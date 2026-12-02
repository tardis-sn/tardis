from __future__ import annotations

import logging
from collections.abc import Collection, Hashable, Mapping
from copy import copy, deepcopy
from dataclasses import dataclass, replace
from time import perf_counter

import astropy.units as u
import numpy as np
import numpy.typing as npt
import pandas as pd
from scipy.optimize import OptimizeResult, least_squares, root
from scipy.special import logsumexp, softmax

from tardis.opacities.sobolevs_from_levels import (
    calculate_sobolev_opacities_from_level_densities,
)
from tardis.plasma.electron_energy_distribution import (
    ThermalElectronEnergyDistribution,
)
from tardis.plasma.equilibrium.inputs import (
    BoundBoundMatrixRates,
    ContinuumCoefficientState,
    ContinuumRateCoefficients,
    DiluteRadiationInputs,
    FixedRateState,
    LevelEquationRates,
    ShellNumberDensity,
    SobolevInputs,
)
from tardis.plasma.equilibrium.ion_populations import IonPopulationSolver
from tardis.plasma.equilibrium.matrix_assembly import (
    assemble_bound_bound_rate_matrix,
)
from tardis.plasma.equilibrium.rate_matrix import (
    AnalyticIonRateMatrix,
    EstimatedIonRateMatrix,
    RateMatrix,
)
from tardis.plasma.equilibrium.rates.collisional_ionization_rates import (
    CollisionalIonizationRateSolver,
)
from tardis.plasma.equilibrium.rates.heating_cooling_rates import (
    AdiabaticThermalRates,
)
from tardis.plasma.equilibrium.rates.photoionization_rates import (
    EstimatedPhotoionizationRateSolver,
)
from tardis.plasma.equilibrium.rates.photoionization_strengths import (
    AnalyticPhotoionizationCoeffSolver,
    SpontaneousRecombinationCoeffSolver,
)
from tardis.plasma.properties.general import (
    BetaElectron,
    BetaRadiation,
    GElectron,
    ThermalGElectron,
)
from tardis.plasma.properties.ion_population import (
    IonNumberDensity,
    PhiSahaNebular,
    RadiationFieldCorrection,
    SahaFactor,
    ThermalPhiSahaLTE,
)
from tardis.plasma.properties.level_population import LevelNumberDensity
from tardis.plasma.properties.partition_function import (
    ThermalLevelBoltzmannFactorLTE,
    ThermalLTEPartitionFunction,
)
from tardis.plasma.radiation_field import DilutePlanckianRadiationField
from tardis.transport.montecarlo.estimators.estimators_continuum import (
    EstimatorsContinuum,
)

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class PlasmaEquilibriumEvaluation:
    """Fixed-density and terminal equilibrium outputs.

    ``relative_level_residual`` contains every physical kinetic equation,
    including the ground state, recomputed using the final absolute levels,
    ion populations and electron density. Unlike ``level_residual``, its
    ground row is not replaced by population normalization. Its flow-scaled
    components are subject to terminal acceptance. ``absolute_level_budget``
    optionally records a separate dimensional accuracy criterion for wholly
    subnormal selected ions; it never replaces these raw relative diagnostics.
    """

    trial_electron_density: pd.Series
    normalized_population: pd.DataFrame
    diagnostic_ion_ratio: pd.Series
    trial_beta_sobolev: pd.DataFrame
    trial_level_residual: pd.DataFrame
    charge_solved_electron_density: pd.Series | None
    absolute_level_population: pd.DataFrame
    ion_population: pd.DataFrame | None
    tau_sobolev: pd.DataFrame
    beta_sobolev: pd.DataFrame
    level_residual: pd.DataFrame
    charge_residual: pd.Series | None
    electron_residual: pd.Series | None
    total_heating: pd.Series | None
    fractional_heating: pd.Series | None
    fixed_heating_rate_density: pd.Series | None
    continuum_coefficients: ContinuumCoefficientState
    level_to_continuum_saha_factor: pd.DataFrame
    lte_ion_population: pd.DataFrame
    lte_level_population: pd.DataFrame
    thermal_budget: pd.DataFrame | None = None
    relative_level_residual: pd.DataFrame | None = None
    absolute_level_budget: pd.DataFrame | None = None
    species_absolute_level_budgets: (
        Mapping[tuple[int, int], pd.DataFrame] | None
    ) = None


def calculate_lte_populations(
    thermal_saha_factor: pd.DataFrame,
    thermal_partition_function: pd.DataFrame,
    elemental_number_density: pd.DataFrame,
    electron_density: pd.Series,
    thermal_level_boltzmann_factor: pd.DataFrame,
    levels: pd.DataFrame | pd.MultiIndex,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculate LTE ion and level populations at an explicit density.

    Parameters
    ----------
    thermal_saha_factor : pandas.DataFrame
        Thermal Saha factors for adjacent ion stages.
    thermal_partition_function : pandas.DataFrame
        Partition functions at electron temperature for each ion.
    elemental_number_density : pandas.DataFrame
        Elemental number densities by shell.
    electron_density : pandas.Series
        Electron number density by shell.
    thermal_level_boltzmann_factor : pandas.DataFrame
        Boltzmann factors at electron temperature for atomic levels.
    levels : pandas.DataFrame or pandas.MultiIndex
        Atomic levels to populate.

    Returns
    -------
    ion_population : pandas.DataFrame
        LTE ion populations by shell.
    level_population : pandas.DataFrame
        LTE level populations by shell.
    """
    ion_population, _ = IonNumberDensity.calculate_with_n_electron(
        thermal_saha_factor,
        thermal_partition_function,
        elemental_number_density,
        electron_density,
        None,
        1e-20,
    )
    ion_population.columns = elemental_number_density.columns
    level_index = levels.index if isinstance(levels, pd.DataFrame) else levels
    level_population = LevelNumberDensity(None).calculate(
        thermal_level_boltzmann_factor,
        ion_population,
        level_index,
        thermal_partition_function,
    )
    level_population.columns = elemental_number_density.columns
    return ion_population, level_population


def calculate_nlte_level_population_residual(
    level_fractions: npt.NDArray[np.float64],
    level_rates: LevelEquationRates,
    rate_matrix_solver: RateMatrix,
    j_blues: pd.DataFrame | None,
    thermal_electron_energy_distribution: ThermalElectronEnergyDistribution
    | None,
    species: tuple[int, int],
    shell_number_density: ShellNumberDensity,
    sobolev: SobolevInputs,
    level_density: npt.NDArray[np.float64] | None = None,
    bound_bound_rates: BoundBoundMatrixRates | None = None,
    case_b: bool = True,
    normalize_residual: bool = False,
    relative_tolerance: float = 1.0e-8,
    continuum_population_ratio: float | None = None,
    replace_normalization_row: bool = True,
    diagnostic_budget: dict[str, npt.NDArray[np.float64]] | None = None,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], float]:
    """Calculate the reduced fixed-density NLTE level residual.

    The auxiliary continuum ratio is eliminated algebraically as

    ``ionized_to_neutral_ratio = (total_ionization_rates @ b)
    / total_recombination_rate``.

    Parameters
    ----------
    level_fractions : numpy.ndarray
        Candidate normalized bound-level fractions.
    level_rates : LevelEquationRates
        Density-specific ionization, recombination, and ionization-loss rates.
    rate_matrix_solver : RateMatrix
        Shared bound-bound matrix owner.
    j_blues : pandas.DataFrame
        Fixed mean intensities for this residual shell.
    thermal_electron_energy_distribution : ThermalElectronEnergyDistribution
        Candidate shell electron distribution.
    species : tuple[int, int]
        Atomic and ion number of the reduced NLTE species.
    shell_number_density : ShellNumberDensity
        Absolute level-density state and selected-level positions.
    sobolev : SobolevInputs
        Line geometry used to calculate candidate beta.
    level_density : numpy.ndarray, optional
        Authoritative absolute level-density state used for final-state
        closure. When omitted, the temporary state implied by the
        ionized-to-neutral ratio is reconstructed from
        ``species_number_density``.
    bound_bound_rates : BoundBoundMatrixRates, optional
        Prepared bound-bound rates for the selected shell.
    case_b : bool, optional
        Suppress recombination directly to the ground level.
    normalize_residual : bool, optional
        Divide kinetic imbalances by gross inflow plus outflow with a
        summation-roundoff allowance. Leave the normalization row dimensionless.
    relative_tolerance : float, optional
        Relative kinetic tolerance used to express the absolute roundoff
        allowance as part of the residual denominator.
    continuum_population_ratio : float, optional
        Authoritative higher-ion to selected-ion number-density ratio for
        final-state closure. Otherwise use the algebraically eliminated ratio.
    replace_normalization_row : bool, optional
        Replace the ground kinetic equation with population normalization for
        reduced solves. False preserves all kinetic equations for validation
        of an authoritative final absolute population.
    diagnostic_budget : dict[str, numpy.ndarray], optional
        Populate with physical net/gross flows and the relative denominator,
        all in s^-1 per selected-ion population. The denominator allowance
        represents rate-summation roundoff, not a population floor.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray, float]
        Component level residual, candidate Sobolev escape probabilities, and
        the reduced ionized-to-neutral ratio.
    """
    level_fractions = np.asarray(level_fractions, dtype=np.float64)
    total_recombination_rates = level_rates.recombination.copy()
    if case_b:
        total_recombination_rates[0] = 0.0
    ionized_to_neutral_ratio = float(
        np.dot(level_rates.ionization, level_fractions)
        / total_recombination_rates.sum()
    )
    if continuum_population_ratio is not None:
        ionized_to_neutral_ratio = continuum_population_ratio
    if level_density is None:
        level_density = shell_number_density.level_number_density.copy()
        level_density[shell_number_density.species_level_positions] = (
            shell_number_density.species_number_density
            / (1.0 + ionized_to_neutral_ratio)
            * level_fractions
        )
    else:
        level_density = np.asarray(level_density, dtype=np.float64).copy()
    _, beta_sobolev = calculate_sobolev_opacities_from_level_densities(
        level_density,
        sobolev.line_indices,
        sobolev.lines_lower_level_index,
        sobolev.lines_upper_level_index,
        sobolev.g_lower,
        sobolev.g_upper,
        sobolev.metastable_upper,
        sobolev.nlte_lines_mask,
        sobolev.tau_coefficient,
    )
    if bound_bound_rates is None:
        if j_blues is None or thermal_electron_energy_distribution is None:
            raise ValueError(
                "Radiation and electron inputs are required when bound-bound "
                "rates are not prepared."
            )
        bound_bound_rates = rate_matrix_solver.prepare_species_rates(
            j_blues,
            thermal_electron_energy_distribution,
            species,
            sobolev.line_index,
        )[0]
    level_rate_matrix = assemble_bound_bound_rate_matrix(
        bound_bound_rates.number_of_levels,
        bound_bound_rates.source_level_idx,
        bound_bound_rates.destination_level_idx,
        bound_bound_rates.radiative_rate_coefficient,
        bound_bound_rates.collisional_rate,
        bound_bound_rates.fixed_rate,
        bound_bound_rates.beta_line_idx,
        beta_sobolev,
    )
    level_rate_matrix += level_rates.ionization_loss_matrix
    recombination_source = total_recombination_rates * ionized_to_neutral_ratio
    level_residual = level_rate_matrix @ level_fractions + recombination_source
    if normalize_residual or diagnostic_budget is not None:
        gross_flow = np.abs(level_rate_matrix) @ np.abs(
            level_fractions
        ) + np.abs(recombination_source)
        # A rate-scaled absolute roundoff allowance, not a population floor:
        # |net_i| <= rtol*gross_i + 64*eps*sum(gross). Uniformly changing
        # all rates therefore cannot alter whether a candidate is accepted.
        flow_scale = (
            gross_flow
            + (64.0 * np.finfo(float).eps / relative_tolerance)
            * gross_flow.sum()
        )
        if diagnostic_budget is not None:
            diagnostic_budget.update(
                net_flow=level_residual.copy(),
                gross_flow=gross_flow,
                flow_scale=flow_scale,
            )
        if normalize_residual:
            level_residual = np.divide(
                level_residual,
                flow_scale,
                out=np.zeros_like(level_residual),
                where=flow_scale != 0.0,
            )
    # Replace the complete ground-state rate equation, including its source.
    # Direct ground recombination still contributes to the continuum ratio.
    if replace_normalization_row:
        level_residual[0] = level_fractions.sum() - 1.0
    return level_residual, beta_sobolev, ionized_to_neutral_ratio


@dataclass(frozen=True)
class IntermediateThermalState:
    """Temperature-dependent inputs shared by evaluation stages."""

    continuum_rate_coefficients: tuple[ContinuumRateCoefficients, ...]
    level_to_continuum_saha_factor: pd.DataFrame
    collisional_ionization_rate_coefficient: pd.DataFrame
    lte_ionization_factor: pd.DataFrame
    continuum_coefficients: ContinuumCoefficientState
    thermal_partition_function: pd.DataFrame
    thermal_level_boltzmann_factor: pd.DataFrame


@dataclass(frozen=True)
class SolvedLevelState:
    """Level-population outputs solved at the trial electron density."""

    fractions: tuple[npt.NDArray[np.float64], ...]
    ionized_to_neutral_ratios: tuple[float, ...]
    full_population: pd.DataFrame
    normalized_population: pd.DataFrame
    trial_escape_probability: pd.DataFrame
    trial_level_residual: pd.DataFrame
    species_index: pd.MultiIndex
    bound_bound_rates: tuple[BoundBoundMatrixRates, ...]


@dataclass(frozen=True)
class LevelClosureSnapshot:
    """Latest completed evaluation and selected-species replay inputs.

    Arrays are retained by reference, not a deep copy of the plasma or an
    evaluation history. Context tuples survive later terminal geometry refreshes.
    """

    evaluation: PlasmaEquilibriumEvaluation
    electron_temperature: npt.NDArray[np.float64]
    shell_number_densities: tuple[ShellNumberDensity, ...]
    continuum_rates: tuple[ContinuumRateCoefficients, ...]
    bound_bound_rates: tuple[BoundBoundMatrixRates, ...]
    evaluation_count: int


class PlasmaEquilibriumEvaluator:
    """Evaluate the reduced fixed-density equilibrium composition.

    The four per-shell input tuples are kept separate so each level-rate
    dependency remains visible at construction and evaluation call sites.
    """

    _is_additional_level_context = False

    def __init__(
        self,
        photoionization_cross_sections: pd.DataFrame,
        level2continuum_edge_idx: pd.Series,
        estimators_continuum: EstimatorsContinuum | None,
        time_simulation: u.Quantity | None,
        volume: u.Quantity | None,
        levels: pd.DataFrame,
        ionization_data: pd.Series,
        rate_matrix_solver: RateMatrix,
        j_blues: pd.DataFrame,
        shell_number_densities: tuple[ShellNumberDensity, ...],
        sobolev_inputs: tuple[SobolevInputs, ...],
        level_population_index: pd.MultiIndex,
        equilibrium_species: tuple[int, int],
        elemental_number_density: pd.DataFrame,
        maximum_electron_density: npt.ArrayLike,
        ion_population_solver: object | None = None,
        ion_population_arguments: Mapping[str, object] | None = None,
        thermal_balance_solver: object | None = None,
        thermal_balance_arguments: Mapping[str, object] | None = None,
        reference_electron_temperature: u.Quantity | None = None,
        radiation_field: DilutePlanckianRadiationField | None = None,
        fixed_rates: FixedRateState | None = None,
        case_b_species: Collection[tuple[int, int]] | None = None,
        time_explosion: u.Quantity | None = None,
        background_level_population_fraction: pd.DataFrame | None = None,
        level_residual_tolerance: float = 1.0e-8,
        dilute_radiation: DiluteRadiationInputs | None = None,
        absolute_level_population_tolerance: float = 0.0,
        additional_species_shell_densities: Mapping[
            tuple[int, int], tuple[ShellNumberDensity, ...]
        ]
        | None = None,
        retain_hydrogen_ground: bool = False,
    ) -> None:
        """Construct an evaluator from fixed scientific inputs.

        Parameters
        ----------
        photoionization_cross_sections : pandas.DataFrame
            Photoionization cross sections for the selected continuum species.
        level2continuum_edge_idx : pandas.Series
            Continuum-estimator positions indexed by level.
        estimators_continuum : EstimatorsContinuum
            Fixed post-Monte-Carlo continuum estimators.
        time_simulation : astropy.units.Quantity
            Monte Carlo simulation time used to normalize estimators.
        volume : astropy.units.Quantity
            Shell volumes used to normalize estimators.
        levels : pandas.DataFrame
            Atomic level energies and statistical weights.
        ionization_data : pandas.Series
            Ionization energies indexed by atomic and ion number.
        rate_matrix_solver : RateMatrix
            Shared bound-bound matrix owner.
        j_blues : pandas.DataFrame
            Fixed post-Monte-Carlo line mean intensities.
        shell_number_densities : tuple[ShellNumberDensity, ...]
            Per-shell absolute number densities, level number densities and species level positions.
        sobolev_inputs : tuple[SobolevInputs, ...]
            Per-shell Sobolev line inputs.
        level_population_index : pandas.MultiIndex
            Complete level-population index used for returned absolute levels.
        equilibrium_species : tuple[int, int]
            Atomic and ion number of the reduced NLTE species.
        elemental_number_density : pandas.DataFrame
            Elemental number density indexed by atomic number and shell.
        maximum_electron_density : array-like
            Maximum electron density used by the charge residual.
        ion_population_solver : IonPopulationSolver, optional
            Existing authoritative charge solver.
        ion_population_arguments : mapping, optional
            Fixed keyword arguments for ``ion_population_solver.solve``.
        thermal_balance_solver : ThermalBalanceSolver, optional
            Existing thermal-rate owner.
        thermal_balance_arguments : mapping, optional
            Fixed keyword arguments for ``thermal_balance_solver.solve``.
        reference_electron_temperature : astropy.units.Quantity, optional
            Temperature at which fixed thermal rate coefficients were built.
        radiation_field : DilutePlanckianRadiationField, optional
            Radiation field used by optional thermal-balance calculations.
        fixed_rates : FixedRateState, optional
            Density-independent rates held fixed during this evaluation.
        case_b_species : collection of tuple[int, int], optional
            Species for which direct recombination to the ground level is
            suppressed in level, ion, and thermal equations. An explicit empty
            collection disables this additional mask. None preserves legacy
            hydrogen level handling and unmodified ion/thermal owner defaults;
            raw hydrogen coefficient suppression is not undone by this policy.
        time_explosion : astropy.units.Quantity, optional
            Homologous expansion age for an electron adiabatic cooling
            estimate in the diagnostic thermal budget. This estimate is not
            included in the thermal-balance residual. Also the relevance
            timescale for optional absolute level-population acceptance.
        background_level_population_fraction : pandas.DataFrame, optional
            Existing excitation fractions, indexed like the full level
            population, for rebuilding ions whose finite input levels sum
            to zero. Nonempty distributions retain their original fractions;
            the reduced NLTE species is still replaced by its solved levels.
            Without this input, zero background populations remain unchanged.
        level_residual_tolerance : float, optional
            Terminal maximum net level flow relative to gross inflow plus outflow.
            An additional absolute allowance of 64 machine epsilons times
            the species' total turnover accommodates summation roundoff.
            The inner solver may return a best-effort physical iterate; this
            tolerance is applied by the outer solver at terminal validation.
        dilute_radiation : DiluteRadiationInputs, optional
            Nebular ionization and dilute-LTE excitation inputs for background
            species without continuum or NLTE rates. Without these inputs,
            background ionization uses LTE and excitation retains its seed.
        absolute_level_population_tolerance : float, optional
            Optional density accuracy in cm^-3 for wholly subnormal selected
            ions. Accept their absolute kinetic error only when total gross
            turnover over ``time_explosion`` is below this density and their
            noncancelled line optical depths are below the relative tolerance.
            Zero disables this criterion. Raw relative residuals are retained.
        additional_species_shell_densities : mapping, optional
            Additional explicit ions with independent reduced level geometry
            in the same shells. These levels enter the same charge solve.
            The adjacent-ion reduction supports one explicit ion per element.
        retain_hydrogen_ground : bool, optional
            Use physical H I ground continuum coefficients, before applying
            the caller's explicit Case B policy.
        """
        self.photoionization_cross_sections = photoionization_cross_sections
        self.last_level_snapshot: LevelClosureSnapshot | None = None
        if (
            not np.isfinite(level_residual_tolerance)
            or level_residual_tolerance <= 0.0
        ):
            raise ValueError(
                "level_residual_tolerance must be finite and positive."
            )
        self.level_residual_tolerance = level_residual_tolerance
        if (
            not np.isfinite(absolute_level_population_tolerance)
            or absolute_level_population_tolerance < 0.0
        ):
            raise ValueError(
                "absolute_level_population_tolerance must be finite and nonnegative."
            )
        self.absolute_level_population_tolerance = (
            absolute_level_population_tolerance
        )
        self.level2continuum_edge_idx = level2continuum_edge_idx
        self.estimators_continuum = estimators_continuum
        self.time_simulation = time_simulation
        self.volume = volume
        self.estimated_photoionization_rate_solver = None
        self.analytic_photoionization_rate_solver = None
        self.spontaneous_recombination_rate_solver = None
        if estimators_continuum is not None:
            self.estimated_photoionization_rate_solver = (
                EstimatedPhotoionizationRateSolver(
                    photoionization_cross_sections,
                    level2continuum_edge_idx,
                    estimators_continuum,
                    time_simulation,
                    volume,
                )
            )
            self.estimated_photoionization_rate_solver.spontaneous_recombination_rate_coeff_solver.retain_hydrogen_ground = retain_hydrogen_ground
        elif radiation_field is not None:
            self.analytic_photoionization_rate_solver = (
                AnalyticPhotoionizationCoeffSolver(
                    photoionization_cross_sections
                )
            )
            self.spontaneous_recombination_rate_solver = (
                SpontaneousRecombinationCoeffSolver(
                    photoionization_cross_sections,
                    retain_hydrogen_ground=retain_hydrogen_ground,
                )
            )
        else:
            raise ValueError(
                "Either fixed continuum estimators or a radiation field is "
                "required."
            )
        self.radiation_field = radiation_field
        self.collisional_ionization_rate_solver = (
            CollisionalIonizationRateSolver(photoionization_cross_sections)
        )
        self.levels = levels
        self.ionization_data = ionization_data
        self.rate_matrix_solver = rate_matrix_solver
        self.j_blues = j_blues.copy(deep=True)
        self.shell_number_densities = shell_number_densities
        self.sobolev_inputs = sobolev_inputs
        self.level_population_index = level_population_index
        self.equilibrium_species = equilibrium_species
        self.elemental_number_density = elemental_number_density.copy(deep=True)
        self.maximum_electron_density = np.asarray(
            maximum_electron_density, dtype=np.float64
        )
        self.ion_population_solver = ion_population_solver
        self.ion_population_arguments = deepcopy(ion_population_arguments or {})
        self.thermal_balance_solver = thermal_balance_solver
        self.thermal_balance_arguments = deepcopy(
            thermal_balance_arguments or {}
        )
        self.reference_electron_temperature = reference_electron_temperature
        self.fixed_rates = fixed_rates
        self.case_b_species = (
            ()
            if additional_species_shell_densities and case_b_species is None
            else case_b_species
        )
        self.time_explosion = time_explosion
        self.background_level_population_fraction = (
            None
            if background_level_population_fraction is None
            else background_level_population_fraction.reindex(
                index=level_population_index,
                columns=elemental_number_density.columns,
            ).copy(deep=True)
        )
        self.dilute_radiation = dilute_radiation
        self._evaluation_count = 0
        # Initial guesses only, never memoized rate solutions or acceptance.
        # Pandas indexes are immutable under the supported input contract.
        self._level_solution_cache: dict[Hashable, npt.NDArray[np.float64]] = {}
        self._level_solution_cache_species = self.equilibrium_species
        self._level_solution_cache_index = self.level_population_index
        self._level_solution_cache_columns = (
            self.elemental_number_density.columns
        )
        if additional_species_shell_densities:
            species_set = (
                equilibrium_species,
                *additional_species_shell_densities,
            )
            if ion_population_solver is None or len(
                {z for z, _ in species_set}
            ) != len(species_set):
                raise ValueError(
                    "Coupled explicit levels need a common ion solver and at most one explicit ion per element."
                )
            if isinstance(
                ion_population_solver, IonPopulationSolver
            ) and isinstance(
                ion_population_solver.rate_matrix_solver, AnalyticIonRateMatrix
            ):
                raise ValueError(
                    "Coupled explicit levels require the shared-coefficient charge matrix, "
                    "not the legacy LTE-weighted analytic ion matrix."
                )
        self._additional_level_contexts: dict[
            tuple[int, int], PlasmaEquilibriumEvaluator
        ] = {}
        # Share fixed coefficient owners and arrays; each context owns its
        # species geometry and level warm-start cache, not a charge solve.
        for species, geometry in (
            additional_species_shell_densities or {}
        ).items():
            context = copy(self)
            context.equilibrium_species = species
            context.shell_number_densities = geometry
            context._level_solution_cache = {}
            context._level_solution_cache_species = species
            context._additional_level_contexts = {}
            context._is_additional_level_context = True
            self._additional_level_contexts[species] = context
        self.equilibrium_species_set = (
            self.equilibrium_species,
            *self._additional_level_contexts,
        )

    @property
    def case_b_species(self) -> frozenset[tuple[int, int]]:
        """Effective level policy, including the legacy hydrogen default."""
        return self._case_b_species

    @case_b_species.setter
    def case_b_species(
        self, species: Collection[tuple[int, int]] | None
    ) -> None:
        """Configure a shared explicit policy, or restore legacy defaults."""
        if species is None and getattr(self, "_additional_level_contexts", {}):
            species = ()
        self._case_b_policy_configured = species is not None
        self._case_b_species = frozenset(
            ((1, 0),) if species is None else species
        )

    def calculate_nebular_ionization_factor(
        self, electron_temperature: npt.NDArray[np.float64]
    ) -> pd.DataFrame:
        """Calculate nebular ionization factors at candidate temperatures.

        Uses the nebular approximation of Mazzali & Lucy (1993) with the
        fixed dilute radiation field.

        Parameters
        ----------
        electron_temperature : numpy.ndarray
            Electron temperatures in each plasma shell [K].

        Returns
        -------
        pandas.DataFrame
            Ionization factor n_(i+1) n_e / n_i indexed by atomic number and
            ion number of the upper ion. Columns are shells.
        """
        radiation_temperature = self.dilute_radiation.radiation_temperature
        dilution_factor = self.dilute_radiation.dilution_factor
        beta_radiation = BetaRadiation(None).calculate(radiation_temperature)
        radiation_field_correction = RadiationFieldCorrection(
            delta_treatment=self.dilute_radiation.delta_treatment
        ).calculate(
            dilution_factor,
            self.ionization_data,
            beta_radiation,
            electron_temperature,
            radiation_temperature,
            BetaElectron(None).calculate(electron_temperature),
        )
        nebular_ionization_factor = PhiSahaNebular.calculate(
            radiation_temperature,
            dilution_factor,
            self.dilute_radiation.zeta_data,
            electron_temperature,
            radiation_field_correction,
            GElectron(None).calculate(beta_radiation),
            beta_radiation,
            self.dilute_radiation.partition_function,
            self.ionization_data,
        )
        nebular_ionization_factor.columns = (
            self.elemental_number_density.columns
        )
        return nebular_ionization_factor

    def calculate_continuum_coefficients(
        self, electron_temperature: npt.NDArray[np.float64]
    ) -> tuple[
        tuple[ContinuumRateCoefficients, ...],
        pd.DataFrame,
        pd.DataFrame,
        pd.DataFrame,
        ContinuumCoefficientState,
        pd.DataFrame,
        pd.DataFrame,
    ]:
        """Calculate candidate-temperature continuum coefficients.

        Parameters
        ----------
        electron_temperature : numpy.ndarray
            Electron temperatures in each plasma shell [K].
        """
        if self.estimated_photoionization_rate_solver is not None:
            (
                photoionization,
                stimulated_recombination,
                spontaneous_recombination,
            ) = self.estimated_photoionization_rate_solver.solve_coefficients(
                electron_temperature * u.K
            )
        else:
            photoionization, stimulated_recombination = (
                self.analytic_photoionization_rate_solver.solve(
                    self.radiation_field,
                    electron_temperature * u.K,
                )
            )
            spontaneous_recombination = (
                self.spontaneous_recombination_rate_solver.solve(
                    electron_temperature * u.K
                )
            )
        collisional_ionization = (
            self.collisional_ionization_rate_solver.solve_coefficients(
                electron_temperature * u.K
            )
        )
        beta_electron = BetaElectron(None).calculate(electron_temperature)
        level_boltzmann_factor = ThermalLevelBoltzmannFactorLTE(None).calculate(
            self.levels.energy,
            self.levels.g,
            beta_electron,
            self.levels.index,
        )
        partition_function = ThermalLTEPartitionFunction(None).calculate(
            level_boltzmann_factor
        )
        thermal_saha_factor = ThermalPhiSahaLTE(None).calculate(
            ThermalGElectron(None).calculate(beta_electron),
            beta_electron,
            partition_function,
            self.ionization_data,
        )
        level_to_continuum_saha_factor = SahaFactor(None).calculate(
            thermal_saha_factor,
            level_boltzmann_factor,
            partition_function,
        )
        shell_index = self.elemental_number_density.columns
        level_to_continuum_saha_factor.columns = shell_index
        collisional_ionization_rate_coefficient = collisional_ionization.copy()
        collisional_ionization_rate_coefficient.columns = shell_index
        thermal_saha_factor.columns = shell_index
        partition_function.columns = shell_index
        level_boltzmann_factor.columns = shell_index
        for frame in (
            photoionization,
            stimulated_recombination,
            spontaneous_recombination,
            collisional_ionization,
        ):
            if len(frame.columns) != len(shell_index):
                raise ValueError(
                    "Continuum rate coefficients must contain one column per shell."
                )
            frame.columns = shell_index
        coefficient_state = ContinuumCoefficientState(
            photoionization.copy(deep=True),
            stimulated_recombination.copy(deep=True),
            spontaneous_recombination.copy(deep=True),
            collisional_ionization.copy(deep=True),
        )
        return (
            self._select_species_continuum_rates(
                coefficient_state, level_to_continuum_saha_factor
            ),
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            thermal_saha_factor,
            coefficient_state,
            partition_function,
            level_boltzmann_factor,
        )

    def _select_species_continuum_rates(
        self,
        coefficient_state: ContinuumCoefficientState,
        level_to_continuum_saha_factor: pd.DataFrame,
    ) -> tuple[ContinuumRateCoefficients, ...]:
        """Prepare shell-local coefficients for this bound species."""
        species_index = self._equilibrium_species_index()
        species_saha_factor = level_to_continuum_saha_factor.reindex(
            species_index
        )
        (
            photoionization,
            stimulated_recombination,
            spontaneous_recombination,
            collisional_ionization,
        ) = (
            frame.reindex(species_index, fill_value=0.0)
            for frame in (
                coefficient_state.photoionization,
                coefficient_state.stimulated_recombination,
                coefficient_state.spontaneous_recombination,
                coefficient_state.collisional_ionization,
            )
        )
        spontaneous_recombination *= species_saha_factor
        stimulated_recombination *= species_saha_factor
        collisional_recombination = collisional_ionization * species_saha_factor

        return tuple(
            ContinuumRateCoefficients(
                photoionization.iloc[:, shell_idx].to_numpy(dtype=np.float64),
                collisional_ionization.iloc[:, shell_idx].to_numpy(
                    dtype=np.float64
                ),
                spontaneous_recombination.iloc[:, shell_idx].to_numpy(
                    dtype=np.float64
                ),
                stimulated_recombination.iloc[:, shell_idx].to_numpy(
                    dtype=np.float64
                ),
                collisional_recombination.iloc[:, shell_idx].to_numpy(
                    dtype=np.float64
                ),
            )
            for shell_idx in range(len(self.elemental_number_density.columns))
        )

    def _calculate_level_equation_rates(
        self,
        shell_idx: int,
        electron_density: float,
        continuum_rates: ContinuumRateCoefficients,
    ) -> LevelEquationRates:
        """Assemble density-specific continuum rates for a shell.

        Parameters
        ----------
        shell_idx : int
            Positional shell index used to select fixed ionization rates.
        electron_density : float
            Electron number density in cm^-3.
        continuum_rates : ContinuumRateCoefficients
            Radiative and collisional level-to-continuum coefficients.

        Returns
        -------
        LevelEquationRates
            Total ionization, recombination, and diagonal ionization losses
            in s^-1. Case B is applied by the consuming level calculation.
        """
        total_ionization_rates = continuum_rates.photoionization + (
            continuum_rates.collisional_ionization * electron_density
        )
        if (
            self.fixed_rates is not None
            and self.fixed_rates.ionization_rates is not None
        ):
            shell = self.elemental_number_density.columns[shell_idx]
            fixed_ionization_rates = self.fixed_rates.ionization_rates
            fixed_species_mask = (
                fixed_ionization_rates.index.get_level_values("atomic_number")
                == self.equilibrium_species[0]
            ) & (
                fixed_ionization_rates.index.get_level_values(
                    "ion_number_source"
                )
                == self.equilibrium_species[1]
            )
            total_ionization_rates = total_ionization_rates + float(
                fixed_ionization_rates.loc[fixed_species_mask, shell].sum()
            )
        total_recombination_rates = (
            continuum_rates.spontaneous_recombination
            + continuum_rates.stimulated_recombination
            + continuum_rates.collisional_recombination * electron_density
        ) * electron_density
        return LevelEquationRates(
            total_ionization_rates,
            total_recombination_rates,
            -np.diag(total_ionization_rates),
        )

    def _calculate_level_state(
        self,
        shell_idx: int,
        electron_density: float,
        electron_temperature: float,
        level_fractions: npt.NDArray[np.float64],
        continuum_rates: ContinuumRateCoefficients,
        population_geometry: ShellNumberDensity,
        sobolev_inputs: SobolevInputs,
        level_density: npt.NDArray[np.float64] | None = None,
        bound_bound_rates: BoundBoundMatrixRates | None = None,
        normalize_residual: bool = False,
        continuum_population_ratio: float | None = None,
        replace_normalization_row: bool = True,
        diagnostic_budget: dict[str, npt.NDArray[np.float64]] | None = None,
    ) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], float]:
        """Evaluate one level residual at an explicit electron density.

        Optional ``diagnostic_budget`` receives physical net/gross flows and
        the relative denominator in s^-1, without altering the returned state.
        """
        level_rates = self._calculate_level_equation_rates(
            shell_idx, electron_density, continuum_rates
        )
        shell_j_blues = None
        electron_distribution = None
        if bound_bound_rates is None:
            shell_j_blues = self.j_blues.iloc[:, [shell_idx]].copy()
            shell_j_blues.columns = pd.RangeIndex(1)
            electron_distribution = ThermalElectronEnergyDistribution(
                0.0 * u.erg,
                np.array([electron_temperature]) * u.K,
                np.array([electron_density]) / u.cm**3,
            )
        residual, beta_sobolev, ionized_to_neutral_ratio = (
            calculate_nlte_level_population_residual(
                level_fractions,
                level_rates,
                self.rate_matrix_solver,
                shell_j_blues,
                electron_distribution,
                self.equilibrium_species,
                population_geometry,
                sobolev_inputs,
                level_density,
                bound_bound_rates,
                self.equilibrium_species in self.case_b_species,
                normalize_residual,
                self.level_residual_tolerance,
                continuum_population_ratio,
                replace_normalization_row,
                diagnostic_budget,
            )
        )
        return residual, beta_sobolev, ionized_to_neutral_ratio

    def _calculate_level_solution(
        self,
        shell_idx: int,
        electron_density: float,
        electron_temperature: float,
        level_seed: npt.NDArray[np.float64],
        continuum_rates: ContinuumRateCoefficients,
        population_geometry: ShellNumberDensity,
        sobolev_inputs: SobolevInputs,
        bound_bound_rates: BoundBoundMatrixRates | None = None,
    ) -> tuple[
        npt.NDArray[np.float64],
        float,
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
    ]:
        """Solve dimensionless level equations, retaining the best physical trial.

        Every candidate is ranked on all physical kinetic rows, including the
        ground equation omitted from the reduced HYBR root. The softmax
        fallback enforces normalization through its coordinates and minimizes
        all physical rows. Intermediate trials may return a finite nonnegative
        best effort; terminal acceptance remains the outer solver's concern.
        Closed shell solutions supply owned warm seeds on later calls, but are
        always ranked against the caller on the current physical equations.
        """
        shell_columns = self.elemental_number_density.columns
        if (
            self._level_solution_cache_species != self.equilibrium_species
            or self._level_solution_cache_index
            is not self.level_population_index
        ):
            self._level_solution_cache.clear()
            self._level_solution_cache_species = self.equilibrium_species
            self._level_solution_cache_index = self.level_population_index
        if self._level_solution_cache_columns is not shell_columns:
            for old_shell in tuple(self._level_solution_cache):
                if old_shell not in shell_columns:
                    del self._level_solution_cache[old_shell]
            self._level_solution_cache_columns = shell_columns
        shell_label = shell_columns[shell_idx]
        cached_seed = self._level_solution_cache.get(shell_label)
        if bound_bound_rates is None:
            shell_j_blues = self.j_blues.iloc[:, [shell_idx]].copy()
            shell_j_blues.columns = pd.RangeIndex(1)
            electron_distribution = ThermalElectronEnergyDistribution(
                0.0 * u.erg,
                np.array([electron_temperature]) * u.K,
                np.array([electron_density]) / u.cm**3,
            )
            bound_bound_rates = self.rate_matrix_solver.prepare_species_rates(
                shell_j_blues,
                electron_distribution,
                self.equilibrium_species,
                sobolev_inputs.line_index,
                None
                if self.fixed_rates is None
                else self.fixed_rates.bound_bound_rates,
            )[0]

        level_solution: npt.NDArray[np.float64] | None = None
        best_residual = np.inf
        candidate_phase = "initial_seed"
        best_candidate_phase = "none"
        optimizer_results: list[tuple[str, OptimizeResult]] = []
        latest_beta_sobolev: npt.NDArray[np.float64] | None = None

        def residual(
            level_fractions: npt.NDArray[np.float64],
            replace_normalization_row: bool = True,
        ) -> npt.NDArray[np.float64]:
            nonlocal level_solution, best_residual, best_candidate_phase
            nonlocal latest_beta_sobolev
            total_fraction = level_fractions.sum()
            fractions = (
                level_fractions / total_fraction
                if total_fraction > 0.0
                else level_fractions
            )
            physical_residual, latest_beta_sobolev, _ = (
                self._calculate_level_state(
                    shell_idx,
                    electron_density,
                    electron_temperature,
                    fractions,
                    continuum_rates,
                    population_geometry,
                    sobolev_inputs,
                    bound_bound_rates=bound_bound_rates,
                    normalize_residual=True,
                    replace_normalization_row=False,
                )
            )
            if (
                total_fraction > 0.0
                and np.isfinite(fractions).all()
                and np.all(fractions >= 0.0)
                and np.isfinite(physical_residual).all()
            ):
                candidate_residual = float(np.max(np.abs(physical_residual)))
                if candidate_residual < best_residual:
                    level_solution = fractions.copy()
                    best_residual = candidate_residual
                    best_candidate_phase = candidate_phase
            if replace_normalization_row:
                physical_residual[0] = total_fraction - 1.0
            return physical_residual

        # An empirical per-level floor lets a retry repopulate excited levels
        # depleted by the previous thermal state while retaining its shape.
        floored_seed = np.maximum(level_seed, 1e-4)
        floored_seed /= floored_seed.sum()
        # Leave a factor-ten margin for the reconstructed ground equation and
        # subsequent ion/opacity coupling, without changing acceptance scaling.
        inner_target = 0.1 * self.level_residual_tolerance
        residual(level_seed)
        initial_residual = best_residual
        cached_residual = np.inf
        if (
            cached_seed is not None
            and cached_seed.shape == level_seed.shape
            and np.isfinite(cached_seed).all()
            and np.all(cached_seed >= 0.0)
            and cached_seed.sum() > 0.0
        ):
            candidate_phase = "warm-start cache"
            cached_residual = float(
                np.max(np.abs(residual(cached_seed.copy(), False)))
            )
        use_warm_seed = cached_residual < initial_residual
        solver_seed = (
            level_solution.copy() if use_warm_seed else level_seed.copy()
        )
        if cached_seed is not None:
            # residual() updates the most recent beta, not necessarily the
            # best candidate's. Freeze opacity at the selected initial seed.
            residual(solver_seed, False)
        logger.debug(
            "Equilibrium level seed for species %s in shell %s: warm start=%s; "
            "caller relative residual=%.6e, cached relative residual=%.6e.",
            self.equilibrium_species,
            shell_label,
            use_warm_seed,
            initial_residual,
            cached_residual,
        )
        frozen_seed: npt.NDArray[np.float64] | None = None
        frozen_seed_residual = np.nan
        initializer_status = "not needed"
        if level_solution is not None and best_residual > inner_target:
            assert latest_beta_sobolev is not None
            frozen_beta = latest_beta_sobolev.copy()
            level_rates = self._calculate_level_equation_rates(
                shell_idx, electron_density, continuum_rates
            )
            recombination = level_rates.recombination.copy()
            if self.equilibrium_species in self.case_b_species:
                recombination[0] = 0.0
            recombination_sum = recombination.sum()
            initializer_status = "unusable recombination rates"
            if (
                np.isfinite(recombination).all()
                and np.all(recombination >= 0.0)
                and np.isfinite(recombination_sum)
                and recombination_sum > 0.0
            ):
                frozen_matrix = assemble_bound_bound_rate_matrix(
                    bound_bound_rates.number_of_levels,
                    bound_bound_rates.source_level_idx,
                    bound_bound_rates.destination_level_idx,
                    bound_bound_rates.radiative_rate_coefficient,
                    bound_bound_rates.collisional_rate,
                    bound_bound_rates.fixed_rate,
                    bound_bound_rates.beta_line_idx,
                    frozen_beta,
                )
                frozen_matrix += level_rates.ionization_loss_matrix
                # Eliminate the continuum without freezing its population:
                # r=(gamma@f)/sum(alpha), so (L+alpha*gamma/sum(alpha))@f=0.
                linear_matrix = frozen_matrix + np.outer(
                    recombination / recombination_sum, level_rates.ionization
                )
                linear_matrix[0] = 1.0
                right_hand_side = np.zeros(len(level_seed))
                right_hand_side[0] = 1.0
                row_scale = np.max(np.abs(linear_matrix), axis=1)
                initializer_status = "singular or nonfinite frozen matrix"
                if np.isfinite(linear_matrix).all() and np.all(row_scale > 0.0):
                    # Equilibrate each kinetic equation separately from the
                    # dimensionless normalization row. No rank cutoff removes
                    # physically small (e.g. 1e-20) transition coefficients.
                    try:
                        linear_population = np.linalg.solve(
                            linear_matrix / row_scale[:, np.newaxis],
                            right_hand_side / row_scale,
                        )
                    except np.linalg.LinAlgError:
                        pass
                    else:
                        population_sum = linear_population.sum()
                        initializer_status = "nonphysical linear population"
                        if (
                            np.isfinite(linear_population).all()
                            and np.all(linear_population >= 0.0)
                            and np.isfinite(population_sum)
                            and population_sum > 0.0
                        ):
                            linear_population /= population_sum
                            continuum_ratio = float(
                                level_rates.ionization
                                @ linear_population
                                / recombination_sum
                            )
                            source = recombination * continuum_ratio
                            net = frozen_matrix @ linear_population + source
                            gross = np.abs(
                                frozen_matrix
                            ) @ linear_population + np.abs(source)
                            denominator = (
                                gross
                                + (
                                    64.0
                                    * np.finfo(float).eps
                                    / self.level_residual_tolerance
                                )
                                * gross.sum()
                            )
                            frozen_residual = np.divide(
                                net,
                                denominator,
                                out=np.zeros_like(net),
                                where=denominator != 0.0,
                            )
                            initializer_status = "unclosed frozen physical rows"
                            if (
                                np.isfinite(frozen_residual).all()
                                and continuum_ratio >= 0.0
                                and np.max(np.abs(frozen_residual))
                                <= self.level_residual_tolerance
                            ):
                                candidate_phase = "frozen-beta initializer"
                                nonlinear_residual = residual(
                                    linear_population,
                                    replace_normalization_row=False,
                                )
                                initializer_status = "nonfinite nonlinear seed"
                                if np.isfinite(nonlinear_residual).all():
                                    frozen_seed = linear_population
                                    frozen_seed_residual = float(
                                        np.max(np.abs(nonlinear_residual))
                                    )
                                    initializer_status = "applied"
        trial_seeds = (level_seed, floored_seed)
        if use_warm_seed:
            trial_seeds = (solver_seed, *trial_seeds)
        if frozen_seed is not None:
            trial_seeds = (frozen_seed, *trial_seeds)
        for attempt_idx, trial_seed in enumerate(trial_seeds, start=1):
            if best_residual <= inner_target:
                break
            candidate_phase = f"HYBR attempt {attempt_idx}"
            root_result = root(residual, trial_seed, options={"xtol": 1e-12})
            optimizer_results.append((candidate_phase, root_result))
            root_solution = root_result.x
            residual(root_solution)
            if best_residual <= inner_target:
                break

            # Log ratios preserve positive, normalized populations while
            # warm starting from the best physical iterate seen by HYBR.
            def calculate_log_ratio_residual(
                log_ratios: npt.NDArray[np.float64],
            ) -> npt.NDArray[np.float64]:
                return residual(
                    softmax(np.concatenate(([0.0], log_ratios))),
                    replace_normalization_row=False,
                )

            minimum_fraction = np.finfo(np.float64).eps
            log_seed = trial_seed if level_solution is None else level_solution
            initial_log_ratios = np.log(
                np.maximum(log_seed[1:], minimum_fraction)
                / max(log_seed[0], minimum_fraction)
            )
            candidate_phase = f"log least-squares attempt {attempt_idx}"
            log_solution = least_squares(
                calculate_log_ratio_residual,
                initial_log_ratios,
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-14,
                max_nfev=3000,
            )
            optimizer_results.append((candidate_phase, log_solution))
            log_fractions = softmax(np.concatenate(([0.0], log_solution.x)))
            residual(log_fractions)
            if best_residual <= inner_target:
                break
        if level_solution is None:
            raise ValueError(
                "Reduced level-population solve returned no physical candidate."
            )
        if not np.isfinite(level_solution).all():
            raise ValueError(
                "Reduced level-population solve returned nonfinite fractions."
            )
        if np.any(level_solution < 0.0):
            raise ValueError(
                "Reduced level-population solve returned negative fractions."
            )
        if level_solution.sum() <= 0.0:
            raise ValueError(
                "Reduced level-population solve returned zero fractions."
            )

        fractions = level_solution / level_solution.sum()
        poor_closure = best_residual > self.level_residual_tolerance
        diagnostic_budget = {} if poor_closure else None
        level_residual, beta_sobolev, ionized_to_neutral_ratio = (
            self._calculate_level_state(
                shell_idx,
                electron_density,
                electron_temperature,
                fractions,
                continuum_rates,
                population_geometry,
                sobolev_inputs,
                bound_bound_rates=bound_bound_rates,
                diagnostic_budget=diagnostic_budget,
            )
        )
        if (
            not np.isfinite(ionized_to_neutral_ratio)
            or ionized_to_neutral_ratio < 0.0
        ):
            raise ValueError(
                "Reduced level-population solve returned an invalid "
                "ionized-to-neutral ratio."
            )
        # Legacy IIP returns a physical iterate at difficult trial points;
        # the workflow checks final closure before accepting a thermal state.
        if not np.isfinite(level_residual).all():
            raise ValueError(
                "Reduced level-population solve returned a nonfinite residual."
            )
        # Recheck the returned normalized vector, not a previous optimizer
        # iterate or the normalization-replaced ground row. Best-effort open
        # candidates do not overwrite a previously successful warm seed.
        cache_residual = residual(fractions, False)
        if (
            np.isfinite(cache_residual).all()
            and np.max(np.abs(cache_residual)) <= inner_target
        ):
            self._level_solution_cache[shell_label] = fractions.copy()
        shell_label = self.elemental_number_density.columns[shell_idx]
        log_level = logging.WARNING if poor_closure else logging.DEBUG
        logger.log(
            logging.INFO if poor_closure else logging.DEBUG,
            "Frozen-beta level initializer for species %s in shell %s: %s; "
            "initial relative residual=%.12e, nonlinear seed residual=%.12e; "
            "retained candidate=%s.",
            self.equilibrium_species,
            shell_label,
            initializer_status,
            initial_residual,
            frozen_seed_residual,
            best_candidate_phase,
        )
        logger.log(
            log_level,
            "Equilibrium inner level solve for species %s in shell %s: "
            "initial relative residual=%.12e, retained relative residual=%.12e "
            "(all physical rows; tolerance=%.3e); improved seed=%s; "
            "relative residual reduction=%.12e; retained candidate=%s.",
            self.equilibrium_species,
            shell_label,
            initial_residual,
            best_residual,
            self.level_residual_tolerance,
            best_residual < initial_residual,
            initial_residual - best_residual,
            best_candidate_phase,
        )
        if diagnostic_budget is not None:
            net_flow = diagnostic_budget["net_flow"]
            gross_flow = diagnostic_budget["gross_flow"]
            flow_scale = diagnostic_budget["flow_scale"]
            relative_flow = np.divide(
                net_flow,
                flow_scale,
                out=np.zeros_like(net_flow),
                where=flow_scale != 0.0,
            )
            worst_level_idx = int(np.argmax(np.abs(relative_flow)))
            temporary_population = (
                population_geometry.species_number_density
                / (1.0 + ionized_to_neutral_ratio)
                * fractions[worst_level_idx]
            )
            logger.warning(
                "Equilibrium inner level closure failure: species=%s, "
                "shell=%s (shell_idx=%d), level=%s, fraction=%.12e, "
                "temporary population=%.12e cm^-3; signed relative "
                "residual=%.12e; net flow=%.12e s^-1, gross flow=%.12e "
                "s^-1, denominator allowance=%.12e s^-1 "
                "(rate-roundoff allowance, not a population floor).",
                self.equilibrium_species,
                shell_label,
                shell_idx,
                self._equilibrium_species_index()[worst_level_idx],
                fractions[worst_level_idx],
                temporary_population,
                relative_flow[worst_level_idx],
                net_flow[worst_level_idx],
                gross_flow[worst_level_idx],
                (64.0 * np.finfo(float).eps / self.level_residual_tolerance)
                * gross_flow.sum(),
            )
        optimizer_log_level = logging.INFO if poor_closure else logging.DEBUG
        if logger.isEnabledFor(optimizer_log_level):
            attempt_summaries = []
            for phase, result in optimizer_results:
                summary = (
                    f"{phase}: success={getattr(result, 'success', None)}, "
                    f"status={getattr(result, 'status', None)}, "
                    f"nfev={getattr(result, 'nfev', None)}, "
                    f"message={str(getattr(result, 'message', '')).strip()!r}"
                )
                if hasattr(result, "jac"):
                    jacobian = np.asarray(result.jac)
                    column_norms = np.linalg.norm(jacobian, axis=0)
                    summary += (
                        f", cost={result.cost:.12e}, "
                        f"optimality={result.optimality:.12e}, "
                        "Jacobian column L2 norm min/max="
                        f"{column_norms.min() if column_norms.size else np.nan:.12e}/"
                        f"{column_norms.max() if column_norms.size else np.nan:.12e}, "
                        f"zero columns={np.count_nonzero(column_norms == 0.0)}"
                        f"/{len(column_norms)}"
                    )
                attempt_summaries.append(summary)
            logger.log(
                optimizer_log_level,
                "Equilibrium inner optimizer diagnostics for species %s in "
                "shell %s: %s",
                self.equilibrium_species,
                shell_label,
                "; ".join(attempt_summaries),
            )
        return (
            fractions,
            ionized_to_neutral_ratio,
            beta_sobolev,
            level_residual,
        )

    def _equilibrium_species_index(self) -> pd.MultiIndex:
        """Return the level index for the reduced NLTE species."""
        level_index = self.level_population_index
        return level_index[
            (
                level_index.get_level_values("atomic_number")
                == self.equilibrium_species[0]
            )
            & (
                level_index.get_level_values("ion_number")
                == self.equilibrium_species[1]
            )
        ]

    def _solve_levels(
        self,
        trial_density: pd.Series,
        electron_temperature: npt.NDArray[np.float64],
        level_seed: pd.DataFrame,
        thermal_state: IntermediateThermalState,
    ) -> SolvedLevelState:
        """Solve all shell-local reduced level equations."""
        fractions: list[npt.NDArray[np.float64]] = []
        ionized_to_neutral_ratios: list[float] = []
        trial_escape_probabilities: list[npt.NDArray[np.float64]] = []
        trial_residuals: list[npt.NDArray[np.float64]] = []
        full_population = pd.DataFrame(
            np.column_stack(
                [
                    geometry.level_number_density
                    for geometry in self.shell_number_densities
                ]
            ),
            index=self.level_population_index,
            columns=self.elemental_number_density.columns,
        )
        electron_distribution = ThermalElectronEnergyDistribution(
            0.0 * u.erg,
            electron_temperature * u.K,
            trial_density.to_numpy() / u.cm**3,
        )
        prepared_bound_bound_rates = (
            self.rate_matrix_solver.prepare_species_rates(
                self.j_blues,
                electron_distribution,
                self.equilibrium_species,
                self.sobolev_inputs[0].line_index,
                (
                    None
                    if self.fixed_rates is None
                    else self.fixed_rates.bound_bound_rates
                ),
            )
        )
        species_index = self._equilibrium_species_index()
        selected_seed = (
            level_seed.loc[species_index]
            if isinstance(level_seed.index, pd.MultiIndex)
            else None
        )
        for shell_idx, (
            continuum_rates,
            population_geometry,
            sobolev_inputs,
        ) in enumerate(
            zip(
                thermal_state.continuum_rate_coefficients,
                self.shell_number_densities,
                self.sobolev_inputs,
                strict=True,
            )
        ):
            if selected_seed is not None:
                seed = selected_seed.iloc[:, shell_idx].to_numpy(dtype=float)
            elif len(level_seed) == len(self.level_population_index):
                seed = level_seed.iloc[
                    population_geometry.species_level_positions, shell_idx
                ].to_numpy(dtype=float)
            else:
                seed = level_seed.iloc[:, shell_idx].to_numpy(dtype=float)
            if self._is_additional_level_context:
                if seed.sum() == 0.0:
                    seed = np.zeros_like(seed)
                    seed[0] = 1.0
                if (
                    self.elemental_number_density.loc[
                        self.equilibrium_species[0]
                    ].iloc[shell_idx]
                    == 0.0
                ):
                    fractions.append(seed / seed.sum())
                    ionized_to_neutral_ratios.append(0.0)
                    trial_escape_probabilities.append(
                        np.ones(len(sobolev_inputs.line_index))
                    )
                    trial_residuals.append(np.zeros_like(seed))
                    continue
            seed = seed / seed.sum()
            shell_result = self._calculate_level_solution(
                shell_idx,
                trial_density.iloc[shell_idx],
                electron_temperature[shell_idx],
                seed,
                continuum_rates,
                population_geometry,
                sobolev_inputs,
                prepared_bound_bound_rates[shell_idx],
            )
            fractions.append(shell_result[0])
            ionized_to_neutral_ratios.append(shell_result[1])
            trial_escape_probabilities.append(shell_result[2])
            trial_residuals.append(shell_result[3])

        columns = self.elemental_number_density.columns
        return SolvedLevelState(
            tuple(fractions),
            tuple(ionized_to_neutral_ratios),
            full_population,
            pd.DataFrame(
                np.asarray(fractions).T, index=species_index, columns=columns
            ),
            pd.DataFrame(
                np.asarray(trial_escape_probabilities).T,
                index=self.sobolev_inputs[0].line_index,
                columns=columns,
            ),
            pd.DataFrame(
                np.asarray(trial_residuals).T,
                index=species_index,
                columns=columns,
            ),
            species_index,
            prepared_bound_bound_rates,
        )

    def _solve_charge_population(
        self,
        state: SolvedLevelState,
        thermal_state: IntermediateThermalState,
        trial_electron_distribution: ThermalElectronEnergyDistribution,
        ion_population_arguments: dict[str, object],
        coupled_level_states: tuple[
            tuple[PlasmaEquilibriumEvaluator, SolvedLevelState], ...
        ] = (),
    ) -> tuple[pd.DataFrame | None, pd.Series | None]:
        """Solve optional charge conservation from the trial level state."""
        if self.ion_population_solver is None:
            return None, None

        if isinstance(
            self.ion_population_solver, IonPopulationSolver
        ) and isinstance(
            self.ion_population_solver.rate_matrix_solver,
            (AnalyticIonRateMatrix, EstimatedIonRateMatrix),
        ):
            self.ion_population_solver.rate_matrix_solver.case_b_species = (
                self.case_b_species
                if self._case_b_policy_configured
                else frozenset()
            )

        estimated_levels = state.full_population.copy(deep=True)
        if coupled_level_states and isinstance(
            self.ion_population_solver, IonPopulationSolver
        ):
            if isinstance(
                self.ion_population_solver.rate_matrix_solver,
                EstimatedIonRateMatrix,
            ):
                self.ion_population_solver.rate_matrix_solver.radiative_ionization_rate_solver.precomputed_continuum_coefficients = thermal_state.continuum_coefficients
        for context, selected in ((self, state), *coupled_level_states):
            for shell_idx, geometry in enumerate(
                context.shell_number_densities
            ):
                temporary_ion = geometry.species_number_density / (
                    1.0 + selected.ionized_to_neutral_ratios[shell_idx]
                )
                estimated_levels.iloc[
                    geometry.species_level_positions, shell_idx
                ] = temporary_ion * selected.fractions[shell_idx]
        trial_density = pd.Series(
            trial_electron_distribution.number_density.to_value("cm^-3"),
            index=self.elemental_number_density.columns,
        )
        lte_ion_population, lte_level_population = calculate_lte_populations(
            thermal_state.lte_ionization_factor,
            thermal_state.thermal_partition_function,
            self.elemental_number_density,
            trial_density,
            thermal_state.thermal_level_boltzmann_factor,
            self.levels,
        )
        solver_arguments = deepcopy(ion_population_arguments)
        solver_arguments.update(
            thermal_electron_energy_distribution=trial_electron_distribution,
            estimated_level_population=estimated_levels,
            lte_level_population=lte_level_population,
            lte_ion_population=lte_ion_population,
            partition_function=thermal_state.thermal_partition_function,
            boltzmann_factor=thermal_state.thermal_level_boltzmann_factor,
            level_to_continuum_saha_factor=(
                thermal_state.level_to_continuum_saha_factor
            ),
        )
        # The solver applies this factor only to species without continuum
        # rates.
        ionization_factor = (
            thermal_state.lte_ionization_factor
            if self.dilute_radiation is None
            else self.calculate_nebular_ionization_factor(
                trial_electron_distribution.temperature.to_value(u.K)
            )
        )
        return self.ion_population_solver.solve(
            lte_ionization_factor=ionization_factor,
            **solver_arguments,
        )

    def _build_absolute_levels(
        self,
        state: SolvedLevelState,
        ion_population: pd.DataFrame | None,
    ) -> pd.DataFrame:
        """Build absolute level populations from normalized shell solutions."""
        absolute_levels = state.full_population.copy(deep=True)
        if ion_population is None:
            for shell_idx, population_geometry in enumerate(
                self.shell_number_densities
            ):
                absolute_levels.iloc[
                    population_geometry.species_level_positions, shell_idx
                ] = (
                    population_geometry.species_number_density
                    / (1.0 + state.ionized_to_neutral_ratios[shell_idx])
                    * state.fractions[shell_idx]
                )
            return absolute_levels

        # Dilute-LTE Boltzmann factors give each ion's level distribution;
        # without them, the fixed input populations keep their distribution.
        base_population = (
            state.full_population
            if self.dilute_radiation is None
            else self.dilute_radiation.level_boltzmann_factor.loc[
                self.level_population_index
            ].set_axis(state.full_population.columns, axis="columns")
        )
        level_atomic_numbers = self.level_population_index.get_level_values(
            "atomic_number"
        )
        level_ion_numbers = self.level_population_index.get_level_values(
            "ion_number"
        )
        for (
            atomic_number,
            ion_number,
        ), ion_density in ion_population.iterrows():
            positions = np.flatnonzero(
                (level_atomic_numbers == atomic_number)
                & (level_ion_numbers == ion_number)
            )
            base_ion_density = base_population.iloc[positions].sum()
            nonzero_density = base_ion_density != 0.0
            base_values = base_ion_density.to_numpy()
            safe_base_values = np.where(
                nonzero_density.to_numpy(), base_values, 1.0
            )
            scaled_values = (
                base_population.iloc[positions].to_numpy()
                / safe_base_values
                * ion_density.to_numpy()
            )
            scaled_values[:, ~nonzero_density.to_numpy()] = (
                state.full_population.iloc[positions].to_numpy()[
                    :, ~nonzero_density.to_numpy()
                ]
            )
            if self.background_level_population_fraction is not None:
                empty = (~nonzero_density.to_numpy()) & np.isfinite(
                    state.full_population.iloc[positions].to_numpy()
                ).all(axis=0)
                background_values = (
                    self.background_level_population_fraction.iloc[
                        positions
                    ].to_numpy()
                    * ion_density.to_numpy()
                )
                scaled_values[:, empty] = background_values[:, empty]
            absolute_levels.iloc[positions] = scaled_values

        species_ion_population = ion_population.loc[self.equilibrium_species]
        absolute_levels.iloc[
            self.level_population_index.get_indexer(state.species_index)
        ] = state.normalized_population.multiply(
            species_ion_population, axis=1
        ).to_numpy()
        return absolute_levels

    def _calculate_final_opacities(
        self,
        absolute_levels: pd.DataFrame,
        state: SolvedLevelState,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Calculate terminal Sobolev optical depths and escape probabilities."""
        final_tau = []
        final_escape_probabilities = []
        for shell_idx, sobolev_inputs in enumerate(self.sobolev_inputs):
            tau, beta = calculate_sobolev_opacities_from_level_densities(
                absolute_levels.iloc[:, shell_idx].to_numpy(dtype=float),
                sobolev_inputs.line_indices,
                sobolev_inputs.lines_lower_level_index,
                sobolev_inputs.lines_upper_level_index,
                sobolev_inputs.g_lower,
                sobolev_inputs.g_upper,
                sobolev_inputs.metastable_upper,
                sobolev_inputs.nlte_lines_mask,
                sobolev_inputs.tau_coefficient,
            )
            final_tau.append(tau)
            final_escape_probabilities.append(beta)
        columns = self.elemental_number_density.columns
        line_index = self.sobolev_inputs[0].line_index
        return (
            pd.DataFrame(
                np.asarray(final_tau).T, index=line_index, columns=columns
            ),
            pd.DataFrame(
                np.asarray(final_escape_probabilities).T,
                index=line_index,
                columns=columns,
            ),
        )

    def _calculate_final_residual(
        self,
        final_density: pd.Series,
        electron_temperature: npt.NDArray[np.float64],
        absolute_levels: pd.DataFrame,
        state: SolvedLevelState,
        thermal_state: IntermediateThermalState,
        normalize_residual: bool = False,
        ion_population: pd.DataFrame | None = None,
    ) -> pd.DataFrame:
        """Re-evaluate level equations at the terminal absolute population."""
        residuals = []
        bound_bound_rates = state.bound_bound_rates
        if normalize_residual:
            electron_distribution = ThermalElectronEnergyDistribution(
                0.0 * u.erg,
                electron_temperature * u.K,
                final_density.to_numpy(dtype=float) / u.cm**3,
            )
            bound_bound_rates = self.rate_matrix_solver.prepare_species_rates(
                self.j_blues,
                electron_distribution,
                self.equilibrium_species,
                self.sobolev_inputs[0].line_index,
                (
                    None
                    if self.fixed_rates is None
                    else self.fixed_rates.bound_bound_rates
                ),
            )
        for shell_idx, (
            continuum_rates,
            population_geometry,
            sobolev_inputs,
        ) in enumerate(
            zip(
                thermal_state.continuum_rate_coefficients,
                self.shell_number_densities,
                self.sobolev_inputs,
                strict=True,
            )
        ):
            if self._is_additional_level_context and (
                self.elemental_number_density.loc[
                    self.equilibrium_species[0]
                ].iloc[shell_idx]
                == 0.0
            ):
                residuals.append(np.zeros_like(state.fractions[shell_idx]))
                continue
            fractions = state.fractions[shell_idx]
            continuum_population_ratio = None
            if normalize_residual:
                species_levels = (
                    absolute_levels.loc[state.species_index]
                    .iloc[:, shell_idx]
                    .to_numpy(dtype=float)
                )
                species_density = species_levels.sum()
                if species_density > 0.0:
                    fractions = species_levels / species_density
                    if ion_population is not None:
                        upper_species = (
                            self.equilibrium_species[0],
                            self.equilibrium_species[1] + 1,
                        )
                        continuum_population_ratio = float(
                            ion_population.loc[upper_species].iloc[shell_idx]
                            / species_density
                        )
                elif (
                    self.elemental_number_density.iloc[:, shell_idx].loc[
                        self.equilibrium_species[0]
                    ]
                    == 0.0
                ):
                    residuals.append(np.zeros_like(fractions))
                    continue
            residuals.append(
                self._calculate_level_state(
                    shell_idx,
                    final_density.iloc[shell_idx],
                    electron_temperature[shell_idx],
                    fractions,
                    continuum_rates,
                    population_geometry,
                    sobolev_inputs,
                    absolute_levels.iloc[:, shell_idx].to_numpy(dtype=float),
                    bound_bound_rates[shell_idx],
                    normalize_residual,
                    continuum_population_ratio,
                    not normalize_residual,
                )[0]
            )
        return pd.DataFrame(
            np.asarray(residuals).T,
            index=state.species_index,
            columns=self.elemental_number_density.columns,
        )

    def _calculate_absolute_level_budget(
        self,
        final_density: pd.Series,
        electron_temperature: npt.NDArray[np.float64],
        absolute_levels: pd.DataFrame,
        ion_population: pd.DataFrame | None,
        state: SolvedLevelState,
        thermal_state: IntermediateThermalState,
        beta_sobolev: pd.DataFrame,
    ) -> pd.DataFrame | None:
        """Bound absolute turnover and opacity of wholly subnormal ions.

        Parameters
        ----------
        final_density : pandas.Series
            Authoritative final electron densities in cm^-3.
        electron_temperature : numpy.ndarray
            Final electron temperatures in K, in shell order.
        absolute_levels : pandas.DataFrame
            Represented level number densities in cm^-3.
        ion_population : pandas.DataFrame or None
            Authoritative ion number densities, including the adjacent upper
            ion. Missing authoritative ions disable absolute acceptance.
        state : SolvedLevelState
            Selected-level labels and fractional-solve state.
        thermal_state : IntermediateThermalState
            Primitive continuum coefficients at the final temperature.
        beta_sobolev : pandas.DataFrame
            Escape probabilities at the final absolute population geometry.

        Returns
        -------
        pandas.DataFrame or None
            Per-shell acceptance and natural-log magnitude bounds, expressed
            relative to canonical units: cm^-3 s^-1 for turnover and cm^-3
            for turnover integrated over the expansion age. Optical-depth
            bounds are dimensionless. None means
            the opt-in tolerance, timescale or authoritative ions are absent.

        Notes
        -----
        ``sum(abs(A) @ n + alpha*n_upper)`` bounds every net population flow
        at fixed rates. Log-domain products preserve subnormal contributions
        before multiplying by a potentially large age. No populations or raw
        kinetic residuals are changed by this snapshot relevance test.
        Directed bound-bound channels are counted as incoming plus outgoing
        turnover, avoiding premature products while conservatively bounding
        the matrix expression even if channels share a source/destination.
        """
        tolerance = self.absolute_level_population_tolerance
        if (
            not np.isfinite(tolerance)
            or tolerance <= 0.0
            or self.time_explosion is None
            or ion_population is None
        ):
            return None
        timescale = float(self.time_explosion.to_value(u.s))
        if not np.isfinite(timescale) or timescale <= 0.0:
            return None
        columns = absolute_levels.columns
        budget = pd.DataFrame(
            {
                "accepted": False,
                "parent_density": ion_population.loc[
                    self.equilibrium_species, columns
                ],
                "log_gross_turnover": np.nan,
                "log_integrated_turnover": np.nan,
                "log_optical_depth_bound": np.nan,
                "timescale": timescale,
                "density_tolerance": tolerance,
                "opacity_tolerance": self.level_residual_tolerance,
            },
            index=columns,
        )
        species_levels = absolute_levels.loc[state.species_index]
        represented_values = species_levels.to_numpy(dtype=float)
        represented_sum = represented_values.sum(axis=0)
        parent = budget["parent_density"].to_numpy(dtype=float)
        eligible = (
            np.isfinite(parent)
            & (parent >= 0.0)
            & (parent < np.finfo(float).tiny)
            & (parent <= tolerance)
            & np.isfinite(represented_values).all(axis=0)
            & (represented_values >= 0.0).all(axis=0)
            & (represented_sum < np.finfo(float).tiny)
            & (represented_sum <= tolerance)
            & np.isfinite(final_density.to_numpy())
            & (final_density.to_numpy() > 0.0)
            & np.isfinite(electron_temperature)
            & (electron_temperature > 0.0)
        )
        if not eligible.any():
            return budget
        rates = self.rate_matrix_solver.prepare_species_rates(
            self.j_blues,
            ThermalElectronEnergyDistribution(
                0.0 * u.erg,
                electron_temperature * u.K,
                final_density.to_numpy() / u.cm**3,
            ),
            self.equilibrium_species,
            self.sobolev_inputs[0].line_index,
            None
            if self.fixed_rates is None
            else self.fixed_rates.bound_bound_rates,
        )
        upper_species = (
            self.equilibrium_species[0],
            self.equilibrium_species[1] + 1,
        )
        for shell_idx in np.flatnonzero(eligible):
            shell = columns[shell_idx]
            continuum = thermal_state.continuum_rate_coefficients[shell_idx]
            recombination_coefficients = np.array(
                [
                    continuum.spontaneous_recombination,
                    continuum.stimulated_recombination,
                    continuum.collisional_recombination,
                ]
            )
            if self.equilibrium_species in self.case_b_species:
                recombination_coefficients[:, 0] = 0.0
            upper_density = float(ion_population.loc[upper_species, shell])
            bound = rates[shell_idx]
            beta = beta_sobolev.iloc[:, shell_idx].to_numpy(dtype=float)
            fixed_ionization = np.zeros(0)
            if (
                self.fixed_rates is not None
                and self.fixed_rates.ionization_rates is not None
            ):
                fixed = self.fixed_rates.ionization_rates
                selected_ion = (
                    fixed.index.get_level_values("atomic_number")
                    == self.equilibrium_species[0]
                ) & (
                    fixed.index.get_level_values("ion_number_source")
                    == self.equilibrium_species[1]
                )
                fixed_ionization = fixed.loc[selected_ion, shell].to_numpy(
                    dtype=float
                )
            positive_inputs = (
                continuum.photoionization,
                continuum.collisional_ionization,
                continuum.spontaneous_recombination,
                continuum.stimulated_recombination,
                continuum.collisional_recombination,
                fixed_ionization,
                bound.radiative_rate_coefficient,
                bound.collisional_rate,
                bound.fixed_rate,
                beta,
                np.array([upper_density]),
            )
            if any(
                not np.isfinite(values).all() or np.any(values < 0.0)
                for values in positive_inputs
            ):
                continue
            geometry = self.sobolev_inputs[shell_idx]
            line_idx = np.empty(0, dtype=np.int64)
            if len(geometry.line_index):
                selected_lines = geometry.line_index.droplevel(
                    ["level_number_lower", "level_number_upper"]
                ).isin([self.equilibrium_species])
                line_idx = geometry.line_indices[selected_lines]
            coefficients = geometry.tau_coefficient[line_idx]
            lower_weights = geometry.g_lower[line_idx]
            upper_weights = geometry.g_upper[line_idx]
            if (
                not np.isfinite(coefficients).all()
                or np.any(coefficients < 0.0)
                or not np.isfinite(lower_weights).all()
                or not np.isfinite(upper_weights).all()
                or np.any(lower_weights <= 0.0)
                or np.any(upper_weights <= 0.0)
            ):
                continue
            shell_levels = absolute_levels.iloc[:, shell_idx].to_numpy(
                dtype=float
            )
            lower_density = shell_levels[
                geometry.lines_lower_level_index[line_idx]
            ]
            upper_level_density = shell_levels[
                geometry.lines_upper_level_index[line_idx]
            ]
            with np.errstate(divide="ignore"):
                log_population = np.log(represented_values[:, shell_idx])
                log_electron_density = np.log(final_density.iloc[shell_idx])
                log_radiative = np.full(len(bound.beta_line_idx), -np.inf)
                radiative = bound.beta_line_idx >= 0
                log_radiative[radiative] = np.log(
                    bound.radiative_rate_coefficient[radiative]
                ) + np.log(beta[bound.beta_line_idx[radiative]])
                # Every directed bound-bound transition contributes once to
                # inflow and once to outflow. Preserve individual channels
                # before products/sums so even rate*beta and alpha*n_e cannot
                # underflow away a significant integrated contribution.
                log_bound = (
                    np.log(2.0)
                    + logsumexp(
                        np.array(
                            [
                                log_radiative,
                                np.log(bound.collisional_rate),
                                np.log(bound.fixed_rate),
                            ]
                        ),
                        axis=0,
                    )
                    + log_population[bound.source_level_idx]
                )
                log_ionization = (
                    np.logaddexp(
                        np.logaddexp(
                            np.log(continuum.photoionization),
                            np.log(continuum.collisional_ionization)
                            + log_electron_density,
                        ),
                        logsumexp(np.log(fixed_ionization)),
                    )
                    + log_population
                )
                log_recombination = (
                    np.log(recombination_coefficients)
                    + np.array([1.0, 1.0, 2.0])[:, None] * log_electron_density
                    + np.log(upper_density)
                )
                log_gross = float(
                    logsumexp(
                        np.concatenate(
                            (
                                log_bound,
                                log_ionization,
                                log_recombination.ravel(),
                            )
                        )
                    )
                )
                log_integrated = log_gross + np.log(timescale)
                log_tau = float(
                    np.max(
                        np.log(coefficients)
                        + np.logaddexp(
                            np.log(lower_density),
                            np.log(lower_weights)
                            - np.log(upper_weights)
                            + np.log(upper_level_density),
                        ),
                        initial=-np.inf,
                    )
                )
            budget.loc[
                shell,
                [
                    "log_gross_turnover",
                    "log_integrated_turnover",
                    "log_optical_depth_bound",
                ],
            ] = (
                log_gross,
                log_integrated,
                log_tau,
            )
            # Conservatively stay inside the log-comparison boundary by a
            # roundoff-sized margin; exact zero turnover/opacity is allowed.
            limits = np.log([tolerance, self.level_residual_tolerance])
            magnitudes = np.array([log_integrated, log_tau])
            finite_magnitudes = np.where(
                np.isfinite(magnitudes), magnitudes, 0.0
            )
            margin = (
                64
                * np.finfo(float).eps
                * (1.0 + np.abs(finite_magnitudes) + np.abs(limits))
            )
            budget.loc[shell, "accepted"] = bool(
                np.all(
                    np.isneginf(magnitudes) | (magnitudes + margin <= limits)
                )
            )
        return budget

    def _calculate_heating(
        self,
        final_electron_distribution: ThermalElectronEnergyDistribution,
        absolute_levels: pd.DataFrame,
        ion_population: pd.DataFrame | None,
        thermal_state: IntermediateThermalState,
    ) -> tuple[pd.Series | None, pd.Series | None, pd.DataFrame | None]:
        """Calculate optional thermal-balance output."""
        if self.thermal_balance_solver is None:
            return None, None, None
        solver_arguments = deepcopy(self.thermal_balance_arguments)
        electron_rate_solver = self.rate_matrix_solver.electron_rate_solver
        collisional_rates = electron_rate_solver.solve(
            final_electron_distribution.temperature
        )
        transition_count = len(collisional_rates) // 2
        transition_index = electron_rate_solver.all_collisional_strengths_index
        collisional_excitation = collisional_rates.iloc[
            :transition_count
        ].copy()
        collisional_deexcitation = collisional_rates.iloc[
            transition_count:
        ].copy()
        collisional_excitation.index = transition_index
        collisional_deexcitation.index = transition_index
        collisional_excitation.columns = absolute_levels.columns
        collisional_deexcitation.columns = absolute_levels.columns
        if self.reference_electron_temperature is not None:
            reference_rates = electron_rate_solver.solve(
                self.reference_electron_temperature
            )
            reference_excitation = reference_rates.iloc[
                :transition_count
            ].copy()
            reference_deexcitation = reference_rates.iloc[
                transition_count:
            ].copy()
            reference_excitation.index = transition_index
            reference_deexcitation.index = transition_index
            reference_excitation.columns = absolute_levels.columns
            reference_deexcitation.columns = absolute_levels.columns
            fixed_excitation = self.thermal_balance_arguments[
                "collisional_excitation_rate_coefficient"
            ]
            fixed_deexcitation = self.thermal_balance_arguments[
                "collisional_deexcitation_rate_coefficient"
            ]
            collisional_excitation = fixed_excitation.multiply(
                collisional_excitation / reference_excitation
            ).reindex(fixed_excitation.index)
            collisional_deexcitation = fixed_deexcitation.multiply(
                collisional_deexcitation / reference_deexcitation
            ).reindex(fixed_deexcitation.index)
        solver_arguments.update(
            collisional_excitation_rate_coefficient=collisional_excitation,
            collisional_deexcitation_rate_coefficient=collisional_deexcitation,
        )
        solver_arguments.update(
            thermal_electron_distribution=final_electron_distribution,
            level_population=absolute_levels,
            ion_population=ion_population,
            collisional_ionization_rate_coefficient=(
                thermal_state.collisional_ionization_rate_coefficient
            ),
            level_population_ratio=thermal_state.level_to_continuum_saha_factor,
        )
        if (
            self.fixed_rates is not None
            and self.fixed_rates.heating_rate_density is not None
        ):
            solver_arguments["nonthermal_heating_rate_density"] = (
                self.fixed_rates.heating_rate_density
            )
        if self._case_b_policy_configured:
            solver_arguments["case_b_species"] = self.case_b_species
        solver = deepcopy(self.thermal_balance_solver)
        total_heating, fractional_heating = solver.solve(**solver_arguments)
        thermal_budget = getattr(solver, "last_budget", None)
        if thermal_budget is not None:
            thermal_budget = thermal_budget.copy()
            thermal_budget["electron_density"] = (
                final_electron_distribution.number_density.to_value(u.cm**-3)
            )
            thermal_budget["electron_temperature"] = (
                final_electron_distribution.temperature.to_value(u.K)
            )
            if self.time_explosion is not None:
                thermal_budget["time_explosion"] = self.time_explosion.to_value(
                    u.s
                )
                thermal_budget["adiabatic_cooling_estimate"] = (
                    AdiabaticThermalRates()
                    .solve(final_electron_distribution, self.time_explosion)
                    .to_value(u.erg / (u.cm**3 * u.s))
                )
        return (
            total_heating,
            fractional_heating,
            thermal_budget,
        )

    def refine_terminal(
        self,
        electron_density: npt.NDArray[np.float64],
        electron_temperature: npt.NDArray[np.float64],
        previous_evaluation: PlasmaEquilibriumEvaluation,
    ) -> PlasmaEquilibriumEvaluation:
        """Refine levels using the authoritative terminal population geometry.

        Parameters
        ----------
        electron_density : numpy.ndarray
            Trial electron number densities [cm^-3].
        electron_temperature : numpy.ndarray
            Trial electron temperatures [K].
        previous_evaluation : PlasmaEquilibriumEvaluation
            Terminal snapshot whose absolute populations and ion totals supply
            the new Sobolev geometry and charge-solver seed. The snapshot is
            not mutated. The refreshed context remains fixed during any
            subsequent outer density-temperature optimization.

        Returns
        -------
        PlasmaEquilibriumEvaluation
            Reconstructed levels, ions, opacities and physical residuals.
        """
        ions = previous_evaluation.ion_population
        for context in (
            self,
            *getattr(self, "_additional_level_contexts", {}).values(),
        ):
            species = context.equilibrium_species
            upper_species = (species[0], species[1] + 1)
            geometries = []
            for shell_idx, geometry in enumerate(
                context.shell_number_densities
            ):
                if ions is None:
                    neutral_density = (
                        previous_evaluation.absolute_level_population.loc[
                            previous_evaluation.normalized_population.index
                        ]
                        .iloc[:, shell_idx]
                        .sum()
                    )
                    species_density = neutral_density * (
                        1.0
                        + previous_evaluation.diagnostic_ion_ratio.iloc[
                            shell_idx
                        ]
                    )
                else:
                    # The eliminated continuum describes only this adjacent pair.
                    # Higher stages (e.g. He III) must not inflate neutral opacity.
                    species_density = float(
                        ions.loc[[species, upper_species]]
                        .iloc[:, shell_idx]
                        .sum()
                    )
                geometries.append(
                    ShellNumberDensity(
                        float(species_density),
                        previous_evaluation.absolute_level_population.iloc[
                            :, shell_idx
                        ].to_numpy(dtype=np.float64, copy=True),
                        geometry.species_level_positions,
                    )
                )
            context.shell_number_densities = tuple(geometries)
        if ions is not None:
            self.ion_population_arguments = {
                **self.ion_population_arguments,
                "estimated_ion_population": ions.copy(deep=True),
            }
        return self.evaluate(
            electron_density,
            electron_temperature,
            previous_evaluation.normalized_population,
        )

    def evaluate(
        self,
        trial_electron_density: npt.NDArray[np.float64],
        electron_temperature: npt.NDArray[np.float64],
        level_seed: pd.DataFrame,
    ) -> PlasmaEquilibriumEvaluation:
        """Evaluate levels and the existing optional charge/thermal stages.

        Parameters
        ----------
        trial_electron_density : numpy.ndarray
            Trial electron densities in each plasma shell [cm^-3].
        electron_temperature : numpy.ndarray
            Electron temperatures in each plasma shell [K]. The array must
            use the plasma's shell ordering and contain unitless float values.
        level_seed : pandas.DataFrame
            Initial normalized level populations.
        """
        self._evaluation_count += 1
        evaluation_idx = self._evaluation_count
        evaluation_start_time = perf_counter()
        logger.debug(
            "Starting plasma equilibrium evaluator call %d.", evaluation_idx
        )
        trial_density = pd.Series(
            np.asarray(trial_electron_density, dtype=np.float64),
            index=self.elemental_number_density.columns,
        )
        if np.any(trial_density <= 0.0):
            raise ValueError("Trial electron densities must be positive.")

        trial_electron_distribution = ThermalElectronEnergyDistribution(
            0.0 * u.erg,
            electron_temperature * u.K,
            trial_density.to_numpy() / u.cm**3,
        )
        stage_start_time = perf_counter()
        (
            continuum_rate_coefficients,
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            lte_ionization_factor,
            continuum_coefficients,
            thermal_partition_function,
            thermal_level_boltzmann_factor,
        ) = self.calculate_continuum_coefficients(electron_temperature)
        logger.debug(
            "Plasma equilibrium evaluator call %d finished continuum "
            "coefficients in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )
        stage_start_time = perf_counter()
        thermal_state = IntermediateThermalState(
            continuum_rate_coefficients,
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            lte_ionization_factor,
            continuum_coefficients,
            thermal_partition_function,
            thermal_level_boltzmann_factor,
        )
        level_state = self._solve_levels(
            trial_density, electron_temperature, level_seed, thermal_state
        )
        level_contexts = []
        for context in self._additional_level_contexts.values():
            context.case_b_species = self.case_b_species
            context.absolute_level_population_tolerance = (
                self.absolute_level_population_tolerance
            )
            context.level_residual_tolerance = self.level_residual_tolerance
            context_thermal = replace(
                thermal_state,
                continuum_rate_coefficients=context._select_species_continuum_rates(
                    thermal_state.continuum_coefficients,
                    thermal_state.level_to_continuum_saha_factor,
                ),
            )
            context_state = context._solve_levels(
                trial_density, electron_temperature, level_seed, context_thermal
            )
            level_contexts.append((context, context_state, context_thermal))
        logger.debug(
            "Plasma equilibrium evaluator call %d finished level populations "
            "in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )
        stage_start_time = perf_counter()
        ion_population, solved_density = self._solve_charge_population(
            level_state,
            thermal_state,
            trial_electron_distribution,
            self.ion_population_arguments,
            tuple((context, state) for context, state, _ in level_contexts),
        )
        logger.debug(
            "Plasma equilibrium evaluator call %d finished ion populations "
            "in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )

        stage_start_time = perf_counter()
        final_density = (
            trial_density.copy(deep=True)
            if solved_density is None
            else pd.Series(
                np.asarray(solved_density, dtype=np.float64),
                index=trial_density.index,
            )
        )
        final_electron_distribution = ThermalElectronEnergyDistribution(
            0.0 * u.erg,
            electron_temperature * u.K,
            final_density.to_numpy() / u.cm**3,
        )
        absolute_levels = self._build_absolute_levels(
            level_state, ion_population
        )
        for context, state, _ in level_contexts:
            absolute_levels.loc[state.species_index] = (
                state.normalized_population.multiply(
                    ion_population.loc[context.equilibrium_species],
                    axis=1,
                )
            )
        lte_ion_population, lte_level_population = calculate_lte_populations(
            thermal_state.lte_ionization_factor,
            thermal_state.thermal_partition_function,
            self.elemental_number_density,
            final_density,
            thermal_state.thermal_level_boltzmann_factor,
            self.levels,
        )
        logger.debug(
            "Plasma equilibrium evaluator call %d finished absolute and LTE "
            "populations in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )

        charge_residual = None
        electron_residual = None
        if ion_population is not None and solved_density is not None:
            charges = ion_population.index.get_level_values(
                "ion_number"
            ).to_numpy()
            charge_density = ion_population.multiply(charges, axis=0).sum()
            charge_residual = (
                charge_density - solved_density
            ) / self.maximum_electron_density

            electron_residual = (solved_density - trial_density) / trial_density
        stage_start_time = perf_counter()
        final_tau, final_escape_probabilities = self._calculate_final_opacities(
            absolute_levels, level_state
        )
        logger.debug(
            "Plasma equilibrium evaluator call %d finished Sobolev opacities "
            "in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )
        stage_start_time = perf_counter()
        total_heating, fractional_heating, thermal_budget = (
            self._calculate_heating(
                final_electron_distribution,
                absolute_levels,
                ion_population,
                thermal_state,
            )
        )
        logger.debug(
            "Plasma equilibrium evaluator call %d finished thermal balance "
            "in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )
        stage_start_time = perf_counter()
        final_residual = self._calculate_final_residual(
            final_density,
            electron_temperature,
            absolute_levels,
            level_state,
            thermal_state,
        )
        relative_level_residual = self._calculate_final_residual(
            final_density,
            electron_temperature,
            absolute_levels,
            level_state,
            thermal_state,
            normalize_residual=True,
            ion_population=ion_population,
        )
        absolute_level_budget = self._calculate_absolute_level_budget(
            final_density,
            electron_temperature,
            absolute_levels,
            ion_population,
            level_state,
            thermal_state,
            final_escape_probabilities,
        )
        normalized_population = level_state.normalized_population
        trial_escape_probability = level_state.trial_escape_probability
        trial_level_residual = level_state.trial_level_residual
        species_budgets = None
        if level_contexts:
            normalized_populations = [normalized_population]
            trial_level_residuals = [trial_level_residual]
            final_residuals = [final_residual]
            relative_level_residuals = [relative_level_residual]
            trial_escape_probability = trial_escape_probability.copy()
            species_budgets = {}
            if absolute_level_budget is not None:
                species_budgets[self.equilibrium_species] = (
                    absolute_level_budget
                )
            absolute_level_budget = None
            for context, state, context_thermal in level_contexts:
                normalized_populations.append(state.normalized_population)
                trial_level_residuals.append(state.trial_level_residual)
                line_mask = trial_escape_probability.index.droplevel(
                    ["level_number_lower", "level_number_upper"]
                ).isin([context.equilibrium_species])
                trial_escape_probability.loc[line_mask] = (
                    state.trial_escape_probability.loc[line_mask]
                )
                final_residuals.append(
                    context._calculate_final_residual(
                        final_density,
                        electron_temperature,
                        absolute_levels,
                        state,
                        context_thermal,
                    )
                )
                relative_level_residuals.append(
                    context._calculate_final_residual(
                        final_density,
                        electron_temperature,
                        absolute_levels,
                        state,
                        context_thermal,
                        normalize_residual=True,
                        ion_population=ion_population,
                    )
                )
                budget = context._calculate_absolute_level_budget(
                    final_density,
                    electron_temperature,
                    absolute_levels,
                    ion_population,
                    state,
                    context_thermal,
                    final_escape_probabilities,
                )
                if budget is not None:
                    species_budgets[context.equilibrium_species] = budget
            normalized_population = pd.concat(
                normalized_populations
            ).sort_index()
            trial_level_residual = pd.concat(trial_level_residuals).sort_index()
            final_residual = pd.concat(final_residuals).sort_index()
            relative_level_residual = pd.concat(
                relative_level_residuals
            ).sort_index()
        logger.debug(
            "Plasma equilibrium evaluator call %d finished final level "
            "residual in %.3f s.",
            evaluation_idx,
            perf_counter() - stage_start_time,
        )
        evaluation_elapsed = perf_counter() - evaluation_start_time
        logger.log(
            logging.INFO if evaluation_elapsed >= 10.0 else logging.DEBUG,
            "Finished plasma equilibrium evaluator call %d in %.3f s.",
            evaluation_idx,
            evaluation_elapsed,
        )

        evaluation = PlasmaEquilibriumEvaluation(
            trial_density,
            normalized_population,
            pd.Series(
                level_state.ionized_to_neutral_ratios,
                index=trial_density.index,
            ),
            trial_escape_probability,
            trial_level_residual,
            solved_density,
            absolute_levels,
            ion_population,
            final_tau,
            final_escape_probabilities,
            final_residual,
            charge_residual,
            electron_residual,
            total_heating,
            fractional_heating,
            (
                None
                if self.fixed_rates is None
                else self.fixed_rates.heating_rate_density
            ),
            thermal_state.continuum_coefficients,
            thermal_state.level_to_continuum_saha_factor,
            lte_ion_population,
            lte_level_population,
            thermal_budget,
            relative_level_residual,
            absolute_level_budget,
            species_budgets,
        )
        self.last_level_snapshot = LevelClosureSnapshot(
            evaluation,
            np.asarray(electron_temperature, dtype=np.float64).copy(),
            self.shell_number_densities,
            thermal_state.continuum_rate_coefficients,
            level_state.bound_bound_rates,
            evaluation_idx,
        )
        return evaluation
