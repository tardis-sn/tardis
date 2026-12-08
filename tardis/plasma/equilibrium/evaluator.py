from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass, replace

import astropy.units as u
import numpy as np
import numpy.typing as npt
import pandas as pd
from scipy.optimize import least_squares, root
from scipy.special import softmax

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
    LevelEquationRates,
    ShellNumberDensity,
    SobolevInputs,
)
from tardis.plasma.equilibrium.matrix_assembly import (
    assemble_bound_bound_rate_matrix,
)
from tardis.plasma.equilibrium.rate_matrix import RateMatrix
from tardis.plasma.equilibrium.rates.collisional_ionization_rates import (
    CollisionalIonizationRateSolver,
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
from tardis.plasma.properties.ion_number_density import (
    IonNumberDensity,
    PhiSahaNebular,
    RadiationFieldCorrection,
    SahaFactor,
    ThermalPhiSahaLTE,
)
from tardis.plasma.properties.level_number_density import LevelNumberDensity
from tardis.plasma.properties.partition_function import (
    ThermalLevelBoltzmannFactorLTE,
    ThermalLTEPartitionFunction,
)
from tardis.plasma.radiation_field import DilutePlanckianRadiationField
from tardis.transport.montecarlo.estimators.estimators_continuum import (
    EstimatorsContinuum,
)

# Level equations close when every scaled residual is below this fraction of the
# total rate into and out of its level.
LEVEL_RESIDUAL_LIMIT = 1e-10


@dataclass(frozen=True)
class PlasmaEquilibriumEvaluation:
    """Fixed-density and terminal equilibrium outputs."""

    trial_electron_density: pd.Series
    fractional_number_density: pd.DataFrame
    diagnostic_ion_ratio: pd.Series
    trial_beta_sobolev: pd.DataFrame
    trial_level_residual: pd.DataFrame
    charge_solved_electron_density: pd.Series | None
    absolute_level_number_density: pd.DataFrame
    ion_number_density: pd.DataFrame | None
    tau_sobolev: pd.DataFrame
    beta_sobolev: pd.DataFrame
    level_residual: pd.DataFrame
    charge_residual: pd.Series | None
    electron_residual: pd.Series | None
    total_heating: pd.Series | None
    fractional_heating: pd.Series | None
    continuum_coefficients: ContinuumCoefficientState
    level_to_continuum_saha_factor: pd.DataFrame
    lte_ion_number_density: pd.DataFrame
    lte_level_number_density: pd.DataFrame
    relative_trial_level_residual: pd.DataFrame
    relative_level_residual: pd.DataFrame


def calculate_lte_number_densities(
    thermal_saha_factor: pd.DataFrame,
    thermal_partition_function: pd.DataFrame,
    elemental_number_density: pd.DataFrame,
    electron_density: pd.Series,
    thermal_level_boltzmann_factor: pd.DataFrame,
    levels: pd.DataFrame | pd.MultiIndex,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculate LTE ion and level number densities at an explicit density.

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
    ion_number_density : pandas.DataFrame
        LTE ion number densities by shell.
    level_number_density : pandas.DataFrame
        LTE level number densities by shell.
    """
    ion_number_density, _ = IonNumberDensity.calculate_with_n_electron(
        thermal_saha_factor,
        thermal_partition_function,
        elemental_number_density,
        electron_density,
        None,
        1e-20,
    )
    level_index = levels.index if isinstance(levels, pd.DataFrame) else levels
    level_number_density = LevelNumberDensity(None).calculate(
        thermal_level_boltzmann_factor,
        ion_number_density,
        level_index,
        thermal_partition_function,
    )
    level_number_density.columns = elemental_number_density.columns
    return ion_number_density, level_number_density


def calculate_nlte_level_number_density_residual(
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
) -> tuple[
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
    float,
    npt.NDArray[np.float64],
]:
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
        ``hydrogen_number_density``.
    bound_bound_rates : BoundBoundMatrixRates, optional
        Prepared bound-bound rates for the selected shell.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray, float, numpy.ndarray]
        Component level residual, candidate Sobolev escape probabilities, the
        reduced ionized-to-neutral ratio, and the total rate of each equation:
        the sum of the magnitudes of its inflow and outflow terms, and 1 for
        the normalization equation.
    """
    level_fractions = np.asarray(level_fractions, dtype=np.float64)
    total_recombination_rates = level_rates.recombination.copy()
    total_recombination_rates[0] = 0.0
    ionized_to_neutral_ratio = float(
        np.dot(level_rates.ionization, level_fractions)
        / total_recombination_rates.sum()
    )
    if level_density is None:
        level_density = shell_number_density.level_number_density.copy()
        level_density[shell_number_density.species_level_positions] = (
            shell_number_density.hydrogen_number_density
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
        bound_bound_rates.beta_line_idx,
        beta_sobolev,
    )
    level_rate_matrix += level_rates.ionization_loss_matrix
    total_rate = np.abs(level_rate_matrix * level_fractions).sum(
        axis=1
    ) + np.abs(total_recombination_rates * ionized_to_neutral_ratio)
    total_rate[0] = 1.0
    level_rate_matrix[0, :] = 1.0
    level_residual = (
        level_rate_matrix @ level_fractions
        + total_recombination_rates * ionized_to_neutral_ratio
    )
    level_residual[0] -= 1.0
    return level_residual, beta_sobolev, ionized_to_neutral_ratio, total_rate


def calculate_relative_level_residual(
    level_residual: npt.NDArray[np.float64],
    total_rate: npt.NDArray[np.float64],
) -> npt.NDArray[np.float64]:
    """Express level residuals relative to the total rate of each equation.

    An absolute residual depends on the unit of time and on how fast a level
    is populated. Dividing by the sum of the magnitudes of the rates that
    enter the equation measures how well the equation balances.

    Parameters
    ----------
    level_residual : numpy.ndarray
        Residual of each level equation.
    total_rate : numpy.ndarray
        Total rate of each equation from
        ``calculate_nlte_level_number_density_residual``.

    Returns
    -------
    numpy.ndarray
        Relative residual; equations without any rate keep their absolute
        residual.
    """
    return np.divide(
        level_residual,
        total_rate,
        out=np.array(level_residual, dtype=np.float64),
        where=total_rate > 0.0,
    )


def restrict_sobolev_to_rate_lines(
    sobolev: SobolevInputs,
    bound_bound_rates: BoundBoundMatrixRates,
) -> tuple[SobolevInputs, BoundBoundMatrixRates]:
    """Restrict Sobolev inputs to the lines used by one bound-bound matrix.

    The reduced level residual only reads the escape probabilities of lines
    referenced by ``bound_bound_rates.beta_line_idx``. Calculating escape
    probabilities for those lines alone gives the same matrix without the cost
    of every line in the model.

    Parameters
    ----------
    sobolev : SobolevInputs
        Line geometry for all lines whose escape probabilities may be needed.
    bound_bound_rates : BoundBoundMatrixRates
        Prepared bound-bound rates whose ``beta_line_idx`` refers to positions
        in ``sobolev.line_indices``. Negative positions mark transitions
        without a line.

    Returns
    -------
    tuple[SobolevInputs, BoundBoundMatrixRates]
        Sobolev inputs for the referenced lines only, and bound-bound rates
        whose ``beta_line_idx`` refers to positions in the restricted inputs.
    """
    beta_line_idx = bound_bound_rates.beta_line_idx
    has_line = beta_line_idx >= 0
    used_line_idx = np.unique(beta_line_idx[has_line])
    restricted_beta_line_idx = np.full_like(beta_line_idx, -1)
    restricted_beta_line_idx[has_line] = np.searchsorted(
        used_line_idx, beta_line_idx[has_line]
    )
    return (
        replace(sobolev, line_indices=sobolev.line_indices[used_line_idx]),
        replace(bound_bound_rates, beta_line_idx=restricted_beta_line_idx),
    )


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
    collisional_rate_coefficients: pd.DataFrame


@dataclass(frozen=True)
class SolvedLevelState:
    """Level number-density outputs solved at the trial electron density."""

    fractions: tuple[npt.NDArray[np.float64], ...]
    ionized_to_neutral_ratios: tuple[float, ...]
    full_number_density: pd.DataFrame
    fractional_number_density: pd.DataFrame
    trial_escape_probability: pd.DataFrame
    trial_level_residual: pd.DataFrame
    relative_trial_level_residual: pd.DataFrame
    hydrogen_index: pd.MultiIndex
    bound_bound_rates: tuple[BoundBoundMatrixRates, ...]


class PlasmaEquilibriumEvaluator:
    """Evaluate the reduced fixed-density equilibrium composition.

    The four per-shell input tuples are kept separate so each level-rate
    dependency remains visible at construction and evaluation call sites.
    """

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
        level_number_density_index: pd.MultiIndex,
        hydrogen_species: tuple[int, int],
        elemental_number_density: pd.DataFrame,
        maximum_electron_density: npt.ArrayLike,
        ion_number_density_solver: object | None = None,
        ion_number_density_arguments: Mapping[str, object] | None = None,
        thermal_balance_solver: object | None = None,
        thermal_balance_arguments: Mapping[str, object] | None = None,
        reference_electron_temperature: u.Quantity | None = None,
        radiation_field: DilutePlanckianRadiationField | None = None,
        dilute_radiation: DiluteRadiationInputs | None = None,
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
        level_number_density_index : pandas.MultiIndex
            Complete level number-density index used for returned absolute levels.
        hydrogen_species : tuple[int, int]
            Atomic and ion number of the reduced NLTE species.
        elemental_number_density : pandas.DataFrame
            Elemental number density indexed by atomic number and shell.
        maximum_electron_density : array-like
            Maximum electron density used by the charge residual.
        ion_number_density_solver : IonNumberDensitySolver, optional
            Existing authoritative charge solver.
        ion_number_density_arguments : mapping, optional
            Fixed keyword arguments for ``ion_number_density_solver.solve``.
        thermal_balance_solver : ThermalBalanceSolver, optional
            Existing thermal-rate owner.
        thermal_balance_arguments : mapping, optional
            Fixed keyword arguments for ``thermal_balance_solver.solve``.
        reference_electron_temperature : astropy.units.Quantity, optional
            Temperature at which fixed thermal rate coefficients were built.
        radiation_field : DilutePlanckianRadiationField, optional
            Radiation field used by optional thermal-balance calculations.
        dilute_radiation : DiluteRadiationInputs, optional
            Radiation field for species without continuum or NLTE rates. When
            given, they use nebular ionization at the candidate electron
            temperature and dilute-LTE excitation. Otherwise they use LTE
            ionization at the candidate electron temperature and keep the
            excitation of ``shell_number_densities``.
        """
        self.photoionization_cross_sections = photoionization_cross_sections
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
        elif radiation_field is not None:
            self.analytic_photoionization_rate_solver = (
                AnalyticPhotoionizationCoeffSolver(
                    photoionization_cross_sections
                )
            )
            self.spontaneous_recombination_rate_solver = (
                SpontaneousRecombinationCoeffSolver(
                    photoionization_cross_sections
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
        self.level_number_density_index = level_number_density_index
        self.hydrogen_species = hydrogen_species
        self.elemental_number_density = elemental_number_density.copy(deep=True)
        self.maximum_electron_density = np.asarray(
            maximum_electron_density, dtype=np.float64
        )
        self.ion_number_density_solver = ion_number_density_solver
        self.ion_number_density_arguments = deepcopy(ion_number_density_arguments or {})
        self.thermal_balance_solver = thermal_balance_solver
        self.thermal_balance_arguments = deepcopy(
            thermal_balance_arguments or {}
        )
        self.reference_electron_temperature = reference_electron_temperature
        # The reference temperature is fixed, so its collisional rates are
        # calculated on first use and reused by every later evaluation.
        self._reference_collisional_rate_coefficients: pd.DataFrame | None = (
            None
        )
        self.dilute_radiation = dilute_radiation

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
            delta_treatment=self.dilute_radiation.delta_treatment,
            chi_0_species=self.dilute_radiation.chi_0_species,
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
        species_saha_factor = level_to_continuum_saha_factor.loc[
            self.hydrogen_species
        ]
        shell_index = self.elemental_number_density.columns
        species_index = species_saha_factor.index
        species_saha_factor.columns = shell_index
        level_to_continuum_saha_factor.columns = shell_index
        collisional_ionization_rate_coefficient = collisional_ionization.copy()
        collisional_ionization_rate_coefficient.columns = shell_index
        thermal_saha_factor.columns = shell_index
        coefficient_state = ContinuumCoefficientState(
            photoionization.copy(deep=True),
            stimulated_recombination.copy(deep=True),
            spontaneous_recombination.copy(deep=True),
            collisional_ionization.copy(deep=True),
        )
        rate_frames = []
        for frame in (
            photoionization,
            stimulated_recombination,
            spontaneous_recombination,
            collisional_ionization,
        ):
            species_frame = frame.loc[self.hydrogen_species].reindex(
                index=species_index
            )
            if len(species_frame.columns) != len(shell_index):
                raise ValueError(
                    "Continuum rate coefficients must contain one column per shell."
                )
            species_frame.columns = shell_index
            rate_frames.append(species_frame)
        (
            photoionization,
            stimulated_recombination,
            spontaneous_recombination,
            collisional_ionization,
        ) = rate_frames
        spontaneous_recombination *= species_saha_factor
        stimulated_recombination *= species_saha_factor
        collisional_recombination = collisional_ionization * species_saha_factor

        continuum_rate_coefficients_per_shell = tuple(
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
            for shell_idx in range(len(shell_index))
        )

        return (
            continuum_rate_coefficients_per_shell,
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            thermal_saha_factor,
            coefficient_state,
            partition_function,
            level_boltzmann_factor,
        )

    def _calculate_level_state(
        self,
        shell_idx: int,
        electron_density: float,
        electron_temperature: float,
        level_fractions: npt.NDArray[np.float64],
        continuum_rates: ContinuumRateCoefficients,
        number_density_geometry: ShellNumberDensity,
        sobolev_inputs: SobolevInputs,
        level_density: npt.NDArray[np.float64] | None = None,
        bound_bound_rates: BoundBoundMatrixRates | None = None,
    ) -> tuple[
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        float,
        npt.NDArray[np.float64],
    ]:
        """Evaluate one level residual at an explicit electron density.

        Returns the outputs of ``calculate_nlte_level_number_density_residual``.
        """
        total_ionization_rates = continuum_rates.photoionization + (
            continuum_rates.collisional_ionization * electron_density
        )
        total_recombination_rates = (
            continuum_rates.spontaneous_recombination
            + continuum_rates.stimulated_recombination
            + continuum_rates.collisional_recombination * electron_density
        ) * electron_density
        level_rates = LevelEquationRates(
            total_ionization_rates,
            total_recombination_rates,
            -np.diag(total_ionization_rates),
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
        residual, beta_sobolev, ionized_to_neutral_ratio, total_rate = (
            calculate_nlte_level_number_density_residual(
                level_fractions,
                level_rates,
                self.rate_matrix_solver,
                shell_j_blues,
                electron_distribution,
                self.hydrogen_species,
                number_density_geometry,
                sobolev_inputs,
                level_density,
                bound_bound_rates,
            )
        )
        return residual, beta_sobolev, ionized_to_neutral_ratio, total_rate

    def _calculate_level_solution(
        self,
        shell_idx: int,
        electron_density: float,
        electron_temperature: float,
        level_seed: npt.NDArray[np.float64],
        continuum_rates: ContinuumRateCoefficients,
        number_density_geometry: ShellNumberDensity,
        sobolev_inputs: SobolevInputs,
        bound_bound_rates: BoundBoundMatrixRates | None = None,
    ) -> tuple[
        npt.NDArray[np.float64],
        float,
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
    ]:
        """Solve one shell's normalized reduced level equations.

        A solution is accepted once every level equation closes to
        ``LEVEL_RESIDUAL_LIMIT`` of its total rate. Returns the fractions,
        the ionized-to-neutral ratio, the escape probabilities, and the
        absolute and relative level residuals.
        """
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
                self.hydrogen_species,
                sobolev_inputs.line_index,
            )[0]
        residual_sobolev_inputs, residual_bound_bound_rates = (
            restrict_sobolev_to_rate_lines(sobolev_inputs, bound_bound_rates)
        )

        def calculate_trial_level_state(
            level_fractions: npt.NDArray[np.float64],
        ) -> tuple[
            npt.NDArray[np.float64],
            npt.NDArray[np.float64],
            float,
            npt.NDArray[np.float64],
        ]:
            return self._calculate_level_state(
                shell_idx,
                electron_density,
                electron_temperature,
                level_fractions,
                continuum_rates,
                number_density_geometry,
                residual_sobolev_inputs,
                bound_bound_rates=residual_bound_bound_rates,
            )

        def residual(
            level_fractions: npt.NDArray[np.float64],
        ) -> npt.NDArray[np.float64]:
            return calculate_trial_level_state(level_fractions)[0]

        def calculate_physical_level_residual(
            candidate: npt.NDArray[np.float64],
        ) -> float:
            if (
                not np.isfinite(candidate).all()
                or np.any(candidate < 0.0)
                or candidate.sum() <= 0.0
            ):
                return np.inf
            candidate_residual, _, _, total_rate = calculate_trial_level_state(
                candidate / candidate.sum()
            )
            if not np.isfinite(candidate_residual).all():
                return np.inf
            return float(
                np.max(
                    np.abs(
                        calculate_relative_level_residual(
                            candidate_residual, total_rate
                        )
                    )
                )
            )

        # An empirical per-level floor lets a retry repopulate excited levels
        # depleted by the previous thermal state while retaining its shape.
        floored_seed = np.maximum(level_seed, 1e-4)
        floored_seed /= floored_seed.sum()
        level_solution = level_seed
        best_residual = np.inf
        for seed_idx, trial_seed in enumerate((level_seed, floored_seed)):
            root_solution = root(
                residual, trial_seed, options={"xtol": 1e-12}
            ).x
            root_residual = calculate_physical_level_residual(root_solution)
            if seed_idx == 0 or root_residual < best_residual:
                level_solution = root_solution
                best_residual = root_residual
            if best_residual <= LEVEL_RESIDUAL_LIMIT:
                break

            # Log ratios preserve positive, normalized number densities while
            # solving from this trial seed.
            def calculate_log_ratio_residual(
                log_ratios: npt.NDArray[np.float64],
            ) -> npt.NDArray[np.float64]:
                return residual(softmax(np.concatenate(([0.0], log_ratios))))[
                    1:
                ]

            minimum_fraction = np.finfo(np.float64).eps
            initial_log_ratios = np.log(
                np.maximum(trial_seed[1:], minimum_fraction)
                / max(trial_seed[0], minimum_fraction)
            )
            log_solution = least_squares(
                calculate_log_ratio_residual,
                initial_log_ratios,
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-14,
                max_nfev=3000,
            )
            log_fractions = softmax(np.concatenate(([0.0], log_solution.x)))
            log_residual = calculate_physical_level_residual(log_fractions)
            if log_residual < best_residual:
                level_solution = log_fractions
                best_residual = log_residual
            if best_residual <= LEVEL_RESIDUAL_LIMIT:
                break
        if not np.isfinite(level_solution).all():
            raise ValueError(
                "Reduced level number-density solve returned nonfinite fractions."
            )
        if np.any(level_solution < 0.0):
            raise ValueError(
                "Reduced level number-density solve returned negative fractions."
            )
        if level_solution.sum() <= 0.0:
            raise ValueError(
                "Reduced level number-density solve returned zero fractions."
            )

        fractions = level_solution / level_solution.sum()
        level_residual, beta_sobolev, ionized_to_neutral_ratio, total_rate = (
            self._calculate_level_state(
                shell_idx,
                electron_density,
                electron_temperature,
                fractions,
                continuum_rates,
                number_density_geometry,
                sobolev_inputs,
                bound_bound_rates=bound_bound_rates,
            )
        )
        if (
            not np.isfinite(ionized_to_neutral_ratio)
            or ionized_to_neutral_ratio < 0.0
        ):
            raise ValueError(
                "Reduced level-number density solve returned an invalid "
                "ionized-to-neutral ratio."
            )
        # Legacy IIP returns a physical iterate at difficult trial points;
        # the workflow checks final closure before accepting a thermal state.
        if not np.isfinite(level_residual).all():
            raise ValueError(
                "Reduced level-number density solve returned a nonfinite residual."
            )
        return (
            fractions,
            ionized_to_neutral_ratio,
            beta_sobolev,
            level_residual,
            calculate_relative_level_residual(level_residual, total_rate),
        )

    def _hydrogen_index(self) -> pd.MultiIndex:
        """Return the level index for the reduced NLTE species."""
        level_index = self.level_number_density_index
        return level_index[
            (
                level_index.get_level_values("atomic_number")
                == self.hydrogen_species[0]
            )
            & (
                level_index.get_level_values("ion_number")
                == self.hydrogen_species[1]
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
        relative_trial_residuals: list[npt.NDArray[np.float64]] = []
        full_number_density = pd.DataFrame(
            np.column_stack(
                [
                    geometry.level_number_density
                    for geometry in self.shell_number_densities
                ]
            ),
            index=self.level_number_density_index,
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
                self.hydrogen_species,
                self.sobolev_inputs[0].line_index,
                thermal_state.collisional_rate_coefficients,
            )
        )
        for shell_idx, (
            continuum_rates,
            number_density_geometry,
            sobolev_inputs,
        ) in enumerate(
            zip(
                thermal_state.continuum_rate_coefficients,
                self.shell_number_densities,
                self.sobolev_inputs,
                strict=True,
            )
        ):
            if len(level_seed) == len(self.level_number_density_index):
                seed = level_seed.iloc[
                    number_density_geometry.species_level_positions, shell_idx
                ].to_numpy(dtype=float)
            else:
                seed = level_seed.iloc[:, shell_idx].to_numpy(dtype=float)
            seed = seed / seed.sum()
            shell_result = self._calculate_level_solution(
                shell_idx,
                trial_density.iloc[shell_idx],
                electron_temperature[shell_idx],
                seed,
                continuum_rates,
                number_density_geometry,
                sobolev_inputs,
                prepared_bound_bound_rates[shell_idx],
            )
            fractions.append(shell_result[0])
            ionized_to_neutral_ratios.append(shell_result[1])
            trial_escape_probabilities.append(shell_result[2])
            trial_residuals.append(shell_result[3])
            relative_trial_residuals.append(shell_result[4])

        hydrogen_index = self._hydrogen_index()
        columns = self.elemental_number_density.columns
        return SolvedLevelState(
            tuple(fractions),
            tuple(ionized_to_neutral_ratios),
            full_number_density,
            pd.DataFrame(
                np.asarray(fractions).T, index=hydrogen_index, columns=columns
            ),
            pd.DataFrame(
                np.asarray(trial_escape_probabilities).T,
                index=self.sobolev_inputs[0].line_index,
                columns=columns,
            ),
            pd.DataFrame(
                np.asarray(trial_residuals).T,
                index=hydrogen_index,
                columns=columns,
            ),
            pd.DataFrame(
                np.asarray(relative_trial_residuals).T,
                index=hydrogen_index,
                columns=columns,
            ),
            hydrogen_index,
            prepared_bound_bound_rates,
        )

    def _solve_charge_number_density(
        self,
        state: SolvedLevelState,
        thermal_state: IntermediateThermalState,
        trial_electron_distribution: ThermalElectronEnergyDistribution,
        ion_number_density_arguments: dict[str, object],
    ) -> tuple[pd.DataFrame | None, pd.Series | None]:
        """Solve optional charge conservation from the trial level state."""
        if self.ion_number_density_solver is None:
            return None, None

        estimated_levels = state.full_number_density.copy(deep=True)
        for shell_idx, shell_number_density in enumerate(
            self.shell_number_densities
        ):
            temporary_ion = shell_number_density.hydrogen_number_density / (
                1.0 + state.ionized_to_neutral_ratios[shell_idx]
            )
            positions = shell_number_density.species_level_positions
            estimated_levels.iloc[positions, shell_idx] = (
                temporary_ion * state.fractions[shell_idx]
            )
        trial_density = pd.Series(
            trial_electron_distribution.number_density.to_value("cm^-3"),
            index=self.elemental_number_density.columns,
        )
        lte_ion_number_density, lte_level_number_density = calculate_lte_number_densities(
            thermal_state.lte_ionization_factor,
            thermal_state.thermal_partition_function,
            self.elemental_number_density,
            trial_density,
            thermal_state.thermal_level_boltzmann_factor,
            self.levels,
        )
        solver_arguments = deepcopy(ion_number_density_arguments)
        solver_arguments.update(
            thermal_electron_energy_distribution=trial_electron_distribution,
            estimated_level_number_density=estimated_levels,
            lte_level_number_density=lte_level_number_density,
            lte_ion_number_density=lte_ion_number_density,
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
        return self.ion_number_density_solver.solve(
            lte_ionization_factor=ionization_factor,
            **solver_arguments,
        )

    def _build_absolute_levels(
        self,
        state: SolvedLevelState,
        ion_number_density: pd.DataFrame | None,
    ) -> pd.DataFrame:
        """Build absolute level number densities from normalized shell solutions."""
        absolute_levels = state.full_number_density.copy(deep=True)
        if ion_number_density is None:
            for shell_idx, number_density_geometry in enumerate(
                self.shell_number_densities
            ):
                absolute_levels.iloc[
                    number_density_geometry.species_level_positions, shell_idx
                ] = (
                    number_density_geometry.hydrogen_number_density
                    / (1.0 + state.ionized_to_neutral_ratios[shell_idx])
                    * state.fractions[shell_idx]
                )
            return absolute_levels

        # Dilute-LTE Boltzmann factors give each ion's level distribution;
        # without them, the fixed input number densities keep their distribution.
        base_number_density = (
            state.full_number_density
            if self.dilute_radiation is None
            else self.dilute_radiation.level_boltzmann_factor.loc[
                self.level_number_density_index
            ].set_axis(state.full_number_density.columns, axis="columns")
        )
        level_atomic_numbers = self.level_number_density_index.get_level_values(
            "atomic_number"
        )
        level_ion_numbers = self.level_number_density_index.get_level_values(
            "ion_number"
        )
        for (
            atomic_number,
            ion_number,
        ), ion_density in ion_number_density.iterrows():
            positions = np.flatnonzero(
                (level_atomic_numbers == atomic_number)
                & (level_ion_numbers == ion_number)
            )
            base_ion_density = base_number_density.iloc[positions].sum()
            nonzero_density = base_ion_density != 0.0
            base_values = base_ion_density.to_numpy()
            safe_base_values = np.where(
                nonzero_density.to_numpy(), base_values, 1.0
            )
            scaled_values = (
                base_number_density.iloc[positions].to_numpy()
                / safe_base_values
                * ion_density.to_numpy()
            )
            scaled_values[:, ~nonzero_density.to_numpy()] = (
                state.full_number_density.iloc[positions].to_numpy()[
                    :, ~nonzero_density.to_numpy()
                ]
            )
            absolute_levels.iloc[positions] = scaled_values

        hydrogen_ion_number_density = ion_number_density.loc[self.hydrogen_species]
        absolute_levels.iloc[
            self.level_number_density_index.get_indexer(state.hydrogen_index)
        ] = state.fractional_number_density.multiply(
            hydrogen_ion_number_density, axis=1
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
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Re-evaluate reduced equations at the terminal density.

        Returns the absolute residuals and the residuals relative to the
        total rate of each equation.
        """
        residuals = []
        relative_residuals = []
        for shell_idx, (
            continuum_rates,
            number_density_geometry,
            sobolev_inputs,
        ) in enumerate(
            zip(
                thermal_state.continuum_rate_coefficients,
                self.shell_number_densities,
                self.sobolev_inputs,
                strict=True,
            )
        ):
            residual, _, _, total_rate = self._calculate_level_state(
                shell_idx,
                final_density.iloc[shell_idx],
                electron_temperature[shell_idx],
                state.fractions[shell_idx],
                continuum_rates,
                number_density_geometry,
                sobolev_inputs,
                absolute_levels.iloc[:, shell_idx].to_numpy(dtype=float),
                state.bound_bound_rates[shell_idx],
            )
            residuals.append(residual)
            relative_residuals.append(
                calculate_relative_level_residual(residual, total_rate)
            )

        residuals_df = pd.DataFrame(
            np.asarray(residuals).T,
            index=state.hydrogen_index,
            columns=self.elemental_number_density.columns,
        )

        relative_residuals_df = pd.DataFrame(
            np.asarray(relative_residuals).T,
            index=state.hydrogen_index,
            columns=self.elemental_number_density.columns,
        )

        return residuals_df, relative_residuals_df

    def _calculate_heating(
        self,
        final_electron_distribution: ThermalElectronEnergyDistribution,
        absolute_levels: pd.DataFrame,
        ion_number_density: pd.DataFrame | None,
        thermal_state: IntermediateThermalState,
    ) -> tuple[pd.Series | None, pd.Series | None]:
        """Calculate optional thermal-balance output."""
        if self.thermal_balance_solver is None:
            return None, None
        solver_arguments = deepcopy(self.thermal_balance_arguments)
        electron_rate_solver = self.rate_matrix_solver.electron_rate_solver
        collisional_rates = thermal_state.collisional_rate_coefficients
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
            if self._reference_collisional_rate_coefficients is None:
                self._reference_collisional_rate_coefficients = (
                    electron_rate_solver.solve(
                        self.reference_electron_temperature
                    )
                )
            reference_rates = self._reference_collisional_rate_coefficients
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
            level_number_density=absolute_levels,
            ion_number_density=ion_number_density,
            collisional_ionization_rate_coefficient=(
                thermal_state.collisional_ionization_rate_coefficient
            ),
            level_number_density_ratio=thermal_state.level_to_continuum_saha_factor,
        )
        solver = deepcopy(self.thermal_balance_solver)
        return solver.solve(**solver_arguments)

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
            Initial fractional level number densities.
        """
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
        (
            continuum_rate_coefficients,
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            lte_ionization_factor,
            continuum_coefficients,
            thermal_partition_function,
            thermal_level_boltzmann_factor,
        ) = self.calculate_continuum_coefficients(electron_temperature)
        thermal_state = IntermediateThermalState(
            continuum_rate_coefficients,
            level_to_continuum_saha_factor,
            collisional_ionization_rate_coefficient,
            lte_ionization_factor,
            continuum_coefficients,
            thermal_partition_function,
            thermal_level_boltzmann_factor,
            self.rate_matrix_solver.electron_rate_solver.solve(
                trial_electron_distribution.temperature
            ),
        )
        level_state = self._solve_levels(
            trial_density,
            electron_temperature,
            level_seed,
            thermal_state,
        )
        ion_number_density, solved_density = self._solve_charge_number_density(
            level_state,
            thermal_state,
            trial_electron_distribution,
            self.ion_number_density_arguments,
        )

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
            level_state, ion_number_density
        )
        lte_ion_number_density, lte_level_number_density = calculate_lte_number_densities(
            thermal_state.lte_ionization_factor,
            thermal_state.thermal_partition_function,
            self.elemental_number_density,
            final_density,
            thermal_state.thermal_level_boltzmann_factor,
            self.levels,
        )

        charge_residual = None
        electron_residual = None
        if ion_number_density is not None and solved_density is not None:
            charges = ion_number_density.index.get_level_values(
                "ion_number"
            ).to_numpy()
            charge_density = ion_number_density.multiply(charges, axis=0).sum()
            charge_residual = (
                charge_density - solved_density
            ) / self.maximum_electron_density

            electron_residual = (solved_density - trial_density) / trial_density
        final_tau, final_escape_probabilities = self._calculate_final_opacities(
            absolute_levels, level_state
        )
        total_heating, fractional_heating = self._calculate_heating(
            final_electron_distribution,
            absolute_levels,
            ion_number_density,
            thermal_state,
        )
        final_residual, relative_final_residual = (
            self._calculate_final_residual(
                final_density,
                electron_temperature,
                absolute_levels,
                level_state,
                thermal_state,
            )
        )

        return PlasmaEquilibriumEvaluation(
            trial_density,
            level_state.fractional_number_density,
            pd.Series(
                level_state.ionized_to_neutral_ratios,
                index=trial_density.index,
            ),
            level_state.trial_escape_probability,
            level_state.trial_level_residual,
            solved_density,
            absolute_levels,
            ion_number_density,
            final_tau,
            final_escape_probabilities,
            final_residual,
            charge_residual,
            electron_residual,
            total_heating,
            fractional_heating,
            thermal_state.continuum_coefficients,
            thermal_state.level_to_continuum_saha_factor,
            lte_ion_number_density,
            lte_level_number_density,
            level_state.relative_trial_level_residual,
            relative_final_residual,
        )
