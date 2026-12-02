import astropy.units as u
import numpy as np
import pandas as pd

from tardis.plasma.electron_energy_distribution import (
    ThermalElectronEnergyDistribution,
)
from tardis.plasma.equilibrium.inputs import ContinuumCoefficientState
from tardis.plasma.equilibrium.rates.photoionization_strengths import (
    AnalyticCorrectedPhotoionizationCoeffSolver,
    EstimatedPhotoionizationCoeffSolver,
    SpontaneousRecombinationCoeffSolver,
)
from tardis.plasma.equilibrium.rates.util import (
    reindex_ion_population_to_level_population,
    reindex_ionization_rate_dataframe,
)
from tardis.plasma.radiation_field import (
    DilutePlanckianRadiationField,
    PlanckianRadiationField,
)


class AnalyticPhotoionizationRateSolver:
    """Solve analytic photoionization and spontaneous recombination rates."""

    def __init__(self, photoionization_cross_sections):
        """Initialize an analytic photoionization rate solver.

        Parameters
        ----------
        photoionization_cross_sections : pandas.DataFrame
            Photoionization cross sections indexed by atomic level.
        """
        self.photoionization_cross_sections = photoionization_cross_sections

        self.spontaneous_recombination_rate_coeff_solver = (
            SpontaneousRecombinationCoeffSolver(
                self.photoionization_cross_sections
            )
        )

    def solve(
        self,
        radiation_field: DilutePlanckianRadiationField
        | PlanckianRadiationField,
        electron_energy_distribution: ThermalElectronEnergyDistribution,
        lte_level_population: pd.DataFrame,
        level_population: pd.DataFrame,
        lte_ion_population: pd.DataFrame,
        ion_population: pd.DataFrame,
        partition_function: pd.DataFrame,
        level_boltzmann_factor: pd.DataFrame,
        level_to_continuum_saha_factor: pd.DataFrame | None = None,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Solve analytic photoionization and recombination rates.

        This case is used when the radiation field is not estimated.

        Parameters
        ----------
        radiation_field : RadiationField
            A radiation field that can compute its mean intensity.
        electron_energy_distribution : ThermalElectronEnergyDistribution
            Electron properties.
        lte_level_population : pd.DataFrame
            LTE level number density. Columns are cells.
        level_population : pd.DataFrame
            Estimated level number density. Columns are cells.
        lte_ion_population : pd.DataFrame
            LTE ion number density. Columns are cells.
        ion_population : pd.DataFrame
            Estimated ion number density. Columns are cells.
        level_to_continuum_saha_factor : pd.DataFrame, optional
            Density-independent Lucy level-to-continuum Saha factor.
        partition_function : pandas.DataFrame
            Partition functions by ion and shell.
        level_boltzmann_factor : pandas.DataFrame
            Level Boltzmann factors by shell.

        Returns
        -------
        pd.DataFrame
            Photoionization rate. Columns are cells.
        pd.DataFrame
            Spontaneous recombination rate. Columns are cells.
        """
        photoionization_rate_coeff_solver = (
            AnalyticCorrectedPhotoionizationCoeffSolver(
                self.photoionization_cross_sections
            )
        )

        photoionization_rate_coeff = photoionization_rate_coeff_solver.solve(
            radiation_field,
            electron_energy_distribution.temperature,
            lte_level_population,
            level_population,
            lte_ion_population,
            ion_population,
        )
        photoionization_rate_coeff.columns = lte_level_population.columns

        spontaneous_recombination_rate_coeff = (
            self.spontaneous_recombination_rate_coeff_solver.solve(
                electron_energy_distribution.temperature
            )
        )
        spontaneous_recombination_rate_coeff.columns = (
            lte_level_population.columns
        )

        partition_function = reindex_ion_population_to_level_population(
            partition_function,
            level_boltzmann_factor,
            next_higher=False,
        )

        fractional_level_population = (
            level_boltzmann_factor / partition_function
        )

        if level_to_continuum_saha_factor is None:
            lte_ion_population = reindex_ion_population_to_level_population(
                lte_ion_population, lte_level_population
            )
            # Lucy 2003 Eq 14
            level_to_continuum_saha_factor = lte_level_population.to_numpy() / (
                lte_ion_population.to_numpy()
                * electron_energy_distribution.number_density
            )

        # used to scale the photoionization rate because we keep the level population
        # fixed while we calculated the ion number density
        photoionization_rate = (
            photoionization_rate_coeff * fractional_level_population
        )

        # Lucy 2003 Eq 20
        spontaneous_recombination_rate = (
            spontaneous_recombination_rate_coeff
            * level_to_continuum_saha_factor
            * electron_energy_distribution.number_density
        )

        photoionization_rate = reindex_ionization_rate_dataframe(
            photoionization_rate, recombination=False
        )

        spontaneous_recombination_rate = reindex_ionization_rate_dataframe(
            spontaneous_recombination_rate, recombination=True
        )

        return photoionization_rate, spontaneous_recombination_rate


class EstimatedPhotoionizationRateSolver:
    """Solve fixed-estimator photoionization and recombination rates."""

    precomputed_continuum_coefficients: ContinuumCoefficientState | None = None

    def __init__(
        self,
        photoionization_cross_sections,
        level2continuum_edge_idx,
        estimators_continuum=None,
        time_simulation=None,
        volume=None,
    ):
        """Initialize a fixed-estimator photoionization rate solver.

        Parameters
        ----------
        photoionization_cross_sections : pandas.DataFrame
            Photoionization cross sections indexed by atomic level.
        level2continuum_edge_idx : pandas.Series
            Mapping from levels to continuum edge indices.
        estimators_continuum : object, optional
            Monte Carlo continuum estimators.
        time_simulation : astropy.units.Quantity, optional
            Simulation time used to normalize estimators.
        volume : astropy.units.Quantity, optional
            Cell volume used to normalize estimators.
        """
        self.photoionization_cross_sections = photoionization_cross_sections
        self.spontaneous_recombination_rate_coeff_solver = (
            SpontaneousRecombinationCoeffSolver(
                self.photoionization_cross_sections
            )
        )
        self.level2continuum_edge_idx = level2continuum_edge_idx
        self.estimators_continuum = estimators_continuum
        self.time_simulation = time_simulation
        self.volume = volume

    def solve_coefficients(
        self, electron_temperature: u.Quantity
    ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        """Solve fixed-estimator photoionization coefficients."""
        if self.precomputed_continuum_coefficients is not None:
            coefficients = self.precomputed_continuum_coefficients
            return (
                coefficients.photoionization,
                coefficients.stimulated_recombination,
                coefficients.spontaneous_recombination,
            )
        if (
            self.estimators_continuum is None
            or self.time_simulation is None
            or self.volume is None
        ):
            raise ValueError(
                "EstimatedPhotoionizationRateSolver requires fixed estimators, "
                "simulation time, and cell volume."
            )

        photoionization_coeff, stimulated_recombination_coeff = (
            EstimatedPhotoionizationCoeffSolver(
                self.level2continuum_edge_idx
            ).solve(
                self.estimators_continuum, self.time_simulation, self.volume
            )
        )
        spontaneous_recombination_coeff = (
            self.spontaneous_recombination_rate_coeff_solver.solve(
                electron_temperature
            )
        )
        return (
            photoionization_coeff,
            stimulated_recombination_coeff,
            spontaneous_recombination_coeff,
        )

    def solve(
        self,
        electron_energy_distribution: ThermalElectronEnergyDistribution,
        level_population: pd.DataFrame,
        ion_population: pd.DataFrame,
        level_to_continuum_saha_factor: pd.DataFrame,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Solve rates using fixed Monte Carlo estimators.

        The estimator supplies the photoionization and stimulated-
        recombination factors. The returned rates are the coefficients used
        by the ionization rate matrix, following Lucy (2003), Eqs. 44--45.

        Parameters
        ----------
        electron_energy_distribution : ThermalElectronEnergyDistribution
            Electron properties.
        level_population : pd.DataFrame
            Estimated bound-level number densities. Columns are cells.
        ion_population : pd.DataFrame
            Estimated ion number densities. Columns are cells.
        level_to_continuum_saha_factor : pd.DataFrame
            Density-independent Lucy level-to-continuum Saha factors.

        Returns
        -------
        tuple[pd.DataFrame, pd.DataFrame]
            Photoionization and recombination rates used by the ionization
            rate matrix.
        """
        (
            photoionization_coeff,
            stimulated_recombination_coeff,
            spontaneous_recombination_coeff,
        ) = self.solve_coefficients(electron_energy_distribution.temperature)
        columns = level_population.columns
        # Raw estimator arrays already follow the supplied plasma's shell
        # order. Their DataFrames have positional columns, not original shell
        # labels: assign labels below rather than selecting positions by label.
        # The ionization matrix stores numerical cgs rates. The estimator
        # normalization and the atomic-data constants can otherwise leave
        # Astropy units attached to only one of the two raw factors.
        photoionization_coeff = pd.DataFrame(
            np.asarray(photoionization_coeff),
            index=photoionization_coeff.index,
            columns=columns,
        )
        stimulated_recombination_coeff = pd.DataFrame(
            np.asarray(stimulated_recombination_coeff),
            index=stimulated_recombination_coeff.index,
            columns=columns,
        )

        # Legacy H handling applies only when the level solve did not supply
        # its physical coefficients. Explicit Case B is applied by the matrix.
        if self.precomputed_continuum_coefficients is None:
            if (1, 0, 0) in photoionization_coeff.index:
                photoionization_coeff.loc[(1, 0, 0)] = 0.0
            if (1, 0, 0) in stimulated_recombination_coeff.index:
                stimulated_recombination_coeff.loc[(1, 0, 0)] = 0.0
        spontaneous_recombination_coeff = pd.DataFrame(
            np.asarray(spontaneous_recombination_coeff),
            index=spontaneous_recombination_coeff.index,
            columns=columns,
        )

        parent_population = reindex_ion_population_to_level_population(
            ion_population, level_population, next_higher=False
        )
        if self.precomputed_continuum_coefficients is not None:
            parent_population = parent_population.mask(
                parent_population == 0.0, 1.0
            )
        level_population_fraction = level_population / parent_population
        photoionization_rate = (
            photoionization_coeff
            * (level_population_fraction.loc[photoionization_coeff.index])
        )

        recombination_rate = (
            spontaneous_recombination_coeff + stimulated_recombination_coeff
        ) * level_to_continuum_saha_factor.loc[
            spontaneous_recombination_coeff.index
        ]
        electron_density = electron_energy_distribution.number_density.to_value(
            "cm^-3"
        )
        recombination_rate = recombination_rate.multiply(
            electron_density, axis="columns"
        )

        return (
            reindex_ionization_rate_dataframe(
                photoionization_rate, recombination=False
            ),
            reindex_ionization_rate_dataframe(
                recombination_rate, recombination=True
            ),
        )
