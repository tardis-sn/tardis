from collections.abc import Collection

import astropy.units as u
import numpy as np
import numpy.typing as npt
import pandas as pd

from tardis import constants as const
from tardis.plasma.electron_energy_distribution import (
    ThermalElectronEnergyDistribution,
)
from tardis.plasma.equilibrium.rates.util import suppress_ground_recombination
from tardis.plasma.radiation_field import DilutePlanckianRadiationField
from tardis.transport.montecarlo.estimators.util import (
    integrate_array_by_blocks,
)


class BoundFreeThermalRates:
    """
    Class to solve the bound-free heating and cooling rates.
    """

    def __init__(
        self,
        photoionization_cross_sections: pd.DataFrame,
        *,
        retain_hydrogen_ground: bool = False,
    ) -> None:
        """Initialize the solver.

        Parameters
        ----------
        photoionization_cross_sections : pd.DataFrame
            Photoionization cross section data.
        retain_hydrogen_ground : bool, optional
            Include physical H I ground-state recombination before Case B.
        """
        self.photoionization_cross_sections = photoionization_cross_sections
        self.retain_hydrogen_ground = retain_hydrogen_ground
        self.nu = photoionization_cross_sections.nu.to_numpy()
        self.photoionization_block_references = np.pad(
            self.photoionization_cross_sections.nu.groupby(level=[0, 1, 2])
            .count()
            .to_numpy()
            .cumsum(),
            [1, 0],
        )

        self.photoionization_index = (
            self.photoionization_cross_sections.index.unique()
        )

    def solve(
        self,
        level_population: pd.DataFrame,
        ion_population: pd.DataFrame,
        thermal_electron_distribution: ThermalElectronEnergyDistribution,
        level_population_ratio: pd.DataFrame,
        radiation_field: DilutePlanckianRadiationField | None = None,
        bound_free_heating_estimator: pd.DataFrame | None = None,
        stimulated_recombination_estimator: pd.DataFrame | None = None,
        case_b_species: Collection[tuple[int, int]] = (),
    ) -> tuple[pd.Series, pd.Series]:
        """Compute the bound-free heating and cooling rates.

        Parameters
        ----------
        level_population : pd.DataFrame
            Estimated level number density. Columns represent cells.
        ion_population : pd.DataFrame
            Estimated ion number density. Columns represent cells.
        thermal_electron_distribution : ThermalElectronEnergyDistribution
            Electron energy distribution containing the number density, temperature and energy.
        level_population_ratio : pd.DataFrame
            Saha factor for the ion populations as defined in Lucy 03 equation 14. Columns represent cells.
        radiation_field : RadiationField, optional
            A radiation field that can compute its mean intensity.
        bound_free_heating_estimator : pd.DataFrame, optional
            Montecarlo bound free heating estimator. Columns represent cells, by default None
        stimulated_recombination_estimator : pd.DataFrame, optional
            Montecarlo stimulated recombination estimator. Columns represent cells, by default None
        case_b_species : collection of tuple[int, int], optional
            Bound ions whose ground recombination cooling is suppressed.

        Returns
        -------
        tuple[pd.Series, pd.Series]
            Heating and cooling rates for the bound-free process for all cells.
        """
        nu_i = self.photoionization_cross_sections.nu.groupby(
            level=[0, 1, 2]
        ).first()
        nu_is = nu_i.loc[self.photoionization_cross_sections.index].to_numpy()
        ### HEATING
        # Lucy 03 eq 58

        if bound_free_heating_estimator is not None:
            # TODO: check if this is correct
            integrated_heating_coefficient = bound_free_heating_estimator
        elif radiation_field is not None:
            mean_intensities = radiation_field.calculate_mean_intensity(
                self.nu * u.Hz
            )

            # Makes broadcasting easier
            one_dimensional_coefficient = (
                4
                * np.pi
                * self.photoionization_cross_sections["x_sect"].to_numpy()
            ) * (1 - nu_is / self.nu)

            heating_coefficient = (
                one_dimensional_coefficient[:, np.newaxis] * mean_intensities
            )

            integrated_heating_coefficient = pd.DataFrame(
                integrate_array_by_blocks(
                    heating_coefficient,
                    self.nu,
                    self.photoionization_block_references,
                ),
                index=self.photoionization_index,
                columns=level_population.columns,
            )
        else:
            raise ValueError(
                "Either bound_free_heating_estimator or radiation_field must be provided."
            )

        heating_rate = (
            integrated_heating_coefficient
            * level_population.loc[integrated_heating_coefficient.index]
        ).sum()

        ### COOLING

        cooling_rate = self.calculate_cooling_rate(
            ion_population,
            thermal_electron_distribution,
            level_population_ratio,
            stimulated_recombination_estimator,
            case_b_species,
        ).sum()

        return heating_rate, cooling_rate

    def calculate_cooling_rate(
        self,
        ion_population: pd.DataFrame,
        thermal_electron_distribution: ThermalElectronEnergyDistribution,
        level_population_ratio: pd.DataFrame,
        stimulated_recombination_estimator: pd.DataFrame | None = None,
        case_b_species: Collection[tuple[int, int]] = (),
    ) -> pd.DataFrame:
        """Calculate free-bound cooling rates for each recombining level.

        Parameters
        ----------
        ion_population : pandas.DataFrame
            Ion densities by shell in cm^-3.
        thermal_electron_distribution : ThermalElectronEnergyDistribution
            Electron temperature and density.
        level_population_ratio : pandas.DataFrame
            Density-independent level-to-continuum Saha factor.
        stimulated_recombination_estimator : pandas.DataFrame, optional
            Level-resolved stimulated recombination cooling coefficients.
        case_b_species : collection of tuple[int, int], optional
            Bound ions whose ground spontaneous and stimulated cooling is
            suppressed in addition to the legacy H spontaneous suppression.

        Returns
        -------
        pandas.DataFrame
            Volumetric cooling in erg s^-1 cm^-3 by bound level and shell.
        """
        # Lucy 03 eq 59
        nu_i = self.photoionization_cross_sections.nu.groupby(
            level=[0, 1, 2]
        ).first()
        nu_is = nu_i.loc[self.photoionization_cross_sections.index].to_numpy()

        boltzmann_factor = np.exp(
            -self.nu[:, np.newaxis]
            * u.Hz
            / thermal_electron_distribution.temperature[np.newaxis, :]
            * (const.h.cgs / const.k_B.cgs)
        )

        spontaneous_recombination_cooling_coefficient = pd.DataFrame(
            (
                8
                * np.pi
                * self.photoionization_cross_sections["x_sect"].to_numpy()[
                    :, np.newaxis
                ]
                * (self.nu[:, np.newaxis] ** 3)
                * const.h.cgs.value
                / const.c.cgs.value**2
            )
            * (1 - nu_is[:, np.newaxis] / self.nu[:, np.newaxis])
            * boltzmann_factor
        )

        integrated_cooling_coefficient = pd.DataFrame(
            integrate_array_by_blocks(
                spontaneous_recombination_cooling_coefficient.to_numpy(),
                self.nu,
                self.photoionization_block_references,
            ),
            index=self.photoionization_index,
            columns=ion_population.columns,
        )

        # optically thick Lymann ground state handling, see Lucy 2003
        hydrogen_ground_state = (1, 0, 0)
        if (
            not self.retain_hydrogen_ground
            and hydrogen_ground_state in integrated_cooling_coefficient.index
        ):
            integrated_cooling_coefficient.loc[hydrogen_ground_state] = 0.0

        atomic_numbers = integrated_cooling_coefficient.index.get_level_values(
            "atomic_number"
        )
        ion_numbers = integrated_cooling_coefficient.index.get_level_values(
            "ion_number"
        )

        upper_ion_index = pd.MultiIndex.from_arrays(
            [
                atomic_numbers,
                ion_numbers + 1,
            ],
            names=["atomic_number", "ion_number"],
        )

        ion_cooling_factor = (
            thermal_electron_distribution.number_density.value
            * ion_population.loc[upper_ion_index].to_numpy()
        )

        def align_level_population_ratio(
            required_index: pd.MultiIndex,
        ) -> pd.DataFrame:
            """Fill ratios only for levels whose upper ion is absent."""
            missing_index = required_index[
                ~required_index.isin(level_population_ratio.index)
            ]
            if len(missing_index) > 0:
                missing_upper_ion_index = pd.MultiIndex.from_arrays(
                    [
                        missing_index.get_level_values("atomic_number"),
                        missing_index.get_level_values("ion_number") + 1,
                    ],
                    names=["atomic_number", "ion_number"],
                )
                missing_upper_ion_population = ion_population.loc[
                    missing_upper_ion_index
                ].to_numpy()
                if np.any(missing_upper_ion_population != 0.0):
                    raise KeyError(
                        "Missing level population ratios for populated "
                        f"recombining levels: {missing_index.tolist()}."
                    )
            return level_population_ratio.reindex(
                required_index, fill_value=0.0
            )

        spontaneous_recombination_cooling_rate = (
            integrated_cooling_coefficient
            * align_level_population_ratio(integrated_cooling_coefficient.index)
            * ion_cooling_factor
        )

        if stimulated_recombination_estimator is not None:
            stimulated_recombination_cooling_rate = (
                stimulated_recombination_estimator
                * align_level_population_ratio(
                    stimulated_recombination_estimator.index
                )
                * ion_cooling_factor
            )
        else:
            stimulated_recombination_cooling_rate = 0.0

        return suppress_ground_recombination(
            spontaneous_recombination_cooling_rate
            + stimulated_recombination_cooling_rate,
            case_b_species,
        )


class FreeFreeThermalRates:
    """
    Class to solve the free-free heating and cooling rates.
    """

    def __init__(self) -> None:
        self.cooling_constant = 1.426e-27  # in cgs units (see Osterbrock 1974)

    def heating_factor(
        self, ion_population: pd.DataFrame, electron_density: float
    ) -> pd.Series:
        """Compute the free-free heating factor.

        Parameters
        ----------
        ion_population : pd.DataFrame
            Ion number density. Columns represent cells.
        electron_density : float
            Electron number density value.

        Returns
        -------
        pd.Series
            The free-free heating factor for all cells.
        """
        ionic_charge_squared = np.square(
            ion_population.index.get_level_values(1).to_numpy()
        )
        heating_factor = (
            electron_density
            * ion_population.multiply(ionic_charge_squared, axis=0).sum()
        )
        return heating_factor

    def cooling_rate(
        self,
        electron_temperature: npt.ArrayLike,
        heating_factor: pd.Series,
    ) -> pd.Series:
        """Calculate the free-free cooling rate in each shell."""
        return (
            self.cooling_constant
            * np.sqrt(electron_temperature)
            * heating_factor
        )

    def solve(
        self,
        heating_estimator: pd.DataFrame,
        thermal_electron_distribution: ThermalElectronEnergyDistribution,
        ion_population: pd.DataFrame,
    ) -> tuple[pd.Series, pd.Series]:
        """Compute the free-free heating and cooling rates for the input plasma conditions.

        Parameters
        ----------
        heating_estimator : pd.DataFrame
            Montecarlo free-free heating estimator value. Columns represent cells.
        thermal_electron_distribution : ThermalElectronEnergyDistribution
            Electron energy distribution containing the number density, temperature and energy.
        ion_population : pd.DataFrame
            Ion number density. Columns represent cells.

        Returns
        -------
        tuple[pd.Series, pd.Series]
            The heating and cooling rates for the free-free process for all cells.
        """
        ### HEATING
        # Lucy 03 Eq 47

        heating_factor = self.heating_factor(
            ion_population,
            thermal_electron_distribution.number_density.cgs.value,
        )

        heating_rate = (
            heating_estimator
            / np.sqrt(thermal_electron_distribution.temperature.cgs.value)
            * heating_factor
        )

        ### COOLING
        # Lucy 03 Eq 32

        cooling_rate = self.cooling_rate(
            thermal_electron_distribution.temperature.cgs.value,
            heating_factor,
        )

        return heating_rate, cooling_rate


class CollisionalIonizationThermalRates:
    """
    Class to solve the collisional ionization heating and cooling rates.
    """

    def __init__(self, photoionization_cross_sections: pd.DataFrame) -> None:
        """Initialize the solver.

        Parameters
        ----------
        photoionization_cross_sections : pd.DataFrame
            Photoionization cross section data.
        """
        self.nu_i = (
            photoionization_cross_sections["nu"]
            .groupby(level=[0, 1, 2])
            .first()
        )

    def solve(
        self,
        electron_density: u.Quantity,
        ion_population: pd.DataFrame,
        level_population: pd.DataFrame,
        collisional_ionization_rate_coefficient: pd.DataFrame,
        level_population_ratio: pd.DataFrame,
        case_b_species: Collection[tuple[int, int]] = (),
    ) -> tuple[pd.Series, pd.Series]:
        """Compute the collisional ionization heating and cooling rates.

        Parameters
        ----------
        electron_density : u.Quantity
            Electron number density with units.
        ion_population : pd.DataFrame
            Ion number density. Columns represent cells.
        level_population : pd.DataFrame
            Level number density. Columns represent cells.
        collisional_ionization_rate_coefficient : pd.DataFrame
            Collisional ionization rate coefficients. Columns represent cells.
        level_population_ratio : pd.DataFrame
            Saha factor for the ion populations as defined in Lucy 03 equation 14. Columns represent cells.
        case_b_species : collection of tuple[int, int], optional
            Bound ions whose ground three-body recombination heating is suppressed.

        Returns
        -------
        tuple[pd.Series, pd.Series]
            Heating and cooling rates for the collisional ionization process for all cells.
        """
        rate_factor = (
            electron_density.cgs.value
            * collisional_ionization_rate_coefficient.multiply(
                self.nu_i, axis=0
            )
            * const.h.cgs.value
        )

        level_index = collisional_ionization_rate_coefficient.index
        upper_ion_index = pd.MultiIndex.from_arrays(
            [
                level_index.get_level_values("atomic_number"),
                level_index.get_level_values("ion_number") + 1,
            ],
            names=ion_population.index.names,
        )
        upper_ion_population = ion_population.reindex(
            upper_ion_index, fill_value=0.0
        )
        upper_ion_population.index = level_index

        heating_rate = suppress_ground_recombination(
            electron_density.cgs.value
            * upper_ion_population
            * level_population_ratio.reindex(level_index, fill_value=0.0)
            * rate_factor,
            case_b_species,
        ).sum()

        cooling_rate = (
            level_population.loc[collisional_ionization_rate_coefficient.index]
            * rate_factor
        ).sum()

        return heating_rate, cooling_rate


class CollisionalBoundThermalRates:
    """
    Class to solve the collisional bound heating and cooling rates.
    """

    def __init__(self, lines: pd.DataFrame) -> None:
        """Initialize the solver.

        Parameters
        ----------
        lines : pd.DataFrame
            Atomic line data.
        """
        self.nu = lines["nu"].to_numpy()

    def solve(
        self,
        electron_density: u.Quantity,
        collisional_deexcitation_rate_coefficient: pd.DataFrame,
        collisional_excitation_rate_coefficient: pd.DataFrame,
        level_population: pd.DataFrame,
    ) -> tuple[pd.Series, pd.Series]:
        """Compute the collisional bound heating and cooling rates.

        Parameters
        ----------
        electron_density : u.Quantity
            Electron number density with units.
        collisional_deexcitation_rate_coefficient : pd.DataFrame
            Collisional deexcitation rate coefficients. Columns represent cells.
        collisional_excitation_rate_coefficient : pd.DataFrame
            Collisional excitation rate coefficients. Columns represent cells.
        level_population : pd.DataFrame
            Level number density. Columns represent cells.

        Returns
        -------
        tuple[pd.Series, pd.Series]
            Heating and cooling rates for the collisional bound process for all cells.
        """
        lower_index = collisional_excitation_rate_coefficient.index.droplevel(
            "level_number_upper"
        )
        upper_index = collisional_excitation_rate_coefficient.index.droplevel(
            "level_number_lower"
        )

        lower_level_number_density = level_population.loc[lower_index]
        upper_level_number_density = level_population.loc[upper_index]

        ### HEATING
        # Lucy 03 eq 33 "similar"

        heating_rate = (
            electron_density.cgs.value
            * (
                collisional_deexcitation_rate_coefficient.to_numpy()
                * upper_level_number_density.to_numpy()
                * self.nu.reshape(-1, 1)  # handle broadcasting
                * const.h.cgs.value
            )
        ).sum(axis=0)

        ### COOLING
        # Lucy 03 eq 33 "similar"

        cooling_rate = (
            electron_density.cgs.value
            * (
                collisional_excitation_rate_coefficient.to_numpy()
                * lower_level_number_density.to_numpy()
                * self.nu.reshape(-1, 1)  # handle broadcasting
                * const.h.cgs.value
            )
        ).sum(axis=0)

        # Convert to Series with proper index
        heating_rate = pd.Series(heating_rate, index=level_population.columns)
        cooling_rate = pd.Series(cooling_rate, index=level_population.columns)

        return heating_rate, cooling_rate


class AdiabaticThermalRates:
    """
    Class to solve the adiabatic cooling rate.
    """

    def __init__(self) -> None:
        pass

    def solve(
        self,
        thermal_electron_distribution: ThermalElectronEnergyDistribution,
        time: u.Quantity,
    ) -> u.Quantity:
        """Solve for the adiabatic cooling rate.

        Parameters
        ----------
        thermal_electron_distribution : ThermalElectronEnergyDistribution
            The thermal electron distribution containing the number density and temperature.
        time : u.Quantity
            The time over which the adiabatic cooling is calculated.

        Returns
        -------
        u.Quantity
            The adiabatic cooling rate in erg cm^-3 s^-1.
        """
        return (
            3
            * const.k_B.cgs
            * thermal_electron_distribution.number_density
            * thermal_electron_distribution.temperature
            / time
        )
