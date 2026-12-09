import importlib

import pandas as pd

from tardis.plasma import BasePlasma
from tardis.plasma.base import PlasmaSolverSettings
from tardis.plasma.exceptions import PlasmaConfigError
from tardis.plasma.properties import (
    HeliumNumericalNLTE,
    IonNumberDensity,
    IonNumberDensityHeNLTE,
    LevelBoltzmannFactorNLTE,
    RadiationFieldCorrection,
    StimulatedEmissionFactor,
)
from tardis.plasma.properties.ion_number_density import (
    ELECTRON_NUMBER_DENSITY_CONVERGENCE_THRESHOLD,
)
from tardis.util.base import species_string_to_tuple


def map_species_from_string(species: list[object]) -> list[tuple[int, int]]:
    """Convert configured species while accepting already-parsed tuples."""
    return [
        spec if isinstance(spec, tuple) else species_string_to_tuple(spec)
        for spec in species
    ]


class PlasmaSolverFactory:
    """Assemble a plasma property graph from configuration and atomic data."""

    ## Analytical Approximations
    excitation_analytical_approximation: str = "lte"
    ionization_analytical_approximation: str = "lte"
    nebular_ionization_delta_treatment: tuple  # species to use for the delta_treatment in nebular ionization ML93

    link_t_rad_t_electron: float = 1.0

    radiative_rates_type: str = "dilute-blackbody"

    ## Ionization solve
    # Relative change of n_e between iterations below which the ionization
    # solve stops; it bounds the charge mismatch of the solved n_e.
    electron_number_density_convergence_threshold: float = (
        ELECTRON_NUMBER_DENSITY_CONVERGENCE_THRESHOLD
    )

    delta_treatment = None

    ## Statistical Balance Solver
    legacy_nlte_species: list = []

    ## Helium Treatment options
    helium_treatment: str = "none"
    heating_rate_data_file: str = "none"

    ## Continuum Interaction
    continuum_interaction_species: list = []

    ## Opacities
    line_interaction_type: str = "scatter"

    ## Assembly properties
    plasma_modules: list = []
    kwargs: dict = {}
    property_kwargs: dict = {}
    plasma_collection = importlib.import_module(
        "tardis.plasma.properties.legacy_property_collections"
    )

    def __init__(
        self,
        atom_data: object,
        config: object | None = None,
    ) -> None:
        """Initialize a plasma solver factory.

        Parameters
        ----------
        atom_data : object
            Atomic data used to prepare plasma properties.
        config : object, optional
            Simulation configuration containing plasma settings.
        """
        self.plasma_modules = []
        self.property_kwargs = {}
        if config is not None:
            self.parse_plasma_config(config.plasma)
        self.atom_data = atom_data

    @property
    def continuum_interaction_species_multi_index(self) -> pd.MultiIndex:
        """Return configured continuum species as a MultiIndex."""
        return pd.MultiIndex.from_tuples(
            map_species_from_string(self.continuum_interaction_species),
            names=["atomic_number", "ion_number"],
        )

    def parse_plasma_config(self, plasma_config: object) -> None:
        """
        Parse the plasma configuration.

        Parameters
        ----------
        plasma_config : PlasmaConfig
            The plasma configuration object containing the plasma parameters.

        Returns
        -------
        None
        """
        self.continuum_interaction_species = (
            plasma_config.continuum_interaction.species
        )
        self.set_nlte_species_from_string(plasma_config.nlte.species)
        self.line_interaction_type = plasma_config.line_interaction_type
        self.link_t_rad_t_electron = plasma_config.link_t_rad_t_electron

        self.excitation_analytical_approximation = plasma_config.excitation
        self.ionization_analytical_approximation = plasma_config.ionization
        self.delta_treatment = plasma_config.get("delta_treatment", None)

        self.helium_treatment = plasma_config.helium_treatment
        self.heating_rate_data_file = plasma_config.heating_rate_data_file

        self.radiative_rates_type = plasma_config.radiative_rates_type

    def prepare_factory(
        self,
        selected_atomic_numbers: object,
        property_collections: str,
        config: object | None = None,
        allow_continuum: bool = False,
    ) -> None:
        """
        Set up the plasma factory.

        Parameters
        ----------
        selected_atomic_numbers : list of int
            Selected atomic numbers in the simulation.
        property_collections : str
            The property collection module to be used in the plasma assembly.
        config : object, optional
            Configuration object containing plasma settings (default: None).
        allow_continuum : bool, optional
            Whether continuum interactions are allowed for this plasma.
        """
        self.plasma_collection = importlib.import_module(property_collections)

        if self.continuum_interaction_species and not allow_continuum:
            raise PlasmaConfigError(
                "Continuum interactions are supported only by the IIP workflow."
            )

        self.atom_data.prepare_atom_data(
            selected_atomic_numbers,
            line_interaction_type=self.line_interaction_type,
            continuum_interaction_species=self.continuum_interaction_species_multi_index,
            nlte_species=self.legacy_nlte_species,
        )

        self.plasma_modules = (
            self.plasma_collection.basic_inputs
            + self.plasma_collection.basic_properties
        )

        self.setup_analytical_approximations()
        self.property_kwargs[RadiationFieldCorrection] = dict(
            delta_treatment=self.delta_treatment
        )
        if allow_continuum:
            self.plasma_modules += self.plasma_collection.non_nlte_properties
            self.plasma_modules += self.plasma_collection.continuum_properties
            self.property_kwargs[StimulatedEmissionFactor] = dict(
                nlte_species=set(self.legacy_nlte_species)
            )
        elif (config is not None) and len(self.legacy_nlte_species) > 0:
            self.setup_legacy_nlte(config.plasma.nlte)
        else:
            self.plasma_modules += self.plasma_collection.non_nlte_properties

        if self.line_interaction_type in ("downbranch", "macroatom"):
            self.plasma_modules += self.plasma_collection.macro_atom_properties

        self.setup_helium_treatment()

    def setup_helium_treatment(self):
        """
        Set up the helium treatment for the plasma assembly.

        Parameters
        ----------
        helium_treatment : str
            The type of helium treatment to be used. Possible values are:
            - "recomb-nlte": Use recombination NLTE treatment for helium.
            - "numerical-nlte": Use numerical NLTE treatment for helium.

        heating_rate_data_file : str or None
            The path to the heating rate data file. Required when using
            "numerical-nlte" helium treatment.

        """
        if self.helium_treatment == "recomb-nlte":
            self.plasma_modules += self.plasma_collection.helium_nlte_properties
        elif self.helium_treatment == "numerical-nlte":
            self.plasma_modules += (
                self.plasma_collection.helium_numerical_nlte_properties
            )
            if self.heating_rate_data_file in ["none", None]:
                raise PlasmaConfigError("Heating rate data file not specified")
            self.property_kwargs[HeliumNumericalNLTE] = dict(
                heating_rate_data_file=self.heating_rate_data_file
            )
        else:
            self.plasma_modules += self.plasma_collection.helium_lte_properties

    def setup_legacy_nlte(self, nlte_config):
        """
        Set up the non-LTE (NLTE) properties for the legacy species.

        Parameters
        ----------
        nlte_config : dict
            A dictionary containing the NLTE configuration.
        """
        self.plasma_modules += self.plasma_collection.nlte_properties
        self.plasma_modules.append(
            LevelBoltzmannFactorNLTE.from_config(nlte_config)
        )
        self.property_kwargs[StimulatedEmissionFactor] = dict(
            nlte_species=self.legacy_nlte_species
        )

    def setup_analytical_approximations(self) -> None:
        """
        Set up the analytical approximations for excitation and ionization.

        Returns
        -------
        None
        """
        if self.excitation_analytical_approximation == "lte":
            self.plasma_modules += (
                self.plasma_collection.lte_excitation_properties
            )
        elif self.excitation_analytical_approximation == "dilute-lte":
            self.plasma_modules += (
                self.plasma_collection.dilute_lte_excitation_properties
            )
        else:
            raise PlasmaConfigError(
                f'Invalid excitation analytical approximation. Configured as {self.excitation_analytical_approximation} but needs to be either "lte" or "dilute-lte"'
            )

        if self.ionization_analytical_approximation == "lte":
            self.plasma_modules += (
                self.plasma_collection.lte_ionization_properties
            )
        elif self.ionization_analytical_approximation == "nebular":
            self.plasma_modules += (
                self.plasma_collection.nebular_ionization_properties
            )
        else:
            raise PlasmaConfigError(
                f'Invalid excitation analytical approximation. Configured as {self.ionization_analytical_approximation} but needs to be either "lte" or "nebular"'
            )

    def initialize_j_blues(self, dilute_planckian_radiation_field, lines_df):
        """
        Initialize the j_blues DataFrame based on the radiative_rates_type and the dilute_planckian_radiation_field.

        Parameters
        ----------
        dilute_planckian_radiation_field : object
            The dilute Planckian radiation field object.
        lines_df : pandas.DataFrame
            The DataFrame containing lines information.

        Returns
        -------
        pandas.DataFrame
            The DataFrame with calculated mean intensity values.

        Raises
        ------
        ValueError
            If the radiative_rates_type is unknown.
        """
        if (self.radiative_rates_type == "dilute-blackbody") or (
            self.radiative_rates_type == "detailed"
        ):
            j_blues = pd.DataFrame(
                dilute_planckian_radiation_field.calculate_mean_intensity(
                    lines_df.nu.to_numpy()
                ),
                index=lines_df.index,
            )

        elif self.radiative_rates_type == "blackbody":
            planckian_rad_field = (
                dilute_planckian_radiation_field.to_planckian_radiation_field()
            )
            j_blues = pd.DataFrame(
                planckian_rad_field.calculate_mean_intensity(
                    lines_df.nu.to_numpy()
                ),
                index=lines_df.index,
            )

        else:
            raise ValueError(
                f"radiative_rates_type type unknown - {self.radiative_rates_type}"
            )

        return j_blues

    def set_nlte_species_from_string(self, nlte_species: list[object]) -> None:
        """
        Set the non-LTE species from a string representation.

        Parameters
        ----------
        nlte_species : str
            A string representation of the non-LTE species.

        Returns
        -------
        None
            This method does not return anything.
        """
        self.legacy_nlte_species = map_species_from_string(nlte_species)

    def setup_electron_densities(self, electron_densities: object) -> None:
        """Configure the electron-number-density inputs of the ionization solve.

        Parameters
        ----------
        electron_densities : object
            Fixed electron number densities, or None to solve them with the ion
            populations to ``electron_number_density_convergence_threshold``.
        """
        ion_number_density_property = (
            IonNumberDensityHeNLTE
            if self.helium_treatment == "numerical-nlte"
            else IonNumberDensity
        )
        self.property_kwargs[ion_number_density_property] = dict(
            electron_densities=electron_densities,
            electron_number_density_convergence_threshold=(
                self.electron_number_density_convergence_threshold
            ),
        )

    def assemble(
        self,
        number_densities,
        dilute_planckian_radiation_field,
        time_explosion,
        electron_densities=None,
        **kwargs,
    ):
        """
        Assemble the plasma based on the provided parameters and settings.

        Parameters
        ----------
        number_densities : dict
            Dictionary of number densities for different species.
        dilute_planckian_radiation_field : object
            The dilute Planckian radiation field object.
        time_explosion : float
            The time of explosion.
        electron_densities : array-like, optional
            Optional electron densities.
        equilibrium_state : object, optional
            Accepted equilibrium state used by the IIP workflow.
        kwargs : object
            Additional property inputs passed to the plasma graph.

        Returns
        -------
        BasePlasma
            The assembled plasma object.

        Raises
        ------
        ValueError
            If an error occurs during assembly.
        """
        j_blues = self.initialize_j_blues(
            dilute_planckian_radiation_field, self.atom_data.lines
        )
        plasma_solver_settings = PlasmaSolverSettings(
            RADIATIVE_RATES_TYPE=self.radiative_rates_type
        )

        plasma_assemble_kwargs = dict(
            time_explosion=time_explosion,
            dilute_planckian_radiation_field=dilute_planckian_radiation_field,
            number_density=number_densities,
            link_t_rad_t_electron=self.link_t_rad_t_electron,
            atomic_data=self.atom_data,
            j_blues=j_blues,
            continuum_interaction_species=self.continuum_interaction_species_multi_index,
        )
        if electron_densities is not None:
            electron_densities = pd.Series(electron_densities.cgs.value)

        self.setup_electron_densities(electron_densities)
        plasma_assemble_kwargs["helium_treatment"] = self.helium_treatment
        plasma_assemble_kwargs.update(kwargs)
        return BasePlasma(
            plasma_properties=self.plasma_modules,
            property_kwargs=self.property_kwargs,
            plasma_solver_settings=plasma_solver_settings,
            **plasma_assemble_kwargs,
        )
