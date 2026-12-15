import logging
from pathlib import Path

import numpy as np
from astropy import units as u

from tardis.io.atom_data.base import AtomData
from tardis.io.configuration.config_reader import Configuration
from tardis.io.hdf_writer_mixin import HDFWriterMixin
from tardis.io.model.csvy import load_csvy
from tardis.io.model.parse_composition_configuration import (
    parse_composition_from_config,
    parse_composition_from_csvy,
)
from tardis.io.model.parse_geometry_configuration import (
    parse_homologous_geometry_from_config,
    parse_homologous_geometry_from_csvy,
    parse_nonhomologous_geometry_from_config,
    parse_nonhomologous_geometry_from_csvy,
)
from tardis.io.model.parse_packet_source_configuration import (
    parse_packet_source_from_config,
)
from tardis.io.model.parse_radiation_field_configuration import (
    parse_radiation_field_state_from_config,
    parse_radiation_field_state_from_csvy,
)
from tardis.transport.montecarlo.physics import Relativity
from tardis.util.base import is_valid_nuclide_or_elem

logger = logging.getLogger(__name__)


SCHEMA_DIR = (
    Path(__file__).parent / ".." / "io" / "configuration" / "schemas"
).resolve()


class SimulationState(HDFWriterMixin):
    """
    An object that hold information about the individual shells.

    Parameters
    ----------
    velocity : np.ndarray
        An array with n+1 (for n shells) velocities "cut" to the provided
        boundaries

        .. note:: To access the entire, "uncut", velocity array, use `raw_velocity`
    abundance : pd.DataFrame
    time_explosion : astropy.units.Quantity
        Time since explosion
    t_inner : astropy.units.Quantity
    elemental_mass: pd.Series
    luminosity_requested : astropy.units.quantity.Quantity
    t_radiative : astropy.units.Quantity
        Radiative temperature for the shells
    dilution_factor : np.ndarray
        If None, the dilution_factor will be initialized with the geometric
        dilution factor.
    v_inner_boundary : astropy.units.Quantity
    v_outer_boundary : astropy.units.Quantity
    raw_velocity : np.ndarray
        The complete array of the velocities, without being cut by
        `v_inner_boundary` and `v_outer_boundary`
    electron_densities : astropy.units.quantity.Quantity

    Attributes
    ----------
    w : numpy.ndarray
        Shortcut for `dilution_factor`
    t_rad : astropy.units.quantity.Quantity
        Shortcut for `t_radiative`
    radius : astropy.units.quantity.Quantity
    r_inner : astropy.units.quantity.Quantity
    r_outer : astropy.units.quantity.Quantity
    r_middle : astropy.units.quantity.Quantity
    v_inner : astropy.units.quantity.Quantity
    v_outer : astropy.units.quantity.Quantity
    v_middle : astropy.units.quantity.Quantity
    density : astropy.units.quantity.Quantity
    volume : astropy.units.quantity.Quantity
    no_of_shells : int
        The number of shells as formed by `v_inner_boundary` and
        `v_outer_boundary`
    no_of_raw_shells : int
    """

    hdf_properties = [
        "t_inner",
        "dilution_factor",
        "t_radiative",
        "v_inner",
        "v_outer",
        "density",
        "r_inner",
        "time_explosion",
        "abundance",
    ]
    hdf_name = "simulation_state"

    def __init__(
        self,
        geometry,
        composition,
        radiation_field_state,
        time_explosion,
        packet_source,
        electron_densities=None,
    ):
        self.geometry = geometry
        self.composition = composition
        self.radiation_field_state = radiation_field_state
        self.time_explosion = time_explosion
        self._electron_densities = electron_densities
        self.packet_source = packet_source

    @property
    def blackbody_packet_source(self):
        return self.packet_source

    @property
    def t_inner(self):
        return self.packet_source.temperature

    @t_inner.setter
    def t_inner(self, value):
        self.packet_source.temperature = value

    @property
    def dilution_factor(self):
        return self.radiation_field_state.dilution_factor[
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx
        ]

    @dilution_factor.setter
    def dilution_factor(self, new_dilution_factor):
        if len(new_dilution_factor) == self.no_of_shells:
            self.radiation_field_state.dilution_factor[
                self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx
            ] = new_dilution_factor
        else:
            raise ValueError(
                "Trying to set dilution_factor for unmatching numberof shells."
            )

    @property
    def t_radiative(self):
        return self.radiation_field_state.temperature[
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx
        ]

    @t_radiative.setter
    def t_radiative(self, new_t_radiative):
        if len(new_t_radiative) == self.no_of_shells:
            self.radiation_field_state.temperature[
                self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx
            ] = new_t_radiative
        else:
            raise ValueError(
                "Trying to set t_radiative for different number of shells."
            )

    def calculate_elemental_number_density(self, element_masses):
        elemental_number_density = (
            (
                self.composition.elemental_mass_fraction
                * self.composition.density
            )
            .divide(element_masses, axis=0)
            .dropna()
        )
        elemental_number_density = elemental_number_density.iloc[
            :,
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx,
        ]
        elemental_number_density.columns = range(
            len(elemental_number_density.columns)
        )
        return elemental_number_density

    @property
    def isotopic_number_density(self):
        isotopic_number_density = (
            self.composition.isotopic_mass_fraction * self.composition.density
        ).divide(
            self.composition.isotope_masses.loc[
                self.composition.isotopic_mass_fraction.index
            ],
            axis=0,
        )
        isotopic_number_density = isotopic_number_density.iloc[
            :,
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx,
        ]
        isotopic_number_density.columns = range(
            len(isotopic_number_density.columns)
        )
        return isotopic_number_density

    @property
    def radius(self) -> u.Quantity:
        """Return the active shell-boundary radii."""
        return self.r_outer.insert(0, self.r_inner[0])

    @property
    def v_inner_boundary(self):
        return self.geometry.v_inner_boundary

    @property
    def v_outer_boundary(self):
        return self.geometry.v_outer_boundary

    @property
    def r_inner(self):
        return self.geometry.r_inner_active

    @property
    def r_outer(self):
        return self.geometry.r_outer_active

    @property
    def r_middle(self):
        return 0.5 * self.r_inner + 0.5 * self.r_outer

    @property
    def velocity(self) -> u.Quantity:
        """Return the active shell-boundary velocities."""
        return self.v_outer.insert(0, self.v_inner[0])

    @property
    def v_inner(self):
        return self.geometry.v_inner_active

    @property
    def v_outer(self):
        return self.geometry.v_outer_active

    @property
    def v_middle(self):
        return 0.5 * self.v_inner + 0.5 * self.v_outer

    @property
    def density(self):
        return self.composition.density[
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx
        ]

    @property
    def abundance(self):
        elemental_mass_fraction = (
            self.composition.elemental_mass_fraction.copy()
        )
        elemental_mass_fraction = elemental_mass_fraction.iloc[
            :,
            self.geometry.v_inner_boundary_idx : self.geometry.v_outer_boundary_idx,
        ]
        elemental_mass_fraction.columns = range(
            len(elemental_mass_fraction.columns)
        )
        return elemental_mass_fraction

    @property
    def volume(self):
        return ((4.0 / 3) * np.pi * (self.r_outer**3 - self.r_inner**3)).cgs

    @property
    def no_of_shells(self):
        return self.geometry.no_of_shells_active

    @property
    def no_of_raw_shells(self):
        return self.geometry.no_of_shells

    @classmethod
    def from_config(
        cls,
        config: Configuration,
        atom_data: AtomData,
        legacy_mode_enabled: bool = False,
        relativity: Relativity | None = None,
    ) -> SimulationState:
        """Create a new SimulationState instance from a Configuration object.

        Parameters
        ----------
        config
            Configuration object.
        atom_data
            Atom data.
        legacy_mode_enabled
            Flag indicating if legacy mode is enabled.
        relativity
            Relativistic treatment the packet source emits for. If None, it
            is read from ``config.montecarlo.enable_full_relativity``.

        Returns
        -------
        simulation_state
            The initialized simulation state.
        """
        time_explosion = config.supernova.time_explosion.cgs

        if hasattr(config.model.structure, "radius"):
            geometry = parse_nonhomologous_geometry_from_config(config)
        else:
            geometry = parse_homologous_geometry_from_config(
                config, time_explosion
            )

        composition, electron_densities = parse_composition_from_config(
            atom_data, config, time_explosion, geometry
        )

        packet_source = parse_packet_source_from_config(
            config, geometry, legacy_mode_enabled, relativity
        )

        radiation_field_state = parse_radiation_field_state_from_config(
            config,
            geometry,
            dilution_factor=None,
            packet_source=packet_source,
        )

        return cls(
            geometry=geometry,
            composition=composition,
            radiation_field_state=radiation_field_state,
            time_explosion=time_explosion,
            packet_source=packet_source,
            electron_densities=electron_densities,
        )

    @classmethod
    def from_csvy(
        cls,
        config: Configuration,
        legacy_mode_enabled: bool = False,
        relativity: Relativity | None = None,
    ) -> SimulationState:
        """
        Create a new SimulationState instance from a Configuration object.

        Parameters
        ----------
        config : tardis.io.config_reader.Configuration
            Configuration object containing CSVY model path.
        legacy_mode_enabled : bool, optional
            Flag indicating if legacy mode is enabled, default is False.
        relativity : Relativity, optional
            Relativistic treatment the packet source emits for. If None, it
            is read from ``config.montecarlo.enable_full_relativity``.

        Returns
        -------
        SimulationState
            The initialized simulation state.
        """
        CSVY_SUPPORTED_COLUMNS = {
            "velocity",
            "density",
            "t_rad",
            "dilution_factor",
            "radius",
        }

        if Path(config.csvy_model).is_absolute():
            csvy_model_fname = config.csvy_model
        else:
            csvy_model_fname = Path(config.config_dirname) / config.csvy_model
        csvy_data = load_csvy(csvy_model_fname)

        if hasattr(csvy_data.raw_csv_data, "columns"):
            abund_names = {
                name
                for name in csvy_data.raw_csv_data.columns
                if is_valid_nuclide_or_elem(name)
            }
            unsupported_columns = (
                set(csvy_data.raw_csv_data.columns)
                - abund_names
                - CSVY_SUPPORTED_COLUMNS
            )

            field_names = {
                field["name"]
                for field in csvy_data.model_config.datatype.fields
            }
            assert set(csvy_data.raw_csv_data.columns) - field_names == set(), (
                "CSVY columns exist without field descriptions"
            )
            assert field_names - set(csvy_data.raw_csv_data.columns) == set(), (
                "CSVY field descriptions exist without corresponding csv data"
            )
            if unsupported_columns != set():
                logger.warning(
                    "The following columns are "
                    "specified in the csvy model file,"
                    " but are IGNORED by TARDIS: %s",
                    unsupported_columns,
                )

        time_explosion = config.supernova.time_explosion.cgs

        electron_densities = None

        if (
            csvy_data.raw_csv_data is not None
            and "radius" in csvy_data.raw_csv_data.columns
        ):
            geometry = parse_nonhomologous_geometry_from_csvy(
                config,
                csvy_data.model_config,
                csvy_data.raw_csv_data,
            )
        else:
            geometry = parse_homologous_geometry_from_csvy(
                config,
                csvy_data.model_config,
                csvy_data.raw_csv_data,
                time_explosion,
            )

        composition = parse_composition_from_csvy(
            csvy_data.model_config,
            csvy_data.raw_csv_data,
            time_explosion,
            geometry,
        )

        packet_source = parse_packet_source_from_config(
            config, geometry, legacy_mode_enabled, relativity
        )

        radiation_field_state = parse_radiation_field_state_from_csvy(
            config,
            csvy_data.model_config,
            csvy_data.raw_csv_data,
            geometry,
            packet_source,
        )

        return cls(
            geometry=geometry,
            composition=composition,
            time_explosion=time_explosion,
            radiation_field_state=radiation_field_state,
            packet_source=packet_source,
            electron_densities=electron_densities,
        )
