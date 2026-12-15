"""Solve opacity coefficients for high-energy transport."""

import numpy as np
from numpy.typing import NDArray

from tardis.energy_input.gamma_ray_transport import (
    iron_group_fraction_per_shell,
)
from tardis.io.atom_data import AtomData
from tardis.model.base import SimulationState
from tardis.opacities.high_energy.opacity_state import HighEnergyOpacityState


def calculate_scaled_elemental_number_density(
    simulation_state: SimulationState,
    ejecta_volume: NDArray[np.float64],
    inverse_volumes: NDArray[np.float64],
    atom_data: AtomData,
    atomic_number_exponent: int,
) -> NDArray[np.float64]:
    """Calculate a time-dependent elemental number-density scaled by atomic number.

    Parameters
    ----------
    simulation_state : SimulationState
        State containing the ejecta geometry and composition.
    ejecta_volume : numpy.ndarray
        Shell volumes in cubic centimeters at the simulation-state time.
    inverse_volumes : numpy.ndarray
        Inverse shell volumes in cm^-3 at the effective times.
    atom_data : AtomData
        Atomic data supplying elemental masses.
    atomic_number_exponent : int
        Exponent applied to each element's atomic number.

    Returns
    -------
    numpy.ndarray
        Number-density moment in inverse cubic centimeters, indexed by shell
        and effective time.

    """
    elemental_number_density = (
        simulation_state.calculate_elemental_number_density(
            atom_data.atom_data.mass
        )
    )

    scaled_number_density = elemental_number_density.mul(
        elemental_number_density.index**atomic_number_exponent,
        axis=0,
    ).sum()
    scaled_number = np.array(scaled_number_density * ejecta_volume)

    return scaled_number[:, np.newaxis] * inverse_volumes


class HighEnergyOpacitySolver:
    """Build high-energy opacity from the ejecta model and interaction prescriptions.

    Parameters
    ----------
    photoabsorption_opacity_type, pair_creation_opacity_type : str
        Interaction prescriptions for the run.
    """

    def __init__(
        self,
        photoabsorption_opacity_type: str = "tardis",
        pair_creation_opacity_type: str = "tardis",
    ) -> None:
        self.photoabsorption_opacity_type = photoabsorption_opacity_type
        self.pair_creation_opacity_type = pair_creation_opacity_type

    def solve(
        self,
        simulation_state: SimulationState,
        atom_data: AtomData,
        inverse_volumes: NDArray[np.float64],
        grey_opacity: float,
    ) -> HighEnergyOpacityState:
        """Solve the high-energy opacity state at the effective times.

        Parameters
        ----------
        simulation_state : SimulationState
            Ejecta geometry, density, and composition at the model epoch.
        atom_data : AtomData
            Atomic masses for evaluating the number densities.
        inverse_volumes : numpy.ndarray
            Inverse shell volumes in cm^-3 at the effective times.
        grey_opacity : float
            Grey opacity in cm²/g, or a negative value for detailed interactions.

        Returns
        -------
        HighEnergyOpacityState
            Interaction prescriptions and opacity coefficients by shell and interval.
        """
        ejecta_volume = simulation_state.volume
        shell_masses = (ejecta_volume * simulation_state.density).to_value("g")
        ejecta_volume_cgs = ejecta_volume.to_value("cm^3")
        electron_density = calculate_scaled_elemental_number_density(
            simulation_state, ejecta_volume_cgs, inverse_volumes, atom_data, 1
        )
        if self.photoabsorption_opacity_type == "kasen":
            kasen_density = calculate_scaled_elemental_number_density(
                simulation_state,
                ejecta_volume_cgs,
                inverse_volumes,
                atom_data,
                5,
            )
        else:
            kasen_density = np.empty((0, 0), dtype=np.float64)

        return HighEnergyOpacityState(
            electron_number_density=electron_density,
            kasen_photoabsorption_density=kasen_density,
            mass_density=shell_masses[:, np.newaxis] * inverse_volumes,
            iron_group_fraction=iron_group_fraction_per_shell(
                simulation_state
            ).to_numpy(),
            grey_opacity=grey_opacity,
            photoabsorption_opacity_type=self.photoabsorption_opacity_type,
            pair_creation_opacity_type=self.pair_creation_opacity_type,
        )
