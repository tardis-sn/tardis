"""Packet transport inputs and outputs for the high-energy mode."""

import numpy as np
from numpy.typing import NDArray

from tardis.model.geometry.radial1d_homologous import (
    NumbaHomologousRadial1DGeometry,
)
from tardis.opacities.high_energy.opacity_state import HighEnergyOpacityState
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GX_PACKET_FIELDS,
    GXPacketCollection,
)
from tardis.transport.montecarlo.packets.trackers.high_energy import (
    HighEnergyPacketTracker,
)
from tardis.transport.time_grid import TransportTimeGrid

type FloatArray = NDArray[np.float64]


class HighEnergyState:
    """Store the inputs and outputs used by high-energy packet transport."""

    def __init__(
        self,
        packet_collection: GXPacketCollection,
        geometry_state_numba: NumbaHomologousRadial1DGeometry,
        opacity_state_numba: HighEnergyOpacityState,
        time_grid: TransportTimeGrid,
        energy_bins: FloatArray,
        estimators: HighEnergyEstimators,
    ) -> None:
        """Initialize the state used by high-energy packet transport.

        Parameters
        ----------
        packet_collection : GXPacketCollection
            Source packets in stable identity order.
        geometry_state_numba : NumbaHomologousRadial1DGeometry
            Numba-compatible geometry describing the active shells.
        opacity_state_numba : HighEnergyOpacityState
            Interaction prescriptions and shell coefficients by time step.
        time_grid : TransportTimeGrid
            Lab-frame time boundaries and effective times in seconds.
        energy_bins : numpy.ndarray
            Escaping spectrum energy grid in keV.
        estimators : HighEnergyEstimators
            Initial spectra and deposition, including positron energy.
        """
        emission_idxs = packet_collection.time_index
        if np.any(emission_idxs < 0):
            raise ValueError("Packet time index less than 0!")
        if np.any(emission_idxs >= len(time_grid.effective_times)):
            raise ValueError("Packet emission lies beyond the time grid.")
        if opacity_state_numba.grey_opacity < 0:
            if opacity_state_numba.photoabsorption_opacity_type not in (
                "kasen",
                "tardis",
            ):
                raise ValueError("Invalid photoabsorption opacity type!")
            if opacity_state_numba.pair_creation_opacity_type not in (
                "artis",
                "tardis",
            ):
                raise ValueError("Invalid pair creation opacity type!")
        # Transport owns its packet arrays independently of the source.
        self.packet_collection = GXPacketCollection(
            *(
                getattr(packet_collection, field).copy()
                for field in GX_PACKET_FIELDS
            )
        )
        self.geometry_state_numba = geometry_state_numba
        self.opacity_state_numba = opacity_state_numba._replace(
            electron_number_density=opacity_state_numba.electron_number_density.copy(),
            kasen_photoabsorption_density=opacity_state_numba.kasen_photoabsorption_density.copy(),
            mass_density=opacity_state_numba.mass_density.copy(),
            iron_group_fraction=opacity_state_numba.iron_group_fraction.copy(),
        )
        self.time_grid = time_grid
        self.energy_bins = energy_bins.copy()
        self.estimators = estimators.copy()
        self.packet_tracker = HighEnergyPacketTracker(
            len(packet_collection.status)
        )
