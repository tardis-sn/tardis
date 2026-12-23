"""Physical time and solved boundary state for high-energy transport."""

from pathlib import Path

import numpy as np

from tardis.energy_input.transport.GXPacket import GXPacketStatus
from tardis.energy_input.transport.high_energy_checkpoint import (
    load_high_energy_checkpoint,
    save_high_energy_checkpoint,
)
from tardis.energy_input.transport.high_energy_state import HighEnergyState
from tardis.energy_input.transport.high_energy_timestep import (
    HighEnergyTimeStepSolver,
)
from tardis.transport.montecarlo.progress_bars import update_packets_pbar
from tardis.transport.time_dependence import (
    AdvanceTransportState,
    TransportBoundary,
)


class HighEnergyTransportSolver:
    """Advance high-energy packets over a physical time grid.

    Parameters
    ----------
    transport_state : HighEnergyState
        Prepared packet collection, transport inputs, tracker, and estimators.
    """

    def __init__(self, transport_state: HighEnergyState) -> None:
        self._time_step_solver = HighEnergyTimeStepSolver()
        self.state_advancer = AdvanceTransportState(
            transport_state.time_grid, TransportBoundary(0, transport_state)
        )

    @property
    def boundary_idx(self) -> int:
        """Index of the most recently solved physical boundary."""
        return self.state_advancer.boundary.idx

    @property
    def transport_state(self) -> HighEnergyState:
        """Return the state at the current time boundary."""
        return self.state_advancer.boundary.state

    def _resume_checkpoint(self, path: Path) -> None:
        """Restore the packets, estimators, and tracker of a solved boundary.

        Parameters
        ----------
        path : pathlib.Path
            Checkpoint from the same run inputs and time grid.
        """
        state = self.state_advancer.boundary.state
        restored = load_high_energy_checkpoint(path, state)
        restored_packets = restored.state.packet_collection
        if not np.array_equal(
            restored_packets.packet_seeds, state.packet_collection.packet_seeds
        ):
            raise ValueError(
                "High-energy checkpoint does not match the prepared packet seeds."
            )

        grid = state.time_grid
        if not 0 <= restored.idx < grid.boundaries.size:
            raise ValueError(
                "High-energy checkpoint time boundary is outside the grid."
            )
        emission_idxs = restored_packets.time_index
        if not np.array_equal(
            emission_idxs, state.packet_collection.time_index
        ):
            raise ValueError(
                "High-energy checkpoint does not match the prepared packet emission steps."
            )
        live = restored_packets.status == GXPacketStatus.IN_PROCESS
        emitted = emission_idxs < restored.idx
        if np.any(
            restored_packets.time_start[emitted & live]
            != grid.boundaries[restored.idx]
        ):
            raise ValueError(
                "High-energy checkpoint packet times do not match the time boundary."
            )

        self.state_advancer = AdvanceTransportState(grid, restored)
        update_packets_pbar(np.count_nonzero(emitted), emission_idxs.size)

    def solve(
        self, checkpoint_path: Path | None = None, resume: bool = False
    ) -> HighEnergyState:
        """Advance transport through the remaining time steps.

        Parameters
        ----------
        checkpoint_path : pathlib.Path, optional
            File to update after each solved boundary.
        resume : bool, optional
            Restore the saved packets, estimators, and diagnostics using
            the original run inputs, and continue from the saved boundary.

        Returns
        -------
        HighEnergyState
            Final packet state, tracker, and estimators.
        """
        if resume:
            if checkpoint_path is None:
                raise ValueError(
                    "Provide a high-energy checkpoint path to resume."
                )
            self._resume_checkpoint(checkpoint_path)

        while self.state_advancer.advance_step(self._time_step_solver.solve):
            boundary = self.state_advancer.boundary
            packets = boundary.state.packet_collection
            completed_step_idx = boundary.idx - 1
            emitted = np.count_nonzero(packets.time_index == completed_step_idx)
            if emitted:
                update_packets_pbar(emitted, packets.time_index.size)

            if checkpoint_path is not None:
                save_high_energy_checkpoint(checkpoint_path, boundary)

        return self.transport_state
