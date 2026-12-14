"""Physical time and solved boundary state for high-energy transport."""

from pathlib import Path

import numpy as np

from tardis.energy_input.transport.GXPacket import GXPacketStatus
from tardis.energy_input.transport.high_energy_checkpoint import (
    load_high_energy_packets,
    save_high_energy_packets,
)
from tardis.energy_input.transport.high_energy_state import HighEnergyState
from tardis.energy_input.transport.high_energy_timestep import (
    HighEnergyTimeStepSolver,
)
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.progress_bars import update_packets_pbar
from tardis.transport.time_dependence import (
    TimeDependentTransport,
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
        self._initial_positron_deposition = (
            transport_state.estimators.total_energy.copy()
        )
        self.start_boundary_idx = 0
        self.time_dependent_solver = TimeDependentTransport(
            transport_state.time_grid, TransportBoundary(0, transport_state)
        )

    @property
    def boundary_idx(self) -> int:
        """Index of the most recently solved physical boundary."""
        return self.time_dependent_solver.boundary.idx

    @property
    def transport_state(self) -> HighEnergyState:
        """Return the state at the current time boundary."""
        return self.time_dependent_solver.boundary.state

    def _resume_checkpoint(self, path: Path) -> None:
        """Restore packets and start fresh diagnostics and estimators.

        Parameters
        ----------
        path : pathlib.Path
            Saved packet collection from the same run inputs and time grid.
        """
        restored = load_high_energy_packets(path)
        state = self.time_dependent_solver.boundary.state
        if not np.array_equal(
            restored.state.packet_seeds, state.packet_collection.packet_seeds
        ):
            raise ValueError(
                "High-energy checkpoint does not match the prepared packet seeds."
            )

        grid = state.time_grid
        if not 0 <= restored.idx < grid.boundaries.size:
            raise ValueError(
                "High-energy checkpoint time boundary is outside the grid."
            )
        emission_idxs = restored.state.time_index
        if not np.array_equal(
            emission_idxs, state.packet_collection.time_index
        ):
            raise ValueError(
                "High-energy checkpoint does not match the prepared packet emission steps."
            )
        live = restored.state.status == GXPacketStatus.IN_PROCESS
        emitted = emission_idxs < restored.idx
        if np.any(
            restored.state.time_start[emitted & live]
            != grid.boundaries[restored.idx]
        ):
            raise ValueError(
                "High-energy checkpoint packet times do not match the time boundary."
            )

        estimators = HighEnergyEstimators._make(
            np.zeros_like(array) for array in state.estimators
        )
        estimators.total_energy[:, restored.idx :] = (
            self._initial_positron_deposition[:, restored.idx :]
        )
        self.time_dependent_solver = TimeDependentTransport(
            grid, TransportBoundary(restored.idx, state)
        )
        state.packet_collection = restored.state
        state.estimators = estimators
        state.packet_tracker.records.fill(0.0)
        self.start_boundary_idx = restored.idx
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
            Restore packets using the original run inputs. Accumulate
            diagnostics and estimators from the saved boundary onward.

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

        while self.time_dependent_solver.advance_step(
            self._time_step_solver.solve
        ):
            boundary = self.time_dependent_solver.boundary
            packets = boundary.state.packet_collection
            completed_step_idx = boundary.idx - 1
            emitted = np.count_nonzero(packets.time_index == completed_step_idx)
            if emitted:
                update_packets_pbar(emitted, packets.time_index.size)

            if checkpoint_path is not None:
                save_high_energy_packets(
                    checkpoint_path, TransportBoundary(boundary.idx, packets)
                )

        return self.transport_state
