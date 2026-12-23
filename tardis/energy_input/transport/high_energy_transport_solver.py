"""Physical time and solved boundary state for high-energy transport."""

import numpy as np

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

    def solve(self) -> HighEnergyState:
        """Advance transport through the remaining time steps.

        Returns
        -------
        HighEnergyState
            Final packet state, tracker, and estimators.
        """
        while self.state_advancer.advance_step(self._time_step_solver.solve):
            boundary = self.state_advancer.boundary
            packets = boundary.state.packet_collection
            completed_step_idx = boundary.idx - 1
            emitted = np.count_nonzero(packets.time_index == completed_step_idx)
            if emitted:
                update_packets_pbar(emitted, packets.time_index.size)

        return self.transport_state
