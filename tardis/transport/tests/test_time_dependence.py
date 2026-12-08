from typing import NamedTuple

import numpy as np
import pytest

from tardis.transport.time_dependence import (
    TimeDependentTransport,
    TransportBoundary,
)
from tardis.transport.time_grid import TransportTimeGrid, TransportTimeStep


class PacketState(NamedTuple):
    """Packet identity and lab time for testing transport evolution."""

    packet_id: int
    time: float


def test_transport_evolution_commits_resumed_intervals_in_order() -> None:
    """Verify that transport resumes from the supplied solved boundary.

    Claim: Each remaining interval is solved and committed exactly once.
    Regime: One packet with its own state type and a saved boundary at 2 s
    on a three-interval grid.
    Verification: Replace propagation with a clock update and compare the
    received interval bounds, representative times, and committed states to
    the explicit remaining grid intervals. All comparisons are exact.
    """
    grid = TransportTimeGrid(
        np.array([1.0, 2.0, 4.0, 7.0]), np.array([1.5, 3.0, 5.0])
    )
    initial = TransportBoundary(1, PacketState(17, 2.0))
    transport = TimeDependentTransport(grid, initial)
    solved_intervals = []

    def solve_interval(
        packet: PacketState, interval: TransportTimeStep
    ) -> PacketState:
        assert packet.time == interval.start
        solved_intervals.append(interval)
        return PacketState(packet.packet_id, interval.end)

    middle = TransportBoundary(2, PacketState(17, 4.0))
    final = TransportBoundary(3, PacketState(17, 7.0))
    assert transport.advance_step(solve_interval)
    assert transport.boundary == middle
    assert transport.advance_step(solve_interval)
    assert transport.boundary == final
    assert not transport.advance_step(solve_interval)
    assert solved_intervals == [
        TransportTimeStep(1, 2.0, 4.0, 3.0, 2.0, False),
        TransportTimeStep(2, 4.0, 7.0, 5.0, 3.0, True),
    ]
    assert transport.boundary == final


def test_transport_evolution_preserves_boundary_when_solver_rejects_step() -> (
    None
):
    """Verify that a rejected step leaves the current boundary in place.

    Claim: Failure in the mode solver preserves the old boundary.
    Regime: One packet at an initial boundary and a solver that rejects the
    first interval.
    Verification: Require the solver error and compare boundary identity.
    This detects advancing the clock before a successful solve.
    """
    grid = TransportTimeGrid(np.array([1.0, 2.0]), np.array([1.5]))
    initial = TransportBoundary(0, PacketState(17, 1.0))
    transport = TimeDependentTransport(grid, initial)

    def reject_interval(
        packet: PacketState, interval: TransportTimeStep
    ) -> PacketState:
        raise ValueError("Rejected packet state.")

    with pytest.raises(ValueError, match="Rejected packet state"):
        transport.advance_step(reject_interval)

    assert transport.boundary is initial
