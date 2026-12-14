"""Run packet transport one time step at a time."""

from collections.abc import Callable
from dataclasses import dataclass

from tardis.transport.time_grid import TransportTimeGrid, TransportTimeStep


@dataclass(frozen=True, slots=True)
class TransportBoundary[State]:
    """Packet state at a time boundary."""

    idx: int
    state: State


type TimeStepSolver[State] = Callable[[State, TransportTimeStep], State]


class TimeDependentTransport[State]:
    """Advance committed state on a physical time grid.

    Parameters
    ----------
    grid : TransportTimeGrid
        Physical time intervals in the units required by the transport mode.
    boundary : TransportBoundary
        Initial or restored boundary and its packet state.
    """

    def __init__(
        self, grid: TransportTimeGrid, boundary: TransportBoundary[State]
    ) -> None:
        if not 0 <= boundary.idx <= len(grid.effective_times):
            raise ValueError(
                "Solved transport boundary is outside the time grid."
            )
        self.grid = grid
        self._boundary = boundary

    @property
    def boundary(self) -> TransportBoundary[State]:
        """Return the most recently committed boundary."""
        return self._boundary

    def advance_step(self, time_step_solver: TimeStepSolver[State]) -> bool:
        """Solve and commit one physical interval.

        Parameters
        ----------
        time_step_solver : callable
            Solver for the time step. It may update the supplied state in
            place. If it raises, the boundary is not advanced.

        Returns
        -------
        bool
            Whether a new physical boundary was reached.
        """
        previous = self._boundary
        if previous.idx == len(self.grid.effective_times):
            return False
        interval = self.grid.time_step(previous.idx)
        state = time_step_solver(previous.state, interval)
        self._boundary = TransportBoundary(previous.idx + 1, state)
        return True
