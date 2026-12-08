"""Physical time intervals for time-dependent transport."""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class TransportTimeStep(NamedTuple):
    """One half-open interval and its effective time."""

    idx: int
    start: float
    end: float
    effective_time: float
    duration: float
    is_last: bool


class TransportTimeGrid:
    """Store consecutive half-open intervals on an absolute time axis.

    Parameters
    ----------
    boundaries : numpy.ndarray
        Positive, finite and strictly increasing interval boundaries.
    effective_times : numpy.ndarray
        One effective time per interval, in the same units
        as the boundaries and within the interval.

    Attributes
    ----------
    boundaries, effective_times : numpy.ndarray
        Writable arrays of interval boundaries and effective times.
    widths : numpy.ndarray
        Durations calculated from the current boundaries.
    """

    def __init__(
        self,
        boundaries: NDArray[np.float64],
        effective_times: NDArray[np.float64],
    ) -> None:
        self.boundaries = np.array(boundaries, dtype=np.float64, copy=True)
        self.effective_times = np.array(
            effective_times, dtype=np.float64, copy=True
        )

    @classmethod
    def from_spacing(
        cls,
        start: float,
        end: float,
        spacing: str,
        interval_count: int,
    ) -> TransportTimeGrid:
        """Create a time grid with linear or logarithmic spacing.

        Parameters
        ----------
        start, end : float
            Positive start and end times in the same units.
        spacing : str
            Either "linear" for arithmetic midpoints or "log" for geometric
            midpoints.
        interval_count : int
            Number of intervals between start and end.

        Returns
        -------
        TransportTimeGrid
            Boundaries and representative times in the input time units.

        Raises
        ------
        ValueError
            If the spacing is invalid or NumPy cannot construct the grid.
        """
        if spacing == "log":
            boundaries = np.geomspace(start, end, interval_count + 1)
            effective_times = np.sqrt(boundaries[:-1] * boundaries[1:])
        elif spacing == "linear":
            boundaries = np.linspace(start, end, interval_count + 1)
            effective_times = 0.5 * (boundaries[:-1] + boundaries[1:])
        else:
            raise ValueError("Spacing must be linear or log")
        return cls(boundaries, effective_times)

    @property
    def widths(self) -> NDArray[np.float64]:
        """Calculate the durations of the physical intervals."""
        return np.diff(self.boundaries)

    def time_step(self, idx: int) -> TransportTimeStep:
        """Return the time step at the given index.

        Parameters
        ----------
        idx : int
            Zero-based physical time step index.

        Returns
        -------
        TransportTimeStep
            Bounds, effective time and duration in the grid's time units.
        """
        start = self.boundaries[idx]
        end = self.boundaries[idx + 1]
        return TransportTimeStep(
            idx,
            start,
            end,
            self.effective_times[idx],
            end - start,
            idx + 1 == len(self.effective_times),
        )
