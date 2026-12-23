from enum import IntEnum

import numpy as np
from numba import float64, int64
from numba.experimental import jitclass
from numpy.typing import NDArray


class GXPacketStatus(IntEnum):
    """Status codes for high-energy packet transport."""

    BETA_DECAY = -1
    COMPTON_SCATTER = 0
    PHOTOABSORPTION = 1
    PAIR_CREATION = 2
    IN_PROCESS = 3
    END = 4
    ESCAPED = 5


gxpacket_spec = [
    ("location", float64[:]),
    ("direction", float64[:]),
    ("energy_rf", float64),
    ("energy_cmf", float64),
    ("nu_rf", float64),
    ("nu_cmf", float64),
    ("status", int64),
    ("shell", int64),
    ("time_start", float64),
    ("tau", float64),
    ("seed", int64),
    ("rng_draw_count", int64),
]


@jitclass(gxpacket_spec)
class GXPacket:
    """
    Indivisible high-energy packet
    """

    def __init__(
        self,
        location: NDArray[np.float64],
        direction: NDArray[np.float64],
        energy_rf: float,
        energy_cmf: float,
        nu_rf: float,
        nu_cmf: float,
        status: int,
        shell: int,
        time_start: float,
        seed: int,
        rng_draw_count: int,
    ) -> None:
        """Create a high-energy packet with its seed and draw count.

        Parameters
        ----------
        location, direction : numpy.ndarray
            Three-dimensional position in cm and unit direction.
        energy_rf, energy_cmf : float
            Packet energies in the rest and comoving frames in ergs.
        nu_rf, nu_cmf : float
            Rest and comoving frequencies in Hz.
        status, shell : int
            Transport status and shell index.
        time_start : float
            Current packet time in seconds.
        seed : int
            Random seed assigned by the source.
        rng_draw_count : int
            Number of uniform draws consumed in earlier intervals.
        """
        self.location = location
        self.direction = direction
        self.energy_rf = energy_rf
        self.energy_cmf = energy_cmf
        self.nu_rf = nu_rf
        self.nu_cmf = nu_cmf
        self.status = status
        self.shell = shell
        self.time_start = time_start
        self.tau = 0.0
        self.seed = seed
        self.rng_draw_count = rng_draw_count

    def random(self) -> float:
        """Count one draw from the worker RNG prepared for this packet.

        Returns
        -------
        float
            Uniform sample on [0, 1).
        """
        self.rng_draw_count += 1
        return np.random.random()

    def get_location_r(self):
        """Calculate radius of the packet

        Returns
        -------
            float: packet radius
        """
        return np.sqrt(
            self.location[0] ** 2.0
            + self.location[1] ** 2.0
            + self.location[2] ** 2.0
        )
