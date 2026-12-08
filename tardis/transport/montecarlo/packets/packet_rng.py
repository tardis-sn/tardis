"""Resume seeded NumPy streams for time-dependent packet transport."""

import numpy as np
from numba import njit

from tardis.transport.montecarlo import njit_dict_no_parallel


@njit(**njit_dict_no_parallel)
def replay_packet_rng(seed: int, draw_count: int) -> None:
    """Restore the packet's random sequence on the current worker.

    Parameters
    ----------
    seed : int
        Packet seed in the unsigned 32-bit range.
    draw_count : int
        Number of uniform draws already consumed by the packet.
    """
    np.random.seed(seed)
    for _ in range(draw_count):
        np.random.random()
