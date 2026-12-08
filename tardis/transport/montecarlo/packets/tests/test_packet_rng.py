import numpy as np
import pytest
from numba import njit
from numpy.typing import NDArray

from tardis.transport.montecarlo.packets.packet_rng import replay_packet_rng


@njit
def draw_after_replay(
    seed: int, draw_count: int, sample_size: int
) -> NDArray[np.float64]:
    """Sample the worker's stream inside compiled code after replay.

    Parameters
    ----------
    seed : int
        Seed assigned to the packet.
    draw_count : int
        Number of previously consumed uniform draws.
    sample_size : int
        Number of new draws to collect.

    Returns
    -------
    numpy.ndarray
        Uniform draws immediately after replay.
    """
    replay_packet_rng(seed, draw_count)
    return np.random.random(sample_size)


@pytest.mark.parametrize("seed", [0, 1963, 2**32 - 1])
@pytest.mark.parametrize("draw_count", [311, 625])
def test_packet_rng_preserves_numpy_sequence_after_replay(
    seed: int, draw_count: int
) -> None:
    """Verify the seeded sequence before and after a packet census.

    Claim: The seed and draw count restore the legacy random draws even
    after another packet has used the worker's RNG.
    Regime: Three unsigned 32-bit seeds, with replay just before the first
    MT19937 key regeneration after initialization or past that regeneration.
    Verification: Compare with NumPy RandomState, which maintains its own
    stream. Exact equality detects reseeding errors and one-draw offsets.
    """
    expected = np.random.RandomState(seed)
    np.testing.assert_array_equal(
        draw_after_replay(seed, 0, draw_count),
        expected.random_sample(draw_count),
    )
    draw_after_replay(1, 0, 1)
    np.testing.assert_array_equal(
        draw_after_replay(seed, draw_count, 625),
        expected.random_sample(625),
    )
