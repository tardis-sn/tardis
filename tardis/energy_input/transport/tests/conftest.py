from collections.abc import Callable

import numpy as np
import pytest

from tardis.energy_input.transport.GXPacket import (
    GXPacket,
    GXPacketStatus,
)
from tardis.energy_input.util import H_CGS_KEV


@pytest.fixture(scope="function")
def basic_gamma_ray(set_seed_fixture: Callable[[int], None]) -> GXPacket:
    """Create a gamma-ray packet and seed the RNG for direct draws.

    Parameters
    ----------
    set_seed_fixture : callable
        Set NumPy's random seed in the current execution mode.

    Returns
    -------
    GXPacket
        Packet with no draws consumed.
    """
    seed = 1963
    set_seed_fixture(seed)
    return GXPacket(
        location=np.array([1.36375693e13, 4.10589818e14, 9.11718168e14]),
        direction=np.array([-0.97113853, 0.23134328, -0.05805379]),
        energy_rf=1e52,
        energy_cmf=1e52,
        nu_rf=1000.0e3 / H_CGS_KEV,
        nu_cmf=1000.0e3 / H_CGS_KEV,
        status=GXPacketStatus.IN_PROCESS,
        shell=1,
        time_start=2.0,
        seed=seed,
        rng_draw_count=0,
    )
