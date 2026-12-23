import numpy.testing as npt

from tardis.energy_input.transport.gamma_ray_grid import (
    move_packet,
)
from tardis.energy_input.transport.GXPacket import GXPacket


def test_move_packet(basic_gamma_ray: GXPacket) -> None:
    """Verify straight-line motion over a specified path length.

    Claim: The packet advances along its direction by the requested distance.
    Regime: A single high-energy packet moving 1e15 cm.
    Verification: Compare with the initial position plus the path-length
    vector from the straight-line trajectory.
    """
    packet = basic_gamma_ray
    distance = 1.0e15

    new = packet.location + distance * packet.direction

    actual = move_packet(packet, distance)

    npt.assert_almost_equal(actual.location, new)
