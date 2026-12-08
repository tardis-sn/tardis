"""Save and load high-energy packet collections at solved boundaries."""

from pathlib import Path

import numpy as np

from tardis.transport.montecarlo.packets.packet_collections import (
    GX_PACKET_FIELDS,
    GXPacketCollection,
)
from tardis.transport.time_dependence import TransportBoundary


def save_high_energy_packets(
    path: Path, boundary: TransportBoundary[GXPacketCollection]
) -> None:
    """Save packet state and boundary to disk.

    Parameters
    ----------
    path : pathlib.Path
        Destination of the packet checkpoint.
    boundary : TransportBoundary
        Committed packet collection, including seeds and RNG draw counts.
    """
    entries = {"boundary_idx": boundary.idx}
    entries.update(
        (field, getattr(boundary.state, field)) for field in GX_PACKET_FIELDS
    )
    with path.open("wb") as checkpoint:
        np.savez(checkpoint, **entries)


def load_high_energy_packets(
    path: Path,
) -> TransportBoundary[GXPacketCollection]:
    """Restore the packet collection and its boundary index.

    Parameters
    ----------
    path : pathlib.Path
        File produced by `save_high_energy_packets`.

    Returns
    -------
    TransportBoundary
        Saved packet state. The caller supplies the physical time grid and
        transport coefficients, and starts new output tallies.
    """
    with np.load(path, allow_pickle=False) as archive:
        packets = GXPacketCollection(
            *(archive[field] for field in GX_PACKET_FIELDS)
        )
        return TransportBoundary(archive["boundary_idx"].item(), packets)
