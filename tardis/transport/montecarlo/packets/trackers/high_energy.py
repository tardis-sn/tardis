"""Compact packet diagnostics for high-energy transport."""

import numpy as np
import pandas as pd
from numba import njit
from numpy.typing import NDArray

from tardis.energy_input.transport.GXPacket import (
    GXPacket,
    GXPacketStatus,
)
from tardis.transport.montecarlo import njit_dict_no_parallel

TRACKER_COLUMNS = (
    "packet_index",
    "status",
    "nu_cmf",
    "nu_rf",
    "energy_cmf",
    "luminosity",
    "energy_rf",
    "shell_number",
)
_STATUS_COLUMN = TRACKER_COLUMNS.index("status")
_IN_PROCESS = float(GXPacketStatus.IN_PROCESS)


class HighEnergyPacketTracker:
    """Store one diagnostic row per high-energy packet."""

    def __init__(self, packet_count: int) -> None:
        """Allocate diagnostic rows in packet index order.

        Parameters
        ----------
        packet_count : int
            Number of source packets.
        """
        self.records = np.zeros((packet_count, len(TRACKER_COLUMNS)))

    def to_dataframe(self) -> pd.DataFrame:
        """Return the workflow diagnostic table with absorbed rows cleared.

        Returns
        -------
        pandas.DataFrame
            One labeled row per source packet.
        """
        records = self.records.copy()
        records[
            records[:, _STATUS_COLUMN] == GXPacketStatus.PHOTOABSORPTION
        ] = 0.0
        return pd.DataFrame(records, columns=TRACKER_COLUMNS)


@njit(**njit_dict_no_parallel)
def track_high_energy_packet(
    record: NDArray[np.float64],
    packet: GXPacket,
    packet_idx: int,
    luminosity: float,
) -> None:
    """Record the packet's latest diagnostic values in its existing row.

    Parameters
    ----------
    record : numpy.ndarray
        Writable diagnostic row in `TRACKER_COLUMNS` order.
    packet : GXPacket
        Packet after the current transport event.
    packet_idx : int
        Index of the packet in the source collection.
    luminosity : float
        Escape luminosity in erg/s, or zero for a packet still inside.

    Notes
    -----
    If a packet is absorbed after a recorded flight segment, keep the last
    in-flight values. Packets absorbed before recording a flight are marked
    as absorbed and cleared when the workflow builds its output table.
    """
    if (
        packet.status == GXPacketStatus.PHOTOABSORPTION
        and record[_STATUS_COLUMN] == _IN_PROCESS
    ):
        return
    record[0] = packet_idx
    record[_STATUS_COLUMN] = packet.status
    record[2] = packet.nu_cmf
    record[3] = packet.nu_rf
    record[4] = packet.energy_cmf
    record[5] = luminosity
    record[6] = packet.energy_rf
    record[7] = packet.shell
