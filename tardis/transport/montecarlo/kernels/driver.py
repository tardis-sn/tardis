"""Compiled real-packet transport driver and its packet helpers."""

import numpy as np
from numba import njit, objmode

from tardis.transport.montecarlo import njit_dict_no_parallel
from tardis.transport.montecarlo.packets.packet_collections import (
    PacketCollection,
)
from tardis.transport.montecarlo.packets.radiative_packet import (
    PacketStatus,
    RPacket,
)
from tardis.transport.montecarlo.progress_bars import update_packets_pbar


@njit(**njit_dict_no_parallel)
def make_r_packet(
    packet_collection: PacketCollection, packet_index: int
) -> RPacket:
    """
    Build and seed a radiative packet from a packet collection.

    Parameters
    ----------
    packet_collection : PacketCollection
        Packet collection containing the initial packet arrays.
    packet_index : int
        Packet index.

    Returns
    -------
    RPacket
        Radiative packet initialized from the packet collection.
    """
    r_packet = RPacket(
        packet_collection.initial_radii[packet_index],
        packet_collection.initial_mus[packet_index],
        packet_collection.initial_nus[packet_index],
        packet_collection.initial_energies[packet_index],
        packet_collection.packet_seeds[packet_index],
        packet_index,
    )
    np.random.seed(r_packet.seed)
    return r_packet


@njit(**njit_dict_no_parallel)
def set_packet_collection_output(
    packet_collection: PacketCollection, r_packet: RPacket, packet_index: int
) -> None:
    """
    Store final packet frequency and signed energy in a packet collection.

    Parameters
    ----------
    packet_collection : PacketCollection
        Packet collection to update.
    r_packet : RPacket
        Packet after propagation.
    packet_index : int
        Packet index.
    """
    packet_collection.output_nus[packet_index] = r_packet.nu

    if r_packet.status == PacketStatus.REABSORBED:
        packet_collection.output_energies[packet_index] = -r_packet.energy
    elif r_packet.status == PacketStatus.EMITTED:
        packet_collection.output_energies[packet_index] = r_packet.energy


@njit(**njit_dict_no_parallel)
def update_packet_progress(
    show_progress_bars: bool,
    thread_id: int,
    main_thread_id: int,
    n_threads: int,
    no_of_packets: int,
) -> None:
    """
    Update the packet progress bar from the main Numba worker thread.

    Parameters
    ----------
    show_progress_bars : bool
        Whether progress bars are enabled.
    thread_id : int
        Current worker thread id.
    main_thread_id : int
        Thread id selected to perform progress updates.
    n_threads : int
        Number of Numba worker threads.
    no_of_packets : int
        Total number of packets.
    """
    if show_progress_bars:
        if thread_id == main_thread_id:
            with objmode:
                update_packets_pbar(n_threads, no_of_packets)
