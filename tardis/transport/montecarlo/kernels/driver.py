"""Compiled real-packet transport driver and its packet helpers."""

import numpy as np
from numba import njit, objmode, prange
from numba.core.registry import CPUDispatcher
from numba.np.ufunc.parallel import get_num_threads, get_thread_id
from numba.typed import List as TypedList

from tardis.model.geometry.radial1d_homologous import (
    NumbaHomologousRadial1DGeometry,
)
from tardis.opacities.opacities import (
    chi_continuum_calculator,
    chi_electron_calculator,
)
from tardis.opacities.opacity_state_numba import OpacityStateNumba
from tardis.transport.frame_transformations import get_doppler_factor
from tardis.transport.montecarlo import njit_dict, njit_dict_no_parallel
from tardis.transport.montecarlo.estimators.estimators_bulk import (
    EstimatorsBulk,
    create_estimators_bulk_list,
    init_estimators_bulk,
)
from tardis.transport.montecarlo.estimators.estimators_continuum import (
    EstimatorsContinuum,
    create_estimators_continuum_list,
    init_estimators_continuum,
)
from tardis.transport.montecarlo.estimators.estimators_line import (
    EstimatorsLine,
    create_estimators_line_list,
    init_estimators_line,
)
from tardis.transport.montecarlo.estimators.radfield_estimator_calcs import (
    update_estimators_bound_free,
)
from tardis.transport.montecarlo.kernels.configuration_enums import (
    LineInteractionType,
    RelativityType,
)
from tardis.transport.montecarlo.kernels.kinematics import (
    initialize_homologous_packet_frame,
    trace_homologous_packet,
)
from tardis.transport.montecarlo.kernels.numba_transport_physics import (
    NumbaTransportPhysics,
)
from tardis.transport.montecarlo.kernels.processes import (
    continuum_event,
    line_scatter_event,
    thomson_scatter,
)
from tardis.transport.montecarlo.packets.movement import (
    move_packet_across_shell_boundary,
    move_r_packet,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    PacketCollection,
)
from tardis.transport.montecarlo.packets.radiative_packet import (
    InteractionType,
    PacketStatus,
    RPacket,
)
from tardis.transport.montecarlo.packets.trackers.tracker_full import (
    TrackerFull,
)
from tardis.transport.montecarlo.packets.trackers.tracker_last_interaction import (
    TrackerLastInteraction,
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


@njit
def propagate_packet(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    numba_physics: NumbaTransportPhysics,
    estimators_bulk: EstimatorsBulk,
    estimators_line: EstimatorsLine,
    estimators_continuum: EstimatorsContinuum,
    rpacket_tracker: TrackerFull | TrackerLastInteraction,
    trace_kinematic_packet: CPUDispatcher,
) -> None:
    """
    Transport one packet through its events until it escapes or is absorbed.

    The caller has already transformed the packet to the lab frame and set
    its line cursor. Each step computes the comoving continuous opacity,
    traces the packet to its next event with the kinematic trace, moves it
    and applies the event's process.

    Parameters
    ----------
    r_packet : RPacket
        Packet to transport, updated in place.
    geometry : NumbaHomologousRadial1DGeometry
        Shell geometry that gives the local velocity.
    time_explosion : float
        Time since explosion in seconds.
    opacity_state : OpacityStateNumba
        Line, macro-atom and nested continuum opacity data.
    numba_physics : NumbaTransportPhysics
        Relativity, line-interaction, electron-scattering and continuum
        selections.
    estimators_bulk : EstimatorsBulk
        Cell-level radiation-field estimators.
    estimators_line : EstimatorsLine
        Line radiation-field estimators.
    estimators_continuum : EstimatorsContinuum
        Continuum estimators; updated only when continuum processes are
        enabled.
    rpacket_tracker : TrackerFull or TrackerLastInteraction
        Tracker that records the packet's events.
    trace_kinematic_packet : numba.core.registry.CPUDispatcher
        Compiled trace for the selected kinematics.
    """
    enable_full_relativity = numba_physics.relativity == RelativityType.FULL
    line_interaction_type = numba_physics.line_interaction
    disable_line_scattering = line_interaction_type == LineInteractionType.NONE
    continuum_processes_enabled = numba_physics.continuum_processes_enabled
    continuum_state = opacity_state.continuum

    rpacket_tracker.track_boundary_event(
        r_packet, from_shell_id=-1, to_shell_id=0
    )

    while r_packet.status == PacketStatus.IN_PROCESS:
        velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
        doppler_factor = get_doppler_factor(
            velocity,
            r_packet.mu,
            enable_full_relativity,
        )
        comov_nu = r_packet.nu * doppler_factor

        if numba_physics.electron_scattering_enabled:
            chi_e = chi_electron_calculator(
                opacity_state, comov_nu, r_packet.current_shell_id
            )
        else:
            chi_e = 0.0

        if continuum_processes_enabled:
            (
                chi_bf_tot,
                chi_bf_contributions,
                current_continua,
                x_sect_bfs,
                chi_ff,
            ) = chi_continuum_calculator(
                continuum_state,
                opacity_state,
                comov_nu,
                r_packet.current_shell_id,
            )
            chi_continuum = chi_e + chi_bf_tot + chi_ff
            escat_prob = chi_e / chi_continuum
        else:
            chi_bf_tot = 0.0
            chi_ff = 0.0
            chi_bf_contributions = np.zeros(0, dtype=np.float64)
            current_continua = np.zeros(0, dtype=np.int64)
            x_sect_bfs = np.zeros(0, dtype=np.float64)
            chi_continuum = chi_e
            escat_prob = 1.0

        if enable_full_relativity:
            chi_continuum *= doppler_factor

        distance, interaction_type, delta_shell = trace_kinematic_packet(
            r_packet,
            geometry,
            time_explosion,
            opacity_state,
            estimators_line,
            chi_continuum,
            escat_prob,
            continuum_processes_enabled,
            enable_full_relativity,
            disable_line_scattering,
        )

        if continuum_processes_enabled:
            update_estimators_bound_free(
                comov_nu,
                r_packet.energy * doppler_factor,
                r_packet.current_shell_id,
                distance * doppler_factor,
                estimators_continuum,
                opacity_state.t_electrons[r_packet.current_shell_id],
                x_sect_bfs,
                current_continua,
                continuum_state.bf_threshold_list_nu,
                chi_ff * doppler_factor,
            )

        if interaction_type == InteractionType.BOUNDARY:
            move_r_packet(
                r_packet,
                distance,
                geometry,
                estimators_bulk,
                enable_full_relativity,
            )
            rpacket_tracker.track_boundary_event(
                r_packet,
                r_packet.current_shell_id,
                r_packet.current_shell_id + delta_shell,
            )
            move_packet_across_shell_boundary(
                r_packet,
                delta_shell,
                len(geometry.r_inner),
            )

        elif interaction_type == InteractionType.LINE:
            move_r_packet(
                r_packet,
                distance,
                geometry,
                estimators_bulk,
                enable_full_relativity,
            )
            rpacket_tracker.track_line_interaction_before(r_packet)
            line_scatter_event(
                r_packet,
                geometry,
                time_explosion,
                line_interaction_type,
                opacity_state,
                continuum_processes_enabled,
                enable_full_relativity,
            )
            rpacket_tracker.track_line_interaction_after(r_packet)

        elif interaction_type == InteractionType.ESCATTERING:
            move_r_packet(
                r_packet,
                distance,
                geometry,
                estimators_bulk,
                enable_full_relativity,
            )
            rpacket_tracker.track_escattering_interaction_before(r_packet)
            thomson_scatter(
                r_packet,
                geometry,
                time_explosion,
                enable_full_relativity,
            )
            rpacket_tracker.track_escattering_interaction_after(r_packet)

        elif interaction_type == InteractionType.CONTINUUM_PROCESS:
            move_r_packet(
                r_packet,
                distance,
                geometry,
                estimators_bulk,
                enable_full_relativity,
            )
            rpacket_tracker.track_continuum_interaction_before(r_packet)
            continuum_event(
                r_packet,
                geometry,
                time_explosion,
                opacity_state,
                chi_bf_tot,
                chi_ff,
                chi_bf_contributions,
                current_continua,
                enable_full_relativity,
            )
            rpacket_tracker.track_continuum_interaction_after(r_packet)

        else:
            rpacket_tracker.track_boundary_event(
                r_packet, from_shell_id=-1, to_shell_id=0
            )

    # Record the packet's exit from the simulation domain. The packet
    # plotting tools read this final boundary event.
    rpacket_tracker.track_boundary_event(
        r_packet,
        from_shell_id=r_packet.current_shell_id,
        to_shell_id=r_packet.current_shell_id + 1,
    )


@njit
def propagate_homologous_packet(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry,
    opacity_state: OpacityStateNumba,
    numba_physics: NumbaTransportPhysics,
    estimators_bulk: EstimatorsBulk,
    estimators_line: EstimatorsLine,
    estimators_continuum: EstimatorsContinuum,
    rpacket_tracker: TrackerFull | TrackerLastInteraction,
) -> None:
    """
    Transport one packet through homologous ejecta.

    Transforms the newly emitted packet to the lab frame, sets its line
    cursor and runs the shared event loop with the homologous trace.

    Parameters
    ----------
    r_packet : RPacket
        Packet to transport, updated in place.
    geometry : NumbaHomologousRadial1DGeometry
        Homologous shell geometry; supplies the time since explosion.
    opacity_state : OpacityStateNumba
        Line, macro-atom and nested continuum opacity data.
    numba_physics : NumbaTransportPhysics
        Compiled physics selections.
    estimators_bulk : EstimatorsBulk
        Cell-level radiation-field estimators.
    estimators_line : EstimatorsLine
        Line radiation-field estimators.
    estimators_continuum : EstimatorsContinuum
        Continuum estimators.
    rpacket_tracker : TrackerFull or TrackerLastInteraction
        Tracker that records the packet's events.
    """
    enable_full_relativity = numba_physics.relativity == RelativityType.FULL
    time_explosion = geometry.time_explosion
    initialize_homologous_packet_frame(
        r_packet, time_explosion, enable_full_relativity
    )
    r_packet.initialize_line_id(
        opacity_state, time_explosion, enable_full_relativity
    )
    propagate_packet(
        r_packet,
        geometry,
        time_explosion,
        opacity_state,
        numba_physics,
        estimators_bulk,
        estimators_line,
        estimators_continuum,
        rpacket_tracker,
        trace_homologous_packet,
    )


@njit(**njit_dict)
def transport_real_packets(
    packet_collection: PacketCollection,
    geometry: NumbaHomologousRadial1DGeometry,
    opacity_state: OpacityStateNumba,
    numba_physics: NumbaTransportPhysics,
    trackers: TypedList[TrackerFull] | TypedList[TrackerLastInteraction],
    show_progress_bars: bool,
    packet_propagator: CPUDispatcher,
) -> tuple[EstimatorsBulk, EstimatorsLine, EstimatorsContinuum]:
    """
    Transport all real packets in parallel and reduce their estimators.

    Parameters
    ----------
    packet_collection : PacketCollection
        Packet input arrays; the output frequencies and signed energies are
        written in place.
    geometry : NumbaHomologousRadial1DGeometry
        Shell geometry.
    opacity_state : OpacityStateNumba
        Line, macro-atom and nested continuum opacity data.
    numba_physics : NumbaTransportPhysics
        Compiled physics selections.
    trackers : numba.typed.List
        One tracker per packet.
    show_progress_bars : bool
        Whether to update the packet progress bar.
    packet_propagator : numba.core.registry.CPUDispatcher
        Compiled propagator for the selected kinematics.

    Returns
    -------
    tuple[EstimatorsBulk, EstimatorsLine, EstimatorsContinuum]
        Bulk, line and continuum estimators summed over threads. The
        continuum estimators have zero bound-free rows when the continuum is
        empty.
    """
    no_of_packets = len(packet_collection.initial_nus)

    main_thread_id = get_thread_id()
    n_threads = get_num_threads()

    n_lines_by_n_cells_tuple = opacity_state.tau_sobolev.shape
    n_cells = len(geometry.r_inner)
    n_levels_bf_species_by_n_cells_tuple = (
        len(opacity_state.continuum.bf_threshold_list_nu),
        n_cells,
    )
    estimators_bulk = init_estimators_bulk(n_cells)
    estimators_line = init_estimators_line(n_lines_by_n_cells_tuple)
    estimators_continuum = init_estimators_continuum(
        n_levels_bf_species_by_n_cells_tuple, n_cells
    )

    estimators_bulk_list_thread = create_estimators_bulk_list(
        n_cells, n_threads
    )
    estimators_line_list_thread = create_estimators_line_list(
        n_lines_by_n_cells_tuple, n_threads
    )
    estimators_continuum_list_thread = create_estimators_continuum_list(
        n_levels_bf_species_by_n_cells_tuple, n_cells, n_threads
    )

    for i in prange(no_of_packets):
        packet_index = np.int64(i)
        thread_id = get_thread_id()
        update_packet_progress(
            show_progress_bars,
            thread_id,
            main_thread_id,
            n_threads,
            no_of_packets,
        )

        r_packet = make_r_packet(packet_collection, packet_index)
        estimators_bulk_thread = estimators_bulk_list_thread[thread_id]
        estimators_line_thread = estimators_line_list_thread[thread_id]
        estimators_continuum_thread = estimators_continuum_list_thread[
            thread_id
        ]
        tracker = trackers[packet_index]

        packet_propagator(
            r_packet,
            geometry,
            opacity_state,
            numba_physics,
            estimators_bulk_thread,
            estimators_line_thread,
            estimators_continuum_thread,
            tracker,
        )
        set_packet_collection_output(packet_collection, r_packet, i)

        tracker.finalize()

    for estimator_thread in estimators_bulk_list_thread:
        estimators_bulk.increment(estimator_thread)

    for estimator_thread in estimators_line_list_thread:
        estimators_line.increment(estimator_thread)

    for estimator_thread in estimators_continuum_list_thread:
        estimators_continuum.increment(estimator_thread)

    return estimators_bulk, estimators_line, estimators_continuum
