from typing import NamedTuple

import numpy as np
from numba import get_num_threads, get_thread_id, njit, prange
from numpy.typing import NDArray

from tardis.energy_input.transport.gamma_ray_grid import (
    distance_trace,
    move_packet,
)
from tardis.energy_input.transport.gamma_ray_interactions import (
    compton_scatter,
    get_compton_fraction_artis,
    pair_creation_packet,
    scatter_type,
)
from tardis.energy_input.transport.GXPacket import (
    GXPacket,
    GXPacketStatus,
)
from tardis.energy_input.transport.high_energy_state import (
    HEPacketUpdates,
)
from tardis.energy_input.util import (
    C_CGS,
    H_CGS_KEV,
    doppler_factor_3d,
    get_index,
    klein_nishina,
)
from tardis.model.geometry.radial1d_homologous import (
    NumbaHomologousRadial1DGeometry,
)
from tardis.opacities.high_energy.opacity_state import HighEnergyOpacityState
from tardis.opacities.opacities import (
    SIGMA_T,
    compton_opacity_calculation,
    kappa_calculation,
    pair_creation_opacity_artis,
    pair_creation_opacity_calculation,
    photoabsorption_opacity_calculation,
    photoabsorption_opacity_calculation_kasen,
)
from tardis.transport.montecarlo import njit_dict, njit_dict_no_parallel
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GXPacketCollection,
)
from tardis.transport.montecarlo.packets.packet_rng import replay_packet_rng
from tardis.transport.montecarlo.packets.trackers.high_energy import (
    track_high_energy_packet,
)
from tardis.transport.time_grid import TransportTimeStep

# gets us to within 2e-14 relative error on the angular distribution compared to 256 points
COMPTON_QUADRATURE_MU, COMPTON_QUADRATURE_WEIGHT = (
    np.polynomial.legendre.leggauss(64)
)


@njit(**njit_dict_no_parallel)
def get_compton_energy_loss_fraction(energy: float) -> float:
    """Return the Klein-Nishina-weighted mean Compton energy loss.

    Integrate the differential cross section with 64-point Gauss--Legendre
    quadrature in cosine angle.

    Parameters
    ----------
    energy : float
        Incoming photon energy in keV.

    Returns
    -------
    float
        Mean fraction of the incoming energy transferred to electrons.
    """
    theta = np.arccos(COMPTON_QUADRATURE_MU)
    retained_energy_fraction = 1.0 / (
        1.0 + kappa_calculation(energy) * (1.0 - COMPTON_QUADRATURE_MU)
    )
    angular_weight = COMPTON_QUADRATURE_WEIGHT * klein_nishina(energy, theta)
    return np.sum(angular_weight * (1.0 - retained_energy_fraction)) / np.sum(
        angular_weight
    )


@njit(**njit_dict_no_parallel)
def make_gx_packet(
    packet_collection: GXPacketCollection,
    packet_idx: int,
) -> GXPacket:
    """Rebuild a high-energy packet from its committed collection fields.

    Parameters
    ----------
    packet_collection : GXPacketCollection
        Packets at the start of the transport interval.
    packet_idx : int
        Index of the packet to reconstruct.

    Returns
    -------
    GXPacket
        Packet with its seed and draw count from the preceding interval.
    """
    return GXPacket(
        packet_collection.location[:, packet_idx],
        packet_collection.direction[:, packet_idx],
        packet_collection.energy_rf[packet_idx],
        packet_collection.energy_cmf[packet_idx],
        packet_collection.nu_rf[packet_idx],
        packet_collection.nu_cmf[packet_idx],
        packet_collection.status[packet_idx],
        packet_collection.shell[packet_idx],
        packet_collection.time_start[packet_idx],
        packet_collection.packet_seeds[packet_idx],
        packet_collection.rng_draw_counts[packet_idx],
    )


class HighEnergyThreadEstimators(NamedTuple):
    """Thread-local spectra and energy deposition for one time step."""

    energy_out: NDArray[np.float64]
    photon_rate: NDArray[np.float64]
    deposited_energy: NDArray[np.float64]
    deposition_estimator: NDArray[np.float64]


@njit(**njit_dict)
def gamma_packet_loop(
    packet_collection: GXPacketCollection,
    packet_idxs: NDArray[np.int64],
    interval: TransportTimeStep,
    geometry: NumbaHomologousRadial1DGeometry,
    opacity: HighEnergyOpacityState,
    energy_bins: NDArray[np.float64],
    estimators: HighEnergyEstimators,
    packets_info_array: NDArray[np.float64],
    packet_updates: HEPacketUpdates,
) -> None:
    """Propagate active high-energy packets to the next physical boundary.

    Parameters
    ----------
    packet_collection : GXPacketCollection
        Packet arrays at the start of the time step.
    packet_idxs : numpy.ndarray
        Stable indices of the active packets.
    interval : TransportTimeStep
        Time boundaries and effective time in seconds.
    geometry : NumbaHomologousRadial1DGeometry
        Active shell velocities in cm/s. Radii are evaluated at transport times.
    opacity : HighEnergyOpacityState
        Shell coefficients and interaction prescriptions for this interval.
    energy_bins : numpy.ndarray
        Escaping spectrum energy grid in keV.
    estimators : HighEnergyEstimators
        Staged spectra and deposition for this time step.
    packets_info_array : numpy.ndarray
        Writable tracker rows in active packet order.
    packet_updates : HEPacketUpdates
        Writable arrays indexed in active packet order.
    """
    n_threads = get_num_threads()
    energy_out_thread = np.zeros((n_threads, estimators.energy_out.size))
    energy_out_cosi_thread = np.zeros(
        (n_threads, estimators.energy_out_cosi.size)
    )
    energy_deposited_gamma_thread = np.zeros(
        (n_threads, estimators.energy_deposited_gamma.size)
    )
    energy_deposition_estimator_thread = np.zeros(
        (n_threads, estimators.energy_deposition_estimator.size)
    )
    # Bind the staged arrays  as variables before prange so Numba writes into caller storage.
    locations = packet_updates.location
    directions = packet_updates.direction
    energies_rf = packet_updates.energy_rf
    energies_cmf = packet_updates.energy_cmf
    frequencies_rf = packet_updates.nu_rf
    frequencies_cmf = packet_updates.nu_cmf
    statuses = packet_updates.status
    shells = packet_updates.shell
    packet_times = packet_updates.time_start
    rng_draw_counts = packet_updates.rng_draw_counts

    for active_idx in prange(len(packet_idxs)):
        packet_idx = packet_idxs[active_idx]
        thread_id = get_thread_id()
        packet = make_gx_packet(packet_collection, packet_idx)
        replay_packet_rng(packet.seed, packet.rng_draw_count)
        thread_estimators = HighEnergyThreadEstimators(
            energy_out_thread[thread_id],
            energy_out_cosi_thread[thread_id],
            energy_deposited_gamma_thread[thread_id],
            energy_deposition_estimator_thread[thread_id],
        )
        packet = single_high_energy_packet_loop(
            packet,
            packet_idx,
            interval,
            geometry,
            opacity,
            energy_bins,
            packets_info_array[active_idx],
            thread_estimators,
        )
        locations[:, active_idx] = packet.location
        directions[:, active_idx] = packet.direction
        energies_rf[active_idx] = packet.energy_rf
        energies_cmf[active_idx] = packet.energy_cmf
        frequencies_rf[active_idx] = packet.nu_rf
        frequencies_cmf[active_idx] = packet.nu_cmf
        statuses[active_idx] = packet.status
        shells[active_idx] = packet.shell
        packet_times[active_idx] = packet.time_start
        rng_draw_counts[active_idx] = packet.rng_draw_count

    for thread_id in range(n_threads):
        estimators.energy_out[:] += energy_out_thread[thread_id]
        estimators.energy_out_cosi[:] += energy_out_cosi_thread[thread_id]
        estimators.energy_deposited_gamma[:] += energy_deposited_gamma_thread[
            thread_id
        ]
        estimators.total_energy[:] += energy_deposited_gamma_thread[thread_id]
        estimators.energy_deposition_estimator[:] += (
            energy_deposition_estimator_thread[thread_id]
        )


@njit(**njit_dict_no_parallel)
def single_high_energy_packet_loop(
    packet: GXPacket,
    packet_idx: int,
    interval: TransportTimeStep,
    geometry: NumbaHomologousRadial1DGeometry,
    opacity: HighEnergyOpacityState,
    energy_bins: NDArray[np.float64],
    diagnostics: NDArray[np.float64],
    estimators: HighEnergyThreadEstimators,
) -> GXPacket:
    """Propagate one packet through a time step using its prepared RNG.

    Parameters
    ----------
    packet : GXPacket
        Active packet at the start of its flight.
    packet_idx : int
        Index of the packet in the original collection.
    interval : TransportTimeStep
        Time boundaries and effective time in seconds.
    geometry : NumbaHomologousRadial1DGeometry
        Active shell velocities in cm/s.
    opacity : HighEnergyOpacityState
        Shell coefficients and interaction prescriptions for the time step.
    energy_bins : numpy.ndarray
        Escaping spectrum energy edges in keV.
    diagnostics : numpy.ndarray
        Writable row of diagnostic values for this packet.
    estimators : HighEnergyThreadEstimators
        Writable spectra and deposition for the current thread.

    Returns
    -------
    GXPacket
        Packet after termination or reaching the time boundary.
    """
    paused = False
    luminosity = 0.0
    photoabsorption_opacity = 0.0
    pair_creation_opacity = 0.0
    doppler_factor = 0.0

    while packet.status == GXPacketStatus.IN_PROCESS and not paused:
        # Calculate packet comoving energy for opacities
        comoving_energy = H_CGS_KEV * packet.nu_cmf

        if opacity.grey_opacity < 0:
            kappa = kappa_calculation(comoving_energy)

            # artis threshold for Thomson scattering
            if kappa < 1e-2:
                compton_opacity = (
                    SIGMA_T * opacity.electron_number_density[packet.shell]
                )
            else:
                compton_opacity = compton_opacity_calculation(
                    comoving_energy,
                    opacity.electron_number_density[packet.shell],
                )

            if opacity.photoabsorption_opacity_type == "kasen":
                photoabsorption_opacity = (
                    photoabsorption_opacity_calculation_kasen(
                        comoving_energy,
                        opacity.kasen_photoabsorption_density[packet.shell],
                    )
                )
            elif opacity.photoabsorption_opacity_type == "tardis":
                photoabsorption_opacity = photoabsorption_opacity_calculation(
                    comoving_energy,
                    opacity.mass_density[packet.shell],
                    opacity.iron_group_fraction[packet.shell],
                )

            if opacity.pair_creation_opacity_type == "artis":
                pair_creation_opacity = pair_creation_opacity_artis(
                    comoving_energy,
                    opacity.mass_density[packet.shell],
                    opacity.iron_group_fraction[packet.shell],
                )
            elif opacity.pair_creation_opacity_type == "tardis":
                pair_creation_opacity = pair_creation_opacity_calculation(
                    comoving_energy,
                    opacity.mass_density[packet.shell],
                    opacity.iron_group_fraction[packet.shell],
                )
        else:
            compton_opacity = 0.0
            pair_creation_opacity = 0.0
            photoabsorption_opacity = (
                opacity.grey_opacity * opacity.mass_density[packet.shell]
            )

        total_opacity = (
            compton_opacity + photoabsorption_opacity + pair_creation_opacity
        )

        # convert opacities to rest frame
        doppler_factor = doppler_factor_3d(
            packet.direction,
            packet.location,
            interval.start,
        )

        total_opacity_rest_frame = total_opacity * doppler_factor

        packet.tau = -np.log(packet.random())

        (
            distance_interaction,
            distance_boundary,
            distance_time,
            shell_change,
        ) = distance_trace(
            packet,
            geometry.v_inner,
            geometry.v_outer,
            total_opacity_rest_frame,
            interval.effective_time,
            interval.end,
        )

        distance = min(distance_interaction, distance_boundary, distance_time)

        # Kasen et al. (2006), equation A10. Pair creation is omitted as
        # in the original estimator; it can be generalized separately.
        deposition_opacity = (
            compton_opacity * get_compton_energy_loss_fraction(comoving_energy)
            + photoabsorption_opacity
        )

        # in ergs
        estimators.deposition_estimator[packet.shell] += (
            packet.energy_cmf * deposition_opacity * doppler_factor * distance
        )

        packet.time_start += distance / C_CGS

        packet = move_packet(packet, distance)

        if distance == distance_time:
            packet.time_start = interval.end
            paused = True
            if interval.is_last:
                packet.status = GXPacketStatus.END
            else:
                packet.shell = get_index(
                    packet.get_location_r(),
                    geometry.v_inner * interval.end,
                )

        elif distance == distance_interaction:
            packet.status = scatter_type(
                compton_opacity,
                photoabsorption_opacity,
                total_opacity,
                packet.random(),
            )

            packet, ejecta_energy_gained = process_packet_path(packet)

            # Ejecta gains energy from the packets (gamma-rays)
            estimators.deposited_energy[packet.shell] += ejecta_energy_gained

            if packet.status != GXPacketStatus.PHOTOABSORPTION:
                packet.status = GXPacketStatus.IN_PROCESS

        else:
            packet.shell += shell_change

            if packet.shell > len(opacity.mass_density) - 1:
                rest_energy = packet.nu_rf * H_CGS_KEV
                energy_bin_idx = get_index(rest_energy, energy_bins)
                bin_width = (
                    energy_bins[energy_bin_idx + 1]
                    - energy_bins[energy_bin_idx]
                )
                freq_bin_width = bin_width / H_CGS_KEV

                # Spectral luminosity density in erg/s/Hz.
                estimators.energy_out[energy_bin_idx] += (
                    packet.energy_rf / interval.duration / freq_bin_width
                )
                # Photon rate per keV.
                estimators.photon_rate[energy_bin_idx] += (
                    1 / interval.duration / bin_width
                )

                luminosity = packet.energy_rf / interval.duration
                packet.status = GXPacketStatus.ESCAPED
            elif packet.shell < 0:
                packet.status = GXPacketStatus.END

        track_high_energy_packet(diagnostics, packet, packet_idx, luminosity)
    return packet


@njit(**njit_dict_no_parallel)
def process_packet_path(packet: GXPacket) -> tuple[GXPacket, float]:
    """Move a packet through interactions.

    Parameters
    ----------
    packet : GXPacket
        Packet to process.

    Returns
    -------
    packet : GXPacket
        Packet after processing.
    ejecta_energy_gained : float
        Energy injected into the ejecta.
    """
    ejecta_energy_gained = 0.0

    if packet.status == GXPacketStatus.COMPTON_SCATTER:
        comoving_freq_energy = packet.nu_cmf * H_CGS_KEV

        compton_angle, compton_fraction = get_compton_fraction_artis(
            comoving_freq_energy, packet.random()
        )

        # Packet is no longer a gamma-ray, destroy it
        if packet.random() < 1 / compton_fraction:
            packet.nu_cmf = packet.nu_cmf / compton_fraction

            packet.direction = compton_scatter(packet, compton_angle)

            # Calculate rest frame frequency after scaling by the fraction that remains
            doppler_factor = doppler_factor_3d(
                packet.direction,
                packet.location,
                packet.time_start,
            )

            packet.nu_rf = packet.nu_cmf / doppler_factor
            packet.energy_rf = packet.energy_cmf / doppler_factor

            ejecta_energy_gained = 0.0
        else:
            packet.status = GXPacketStatus.PHOTOABSORPTION

    if packet.status == GXPacketStatus.PAIR_CREATION:
        packet = pair_creation_packet(packet)
        ejecta_energy_gained = 0.0

    if packet.status == GXPacketStatus.PHOTOABSORPTION:
        # Ejecta gains comoving energy
        ejecta_energy_gained = packet.energy_cmf

    return packet, ejecta_energy_gained
