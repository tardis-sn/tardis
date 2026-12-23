import numpy as np
from numba import njit, prange
from numba.np.ufunc.parallel import get_num_threads, get_thread_id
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
from tardis.energy_input.util import (
    C_CGS,
    H_CGS_KEV,
    doppler_factor_3d,
    get_index,
    klein_nishina,
)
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
from tardis.transport.montecarlo.modes.montecarlo_transport import (
    update_packet_progress,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GXPacketCollection,
)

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
    packet_collection: GXPacketCollection, packet_idx: int
) -> GXPacket:
    """Build a transient gamma-ray packet from a packet collection."""
    np.random.seed(packet_collection.packet_seeds[packet_idx])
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
        packet_collection.time_index[packet_idx],
    )


@njit(**njit_dict)
def gamma_packet_loop(
    packet_collection: GXPacketCollection,
    grey_opacity: float,
    photoabsorption_opacity_type: str,
    pair_creation_opacity_type: str,
    electron_number_density_time: NDArray[np.float64],
    kasen_photoabsorption_density_time: NDArray[np.float64],
    mass_density_time: NDArray[np.float64],
    iron_group_fraction_per_shell: NDArray[np.float64],
    inner_velocities: NDArray[np.float64],
    outer_velocities: NDArray[np.float64],
    dt_array: NDArray[np.float64],
    times: NDArray[np.float64],
    effective_time_array: NDArray[np.float64],
    energy_bins: NDArray[np.float64],
    energy_out: NDArray[np.float64],
    energy_out_cosi: NDArray[np.float64],
    total_energy: NDArray[np.float64],
    energy_deposited_gamma: NDArray[np.float64],
    energy_deposition_estimator: NDArray[np.float64],
    packets_info_array: NDArray[np.float64],
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
]:
    r"""Propagate gamma-ray packets through the simulation.

    Parameters
    ----------
    packet_collection : GXPacketCollection
        Initial packet arrays to propagate through the ejecta.
    grey_opacity : float
        Grey opacity value in cm^2/g. Negative values trigger detailed opacity
        calculations.
    photoabsorption_opacity_type : str
        Method used to calculate photoabsorption opacity.
    pair_creation_opacity_type : str
        Method used to calculate pair creation opacity.
    electron_number_density_time : array float64
        Electron number densities indexed by shell and time.
    kasen_photoabsorption_density_time : array float64
        Composition-weighted number density, summed as ``n_i * Z_i**5`` over
        elements and indexed by shell and time.
    mass_density_time : array float64
        Mass densities indexed by shell and time.
    iron_group_fraction_per_shell : array float64
        Iron-group mass fraction for each shell.
    inner_velocities : array float64
        Inner shell velocities.
    outer_velocities : array float64
        Outer shell velocities.
    dt_array : array float64
        Simulation delta-time steps.
    times : array float64
        Simulation time-step boundaries.
    effective_time_array : array float64
        Effective simulation times for opacity and geometry calculations.
    energy_bins : array float64
        Energy bins for escaping gamma-rays.
    energy_out : array float64
        Escaped energy array updated in-place.
    energy_out_cosi : array float64
        Escaped photon count-rate array updated in-place.
    total_energy : array float64
        Total deposited energy array updated in-place.
    energy_deposited_gamma : array float64
        Gamma-ray deposited energy array updated in-place.
    energy_deposition_estimator : array float64
        Cell-integrated path-estimator energy tally updated in-place, in ergs.
    packets_info_array : array float64
        Packet diagnostic output array updated in-place.

    Returns
    -------
    energy_out : array float64
        Escaped energy array.
    energy_out_cosi : array float64
        Escaped photon count-rate array.
    packets_info_array : array float64
        Packet diagnostic output array.
    energy_deposited_gamma : array float64
        Gamma-ray deposited energy array.
    total_energy : array float64
        Total deposited energy array.
    energy_deposition_estimator : array float64
        Cell-integrated path-estimator energy tally, in ergs.

    Raises
    ------
    ValueError
        Packet time index less than zero
    """
    escaped_packets = 0
    scattered_packets = 0
    packet_count = len(packet_collection.energy_rf)
    n_threads = get_num_threads()
    energy_out_thread = np.zeros(
        (n_threads, energy_out.shape[0], energy_out.shape[1])
    )
    energy_out_cosi_thread = np.zeros(
        (n_threads, energy_out_cosi.shape[0], energy_out_cosi.shape[1])
    )
    energy_deposited_gamma_thread = np.zeros(
        (
            n_threads,
            energy_deposited_gamma.shape[0],
            energy_deposited_gamma.shape[1],
        )
    )
    total_energy_thread = np.zeros(
        (n_threads, total_energy.shape[0], total_energy.shape[1])
    )
    energy_deposition_estimator_thread = np.zeros(
        (
            n_threads,
            energy_deposition_estimator.shape[0],
            energy_deposition_estimator.shape[1],
        )
    )
    escaped_packets_thread = np.zeros(n_threads, dtype=np.int64)
    scattered_packets_thread = np.zeros(n_threads, dtype=np.int64)

    for packet_idx in range(packet_count):
        if packet_collection.time_index[packet_idx] < 0:
            print(
                packet_collection.time_start[packet_idx],
                packet_collection.time_index[packet_idx],
            )
            raise ValueError("Packet time index less than 0!")

    if grey_opacity < 0:
        if (
            photoabsorption_opacity_type != "kasen"
            and photoabsorption_opacity_type != "tardis"
        ):
            raise ValueError("Invalid photoabsorption opacity type!")
        if (
            pair_creation_opacity_type != "artis"
            and pair_creation_opacity_type != "tardis"
        ):
            raise ValueError("Invalid pair creation opacity type!")

    # Logging does not work with numba. Using print instead.
    print("Entering gamma ray loop for " + str(packet_count) + " packets")

    main_thread_id = get_thread_id()

    for packet_idx in prange(packet_count):
        thread_id = get_thread_id()
        update_packet_progress(
            True,
            thread_id,
            main_thread_id,
            n_threads,
            packet_count,
        )

        packet = make_gx_packet(packet_collection, packet_idx)
        time_idx = packet.time_idx

        scattered = False
        # Not used now. Useful for the deposition estimator.
        # initial_energy = packet.energy_cmf
        luminosity = 0.0
        photoabsorption_opacity = 0.0
        pair_creation_opacity = 0.0
        doppler_factor = 0.0

        while packet.status == GXPacketStatus.IN_PROCESS:
            # Get delta-time value for this step
            dt = dt_array[time_idx]
            # Calculate packet comoving energy for opacities
            comoving_energy = H_CGS_KEV * packet.nu_cmf

            if grey_opacity < 0:
                kappa = kappa_calculation(comoving_energy)

                # artis threshold for Thomson scattering
                if kappa < 1e-2:
                    compton_opacity = (
                        SIGMA_T
                        * electron_number_density_time[packet.shell, time_idx]
                    )
                else:
                    compton_opacity = compton_opacity_calculation(
                        comoving_energy,
                        electron_number_density_time[packet.shell, time_idx],
                    )

                if photoabsorption_opacity_type == "kasen":
                    photoabsorption_opacity = (
                        photoabsorption_opacity_calculation_kasen(
                            comoving_energy,
                            kasen_photoabsorption_density_time[
                                packet.shell, time_idx
                            ],
                        )
                    )
                elif photoabsorption_opacity_type == "tardis":
                    photoabsorption_opacity = (
                        photoabsorption_opacity_calculation(
                            comoving_energy,
                            mass_density_time[packet.shell, time_idx],
                            iron_group_fraction_per_shell[packet.shell],
                        )
                    )

                if pair_creation_opacity_type == "artis":
                    pair_creation_opacity = pair_creation_opacity_artis(
                        comoving_energy,
                        mass_density_time[packet.shell, time_idx],
                        iron_group_fraction_per_shell[packet.shell],
                    )
                elif pair_creation_opacity_type == "tardis":
                    pair_creation_opacity = pair_creation_opacity_calculation(
                        comoving_energy,
                        mass_density_time[packet.shell, time_idx],
                        iron_group_fraction_per_shell[packet.shell],
                    )
            else:
                compton_opacity = 0.0
                pair_creation_opacity = 0.0
                photoabsorption_opacity = (
                    grey_opacity * mass_density_time[packet.shell, time_idx]
                )

            total_opacity = (
                compton_opacity
                + photoabsorption_opacity
                + pair_creation_opacity
            )

            # convert opacities to rest frame
            doppler_factor = doppler_factor_3d(
                packet.direction,
                packet.location,
                times[time_idx],
            )

            total_opacity_rest_frame = total_opacity * doppler_factor

            packet.tau = -np.log(np.random.random())

            (
                distance_interaction,
                distance_boundary,
                distance_time,
                shell_change,
            ) = distance_trace(
                packet,
                inner_velocities,
                outer_velocities,
                total_opacity_rest_frame,
                effective_time_array[time_idx],
                times[time_idx + 1],
            )

            distance = min(
                distance_interaction, distance_boundary, distance_time
            )

            # Kasen et al. (2006), equation A10. Pair creation is omitted as
            # in the original estimator; it can be generalized separately.
            deposition_opacity = (
                compton_opacity
                * get_compton_energy_loss_fraction(comoving_energy)
                + photoabsorption_opacity
            )

            # in ergs
            energy_deposition_estimator_thread[
                thread_id, packet.shell, time_idx
            ] += (
                packet.energy_cmf
                * deposition_opacity
                * doppler_factor
                * distance
            )

            packet.time_start += distance / C_CGS

            packet = move_packet(packet, distance)

            if distance == distance_time:
                time_idx += 1

                if time_idx > len(effective_time_array) - 1:
                    # Packet ran out of time
                    packet.status = GXPacketStatus.END
                else:
                    packet.shell = get_index(
                        packet.get_location_r(),
                        inner_velocities * times[time_idx],
                    )

            elif distance == distance_interaction:
                packet.status = scatter_type(
                    compton_opacity,
                    photoabsorption_opacity,
                    total_opacity,
                )

                packet, ejecta_energy_gained = process_packet_path(packet)

                # Ejecta gains energy from the packets (gamma-rays)
                energy_deposited_gamma_thread[
                    thread_id, packet.shell, time_idx
                ] += ejecta_energy_gained
                # Ejecta gains energy from both gamma-rays and positrons
                total_energy_thread[thread_id, packet.shell, time_idx] += (
                    ejecta_energy_gained
                )

                if packet.status != GXPacketStatus.PHOTOABSORPTION:
                    packet.status = GXPacketStatus.IN_PROCESS
                    scattered = True

            else:
                packet.shell += shell_change

                if packet.shell > len(mass_density_time[:, 0]) - 1:
                    rest_energy = packet.nu_rf * H_CGS_KEV
                    energy_bin_idx = get_index(rest_energy, energy_bins)
                    bin_width = (
                        energy_bins[energy_bin_idx + 1]
                        - energy_bins[energy_bin_idx]
                    )
                    freq_bin_width = bin_width / H_CGS_KEV

                    # get energy out in ergs per second per keV
                    energy_out_thread[thread_id, energy_bin_idx, time_idx] += (
                        packet.energy_rf
                        / dt
                        / freq_bin_width  # Take light crossing time into account
                    )
                    # get energy out in photons per second per keV
                    energy_out_cosi_thread[
                        thread_id, energy_bin_idx, time_idx
                    ] += 1 / dt / bin_width

                    luminosity = packet.energy_rf / dt
                    packet.status = GXPacketStatus.ESCAPED
                    escaped_packets_thread[thread_id] += 1
                    if scattered:
                        scattered_packets_thread[thread_id] += 1
                elif packet.shell < 0:
                    packet.status = GXPacketStatus.END

            if not (
                packet.status == GXPacketStatus.PHOTOABSORPTION
                and packets_info_array[packet_idx, 1]
                == 3.0  # IN_PROCESS state, numba can't cast the IntEnum
            ):
                packets_info_array[packet_idx] = np.array(
                    [
                        packet_idx,
                        packet.status,
                        packet.nu_cmf,
                        packet.nu_rf,
                        packet.energy_cmf,
                        luminosity,
                        packet.energy_rf,
                        packet.shell,
                    ]
                )

    for thread_id in range(n_threads):
        escaped_packets += escaped_packets_thread[thread_id]
        scattered_packets += scattered_packets_thread[thread_id]
        energy_out += energy_out_thread[thread_id]
        energy_out_cosi += energy_out_cosi_thread[thread_id]
        energy_deposited_gamma += energy_deposited_gamma_thread[thread_id]
        total_energy += total_energy_thread[thread_id]
        energy_deposition_estimator += energy_deposition_estimator_thread[
            thread_id
        ]

    print("Number of escaped packets:", escaped_packets)
    print("Number of scattered packets:", scattered_packets)

    return (
        energy_out,
        energy_out_cosi,
        packets_info_array,
        energy_deposited_gamma,
        total_energy,
        energy_deposition_estimator,
    )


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
            comoving_freq_energy
        )

        # Packet is no longer a gamma-ray, destroy it
        if np.random.random() < 1 / compton_fraction:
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
