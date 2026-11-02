"""Interaction processes shared by every Monte Carlo transport mode.

Each process takes the geometry and evaluates the packet's local velocity at
its current, post-move position, so one implementation serves homologous and
nonhomologous transport. ``time_explosion`` is used only by the
full-relativity angle aberration, which only homologous transport reaches.
"""

import numpy as np
import numpy.typing as npt
from numba import njit

from tardis import constants as const
from tardis.model.geometry.radial1d import NumbaRadial1DGeometry
from tardis.model.geometry.radial1d_homologous import (
    NumbaHomologousRadial1DGeometry,
)
from tardis.opacities.continuum.continuum_state_numba import (
    ContinuumOpacityStateNumba,
)
from tardis.opacities.opacity_state_numba import OpacityStateNumba
from tardis.transport.frame_transformations import (
    angle_aberration_CMF_to_LF,
    get_doppler_factor,
    get_inverse_doppler_factor,
)
from tardis.transport.montecarlo import njit_dict_no_parallel
from tardis.transport.montecarlo.kernels.configuration_enums import (
    LineInteractionType,
)
from tardis.transport.montecarlo.macro_atom import (
    MacroAtomTransitionType,
    macro_atom_interaction,
    macro_atom_interaction_iip,
)
from tardis.transport.montecarlo.packets.radiative_packet import (
    PacketStatus,
    RPacket,
)
from tardis.transport.montecarlo.utils import get_random_mu

K_B = const.k_B.cgs.value
H = const.h.cgs.value


@njit(**njit_dict_no_parallel)
def get_current_line_id(nu: float, line_list: npt.NDArray[np.float64]) -> int:
    """
    Get the line id corresponding to a frequency nu in a line list.

    Parameters
    ----------
    nu : float
        Comoving frequency [Hz].
    line_list : numpy.ndarray
        Line frequencies in descending order [Hz].

    Returns
    -------
    int
        Index of the first line with a frequency below ``nu``.
    """
    # Note: Since this reverses the array,
    # it may be faster to just write our own reverse-binary-search

    reverse_line_list = line_list[::-1]
    number_of_lines = len(line_list)
    line_id = number_of_lines - np.searchsorted(reverse_line_list, nu)
    return line_id


@njit(**njit_dict_no_parallel)
def sample_nu_free_bound(
    continuum_state: ContinuumOpacityStateNumba,
    shell: int,
    continuum_id: int,
) -> float:
    """
    Sample the comoving frequency of a free-bound emission.

    Parameters
    ----------
    continuum_state : ContinuumOpacityStateNumba
        Continuum data with the free-bound emissivities.
    shell : int
        Current shell id.
    continuum_id : int
        Continuum that emits.

    Returns
    -------
    float
        Comoving emission frequency [Hz].
    """
    start = continuum_state.photo_ion_block_references[continuum_id]
    end = continuum_state.photo_ion_block_references[continuum_id + 1]
    phot_nus_block = continuum_state.phot_nus[start:end]
    em = continuum_state.emissivities[start:end, shell]

    zrand = np.random.random()
    idx = np.searchsorted(em, zrand, side="right")

    return phot_nus_block[idx] - (em[idx] - zrand) / (em[idx] - em[idx - 1]) * (
        phot_nus_block[idx] - phot_nus_block[idx - 1]
    )


@njit(**njit_dict_no_parallel)
def bound_free_emission(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    continuum_id: int,
    enable_full_relativity: bool,
) -> None:
    """
    Bound-free emission: set the frequency from photo-ionization.

    Parameters
    ----------
    r_packet : RPacket
        Packet that emits.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the line list and the continuum.
    continuum_id : int
        Continuum that emits.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    inverse_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )

    comov_nu = sample_nu_free_bound(
        opacity_state.continuum, r_packet.current_shell_id, continuum_id
    )
    r_packet.nu = comov_nu * inverse_doppler_factor
    current_line_id = get_current_line_id(comov_nu, opacity_state.line_list_nu)
    r_packet.next_line_id = current_line_id

    if enable_full_relativity:
        r_packet.mu = angle_aberration_CMF_to_LF(
            r_packet, time_explosion, r_packet.mu
        )


@njit(**njit_dict_no_parallel)
def bf_cooling(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    enable_full_relativity: bool,
) -> None:
    """
    Bound-free cooling: choose a continuum and run its bound-free emission.

    Parameters
    ----------
    r_packet : RPacket
        Packet that emits.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the line list and the continuum.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    # Josh: I don't think we need to do this - BF cooling already picks one
    # The interaction handler already sends you to an individual level, but here we
    # ignore that and choose the level again.
    fb_cooling_prob = opacity_state.continuum.p_fb_deactivation[
        :, r_packet.current_shell_id
    ]
    p = fb_cooling_prob[0]  # First fb_cooling prob_is 0
    i = 0
    zrand = np.random.random()
    while p <= zrand:  # Can't search-sorted this because it's not cumulative
        i += 1
        p += fb_cooling_prob[i]
    continuum_idx = i
    bound_free_emission(
        r_packet,
        geometry,
        time_explosion,
        opacity_state,
        continuum_idx,
        enable_full_relativity,
    )


@njit(**njit_dict_no_parallel)
def adiabatic_cooling(r_packet: RPacket) -> None:
    """
    Adiabatic cooling: equivalent to destruction of the packet.

    Parameters
    ----------
    r_packet : RPacket
        Packet that is destroyed.
    """
    r_packet.status = PacketStatus.ADIABATIC_COOLING


@njit(**njit_dict_no_parallel)
def sample_nu_free_free(opacity_state: OpacityStateNumba, shell: int) -> float:
    """
    Sample the comoving frequency of a free-free emission.

    Parameters
    ----------
    opacity_state : OpacityStateNumba
        Opacity state with the electron temperatures.
    shell : int
        Current shell id.

    Returns
    -------
    float
        Comoving emission frequency [Hz].
    """
    temperature = opacity_state.t_electrons[shell]
    zrand = np.random.random()
    return -K_B * temperature / H * np.log(zrand)


@njit(**njit_dict_no_parallel)
def free_free_emission(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    enable_full_relativity: bool,
) -> None:
    """
    Free-free emission: set the frequency from an electron-ion interaction.

    Parameters
    ----------
    r_packet : RPacket
        Packet that emits.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the line list and electron temperatures.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    inverse_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    comov_nu = sample_nu_free_free(opacity_state, r_packet.current_shell_id)
    r_packet.nu = comov_nu * inverse_doppler_factor
    current_line_id = get_current_line_id(comov_nu, opacity_state.line_list_nu)
    r_packet.next_line_id = current_line_id

    if enable_full_relativity:
        r_packet.mu = angle_aberration_CMF_to_LF(
            r_packet, time_explosion, r_packet.mu
        )


@njit(**njit_dict_no_parallel)
def thomson_scatter(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    enable_full_relativity: bool,
) -> None:
    """
    Thomson scattering of the packet off a free electron.

    1. Get the Doppler factor at the packet position with the old angle.
    2. Convert the energy and frequency to the comoving frame.
    3. Draw a new direction.
    4. Transform the comoving energy and frequency back with the new angle.

    Parameters
    ----------
    r_packet : RPacket
        Packet that scatters.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    old_doppler_factor = get_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    comov_nu = r_packet.nu * old_doppler_factor
    comov_energy = r_packet.energy * old_doppler_factor
    r_packet.mu = get_random_mu()
    inverse_new_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )

    r_packet.nu = comov_nu * inverse_new_doppler_factor
    r_packet.energy = comov_energy * inverse_new_doppler_factor
    if enable_full_relativity:
        r_packet.mu = angle_aberration_CMF_to_LF(
            r_packet, time_explosion, r_packet.mu
        )


@njit(**njit_dict_no_parallel)
def line_emission(
    r_packet: RPacket,
    emission_line_id: int,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    enable_full_relativity: bool,
) -> None:
    """
    Set the packet frequency from the emitting line and exclude that line from
    the line search in both directions.

    Parameters
    ----------
    r_packet : RPacket
        Packet whose outgoing frequency and line cursors are updated.
    emission_line_id : int
        Line that emits.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the line list.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    inverse_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    r_packet.nu = (
        opacity_state.line_list_nu[emission_line_id] * inverse_doppler_factor
    )
    r_packet.next_line_id = emission_line_id + 1
    r_packet.prev_line_id = emission_line_id - 1

    if enable_full_relativity:
        r_packet.mu = angle_aberration_CMF_to_LF(
            r_packet, time_explosion, r_packet.mu
        )


@njit(**njit_dict_no_parallel)
def determine_bf_macro_activation_idx(
    continuum_state: ContinuumOpacityStateNumba,
    nu: float,
    chi_bf_contributions: npt.NDArray[np.float64],
    active_continua: npt.NDArray[np.int64],
) -> int:
    """
    Determine the macro atom activation level after bound-free absorption.

    Parameters
    ----------
    continuum_state : ContinuumOpacityStateNumba
        Continuum data with the thresholds and activation levels.
    nu : float
        Comoving frequency of the r-packet [Hz].
    chi_bf_contributions : numpy.ndarray
        Cumulative distribution of bound-free opacities at frequency `nu`.
    active_continua : numpy.ndarray
        Continuum ids for which absorption is possible for frequency `nu`.

    Returns
    -------
    int
        Macro atom activation idx.
    """
    # Perform a MC experiment to determine the continuum for absorption
    sampled_continuum_idx = np.searchsorted(
        chi_bf_contributions, np.random.random()
    )
    active_continuum_idx = active_continua[sampled_continuum_idx]

    # Perform a MC experiment to determine whether thermal or
    # ionization energy is created
    nu_threshold = continuum_state.photo_ion_nu_threshold_mins[
        active_continuum_idx
    ]
    fraction_ionization = nu_threshold / nu
    if (
        np.random.random() < fraction_ionization
    ):  # Create ionization energy (i-packet)
        destination_level_idx = continuum_state.photo_ion_activation_idx[
            active_continuum_idx
        ]
    else:  # Create thermal energy (k-packet)
        destination_level_idx = continuum_state.k_packet_idx
    return destination_level_idx


@njit(**njit_dict_no_parallel)
def determine_continuum_macro_activation_idx(
    continuum_state: ContinuumOpacityStateNumba,
    nu: float,
    chi_bf: float,
    chi_ff: float,
    chi_bf_contributions: npt.NDArray[np.float64],
    active_continua: npt.NDArray[np.int64],
) -> int:
    """
    Determine the macro-atom activation level after continuum absorption.

    Parameters
    ----------
    continuum_state : ContinuumOpacityStateNumba
        Continuum data with the thresholds and activation levels.
    nu : float
        Comoving frequency of the r-packet [Hz].
    chi_bf : float
        Total bound-free opacity at `nu` [cm^-1].
    chi_ff : float
        Free-free opacity at `nu` [cm^-1].
    chi_bf_contributions : numpy.ndarray
        Cumulative distribution of bound-free opacities at frequency `nu`.
    active_continua : numpy.ndarray
        Continuum ids for which absorption is possible for frequency `nu`.

    Returns
    -------
    int
        Macro atom activation idx.
    """
    fraction_bf = chi_bf / (chi_bf + chi_ff)
    if np.random.random() < fraction_bf:
        return determine_bf_macro_activation_idx(
            continuum_state, nu, chi_bf_contributions, active_continua
        )
    return continuum_state.k_packet_idx


@njit(**njit_dict_no_parallel)
def macro_atom_event(
    destination_level_idx: int,
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    continuum_processes_enabled: bool,
    enable_full_relativity: bool,
) -> None:
    """
    Run the macro atom and handle the emission channel it selects.

    With continuum processes the macro atom jumps to an absorbing state and can
    emit by free-free, bound-free or line emission. Without them it only emits
    lines or cools adiabatically.

    Parameters
    ----------
    destination_level_idx : int
        Activated macro-atom level.
    r_packet : RPacket
        Packet that activates the macro atom.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the macro-atom data and the continuum.
    continuum_processes_enabled : bool
        Use the continuum macro atom and its emission channels.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    if continuum_processes_enabled:
        transition_id, transition_type = macro_atom_interaction_iip(
            destination_level_idx,
            r_packet.current_shell_id,
            opacity_state,
            opacity_state.continuum,
        )

        if transition_type in (
            MacroAtomTransitionType.FF_EMISSION,
            MacroAtomTransitionType.FF_COOLING,
        ):
            free_free_emission(
                r_packet,
                geometry,
                time_explosion,
                opacity_state,
                enable_full_relativity,
            )
        elif transition_type in (
            MacroAtomTransitionType.BF_EMISSION,
            MacroAtomTransitionType.FB_COOLING,
            MacroAtomTransitionType.PHOTO_RECOMB_EMISSION,
        ):
            bound_free_emission(
                r_packet,
                geometry,
                time_explosion,
                opacity_state,
                transition_id,
                enable_full_relativity,
            )
        elif transition_type == MacroAtomTransitionType.ADIABATIC_COOLING:
            adiabatic_cooling(r_packet)
        elif transition_type == MacroAtomTransitionType.BB_EMISSION:
            line_emission(
                r_packet,
                transition_id,
                geometry,
                time_explosion,
                opacity_state,
                enable_full_relativity,
            )
        else:
            raise Exception(
                f"Interaction {transition_type} not known or implemented!"
            )
    else:
        transition_id, transition_type = macro_atom_interaction(
            destination_level_idx, r_packet.current_shell_id, opacity_state
        )
        if transition_type == MacroAtomTransitionType.BB_EMISSION:
            line_emission(
                r_packet,
                transition_id,
                geometry,
                time_explosion,
                opacity_state,
                enable_full_relativity,
            )
        elif transition_type == MacroAtomTransitionType.ADIABATIC_COOLING:
            adiabatic_cooling(r_packet)
        else:
            raise Exception(
                f"Interaction {transition_type} not known or implemented!"
            )


@njit(**njit_dict_no_parallel)
def continuum_event(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    opacity_state: OpacityStateNumba,
    chi_bf_tot: float,
    chi_ff: float,
    chi_bf_contributions: npt.NDArray[np.float64],
    current_continua: npt.NDArray[np.int64],
    enable_full_relativity: bool,
) -> None:
    """
    Handle a continuum absorption event.

    The packet direction is redrawn and its energy transformed with it; the
    frequency is left for the macro-atom emission channel to set.

    Parameters
    ----------
    r_packet : RPacket
        Packet that is absorbed.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    opacity_state : OpacityStateNumba
        Opacity state with the macro-atom data and the continuum.
    chi_bf_tot : float
        Total bound-free opacity at the comoving frequency [cm^-1].
    chi_ff : float
        Free-free opacity at the comoving frequency [cm^-1].
    chi_bf_contributions : numpy.ndarray
        Cumulative distribution of bound-free opacities.
    current_continua : numpy.ndarray
        Continuum ids for which absorption is possible.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    old_doppler_factor = get_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    r_packet.mu = get_random_mu()
    inverse_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    r_packet.energy *= old_doppler_factor * inverse_doppler_factor
    comov_nu = r_packet.nu * old_doppler_factor

    destination_level_idx = determine_continuum_macro_activation_idx(
        opacity_state.continuum,
        comov_nu,
        chi_bf_tot,
        chi_ff,
        chi_bf_contributions,
        current_continua,
    )
    macro_atom_event(
        destination_level_idx,
        r_packet,
        geometry,
        time_explosion,
        opacity_state,
        True,
        enable_full_relativity,
    )


@njit(**njit_dict_no_parallel)
def line_scatter_event(
    r_packet: RPacket,
    geometry: NumbaHomologousRadial1DGeometry | NumbaRadial1DGeometry,
    time_explosion: float,
    line_interaction_type: LineInteractionType,
    opacity_state: OpacityStateNumba,
    continuum_processes_enabled: bool,
    enable_full_relativity: bool,
) -> None:
    """
    Handle a line interaction: redraw the direction and re-emit the packet.

    SCATTER re-emits in the absorbing line. DOWNBRANCH and MACROATOM activate
    the macro atom; their difference is encoded in the transition
    probabilities.

    Parameters
    ----------
    r_packet : RPacket
        Packet that interacts.
    geometry : NumbaHomologousRadial1DGeometry or NumbaRadial1DGeometry
        Geometry that gives the local velocity.
    time_explosion : float
        Time since explosion [s], used for full-relativity aberration.
    line_interaction_type : LineInteractionType
        Selected bound-bound interaction.
    opacity_state : OpacityStateNumba
        Opacity state with the line list, macro-atom data and continuum.
    continuum_processes_enabled : bool
        Use the continuum macro atom and its emission channels.
    enable_full_relativity : bool
        Use full special-relativistic frame transformations.
    """
    velocity = geometry.get_velocity(r_packet.r, r_packet.current_shell_id)
    old_doppler_factor = get_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    r_packet.mu = get_random_mu()
    inverse_new_doppler_factor = get_inverse_doppler_factor(
        velocity, r_packet.mu, enable_full_relativity
    )
    comov_energy = r_packet.energy * old_doppler_factor
    r_packet.energy = comov_energy * inverse_new_doppler_factor
    if line_interaction_type == LineInteractionType.SCATTER:
        line_emission(
            r_packet,
            r_packet.next_line_id,
            geometry,
            time_explosion,
            opacity_state,
            enable_full_relativity,
        )
    else:  # includes both macro atom and downbranch - encoded in the transition probabilities
        comov_nu = r_packet.nu * old_doppler_factor  # Is this necessary?
        r_packet.nu = (
            comov_nu * inverse_new_doppler_factor
        )  # NOTE - this should get overwritten by macro_atom_event, but makes tests fail potentially from different rng
        activation_level_id = opacity_state.line2macro_level_upper[
            r_packet.next_line_id
        ]
        macro_atom_event(
            activation_level_id,
            r_packet,
            geometry,
            time_explosion,
            opacity_state,
            continuum_processes_enabled,
            enable_full_relativity,
        )
