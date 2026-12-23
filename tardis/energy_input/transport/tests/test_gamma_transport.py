from collections.abc import Callable
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest
from numpy.typing import NDArray
from tardisbase.testing.regression_data.regression_data import RegressionData

import tardis.energy_input.transport.gamma_packet_loop as gamma_packet_loop
import tardis.energy_input.transport.high_energy_transport_solver as high_energy_transport_solver
from tardis.conftest import sync_ndarray_assert_allclose
from tardis.energy_input.transport.gamma_packet_loop import (
    HighEnergyThreadEstimators,
    get_compton_energy_loss_fraction,
    process_packet_path,
    single_high_energy_packet_loop,
)
from tardis.energy_input.transport.gamma_ray_grid import (
    calculate_distance_radial,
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
from tardis.energy_input.transport.high_energy_checkpoint import (
    save_high_energy_checkpoint,
)
from tardis.energy_input.transport.high_energy_state import (
    HighEnergyState,
)
from tardis.energy_input.transport.high_energy_transport_solver import (
    HighEnergyTransportSolver,
)
from tardis.energy_input.util import (
    C_CGS,
    ELECTRON_MASS_ENERGY_KEV,
    H_CGS_KEV,
    doppler_factor_3d,
)
from tardis.model.geometry.radial1d_homologous import HomologousRadial1DGeometry
from tardis.opacities.high_energy.opacity_state import HighEnergyOpacityState
from tardis.opacities.opacities import (
    compton_opacity_calculation,
    pair_creation_opacity_artis,
    photoabsorption_opacity_calculation,
)
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GX_PACKET_FIELDS,
    GXPacketCollection,
)
from tardis.transport.time_dependence import TransportBoundary
from tardis.transport.time_grid import TransportTimeGrid

RTOL = 1.0e-12


@pytest.fixture
def gamma_packet(basic_gamma_ray: GXPacket) -> GXPacket:
    basic_gamma_ray.location = np.array([1.0e14, 0.0, 0.0])
    basic_gamma_ray.direction = np.array([1.0, 0.0, 0.0])
    basic_gamma_ray.energy_rf = 1.0e42
    basic_gamma_ray.energy_cmf = 1.0e42
    basic_gamma_ray.nu_rf = 1000.0 / H_CGS_KEV
    basic_gamma_ray.nu_cmf = 1000.0 / H_CGS_KEV
    basic_gamma_ray.status = GXPacketStatus.IN_PROCESS
    basic_gamma_ray.shell = 0
    basic_gamma_ray.time_start = 1.2e5
    return basic_gamma_ray


@pytest.fixture
def gamma_packet_collection(gamma_packet: GXPacket) -> GXPacketCollection:
    return GXPacketCollection(
        gamma_packet.location[:, np.newaxis].copy(),
        gamma_packet.direction[:, np.newaxis].copy(),
        np.array([gamma_packet.energy_rf]),
        np.array([gamma_packet.energy_cmf]),
        np.array([gamma_packet.nu_rf]),
        np.array([gamma_packet.nu_cmf]),
        np.array([gamma_packet.status], dtype=np.int64),
        np.array([gamma_packet.shell], dtype=np.int64),
        np.array([gamma_packet.time_start]),
        np.array([0], dtype=np.int64),
        np.array(["Ni56"], dtype="<U16"),
        np.array([gamma_packet.seed], dtype=np.int64),
        np.array([gamma_packet.rng_draw_count], dtype=np.int64),
    )


@pytest.fixture
def high_energy_time_grid() -> TransportTimeGrid:
    """Use two 50000 s intervals with midpoint effective times."""
    return TransportTimeGrid(
        np.array([1.0e5, 1.5e5, 2.0e5]), np.array([1.25e5, 1.75e5])
    )


@pytest.fixture
def high_energy_geometry() -> HomologousRadial1DGeometry:
    """Set up one homologous shell with velocities in cm/s."""
    return HomologousRadial1DGeometry(
        np.array([5.0e8]) * u.cm / u.s,
        np.array([2.0e9]) * u.cm / u.s,
        None,
        None,
        1.0e5 * u.s,
    )


@pytest.fixture
def high_energy_opacity() -> HighEnergyOpacityState:
    """Use constant shell densities over two intervals."""
    return HighEnergyOpacityState(
        electron_number_density=np.ones((1, 2)) * 1.0e8,
        kasen_photoabsorption_density=np.ones((1, 2)) * 1.0e12,
        mass_density=np.ones((1, 2)) * 1.0e-12,
        iron_group_fraction=np.array([0.5]),
    )


@pytest.fixture
def high_energy_bins() -> NDArray[np.float64]:
    """Set the edges of three escaping spectrum bins in keV."""
    return np.array([0.0, 500.0, 1500.0, 3000.0])


@pytest.fixture
def high_energy_estimators() -> HighEnergyEstimators:
    """Allocate empty estimators for three energy bins and two steps."""
    return HighEnergyEstimators(
        energy_out=np.zeros((3, 2)),
        energy_out_cosi=np.zeros((3, 2)),
        energy_deposited_gamma=np.zeros((1, 2)),
        total_energy=np.zeros((1, 2)),
        energy_deposition_estimator=np.zeros((1, 2)),
    )


def test_get_compton_energy_loss_fraction(
    regression_data: RegressionData,
) -> None:
    energies = np.array([100.0, 511.0, 1000.0, 6300.0])
    actual = np.array(
        [get_compton_energy_loss_fraction(energy) for energy in energies]
    )

    np.testing.assert_allclose(
        actual, regression_data.sync_ndarray(actual), rtol=RTOL
    )


def test_gamma_distance_radial(
    gamma_packet: GXPacket,
    regression_data,
) -> None:
    packet = gamma_packet

    distance, shell_change = calculate_distance_radial(
        packet,
        5.0e13,
        2.0e14,
    )

    sync_ndarray_assert_allclose(regression_data, distance, rtol=RTOL)
    assert shell_change == 1


def test_gamma_distance_radial_inward(
    gamma_packet: GXPacket,
    regression_data,
) -> None:
    packet = gamma_packet
    packet.direction = np.array([-1.0, 0.0, 0.0])

    distance, shell_change = calculate_distance_radial(
        packet,
        5.0e13,
        2.0e14,
    )

    sync_ndarray_assert_allclose(regression_data, distance, rtol=RTOL)
    assert shell_change == -1


@pytest.mark.parametrize(
    ("location", "expected_distance"),
    [
        (np.array([1.0e14, 0.0, 0.0]), 3.0e14),
        (np.zeros(3), 2.0e14),
    ],
)
def test_gamma_distance_radial_crosses_origin(
    gamma_packet: GXPacket,
    location: np.ndarray,
    expected_distance: float,
) -> None:
    gamma_packet.location = location
    gamma_packet.direction = np.array([-1.0, 0.0, 0.0])

    distance, shell_change = calculate_distance_radial(
        gamma_packet,
        0.0,
        2.0e14,
    )

    assert distance == pytest.approx(expected_distance)
    assert shell_change == 1


def test_gamma_distance_trace_treats_first_shell_as_central(
    gamma_packet: GXPacket,
) -> None:
    gamma_packet.direction = np.array([-1.0, 0.0, 0.0])

    _, distance_boundary, _, shell_change = distance_trace(
        gamma_packet,
        np.array([5.0e8]),
        np.array([2.0e9]),
        2.0e-14,
        1.0e5,
        1.5e5,
    )

    assert distance_boundary == pytest.approx(3.0e14)
    assert shell_change == 1


def test_gamma_distance_radial_no_root(
    gamma_packet: GXPacket,
) -> None:
    packet = gamma_packet
    packet.location = np.array([3.0e14, 0.0, 0.0])
    packet.direction = np.array([0.0, 1.0, 0.0])

    with pytest.raises(
        ValueError, match="No root found for distance calculation!"
    ):
        calculate_distance_radial(
            packet,
            5.0e13,
            2.0e14,
        )


def test_gamma_distance_trace(
    gamma_packet: GXPacket,
    regression_data,
) -> None:

    # set deterministic optical depth
    gamma_packet.tau = 0.1

    (
        distance_interaction,
        distance_boundary,
        distance_time,
        shell_change,
    ) = distance_trace(
        gamma_packet,
        np.array([5.0e8, 2.0e9]),
        np.array([2.0e9, 3.0e9]),
        2.0e-14,
        1.0e5,
        1.5e5,
    )

    sync_ndarray_assert_allclose(
        regression_data,
        np.array([distance_interaction, distance_boundary, distance_time]),
        rtol=RTOL,
    )
    assert shell_change == 1


@pytest.mark.parametrize(
    (
        "tau",
        "total_opacity",
        "next_time",
    ),
    [
        (1.0e-3, 2.0e-14, 1.5e5),
        (10.0, 2.0e-14, 1.5e5),
        (10.0, 1.0e-20, 1.2001e5),
    ],
)
def test_gamma_distance_trace_winner(
    gamma_packet: GXPacket,
    tau: float,
    total_opacity: float,
    next_time: float,
    regression_data,
) -> None:
    gamma_packet.tau = tau

    actual = distance_trace(
        gamma_packet,
        np.array([5.0e8, 1.0e9]),
        np.array([2.0e9, 3.0e9]),
        total_opacity,
        1.0e5,
        next_time,
    )

    sync_ndarray_assert_allclose(regression_data, actual[:3], rtol=RTOL)
    assert actual[3] == 1


def test_gamma_move_packet(gamma_packet: GXPacket, regression_data) -> None:
    moved_packet = move_packet(gamma_packet, 2.5e13)

    sync_ndarray_assert_allclose(
        regression_data,
        moved_packet.location,
        moved_packet.nu_cmf,
        moved_packet.energy_cmf,
        rtol=RTOL,
    )


@pytest.mark.parametrize(
    (
        "seed",
        "compton_opacity",
        "photoabsorption_opacity",
        "total_opacity",
        "expected",
    ),
    [
        (1963, 1.0, 0.0, 1.0, GXPacketStatus.COMPTON_SCATTER),
        (1963, 0.0, 1.0, 1.0, GXPacketStatus.PHOTOABSORPTION),
        (1963, 0.0, 0.0, 1.0, GXPacketStatus.PAIR_CREATION),
    ],
)
def test_gamma_scatter_type(
    seed: int,
    compton_opacity: float,
    photoabsorption_opacity: float,
    total_opacity: float,
    expected: GXPacketStatus,
) -> None:
    actual = scatter_type(
        compton_opacity,
        photoabsorption_opacity,
        total_opacity,
        np.random.RandomState(seed).random(),
    )

    assert actual == expected


def test_gamma_compton_fraction_artis(regression_data: RegressionData) -> None:
    angle, fraction = get_compton_fraction_artis(
        1000.0, np.random.RandomState(1963).random()
    )

    sync_ndarray_assert_allclose(
        regression_data, np.array([angle, fraction]), rtol=RTOL
    )


def test_gamma_compton_scatter(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    actual = compton_scatter(gamma_packet, 0.5)

    sync_ndarray_assert_allclose(regression_data, actual, rtol=RTOL)


def test_gamma_pair_creation_survives(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
    set_seed_fixture: Callable[[int], None],
) -> None:
    packet = gamma_packet
    packet.nu_cmf = 2.0 * ELECTRON_MASS_ENERGY_KEV / H_CGS_KEV
    packet.nu_rf = packet.nu_cmf
    packet.seed = 2
    set_seed_fixture(packet.seed)
    actual = pair_creation_packet(packet)

    assert actual.status == GXPacketStatus.IN_PROCESS
    sync_ndarray_assert_allclose(
        regression_data,
        actual.nu_cmf,
        actual.nu_rf,
        actual.energy_rf,
        actual.direction,
        rtol=RTOL,
    )


def test_gamma_process_packet_path_photoabsorption(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    packet = gamma_packet
    packet.status = GXPacketStatus.PHOTOABSORPTION

    actual, ejecta_energy_gained = process_packet_path(packet)

    assert actual.status == GXPacketStatus.PHOTOABSORPTION
    sync_ndarray_assert_allclose(
        regression_data, ejecta_energy_gained, rtol=RTOL
    )


def test_gamma_process_packet_path_pair_creation(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    packet = gamma_packet
    packet.status = GXPacketStatus.PAIR_CREATION
    actual, ejecta_energy_gained = process_packet_path(packet)

    assert actual.status == GXPacketStatus.PAIR_CREATION
    sync_ndarray_assert_allclose(
        regression_data,
        actual.nu_cmf,
        actual.energy_rf,
        ejecta_energy_gained,
        rtol=RTOL,
    )


def test_gamma_process_packet_path_compton(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    packet = gamma_packet
    packet.status = GXPacketStatus.COMPTON_SCATTER
    actual, ejecta_energy_gained = process_packet_path(packet)

    assert actual.status == GXPacketStatus.PHOTOABSORPTION
    sync_ndarray_assert_allclose(
        regression_data,
        actual.nu_cmf,
        actual.energy_rf,
        ejecta_energy_gained,
        rtol=RTOL,
    )


def test_gamma_packet_loop_negative_time_index(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
) -> None:
    gamma_packet_collection.time_index[0] = -1

    with pytest.raises(ValueError, match="Packet time index less than 0!"):
        HighEnergyTransportSolver(
            HighEnergyState(
                gamma_packet_collection,
                geometry_state_numba=high_energy_geometry.to_numba(),
                opacity_state_numba=high_energy_opacity._replace(
                    grey_opacity=-1.0,
                    photoabsorption_opacity_type="tardis",
                    pair_creation_opacity_type="artis",
                ),
                time_grid=high_energy_time_grid,
                energy_bins=high_energy_bins,
                estimators=high_energy_estimators,
            ),
        ).solve()


def test_gamma_packet_loop_estimator_for_noninteracting_segment(
    gamma_packet: GXPacket,
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
) -> None:
    """Verify deposition along a flight without a sampled interaction.

    Claim: A flight segment contributes to the deposition estimator even
    when it produces zero discrete deposition.
    Regime: One outward 1000 keV photon in a low-opacity shell, emitted in
    the second interval. The shell boundary is its nearest event.
    Verification: Compare with packet energy times the loss opacity,
    Doppler factor, and path length. RTOL allows rounding when multiplying
    those factors. Require escape and zero discrete deposition exactly.
    """
    time_idx = 1
    gamma_packet_collection.time_index[0] = time_idx
    gamma_packet_collection.time_start[0] = high_energy_time_grid.boundaries[
        time_idx
    ]
    high_energy_opacity.electron_number_density[0, time_idx] *= 1.0e-4
    high_energy_opacity.mass_density[0, time_idx] *= 1.0e-4

    comoving_energy = 1000.0
    compton_opacity = compton_opacity_calculation(
        comoving_energy,
        high_energy_opacity.electron_number_density[0, time_idx],
    )
    photoabsorption_opacity = photoabsorption_opacity_calculation(
        comoving_energy,
        high_energy_opacity.mass_density[0, time_idx],
        high_energy_opacity.iron_group_fraction[0],
    )
    pair_creation_opacity = pair_creation_opacity_artis(
        comoving_energy,
        high_energy_opacity.mass_density[0, time_idx],
        high_energy_opacity.iron_group_fraction[0],
    )
    doppler_factor = doppler_factor_3d(
        gamma_packet_collection.direction[:, 0],
        gamma_packet_collection.location[:, 0],
        high_energy_time_grid.boundaries[time_idx],
    )
    gamma_packet.time_start = gamma_packet_collection.time_start[0]
    gamma_packet.tau = -np.log(
        np.random.RandomState(
            gamma_packet_collection.packet_seeds[0]
        ).random_sample()
    )
    distances = distance_trace(
        gamma_packet,
        high_energy_geometry.v_inner_active.to_value("cm/s"),
        high_energy_geometry.v_outer_active.to_value("cm/s"),
        (compton_opacity + photoabsorption_opacity + pair_creation_opacity)
        * doppler_factor,
        high_energy_time_grid.effective_times[time_idx],
        high_energy_time_grid.boundaries[time_idx + 1],
    )
    distance_interaction, distance_boundary, distance_time, _ = distances
    assert distance_boundary == min(
        distance_interaction, distance_boundary, distance_time
    )

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="tardis",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    energy_deposition_estimator = (
        transport_state.estimators.energy_deposition_estimator
    )

    expected = (
        gamma_packet_collection.energy_cmf[0]
        * (
            compton_opacity * get_compton_energy_loss_fraction(comoving_energy)
            + photoabsorption_opacity
        )
        * doppler_factor
        * distance_boundary
    )
    assert energy_deposition_estimator[0, 1] == pytest.approx(
        expected, rel=RTOL
    )
    assert energy_deposition_estimator[0, 0] == 0.0
    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    np.testing.assert_array_equal(energy_deposited_gamma, 0.0)


@pytest.mark.parametrize("grey_opacity", [-1.0, 1e-4])
def test_gamma_packet_loop_escape_binning(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    grey_opacity: float,
    regression_data: RegressionData,
) -> None:
    """Verify escape binning under grey and detailed opacities.

    Claim: The outward photon contributes to the expected energy bin and
    time step when it escapes.
    Regime: One seeded photon just inside the outer boundary. Exercise
    the grey and Kasen/ARTIS opacity configurations.
    Verification: Check the escape status and shell exactly, then compare
    the spectrum, escape diagnostics, and deposition with the stored
    reference at the existing RTOL.
    """
    # Put the packet just inside the outer boundary so the loop exercises
    # escape binning rather than an interaction branch.
    gamma_packet_collection.location[:, 0] = np.array([1.9e14, 0.0, 0.0])
    gamma_packet_collection.direction[:, 0] = np.array([1.0, 0.0, 0.0])

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=grey_opacity,
                photoabsorption_opacity_type="kasen",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    energy_out = transport_state.estimators.energy_out
    energy_out_cosi = transport_state.estimators.energy_out_cosi
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    assert packets_info_array[0, 7] == 1
    sync_ndarray_assert_allclose(
        regression_data,
        energy_out[1, 0],
        energy_out_cosi[1, 0],
        packets_info_array[0, 5],
        packets_info_array[0, 6],
        energy_deposited_gamma,
        total_energy,
        rtol=RTOL,
    )


def test_gamma_packet_loop_inward_crosses_center(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
) -> None:
    """Verify that inward flight through the center can reach escape.

    Claim: A photon crossing the center of a transparent shell retains its
    rest-frame energy and escapes from the far side.
    Regime: One radial 1000 keV photon directed inward, with zero opacity.
    Verification: Require escape at the outer edge and compare the
    rest-frame energy with its initial value, allowing floating-point
    roundoff. Deposition must be exactly zero.
    """
    gamma_packet_collection.direction[:, 0] = np.array([-1.0, 0.0, 0.0])

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=0.0,
                photoabsorption_opacity_type="tardis",
                pair_creation_opacity_type="tardis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    assert packets_info_array[0, 6] == pytest.approx(
        gamma_packet_collection.energy_rf[0]
    )
    assert packets_info_array[0, 7] == 1
    np.testing.assert_array_equal(energy_deposited_gamma, 0.0)
    np.testing.assert_array_equal(total_energy, 0.0)


def test_gamma_packet_loop_tardis_opacity(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    regression_data: RegressionData,
) -> None:
    """Compare escaping spectra and deposition using the TARDIS opacity.

    Claim: An outward packet near the surface escapes with the reference
    spectral rates and deposition.
    Regime: One packet just inside the outer shell with the TARDIS opacity
    prescriptions and a fixed random seed.
    Verification: Require an escaped packet and compare the spectral bin
    and deposition arrays with the existing reference at RTOL.
    """
    # Put the packet just inside the outer boundary so the TARDIS opacity path
    # reaches escape binning deterministically.
    high_energy_opacity = high_energy_opacity._replace(
        kasen_photoabsorption_density=np.empty((0, 0), dtype=np.float64)
    )
    gamma_packet_collection.location[:, 0] = np.array([1.9e14, 0.0, 0.0])
    gamma_packet_collection.direction[:, 0] = np.array([1.0, 0.0, 0.0])

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="tardis",
                pair_creation_opacity_type="tardis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    energy_out = transport_state.estimators.energy_out
    energy_out_cosi = transport_state.estimators.energy_out_cosi
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    sync_ndarray_assert_allclose(
        regression_data,
        energy_out[1, 0],
        energy_out_cosi[1, 0],
        energy_deposited_gamma,
        total_energy,
        rtol=RTOL,
    )


@pytest.mark.parametrize(
    ("photoabsorption_opacity_type", "pair_creation_opacity_type", "match"),
    [
        ("invalid", "artis", "Invalid photoabsorption opacity type!"),
        ("kasen", "invalid", "Invalid pair creation opacity type!"),
    ],
)
def test_gamma_packet_loop_invalid_opacity_type(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    photoabsorption_opacity_type: str,
    pair_creation_opacity_type: str,
    match: str,
) -> None:
    with pytest.raises(ValueError, match=match):
        HighEnergyTransportSolver(
            HighEnergyState(
                gamma_packet_collection,
                geometry_state_numba=high_energy_geometry.to_numba(),
                opacity_state_numba=high_energy_opacity._replace(
                    grey_opacity=-1.0,
                    photoabsorption_opacity_type=photoabsorption_opacity_type,
                    pair_creation_opacity_type=pair_creation_opacity_type,
                ),
                time_grid=high_energy_time_grid,
                energy_bins=high_energy_bins,
                estimators=high_energy_estimators,
            ),
        ).solve()


def test_gamma_packet_loop_time_boundary_end_numba_disabled(
    monkeypatch: pytest.MonkeyPatch,
    python_numba_disabled: None,
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    regression_data: RegressionData,
) -> None:
    """Verify the terminal status at the last time boundary.

    Claim: Flight to the final time boundary ends transport in the current
    shell.
    Regime: One packet assigned to the last interval. Force the time
    boundary to be the nearest event.
    Verification: Check END status and the unchanged shell exactly.
    Compare deposited energies with the stored reference at the existing
    RTOL to detect changes in bookkeeping along this path.
    """
    gamma_packet_collection.time_index[0] = 1

    # Force the time-boundary branch without depending on sampled distances.
    monkeypatch.setattr(
        gamma_packet_loop,
        "distance_trace",
        lambda _packet, _inner, _outer, _opacity, _start, _end: (
            10.0,
            20.0,
            1.0,
            0,
        ),
    )

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="kasen",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert gamma_packet_collection.status[0] == GXPacketStatus.IN_PROCESS
    assert gamma_packet_collection.shell[0] == 0
    assert packets_info_array[0, 1] == GXPacketStatus.END
    assert packets_info_array[0, 7] == 0
    sync_ndarray_assert_allclose(
        regression_data,
        energy_deposited_gamma,
        total_energy,
        rtol=RTOL,
    )


def test_gamma_packet_loop_inner_boundary_end_numba_disabled(
    monkeypatch: pytest.MonkeyPatch,
    python_numba_disabled: None,
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    regression_data: RegressionData,
) -> None:
    """Verify the terminal status when a trace leaves the innermost shell.

    Claim: A boundary crossing to shell -1 ends transport.
    Regime: One packet in shell zero with a forced inward boundary event.
    Verification: Check END status and the terminal shell exactly. Compare
    energy diagnostics and deposition with the stored reference at the
    existing RTOL. The forced trace isolates terminal-status bookkeeping.
    """
    # Force the inner-boundary branch without depending on sampled distances.
    monkeypatch.setattr(
        gamma_packet_loop,
        "distance_trace",
        lambda _packet, _inner, _outer, _opacity, _start, _end: (
            20.0,
            1.0,
            10.0,
            -1,
        ),
    )

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="kasen",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert gamma_packet_collection.status[0] == GXPacketStatus.IN_PROCESS
    assert gamma_packet_collection.shell[0] == 0
    assert packets_info_array[0, 1] == GXPacketStatus.END
    assert packets_info_array[0, 7] == -1
    sync_ndarray_assert_allclose(
        regression_data,
        packets_info_array[0, 6],
        packets_info_array[0, 4],
        energy_deposited_gamma,
        total_energy,
        rtol=RTOL,
    )


def test_gamma_packet_loop_interaction_deposition_numba_disabled(
    monkeypatch: pytest.MonkeyPatch,
    python_numba_disabled: None,
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    regression_data: RegressionData,
) -> None:
    """Verify energy bookkeeping after forced photoabsorption.

    Claim: A photoabsorbed photon deposits its energy and stops propagating.
    Regime: One photon with an interaction closer than either boundary.
    Force the sampled interaction to be photoabsorption.
    Verification: Check the terminal status exactly and compare the
    deposition and diagnostic row with the reference at the existing
    RTOL. This detects a missed deposition or a wrong terminal status.
    """
    # Force an immediate photoabsorption interaction to characterize deposition
    # bookkeeping in the loop.
    monkeypatch.setattr(
        gamma_packet_loop,
        "distance_trace",
        lambda _packet, _inner, _outer, _opacity, _start, _end: (
            1.0,
            20.0,
            10.0,
            0,
        ),
    )
    monkeypatch.setattr(
        gamma_packet_loop,
        "scatter_type",
        lambda _compton, _photoabsorption, _total, _quantile: (
            GXPacketStatus.PHOTOABSORPTION
        ),
    )

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="kasen",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert gamma_packet_collection.status[0] == GXPacketStatus.IN_PROCESS
    assert packets_info_array[0, 1] == GXPacketStatus.PHOTOABSORPTION
    sync_ndarray_assert_allclose(
        regression_data,
        energy_deposited_gamma,
        total_energy,
        packets_info_array,
        rtol=RTOL,
    )


def test_gamma_packet_loop_scattered_escape_numba_disabled(
    monkeypatch: pytest.MonkeyPatch,
    python_numba_disabled: None,
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    regression_data: RegressionData,
) -> None:
    """Verify that a nonterminal interaction permits subsequent escape.

    Claim: A packet can continue to the outer boundary after its interaction
    status is reset.
    Regime: One packet with a forced pair-creation status and a mocked
    interaction that deposits zero energy, followed by an outward crossing.
    Verification: Check escape and the final shell exactly. Compare the
    deposited energies with the reference at the existing RTOL. This
    detects termination immediately after the first event.
    """
    distances_to_return = [
        # First loop step: interaction distance wins.
        (1.0, 20.0, 10.0, 0),
        # Second loop step: boundary distance wins and moves out one shell.
        (20.0, 1.0, 10.0, 1),
    ]

    def distance_trace_interacts_then_escapes(
        _packet: GXPacket,
        _inner: NDArray[np.float64],
        _outer: NDArray[np.float64],
        _opacity: float,
        _start: float,
        _end: float,
    ) -> tuple[float, float, float, int]:
        assert distances_to_return
        return distances_to_return.pop(0)

    def process_packet_path_as_pair_creation(
        packet: GXPacket,
    ) -> tuple[GXPacket, float]:
        packet.status = GXPacketStatus.PAIR_CREATION
        return packet, 0.0

    # Force an interaction followed by boundary escape to characterize the
    # status reset after a scattering-like path.
    monkeypatch.setattr(
        gamma_packet_loop,
        "distance_trace",
        distance_trace_interacts_then_escapes,
    )
    monkeypatch.setattr(
        gamma_packet_loop,
        "scatter_type",
        lambda _compton, _photoabsorption, _total, _quantile: (
            GXPacketStatus.PAIR_CREATION
        ),
    )
    monkeypatch.setattr(
        gamma_packet_loop,
        "process_packet_path",
        process_packet_path_as_pair_creation,
    )

    transport_state = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(
                grey_opacity=-1.0,
                photoabsorption_opacity_type="kasen",
                pair_creation_opacity_type="artis",
            ),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    ).solve()
    packets_info_array = transport_state.packet_tracker.records
    energy_deposited_gamma = transport_state.estimators.energy_deposited_gamma
    total_energy = transport_state.estimators.total_energy

    assert gamma_packet_collection.status[0] == GXPacketStatus.IN_PROCESS
    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    assert packets_info_array[0, 5] > 0.0
    assert packets_info_array[0, 7] == 1
    sync_ndarray_assert_allclose(
        regression_data,
        energy_deposited_gamma,
        total_energy,
        rtol=RTOL,
    )


@pytest.fixture
def transparent_two_step_transport_solver(
    gamma_packet_collection: GXPacketCollection,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
) -> HighEnergyTransportSolver:
    """Set up two 1000 keV outward packets in a transparent shell.

    Both start at radius 1e14 cm. Packet 1 starts at 120000 s and packet 0
    starts at the next boundary, 120010 s. The final boundary is at 150000 s.
    Reversing their identity and emission order exposes admission by input
    order instead of physical time.
    """
    initial = gamma_packet_collection
    packets = GXPacketCollection(
        np.repeat(initial.location, 2, axis=1),
        np.repeat(initial.direction, 2, axis=1),
        np.repeat(initial.energy_rf, 2),
        np.repeat(initial.energy_cmf, 2),
        np.repeat(initial.nu_rf, 2),
        np.repeat(initial.nu_cmf, 2),
        np.repeat(initial.status, 2),
        np.repeat(initial.shell, 2),
        np.array([1.2001e5, 1.2e5]),
        np.array([1, 0]),
        np.repeat(initial.source_isotopes, 2),
        np.array([2, 1963], dtype=np.int64),
        np.zeros(2, dtype=np.int64),
    )
    grid = TransportTimeGrid(
        np.array([1.2e5, 1.2001e5, 1.5e5]), np.array([1.20005e5, 1.35e5])
    )
    return HighEnergyTransportSolver(
        HighEnergyState(
            packets,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(grey_opacity=0.0),
            time_grid=grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    )


@pytest.fixture
def first_step_checkpoint(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> Path:
    """Interrupt a transparent run just after saving its first boundary.

    Parameters
    ----------
    transparent_two_step_transport_solver : HighEnergyTransportSolver
        Two-interval transport with one packet emitted per interval.
    monkeypatch : pytest.MonkeyPatch
        Temporarily stop the solve after the real checkpoint write.
    tmp_path : pathlib.Path
        Directory for the saved packet archive.

    Returns
    -------
    pathlib.Path
        Checkpoint at the first solved boundary.
    """

    def interrupt_after_save(
        path: Path, boundary: TransportBoundary[HighEnergyState]
    ) -> None:
        """Save the boundary before simulating an interrupted solve."""
        save_high_energy_checkpoint(path, boundary)
        raise InterruptedError("Stopped after saving the first boundary")

    checkpoint = tmp_path / "boundary.npz"
    with monkeypatch.context() as patch:
        patch.setattr(
            high_energy_transport_solver,
            "save_high_energy_checkpoint",
            interrupt_after_save,
        )
        with pytest.raises(InterruptedError, match="Stopped after saving"):
            transparent_two_step_transport_solver.solve(checkpoint)
    return checkpoint


@pytest.mark.usefixtures("first_step_checkpoint")
def test_high_energy_step_admits_packets_at_their_emission_interval(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
) -> None:
    """Keep a future emission pending and carry the live early packet forward.

    Claim: Only the early packet enters the first census, and both escape
    during the second interval.
    Regime: A transparent shell with a 10 s first interval shorter than the
    early packet's flight to the outer boundary. The late packet is emitted
    exactly at the start of the second interval.
    Verification: The early packet draws one optical depth before the first
    boundary and the pending packet draws zero. Both have status IN_PROCESS
    at that boundary and ESCAPED at the end. Compare counts and statuses
    exactly to detect early admission or premature termination.
    """
    transport_solver = transparent_two_step_transport_solver
    assert transport_solver.boundary_idx == 1
    packets = transport_solver.transport_state.packet_collection
    np.testing.assert_array_equal(packets.rng_draw_counts, [0, 1])
    np.testing.assert_array_equal(packets.status, GXPacketStatus.IN_PROCESS)
    np.testing.assert_array_equal(
        transport_solver.transport_state.estimators.energy_out, 0.0
    )
    np.testing.assert_array_equal(
        transport_solver.transport_state.packet_tracker.records[0], 0.0
    )

    solved = transport_solver.solve()
    np.testing.assert_array_equal(
        solved.packet_collection.status, GXPacketStatus.ESCAPED
    )
    np.testing.assert_array_equal(
        solved.packet_tracker.records[:, 1],
        GXPacketStatus.ESCAPED,
    )


def test_high_energy_escape_tally_uses_escape_interval(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
) -> None:
    """Verify that escape tallies use the escape interval's duration.

    Claim: Both photons contribute to the second interval's count rate.
    Regime: Two outward 1000 keV packets in a transparent shell escape during
    the 29990 s second interval in the 500 to 1500 keV energy bin.
    Verification: Compute two counts divided by 29990 s and by 1000 keV,
    independently of the transport tally. Relative tolerance 1e-15 covers
    float64 division and addition. All other bins must equal zero.
    """
    transport_solver = transparent_two_step_transport_solver
    transport_solver.solve()
    expected = np.zeros((3, 2))
    # Two escaped packets, a 29990 s interval and a 1000 keV wide energy bin.
    expected[1, 1] = 2.0 / (29990.0 * 1000.0)
    np.testing.assert_allclose(
        transport_solver.transport_state.estimators.energy_out_cosi,
        expected,
        rtol=1e-15,  # Allow roundoff from dividing before reduction.
        atol=0.0,
        err_msg="Escaped photons were not counted in the interval where they escaped",
    )


def test_high_energy_census_preserves_analytic_free_flight_position(
    first_step_checkpoint: Path,
) -> None:
    """Verify the distance traveled to a time boundary.

    Claim: A censused photon has advanced by c times the elapsed lab time.
    Regime: A 1000 keV photon travels radially outward from 1e14 cm for
    10 s through a transparent shell without reaching its outer boundary.
    Verification: Compare the checkpoint clock exactly and the position to
    the analytic displacement r0 + c * 10 s. Relative tolerance 1e-15 covers
    roundoff from the float64 multiplication and addition. The transverse
    components must remain exactly zero.
    """
    with np.load(first_step_checkpoint, allow_pickle=False) as archive:
        assert archive["time_start"][1] == 120010.0  # seconds
        # One multiplication and addition in float64. Allow a few ULPs.
        np.testing.assert_allclose(
            archive["location"][:, 1],
            [1.0e14 + 10.0 * C_CGS, 0.0, 0.0],
            rtol=1e-15,
            atol=0.0,
            err_msg="The censused packet did not travel one light flight to the boundary",
        )


def test_high_energy_census_preserves_consumed_random_draw(
    first_step_checkpoint: Path,
) -> None:
    """Verify the RNG position saved at census.

    Claim: The early photon consumes one optical-depth draw before census.
    Regime: One admitted packet with seed 1963 reaches the time boundary
    without an interaction in the transparent first interval.
    Verification: The saved counts must be exactly zero for the pending
    photon and one for the admitted photon, which samples optical depth
    once and has no interactions in this interval. This catches omitted
    draws, extra draws, and counts written to the wrong packet.
    """
    with np.load(first_step_checkpoint, allow_pickle=False) as archive:
        assert set(archive.files) == {
            "schema_version",
            "tardis_version",
            "numba_threads",
            "boundary_idx",
            "time_boundaries",
            "effective_times",
            "energy_bins",
            "tracker_records",
            "estimator_energy_out",
            "estimator_energy_out_cosi",
            "estimator_energy_deposited_gamma",
            "estimator_total_energy",
            "estimator_energy_deposition_estimator",
            "location",
            "direction",
            "energy_rf",
            "energy_cmf",
            "nu_rf",
            "nu_cmf",
            "status",
            "shell",
            "time_start",
            "time_index",
            "source_isotopes",
            "packet_seeds",
            "rng_draw_counts",
        }
        np.testing.assert_array_equal(archive["rng_draw_counts"], [0, 1])


def test_high_energy_step_checkpoint_continuation_is_bitwise_identical(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
    first_step_checkpoint: Path,
    set_seed_fixture: Callable[[int], None],
) -> None:
    """Verify bitwise reproducibility across a checkpoint.

    Claim: Saving and restoring at the first boundary preserves the solved
    state and its continuation.
    Regime: A 1000 keV packet crosses a transparent first step. The grey
    optical depth to escape in the second step is about 0.2.
    Verification: The seed's second optical-depth draw is about 0.77, so
    the packet escapes. Repeating the first draw (about 0.044) absorbs it.
    Compare the estimator arrays and packet records exactly after restarting.
    """
    transport_solver = transparent_two_step_transport_solver
    state = transport_solver.transport_state
    opacity = state.opacity_state_numba
    opacity.mass_density[0, :] = [0.0, 1.2e-15]  # g/cm³
    state.opacity_state_numba = opacity._replace(grey_opacity=1.0)
    transport_solver.solve()
    expected_estimators = transport_solver.transport_state.estimators.copy()
    expected_records = (
        transport_solver.transport_state.packet_tracker.records.copy()
    )
    assert expected_records[1, 1] == GXPacketStatus.ESCAPED
    # Deliberately set a different ambient RNG position for the restarted step.
    set_seed_fixture(1963)
    transport_solver.solve(first_step_checkpoint, resume=True)
    assert transport_solver.boundary_idx == 2
    for actual, expected in zip(
        transport_solver.transport_state.estimators,
        expected_estimators,
        strict=True,
    ):
        np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(
        transport_solver.transport_state.packet_tracker.records,
        expected_records,
    )


def test_high_energy_checkpoint_rejects_changed_boundary(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
    first_step_checkpoint: Path,
) -> None:
    """Reject a restart that changes the time of the saved boundary.

    Claim: A saved live packet can resume only at its saved lab-frame time.
    Regime: One live packet at 120010 s with the original seeds and emission
    intervals. Move the boundary to 120020 s before restoring.
    Verification: Require a time mismatch error before advancing transport.
    The 10 s difference is exact.
    """
    transport_solver = transparent_two_step_transport_solver
    transport_solver.transport_state.time_grid.boundaries[1] = 120020.0
    with pytest.raises(ValueError, match=r"checkpoint.*time boundary"):
        transport_solver.solve(first_step_checkpoint, resume=True)


def test_high_energy_checkpoint_records_terminal_status(
    transparent_two_step_transport_solver: HighEnergyTransportSolver,
    tmp_path: Path,
) -> None:
    """Record the final packet status consistently in output and checkpoint.

    Claim: Packets still in flight at the final boundary have status END.
    Regime: Two outward packets in a transparent shell. Shorten the second
    step to 10 s so neither can reach the outer boundary.
    Verification: Require END exactly in both diagnostics and saved status
    arrays based on the known light-flight distance. The requested path has
    no suffix, and its archive must contain the second boundary's results.
    """
    transport_solver = transparent_two_step_transport_solver
    grid = transport_solver.transport_state.time_grid
    grid.boundaries[-1] = 120020.0
    grid.effective_times[-1] = 120015.0
    checkpoint = tmp_path / "final"
    transport_state = transport_solver.solve(checkpoint)
    with np.load(checkpoint, allow_pickle=False) as archive:
        assert archive["boundary_idx"].item() == 2
        np.testing.assert_array_equal(archive["status"], GXPacketStatus.END)
    np.testing.assert_array_equal(
        transport_state.packet_tracker.records[:, 1], GXPacketStatus.END
    )


def test_single_high_energy_packet_loop_escapes(
    gamma_packet: GXPacket,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
) -> None:
    """Verify the compiled single-packet loop on an outward flight.

    Claim: A photon in a transparent shell contributes one escape to its
    energy bin in the step that contains its flight to the outer edge.
    Regime: One 1000 keV photon moves outward through a transparent shell
    in a 30000 s time step with shell radii evaluated at 135000 s.
    Verification: Compute the radial distance to the outer edge directly
    and compare the escape time and photon rate. Relative tolerance 1e-15
    covers rounding of the flight time and the rate divisions.
    """
    grid = TransportTimeGrid(
        np.array([120000.0, 150000.0]), np.array([135000.0])
    )
    estimators = HighEnergyThreadEstimators(
        np.zeros(3), np.zeros(3), np.zeros(1), np.zeros(1)
    )
    diagnostics = np.zeros(8)
    outer_radius = 2.0e9 * 135000.0  # cm
    expected_time = 120000.0 + (outer_radius - 1.0e14) / C_CGS
    packet = single_high_energy_packet_loop(
        gamma_packet,
        0,
        grid.time_step(0),
        high_energy_geometry.to_numba(),
        high_energy_opacity.for_interval(0)._replace(grey_opacity=0.0),
        high_energy_bins,
        diagnostics,
        estimators,
    )
    assert packet.status == GXPacketStatus.ESCAPED
    np.testing.assert_allclose(packet.time_start, expected_time, rtol=1e-15)
    np.testing.assert_allclose(
        estimators.photon_rate, [0.0, 1.0 / (30000.0 * 1000.0), 0.0], rtol=1e-15
    )


def test_high_energy_step_rejects_invalid_tally_without_commit(
    gamma_packet_collection: GXPacketCollection,
    high_energy_time_grid: TransportTimeGrid,
    high_energy_geometry: HomologousRadial1DGeometry,
    high_energy_opacity: HighEnergyOpacityState,
    high_energy_bins: NDArray[np.float64],
    high_energy_estimators: HighEnergyEstimators,
    tmp_path: Path,
) -> None:
    """Verify rollback after a failed tally check.

    Claim: A rejected interval leaves the solved clock and state intact.
    Regime: One transparent flight with a deliberately nonfinite entry in
    the step's total deposition tally.
    Verification: Require the expected validation error and compare the
    boundary index, estimators, diagnostics, packet arrays, and checkpoint
    bytes before and after the attempt. Exact equality detects a partial
    commit.
    """
    high_energy_estimators.total_energy[0, 0] = np.nan
    transport_solver = HighEnergyTransportSolver(
        HighEnergyState(
            gamma_packet_collection,
            geometry_state_numba=high_energy_geometry.to_numba(),
            opacity_state_numba=high_energy_opacity._replace(grey_opacity=0.0),
            time_grid=high_energy_time_grid,
            energy_bins=high_energy_bins,
            estimators=high_energy_estimators,
        ),
    )
    checkpoint = tmp_path / "boundary.npz"
    save_high_energy_checkpoint(
        checkpoint, transport_solver.state_advancer.boundary
    )
    original = checkpoint.read_bytes()
    original_estimators = transport_solver.transport_state.estimators.copy()
    original_records = (
        transport_solver.transport_state.packet_tracker.records.copy()
    )

    with pytest.raises(ValueError, match="Nonfinite high-energy tally"):
        transport_solver.solve(checkpoint)

    assert transport_solver.boundary_idx == 0
    for actual, expected in zip(
        transport_solver.transport_state.estimators,
        original_estimators,
        strict=True,
    ):
        np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(
        transport_solver.transport_state.packet_tracker.records,
        original_records,
    )
    assert checkpoint.read_bytes() == original
    with np.load(checkpoint, allow_pickle=False) as archive:
        packets = transport_solver.transport_state.packet_collection
        for field in GX_PACKET_FIELDS:
            np.testing.assert_array_equal(
                getattr(packets, field), archive[field]
            )
