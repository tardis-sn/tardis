from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from tardisbase.testing.regression_data.regression_data import RegressionData

import tardis.energy_input.transport.gamma_packet_loop as gamma_loop_module
from tardis.conftest import sync_ndarray_assert_allclose
from tardis.energy_input.transport.gamma_packet_loop import (
    get_compton_energy_loss_fraction,
    process_packet_path,
)
from tardis.energy_input.transport.gamma_ray_evolution import (
    GammaRayEvolution,
    GammaRayTimeGrid,
    create_packet_rng,
    gamma_packet_loop,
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
    GXPacketCollection,
    GXPacketStatus,
)
from tardis.energy_input.util import (
    C_CGS,
    ELECTRON_MASS_ENERGY_KEV,
    H_CGS_KEV,
    doppler_factor_3d,
)
from tardis.opacities.opacities import (
    compton_opacity_calculation,
    pair_creation_opacity_artis,
    photoabsorption_opacity_calculation,
)

RTOL = 1.0e-12


@pytest.fixture
def gamma_packet(basic_gamma_ray: GXPacket, set_seed_fixture) -> GXPacket:
    set_seed_fixture(1963)
    basic_gamma_ray.location = np.array([1.0e14, 0.0, 0.0])
    basic_gamma_ray.direction = np.array([1.0, 0.0, 0.0])
    basic_gamma_ray.energy_rf = 1.0e42
    basic_gamma_ray.energy_cmf = 1.0e42
    basic_gamma_ray.nu_rf = 1000.0 / H_CGS_KEV
    basic_gamma_ray.nu_cmf = 1000.0 / H_CGS_KEV
    basic_gamma_ray.status = GXPacketStatus.IN_PROCESS
    basic_gamma_ray.shell = 0
    basic_gamma_ray.time_start = 1.2e5
    basic_gamma_ray.time_idx = 0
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
        np.array([gamma_packet.time_idx], dtype=np.int64),
        np.array(["Ni56"], dtype="<U16"),
        np.array([1963], dtype=np.int64),
    )


@pytest.fixture
def gamma_loop_arrays() -> dict[str, np.ndarray]:
    return {
        "electron_number_density_time": np.ones((1, 2)) * 1.0e8,
        "kasen_photoabsorption_density_time": np.ones((1, 2)) * 1.0e12,
        "mass_density_time": np.ones((1, 2)) * 1.0e-12,
        "iron_group_fraction_per_shell": np.array([0.5]),
        "inner_velocities": np.array([5.0e8]),
        "outer_velocities": np.array([2.0e9]),
        "dt_array": np.array([5.0e4, 5.0e4]),
        "times": np.array([1.0e5, 1.5e5, 2.0e5]),
        "effective_time_array": np.array([1.25e5, 1.75e5]),
        "energy_bins": np.array([0.0, 500.0, 1500.0, 3000.0]),
        "energy_out": np.zeros((3, 2)),
        "energy_out_cosi": np.zeros((3, 2)),
        "total_energy": np.zeros((1, 2)),
        "energy_deposited_gamma": np.zeros((1, 2)),
        "energy_deposition_estimator": np.zeros((1, 2)),
        "packets_info_array": np.zeros((1, 8)),
    }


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
        create_packet_rng(seed),
    )

    assert actual == expected


def test_gamma_compton_fraction_artis(regression_data: RegressionData) -> None:
    angle, fraction = get_compton_fraction_artis(
        1000.0, create_packet_rng(1963)
    )

    sync_ndarray_assert_allclose(
        regression_data, np.array([angle, fraction]), rtol=RTOL
    )


def test_gamma_compton_scatter(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    actual = compton_scatter(gamma_packet, 0.5, create_packet_rng(1963))

    sync_ndarray_assert_allclose(regression_data, actual, rtol=RTOL)


def test_gamma_pair_creation_survives(
    gamma_packet: GXPacket,
    regression_data: RegressionData,
) -> None:
    packet = gamma_packet
    packet.nu_cmf = 2.0 * ELECTRON_MASS_ENERGY_KEV / H_CGS_KEV
    packet.nu_rf = packet.nu_cmf
    actual = pair_creation_packet(packet, create_packet_rng(2))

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

    actual, ejecta_energy_gained = process_packet_path(
        packet, create_packet_rng(1963)
    )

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
    actual, ejecta_energy_gained = process_packet_path(
        packet, create_packet_rng(1963)
    )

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
    actual, ejecta_energy_gained = process_packet_path(
        packet, create_packet_rng(1963)
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
) -> None:
    gamma_packet_collection.time_index[0] = -1

    with pytest.raises(ValueError, match="Packet time index less than 0!"):
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            "tardis",
            "artis",
            **gamma_loop_arrays,
        )


def test_gamma_packet_loop_estimator_for_noninteracting_segment(
    gamma_packet: GXPacket,
    gamma_packet_collection: GXPacketCollection,
    gamma_loop_arrays: dict[str, np.ndarray],
) -> None:
    time_idx = 1
    gamma_packet_collection.time_index[0] = time_idx
    gamma_packet_collection.time_start[0] = gamma_loop_arrays["times"][time_idx]
    gamma_loop_arrays["electron_number_density_time"][0, time_idx] *= 1.0e-4
    gamma_loop_arrays["mass_density_time"][0, time_idx] *= 1.0e-4

    comoving_energy = 1000.0
    compton_opacity = compton_opacity_calculation(
        comoving_energy,
        gamma_loop_arrays["electron_number_density_time"][0, time_idx],
    )
    photoabsorption_opacity = photoabsorption_opacity_calculation(
        comoving_energy,
        gamma_loop_arrays["mass_density_time"][0, time_idx],
        gamma_loop_arrays["iron_group_fraction_per_shell"][0],
    )
    pair_creation_opacity = pair_creation_opacity_artis(
        comoving_energy,
        gamma_loop_arrays["mass_density_time"][0, time_idx],
        gamma_loop_arrays["iron_group_fraction_per_shell"][0],
    )
    doppler_factor = doppler_factor_3d(
        gamma_packet_collection.direction[:, 0],
        gamma_packet_collection.location[:, 0],
        gamma_loop_arrays["times"][time_idx],
    )
    gamma_packet.time_idx = time_idx
    gamma_packet.time_start = gamma_packet_collection.time_start[0]
    gamma_packet.tau = -np.log(
        np.random.RandomState(
            gamma_packet_collection.packet_seeds[0]
        ).random_sample()
    )
    distances = distance_trace(
        gamma_packet,
        gamma_loop_arrays["inner_velocities"],
        gamma_loop_arrays["outer_velocities"],
        (compton_opacity + photoabsorption_opacity + pair_creation_opacity)
        * doppler_factor,
        gamma_loop_arrays["effective_time_array"][time_idx],
        gamma_loop_arrays["times"][time_idx + 1],
    )
    distance_interaction, distance_boundary, distance_time, _ = distances
    assert distance_boundary == min(
        distance_interaction, distance_boundary, distance_time
    )

    (
        _,
        _,
        packets_info_array,
        energy_deposited_gamma,
        _,
        energy_deposition_estimator,
    ) = gamma_packet_loop(
        gamma_packet_collection,
        -1.0,
        "tardis",
        "artis",
        **gamma_loop_arrays,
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
    gamma_loop_arrays: dict[str, np.ndarray],
    grey_opacity: float,
    set_seed_fixture: Callable[[int], None],
    regression_data: object,
) -> None:
    # Put the packet just inside the outer boundary so the loop exercises
    # escape binning rather than an interaction branch.
    gamma_packet_collection.location[:, 0] = np.array([1.9e14, 0.0, 0.0])
    gamma_packet_collection.direction[:, 0] = np.array([1.0, 0.0, 0.0])
    set_seed_fixture(1963)

    (
        energy_out,
        energy_out_cosi,
        packets_info_array,
        energy_deposited_gamma,
        total_energy,
        _,
    ) = gamma_packet_loop(
        gamma_packet_collection,
        grey_opacity,
        "kasen",
        "artis",
        **gamma_loop_arrays,
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
) -> None:
    gamma_packet_collection.direction[:, 0] = np.array([-1.0, 0.0, 0.0])

    _, _, packets_info_array, energy_deposited_gamma, total_energy, _ = (
        gamma_packet_loop(
            gamma_packet_collection,
            0.0,
            "tardis",
            "tardis",
            **gamma_loop_arrays,
        )
    )

    assert packets_info_array[0, 1] == GXPacketStatus.ESCAPED
    assert packets_info_array[0, 6] == pytest.approx(
        gamma_packet_collection.energy_rf[0]
    )
    assert packets_info_array[0, 7] == 1
    np.testing.assert_array_equal(energy_deposited_gamma, 0.0)
    np.testing.assert_array_equal(total_energy, 0.0)


def test_gamma_packet_loop_tardis_opacity(
    gamma_packet_collection: GXPacketCollection,
    gamma_loop_arrays: dict[str, np.ndarray],
    set_seed_fixture,
    regression_data,
) -> None:
    # Put the packet just inside the outer boundary so the TARDIS opacity path
    # reaches escape binning deterministically.
    gamma_loop_arrays["kasen_photoabsorption_density_time"] = np.empty(
        (0, 0), dtype=np.float64
    )
    gamma_packet_collection.location[:, 0] = np.array([1.9e14, 0.0, 0.0])
    gamma_packet_collection.direction[:, 0] = np.array([1.0, 0.0, 0.0])
    set_seed_fixture(1963)

    (
        energy_out,
        energy_out_cosi,
        packets_info_array,
        energy_deposited_gamma,
        total_energy,
        _,
    ) = gamma_packet_loop(
        gamma_packet_collection,
        -1.0,
        "tardis",
        "tardis",
        **gamma_loop_arrays,
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
    photoabsorption_opacity_type: str,
    pair_creation_opacity_type: str,
    match: str,
) -> None:
    with pytest.raises(ValueError, match=match):
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            photoabsorption_opacity_type,
            pair_creation_opacity_type,
            **gamma_loop_arrays,
        )


def test_gamma_packet_loop_time_boundary_end_numba_disabled(
    monkeypatch: pytest.MonkeyPatch,
    python_numba_disabled: None,
    gamma_packet_collection: GXPacketCollection,
    gamma_loop_arrays: dict[str, np.ndarray],
    regression_data: object,
) -> None:
    gamma_packet_collection.time_index[0] = 1

    # Force the time-boundary branch without depending on sampled distances.
    monkeypatch.setattr(
        gamma_loop_module,
        "distance_trace",
        lambda *args: (10.0, 20.0, 1.0, 0),
    )

    _, _, packets_info_array, energy_deposited_gamma, total_energy, _ = (
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            "kasen",
            "artis",
            **gamma_loop_arrays,
        )
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
    regression_data: object,
) -> None:
    # Force the inner-boundary branch without depending on sampled distances.
    monkeypatch.setattr(
        gamma_loop_module,
        "distance_trace",
        lambda *args: (20.0, 1.0, 10.0, -1),
    )

    _, _, packets_info_array, energy_deposited_gamma, total_energy, _ = (
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            "kasen",
            "artis",
            **gamma_loop_arrays,
        )
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
    regression_data: object,
) -> None:
    # Force an immediate photoabsorption interaction to characterize deposition
    # bookkeeping in the loop.
    monkeypatch.setattr(
        gamma_loop_module,
        "distance_trace",
        lambda *args: (1.0, 20.0, 10.0, 0),
    )
    monkeypatch.setattr(
        gamma_loop_module,
        "scatter_type",
        lambda *args: GXPacketStatus.PHOTOABSORPTION,
    )

    _, _, packets_info_array, energy_deposited_gamma, total_energy, _ = (
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            "kasen",
            "artis",
            **gamma_loop_arrays,
        )
    )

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
    gamma_loop_arrays: dict[str, np.ndarray],
    regression_data: object,
) -> None:
    distances_to_return = [
        # First loop step: interaction distance wins.
        (1.0, 20.0, 10.0, 0),
        # Second loop step: boundary distance wins and moves out one shell.
        (20.0, 1.0, 10.0, 1),
    ]

    def distance_trace_interacts_then_escapes(
        *args: object,
    ) -> tuple[float, float, float, int]:
        assert distances_to_return
        return distances_to_return.pop(0)

    def process_packet_path_as_pair_creation(
        packet: GXPacket,
        rng: np.random.Generator,
    ) -> tuple[GXPacket, float]:
        packet.status = GXPacketStatus.PAIR_CREATION
        return packet, 0.0

    # Force an interaction followed by boundary escape to characterize the
    # status reset after a scattering-like path.
    monkeypatch.setattr(
        gamma_loop_module,
        "distance_trace",
        distance_trace_interacts_then_escapes,
    )
    monkeypatch.setattr(
        gamma_loop_module,
        "scatter_type",
        lambda *args: GXPacketStatus.PAIR_CREATION,
    )
    monkeypatch.setattr(
        gamma_loop_module,
        "process_packet_path",
        process_packet_path_as_pair_creation,
    )

    _, _, packets_info_array, energy_deposited_gamma, total_energy, _ = (
        gamma_packet_loop(
            gamma_packet_collection,
            -1.0,
            "kasen",
            "artis",
            **gamma_loop_arrays,
        )
    )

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


@pytest.mark.parametrize("boundaries", [[1.0, 1.0], [2.0, 1.0], [1.0, np.inf]])
def test_gamma_time_grid_rejects_invalid_boundaries(
    boundaries: list[float],
) -> None:
    """Reject a grid that cannot define consecutive physical intervals.

    Claim: Physical time boundaries must be finite and strictly increasing.
    Regime: Two boundaries in seconds, with a duplicate, reversal, or infinity.
    Verification: Each invalid ordering is specified directly. Grid creation
    must raise ValueError before propagation. No numerical tolerance applies.
    """
    with pytest.raises(ValueError, match="strictly increasing"):
        GammaRayTimeGrid(np.array(boundaries), np.array([1.0]))


@pytest.fixture
def transparent_two_step_evolution(
    gamma_packet_collection: GXPacketCollection,
    gamma_loop_arrays: dict[str, np.ndarray],
) -> GammaRayEvolution:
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
    )
    gamma_loop_arrays["times"] = np.array([1.2e5, 1.2001e5, 1.5e5])
    gamma_loop_arrays["effective_time_array"] = np.array([1.20005e5, 1.35e5])
    gamma_loop_arrays["dt_array"] = np.diff(gamma_loop_arrays["times"])
    gamma_loop_arrays["packets_info_array"] = np.zeros((2, 8))
    return GammaRayEvolution(
        packets,
        grey_opacity=0.0,
        photoabsorption_opacity_type="tardis",
        pair_creation_opacity_type="tardis",
        **gamma_loop_arrays,
    )


def test_gamma_step_admits_packets_at_their_emission_interval(
    transparent_two_step_evolution: GammaRayEvolution,
) -> None:
    """Keep a future emission pending and carry the live early packet forward.

    Claim: Only the early packet enters the first census, and both escape
    during the second interval.
    Regime: A transparent shell with a 10 s first interval shorter than the
    early packet's flight to the outer boundary. The late packet is emitted
    exactly at the start of the second interval.
    Verification: Derive expected admissions from the half-open time grid and
    compare identities, statuses, and empty tallies exactly. This catches
    early admission or premature termination at the first boundary.
    """
    evolution = transparent_two_step_evolution
    assert evolution.advance_step()
    assert evolution.boundary_idx == 1
    np.testing.assert_array_equal(evolution.census_packet_idxs, [1])
    np.testing.assert_array_equal(evolution.outputs[0], 0.0)
    np.testing.assert_array_equal(evolution.outputs[2][0], 0.0)

    assert evolution.advance_step()
    np.testing.assert_array_equal(evolution.census_packet_idxs, [])
    np.testing.assert_array_equal(
        evolution.outputs[2][:, 1], GXPacketStatus.ESCAPED
    )


def test_gamma_escape_tally_uses_escape_interval(
    transparent_two_step_evolution: GammaRayEvolution,
) -> None:
    """Verify that escape tallies use the escape interval's duration.

    Claim: Both photons contribute to the second interval's count rate.
    Regime: Two outward 1000 keV packets in a transparent shell escape during
    the 29990 s second interval in the 500 to 1500 keV energy bin.
    Verification: Compute two counts divided by 29990 s and by 1000 keV,
    independently of the transport tally. Relative tolerance 1e-15 covers
    float64 division and addition. All other bins must equal zero.
    """
    evolution = transparent_two_step_evolution
    assert evolution.advance_step()
    assert evolution.advance_step()
    expected = np.zeros((3, 2))
    # Two escaped packets, a 29990 s interval and a 1000 keV wide energy bin.
    expected[1, 1] = 2.0 / (29990.0 * 1000.0)
    np.testing.assert_allclose(
        evolution.outputs[1],
        expected,
        rtol=1e-15,  # Allow roundoff from dividing before reduction.
        atol=0.0,
        err_msg="Escaped photons were not counted in the interval where they escaped",
    )


def test_gamma_census_preserves_analytic_free_flight_position(
    transparent_two_step_evolution: GammaRayEvolution,
    tmp_path: Path,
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
    evolution = transparent_two_step_evolution
    assert evolution.advance_step()
    checkpoint = tmp_path / "boundary.npz"
    evolution.save_checkpoint(checkpoint)
    with np.load(checkpoint, allow_pickle=False) as archive:
        assert archive["packet_time_start"][1] == 120010.0  # seconds
        # One multiplication and addition in float64. Allow a few ULPs.
        np.testing.assert_allclose(
            archive["packet_location"][:, 1],
            [1.0e14 + 10.0 * C_CGS, 0.0, 0.0],
            rtol=1e-15,
            atol=0.0,
            err_msg="The censused packet did not travel one light flight to the boundary",
        )


def test_gamma_census_preserves_consumed_random_draw(
    transparent_two_step_evolution: GammaRayEvolution,
    tmp_path: Path,
) -> None:
    """Verify the RNG position saved at census.

    Claim: The early photon consumes one optical-depth draw before census.
    Regime: One admitted packet with seed 1963 reaches the time boundary
    without an interaction in the transparent first interval.
    Verification: Advance NumPy RandomState from the same seed by one draw
    and compare the saved packet identity, MT19937 key, and cursor exactly.
    This catches an omitted draw, an extra draw, or reseeding at census.
    """
    evolution = transparent_two_step_evolution
    assert evolution.advance_step()
    checkpoint = tmp_path / "boundary.npz"
    evolution.save_checkpoint(checkpoint)
    with np.load(checkpoint, allow_pickle=False) as archive:
        # The independent legacy stream advances once, with no interaction.
        expected_rng = np.random.RandomState(1963)
        expected_rng.random()
        _, key, position, _, _ = expected_rng.get_state()
        np.testing.assert_array_equal(archive["rng_idxs"], [1])
        np.testing.assert_array_equal(archive["rng_keys"], [key])
        np.testing.assert_array_equal(archive["rng_positions"], [position])


def test_gamma_step_checkpoint_continuation_is_bitwise_identical(
    transparent_two_step_evolution: GammaRayEvolution,
    tmp_path: Path,
) -> None:
    """Verify bitwise reproducibility across a checkpoint.

    Claim: Saving and restoring at the first boundary preserves the solved
    state and its continuation.
    Regime: One live packet and one pending emission in a transparent shell.
    The resumed and in-memory runs use the same numerical environment and
    thread layout.
    Verification: Compare the checkpoint bytes before and after load, then
    compare final outputs to the uninterrupted run bit for bit. A numerically
    close result is insufficient for this restart contract.
    """
    evolution = transparent_two_step_evolution
    assert evolution.advance_step()
    checkpoint = tmp_path / "boundary.npz"
    evolution.save_checkpoint(checkpoint)
    resumed = GammaRayEvolution.load_checkpoint(checkpoint)
    roundtrip = tmp_path / "roundtrip.npz"
    resumed.save_checkpoint(roundtrip)
    assert roundtrip.read_bytes() == checkpoint.read_bytes()
    assert resumed.advance_step()
    assert evolution.advance_step()
    assert not resumed.advance_step()
    for actual, expected in zip(
        resumed.outputs, evolution.outputs, strict=True
    ):
        assert actual.tobytes() == expected.tobytes()


def test_gamma_step_rejects_invalid_tally_without_commit(
    gamma_packet_collection: GXPacketCollection,
    gamma_loop_arrays: dict[str, np.ndarray],
    tmp_path: Path,
) -> None:
    """Verify rollback after a failed tally check.

    Claim: A rejected interval leaves the solved clock and state intact.
    Regime: One transparent flight with a deliberately nonfinite entry in
    the step's total deposition tally.
    Verification: Require the expected validation error and compare the
    boundary index and saved state bytes before and after the attempt.
    Exact equality detects any partial commit.
    """
    gamma_loop_arrays["total_energy"][0, 0] = np.nan
    evolution = GammaRayEvolution(
        gamma_packet_collection,
        grey_opacity=0.0,
        photoabsorption_opacity_type="tardis",
        pair_creation_opacity_type="tardis",
        **gamma_loop_arrays,
    )
    checkpoint = tmp_path / "boundary.npz"
    evolution.save_checkpoint(checkpoint)
    original = checkpoint.read_bytes()

    with pytest.raises(ValueError, match="Nonfinite gamma-ray tally"):
        evolution.advance_step()

    assert evolution.boundary_idx == 0
    evolution.save_checkpoint(checkpoint)
    assert checkpoint.read_bytes() == original
