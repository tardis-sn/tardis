"""Test the gamma ray packet source using actual workflow configurations."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from numpy.testing import assert_allclose

import tardis
from tardis.energy_input.gamma_ray_channel import (
    calculate_total_decays,
    create_inventories_dict,
    create_isotope_decay_df,
    create_isotope_dicts,
    time_evolve_cumulative_decay,
)
from tardis.energy_input.util import H_CGS_KEV
from tardis.io.atom_data import AtomData
from tardis.io.configuration.config_reader import Configuration
from tardis.model import SimulationState
from tardis.transport.montecarlo.packet_source.high_energy import (
    GammaRayPacketSource,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GXPacketCollection,
)
from tardis.transport.time_grid import TransportTimeGrid


@pytest.fixture(scope="module")
def simulation_state(atomic_dataset):
    """Create a simulation state from the HE workflow config."""

    # Get tardis root directory
    tardis_root = Path(tardis.__path__[0])
    config_path = (
        tardis_root
        / "workflows"
        / "high_energy"
        / "tests"
        / "data"
        / "tardis_he_test_config.yml"
    )

    return SimulationState.from_csvy(Configuration.from_yaml(str(config_path)))


@pytest.fixture(scope="module")
def total_decays_df(simulation_state):
    """
    Create total decays dataframe using the same method as the workflow.
    """
    isotopic_mass_fraction = simulation_state.composition.nuclide_mass_fraction
    cell_masses = (simulation_state.volume * simulation_state.density).to(u.g)

    isotope_dicts = create_isotope_dicts(isotopic_mass_fraction, cell_masses)
    inventories_dict = create_inventories_dict(isotope_dicts)

    total_decays = calculate_total_decays(inventories_dict, 86400.0 * u.s)

    return total_decays


@pytest.fixture(scope="module")
def isotope_decay_df(total_decays_df, atomic_dataset):
    """
    Create isotope decay dataframe from total decays and gamma ray lines.
    """
    gamma_ray_lines = atomic_dataset.decay_radiation_data
    isotope_decay_df = create_isotope_decay_df(total_decays_df, gamma_ray_lines)

    return isotope_decay_df


@pytest.fixture(scope="module")
def effective_time_array() -> TransportTimeGrid:
    """Use two equal decay intervals between 0.1 and 1 day."""
    return TransportTimeGrid.from_spacing(0.1, 1.0, "linear", 2)


@pytest.fixture(scope="module")
def cumulative_decays_df(
    simulation_state: SimulationState,
    atomic_dataset: AtomData,
    effective_time_array: TransportTimeGrid,
) -> pd.DataFrame:
    """Compute shell and isotope decays at the grid boundaries in days."""
    isotopic_mass_fraction = simulation_state.composition.nuclide_mass_fraction
    cell_masses = (simulation_state.volume * simulation_state.density).to(u.g)
    gamma_ray_lines = atomic_dataset.decay_radiation_data

    cumulative_decays_df = time_evolve_cumulative_decay(
        isotopic_mass_fraction,
        cell_masses,
        gamma_ray_lines,
        effective_time_array.boundaries,
    )

    return cumulative_decays_df


@pytest.fixture(scope="module")
def packet_source_params(
    simulation_state: SimulationState,
    isotope_decay_df: pd.DataFrame,
    effective_time_array: TransportTimeGrid,
    cumulative_decays_df: pd.DataFrame,
) -> dict[str, object]:
    """Calculate parameters for packet source from simulation state."""
    inner_velocities = simulation_state.v_inner.to("cm/s").value
    outer_velocities = simulation_state.v_outer.to("cm/s").value

    times = effective_time_array.boundaries
    effective_times = effective_time_array.effective_times

    return {
        "cumulative_decays_df": cumulative_decays_df,
        "isotope_decay_df": isotope_decay_df,
        "positronium_fraction": 0.0,
        "inner_velocities": inner_velocities,
        "outer_velocities": outer_velocities,
        "times": times,
        "effective_times": effective_times,
        "base_seed": 1963,
    }


@pytest.fixture(scope="module")
def gamma_ray_source(packet_source_params):
    """Create a new GammaRayPacketSource using workflow data."""
    return GammaRayPacketSource(**packet_source_params)


@pytest.fixture(scope="module")
def legacy_energy_per_packet(gamma_ray_source):
    """Calculate legacy energy per packet from isotope_decay_df."""
    gamma_df = gamma_ray_source.isotope_decay_df[
        gamma_ray_source.isotope_decay_df["radiation"] == "g"
    ]
    total_energy_gamma = gamma_df["decay_energy_erg"].sum()
    n_packets = 300000  # Number of packets to create

    if total_energy_gamma == 0:
        pytest.skip(
            "No gamma ray decays in the time interval, skipping legacy energy calculation."
        )

    return total_energy_gamma / n_packets


@pytest.fixture(scope="module")
def created_packets_data_legacy(
    gamma_ray_source, cumulative_decays_df, legacy_energy_per_packet
):
    """Creates gamma ray packets using legacy energy calculation from isotope_decay_df."""
    n_packets = 300000  # Number of packets to create
    packets = gamma_ray_source.create_packets(
        cumulative_decays_df,
        number_of_packets=n_packets,
        legacy_energy_per_packet=legacy_energy_per_packet,
    )
    return packets, n_packets


@pytest.fixture(scope="module")
def created_packets_data_cumulative(gamma_ray_source, cumulative_decays_df):
    """Creates gamma ray packets using energy calculation from cumulative_decays_df."""
    # Check if there's any gamma ray energy to create packets from
    gamma_df = gamma_ray_source.cumulative_decays_df[
        gamma_ray_source.cumulative_decays_df["radiation"] == "g"
    ]
    total_energy_gamma = gamma_df["decay_energy_erg"].sum()

    if total_energy_gamma == 0:
        pytest.skip(
            "No gamma ray decays in the time interval, skipping packet creation dependent tests."
        )

    n_packets = 300000  # Number of packets to create
    packets = gamma_ray_source.create_packets(
        cumulative_decays_df, number_of_packets=n_packets
    )
    return packets, n_packets


# Attributes to test for GXPacketCollection, with their expected type format
# (name, type_string where '[:]' indicates an array)
GX_COLLECTION_ATTR_TEST = [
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
]


@pytest.mark.parametrize("gx_collection_attr", GX_COLLECTION_ATTR_TEST)
def test_gamma_ray_packet_properties_legacy_energy(
    gx_collection_attr, created_packets_data_legacy, regression_data
):
    """Test properties of the GXPacketCollection using legacy energy calculation from isotope_decay_df."""
    packets, _n_packets = created_packets_data_legacy

    actual_value = getattr(packets, gx_collection_attr)

    # The distinction based on type_str for array vs scalar is removed as per instruction.
    # We now pass actual_value directly to sync_ndarray.
    value_to_sync = actual_value

    # The key argument is removed as per instruction.
    expected_synced_value = regression_data.sync_ndarray(value_to_sync)

    assert_allclose(value_to_sync, expected_synced_value, rtol=1e-7)


@pytest.mark.parametrize("gx_collection_attr", GX_COLLECTION_ATTR_TEST)
def test_gamma_ray_packet_properties_cumulative_energy(
    gx_collection_attr, created_packets_data_cumulative, regression_data
):
    """Test properties of the GXPacketCollection using energy calculation from cumulative_decays_df."""
    packets, _n_packets = created_packets_data_cumulative

    actual_value = getattr(packets, gx_collection_attr)

    # The distinction based on type_str for array vs scalar is removed as per instruction.
    # We now pass actual_value directly to sync_ndarray.
    value_to_sync = actual_value

    # The key argument is removed as per instruction.
    expected_synced_value = regression_data.sync_ndarray(value_to_sync)

    assert_allclose(value_to_sync, expected_synced_value, rtol=1e-7)


def test_gamma_ray_packet_source_creates_packet_seeds(
    created_packets_data_legacy: tuple[GXPacketCollection, int],
) -> None:
    """Test that gamma-ray packet creation stores one seed per packet."""
    packets, n_packets = created_packets_data_legacy

    assert len(packets.packet_seeds) == n_packets
    assert packets.packet_seeds.dtype == np.int64
    assert np.all(packets.packet_seeds >= 0)
    assert np.all(packets.packet_seeds < GammaRayPacketSource.MAX_SEED_VAL)


def test_gamma_ray_packet_source_preserves_seeded_weighted_sampling() -> None:
    """Test deterministic weighted selection without regression data."""
    packet_index = pd.MultiIndex.from_tuples(
        [
            ("Ni56", 0, 0),
            ("Co56", 1, 0),
            ("Fe52", 1, 1),
            ("Co56", 0, 1),
        ],
        names=["isotope", "shell_number", "time_index"],
    )
    cumulative_decays_df = pd.DataFrame(
        {
            "radiation": ["g", "g", "g", "bp"],
            "decay_energy_erg": [1.0, 2.0, 7.0, 100.0],
            "radiation_energy_keV": [100.0, 200.0, 300.0, 400.0],
        },
        index=packet_index,
    )
    packet_source = GammaRayPacketSource(
        cumulative_decays_df=cumulative_decays_df,
        isotope_decay_df=cumulative_decays_df,
        positronium_fraction=0.0,
        inner_velocities=np.array([1.0e8, 2.0e8]),
        outer_velocities=np.array([2.0e8, 3.0e8]),
        times=np.array([1.0e5, 2.0e5]),
        effective_times=np.array([1.5e5, 2.5e5]),
        base_seed=42,
    )

    packets = packet_source.create_packets(cumulative_decays_df, 8)

    np.testing.assert_array_equal(
        packets.source_isotopes,
        ["Fe52", "Fe52", "Fe52", "Fe52", "Co56", "Co56", "Ni56", "Fe52"],
    )
    np.testing.assert_array_equal(packets.shell, [1, 1, 1, 1, 1, 1, 0, 1])
    np.testing.assert_array_equal(packets.time_index, [1, 1, 1, 1, 0, 0, 0, 1])
    np.testing.assert_allclose(
        packets.nu_cmf * H_CGS_KEV,
        [300.0, 300.0, 300.0, 300.0, 200.0, 200.0, 100.0, 300.0],
    )
