from pathlib import Path

import pytest
from numpy.testing import assert_allclose
from pandas.testing import assert_frame_equal

from tardis.transport.montecarlo.progress_bars import (
    packet_pbar,
    reset_packet_pbar,
)
from tardis.workflows.high_energy.tardis_he_workflow import TARDISHEWorkflow


@pytest.fixture(scope="session")
def he_workflow_instance_session(atomic_dataset, he_test_configs):
    """Create a TARDISHEWorkflow instance for testing (session-scoped)."""
    return TARDISHEWorkflow(atomic_dataset, he_test_configs, config_type="csvy")


@pytest.fixture(scope="session")
def he_workflow_minimal_run_params():
    """Minimal parameters for HE workflow run."""
    return {
        "time_start": 2.0,
        "time_end": 100.0,
        "number_of_packets": int(3e4),
        "time_steps": 20,
        "time_space": "log",
        "seed": 1993,
        "fp": 1.0,
        "spectrum_bins": 1000,
        "grey_opacity": -1,
    }


@pytest.fixture(scope="session")
def he_workflow_result(
    he_workflow_instance_session, he_workflow_minimal_run_params
):
    """Run the HE workflow once and cache the result for multiple tests."""
    return he_workflow_instance_session.run(**he_workflow_minimal_run_params)


def test_he_workflow_initializes_packet_progress_bar(
    he_workflow_instance_session: TARDISHEWorkflow,
    he_workflow_minimal_run_params: dict[str, object],
) -> None:
    """Initialize packet progress for each HE transport run."""
    run_params = he_workflow_minimal_run_params | {"number_of_packets": 10}
    reset_packet_pbar(1)

    he_workflow_instance_session.run(**run_params)

    assert packet_pbar.total == run_params["number_of_packets"]
    assert packet_pbar.n == run_params["number_of_packets"]


def test_he_workflow_resumes_checkpoint(
    he_workflow_instance_session: TARDISHEWorkflow,
    he_workflow_minimal_run_params: dict[str, object],
    tmp_path: Path,
) -> None:
    """Verify the workflow's checkpoint and input matching contract.

    Claim: The workflow restores committed outputs for the original inputs
    and rejects a checkpoint when the packet source seed is different.
    Regime: Ten packets with detailed opacity for each of the four ejecta
    configurations, resumed from a completed run in the same environment.
    Verification: Use the original run as a reproducibility reference.
    Compare all data frames, including their labels, exactly. Then change
    only the seed and require the input mismatch error.
    """
    params = he_workflow_minimal_run_params | {"number_of_packets": 10}
    checkpoint = tmp_path / "gamma.npz"
    original = he_workflow_instance_session.run(
        **params, checkpoint_path=checkpoint
    )
    resumed = he_workflow_instance_session.run(
        **params, checkpoint_path=checkpoint, resume=True
    )
    for field in original.hdf_properties:
        assert_frame_equal(
            getattr(resumed, field), getattr(original, field), check_exact=True
        )
    with pytest.raises(ValueError, match="does not match"):
        he_workflow_instance_session.run(
            **(params | {"seed": 1994}), checkpoint_path=checkpoint, resume=True
        )


@pytest.mark.parametrize(
    "output_he",
    [
        "escape_energy",
        "escape_energy_cosi",
        "packets_escaped",
        "gamma_ray_deposited_energy",
        "gamma_ray_deposition_estimator",
        "total_deposited_energy",
        "positron_energy",
    ],
)
def test_he_workflow_all_outputs_regression(
    he_workflow_result, regression_data, output_he
):
    """
    Test each main HE workflow output (DataFrame) against regression data.
    """
    output = getattr(he_workflow_result, output_he)
    expected = regression_data.sync_dataframe(output, key=output_he)
    assert_allclose(output.to_numpy(), expected.to_numpy(), rtol=1e-5)
