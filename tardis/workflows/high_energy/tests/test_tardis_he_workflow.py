from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from pandas.testing import assert_frame_equal, assert_index_equal
from tardisbase.testing.regression_data.regression_data import RegressionData

from tardis.transport.montecarlo.progress_bars import (
    packet_pbar,
    reset_packet_pbar,
)
from tardis.workflows.high_energy.tardis_he_workflow import (
    TARDISHEWorkflow,
    TARDISHEWorkflowResult,
)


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
    """Verify packet-only restart at the final workflow boundary.

    Claim: A completed checkpoint restores packets without replaying any
    past output, and a checkpoint from a different packet seed is rejected.
    Regime: Ten packets with detailed opacity for each ejecta configuration.
    Verification: The resumed run has the same axes and no remaining
    intervals, so every transport tally is exactly zero. Changing only
    the seed must produce an input mismatch.
    """
    params = he_workflow_minimal_run_params | {"number_of_packets": 10}
    checkpoint = tmp_path / "gamma.npz"
    original = he_workflow_instance_session.run(
        **params, checkpoint_path=checkpoint
    )
    resumed = he_workflow_instance_session.run(
        **params, checkpoint_path=checkpoint, resume=True
    )
    assert_frame_equal(
        resumed.decay_radiation, original.decay_radiation, check_exact=True
    )
    for field in original.hdf_properties:
        if field != "decay_radiation":
            expected = getattr(original, field)
            actual = getattr(resumed, field)
            assert actual.index.equals(expected.index)
            assert actual.columns.equals(expected.columns)
            np.testing.assert_array_equal(actual.to_numpy(), 0.0)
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
    he_workflow_result: TARDISHEWorkflowResult,
    regression_data: RegressionData,
    output_he: str,
) -> None:
    """Compare each high-energy workflow output with its stored reference.

    Claim: The time step transport preserves the values and labeled axes.
    Regime: Four ejecta configurations with 30000 packets and 20 time steps.
    Verification: Compare reference values with the existing relative
    tolerance and check row and column labels separately. Float labels
    (energy bins and times) allow last-bit rounding differences between
    NumPy builds; other labels are compared exactly.
    """
    output = getattr(he_workflow_result, output_he)
    expected = regression_data.sync_dataframe(output, key=output_he)
    assert_allclose(output.to_numpy(), expected.to_numpy(), rtol=1e-5)
    assert_index_equal(
        output.index, expected.index, check_exact=False, rtol=1e-12
    )
    assert_index_equal(
        output.columns, expected.columns, check_exact=False, rtol=1e-12
    )
