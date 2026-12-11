import threading
import time

import numpy as np
import pandas as pd
import pytest
import scipy

from tardis.opacities.macro_atom import absorbing_markov_chain
from tardis.opacities.macro_atom.absorbing_markov_chain import (
    create_absorbing_probs,
)


def _create_absorbing_probs_reference(
    transition_probabilities: pd.DataFrame, metadata: pd.DataFrame
) -> tuple[np.ndarray, pd.DataFrame]:
    """Calculate absorbing probabilities using the full diagonal RHS method.

    Parameters
    ----------
    transition_probabilities : pandas.DataFrame
        Transition probabilities for each cell.
    metadata : pandas.DataFrame
        Transition metadata with source and destination level indices.

    Returns
    -------
    tuple[numpy.ndarray, pandas.DataFrame]
        Reference absorbing probability matrix and deactivating probabilities.
    """
    num_cells = transition_probabilities.shape[1]
    num_states = len(metadata.source.unique())
    internal_mask = metadata.transition_type >= 0
    internal_jump_probs = transition_probabilities[internal_mask]

    absorbing_probability_matrix = np.zeros((num_cells, num_states, num_states))
    rows = metadata[internal_mask].source_level_idx.to_numpy()
    cols = metadata[internal_mask].destination_level_idx.to_numpy()
    for cell in range(num_cells):
        internal_jump_matrix = scipy.sparse.coo_matrix(
            (internal_jump_probs.iloc[:, cell].to_numpy(), (rows, cols)),
            shape=(num_states, num_states),
        )
        identity_minus_q = (
            scipy.sparse.identity(num_states) - internal_jump_matrix
        ).tocsc()
        deactivation_row = np.asarray(
            internal_jump_matrix.sum(axis=1)
        ).flatten()
        rhs = np.diag(1 - deactivation_row)
        absorbing_probability_matrix[cell] = scipy.sparse.linalg.spsolve(
            identity_minus_q, rhs
        )

    deactivating_probs = transition_probabilities.copy()
    deactivating_probs[internal_mask] *= 0
    return absorbing_probability_matrix, deactivating_probs


def test_create_absorbing_probs_matches_full_diagonal_solve() -> None:
    """Compare production absorbing probabilities with the reference solve."""
    metadata = pd.DataFrame(
        {
            "source": [
                (1, 1, 0),
                (1, 1, 0),
                (1, 1, 1),
                (1, 1, 1),
                ("k", -99, -99),
                ("k", -99, -99),
            ],
            "destination": [
                (1, 1, 1),
                ("k", -99, -99),
                (1, 1, 0),
                ("k", -99, -99),
                (1, 1, 0),
                ("k", -99, -99),
            ],
            "transition_type": [1, -1, 1, -1, 1, -1],
            "source_level_idx": [0, 0, 1, 1, 2, 2],
            "destination_level_idx": [1, 2, 0, 2, 0, 2],
        }
    )
    transition_probabilities = pd.DataFrame(
        np.array(
            [
                [0.20, 0.15, 0.10],
                [0.80, 0.85, 0.90],
                [0.35, 0.25, 0.45],
                [0.65, 0.75, 0.55],
                [0.00, 0.00, 0.00],
                [1.00, 1.00, 1.00],
            ]
        )
    )

    result = create_absorbing_probs(transition_probabilities, metadata)
    expected_matrix, expected_deactivating_probs = (
        _create_absorbing_probs_reference(transition_probabilities, metadata)
    )

    np.testing.assert_allclose(result.matrix, expected_matrix, rtol=1e-14)
    pd.testing.assert_frame_equal(
        result.residual_probabilities, expected_deactivating_probs
    )


def test_create_absorbing_probs_serializes_superlu_solve(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verify multi-threaded absorbing solves match serial and serialize LU.solve.

    Parameters
    ----------
    monkeypatch : pytest.MonkeyPatch
        Pytest fixture for wrapping ``splu`` cleanly.
    """
    metadata = pd.DataFrame(
        {
            "source": [
                (1, 1, 0),
                (1, 1, 0),
                (1, 1, 1),
                (1, 1, 1),
                ("k", -99, -99),
                ("k", -99, -99),
            ],
            "destination": [
                (1, 1, 1),
                ("k", -99, -99),
                (1, 1, 0),
                ("k", -99, -99),
                (1, 1, 0),
                ("k", -99, -99),
            ],
            "transition_type": [1, -1, 1, -1, 1, -1],
            "source_level_idx": [0, 0, 1, 1, 2, 2],
            "destination_level_idx": [1, 2, 0, 2, 0, 2],
        }
    )
    transition_probabilities = pd.DataFrame(
        np.array(
            [
                [0.20, 0.15, 0.10, 0.25],
                [0.80, 0.85, 0.90, 0.75],
                [0.35, 0.25, 0.45, 0.30],
                [0.65, 0.75, 0.55, 0.70],
                [0.00, 0.00, 0.00, 0.00],
                [1.00, 1.00, 1.00, 1.00],
            ]
        )
    )
    serial = create_absorbing_probs(
        transition_probabilities, metadata, max_workers=1
    )

    real_splu = scipy.sparse.linalg.splu
    state_lock = threading.Lock()
    active_solves = 0
    max_concurrent_solves = 0
    solve_calls = 0

    class TrackedLU:
        """Wrapper around SuperLU that tracks concurrent solve calls."""

        def __init__(self, lu: scipy.sparse.linalg.SuperLU) -> None:
            self._lu = lu

        def solve(self, rhs: np.ndarray) -> np.ndarray:
            nonlocal active_solves, max_concurrent_solves, solve_calls
            with state_lock:
                active_solves += 1
                solve_calls += 1
                max_concurrent_solves = max(
                    max_concurrent_solves, active_solves
                )
            try:
                time.sleep(0.01)
                return self._lu.solve(rhs)
            finally:
                with state_lock:
                    active_solves -= 1

    monkeypatch.setattr(
        absorbing_markov_chain,
        "splu",
        lambda *args, **kwargs: TrackedLU(real_splu(*args, **kwargs)),
    )

    parallel = create_absorbing_probs(
        transition_probabilities, metadata, max_workers=4
    )

    assert solve_calls == transition_probabilities.shape[1]
    assert max_concurrent_solves == 1
    np.testing.assert_allclose(parallel.matrix, serial.matrix, rtol=1e-14)
