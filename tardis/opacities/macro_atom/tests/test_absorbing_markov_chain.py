import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import numpy.typing as npt
import pandas as pd
import pytest
import scipy
from scipy import sparse

from tardis.opacities.macro_atom import absorbing_markov_chain
from tardis.opacities.macro_atom.absorbing_markov_chain import (
    create_absorbing_probs,
    solve_cell_full,
    solve_cell_partial,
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


def _build_multicell_stochastic_network(
    num_cells: int = 4,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Create a valid multi-cell H/He/k macro-atom transition network.

    Parameters
    ----------
    num_cells : int, optional
        Number of plasma cells to generate. Defaults to 4.

    Returns
    -------
    tuple[pandas.DataFrame, pandas.DataFrame]
        Normalized transition probabilities and transition metadata.
    """
    metadata = pd.DataFrame(
        {
            "source": [
                (1, 1, 0),
                (1, 1, 0),
                (1, 1, 0),
                (1, 1, 1),
                (1, 1, 1),
                (1, 1, 1),
                (2, 0, 0),
                (2, 0, 0),
                ("k", -99, -99),
                ("k", -99, -99),
            ],
            "destination": [
                (1, 1, 1),
                (2, 0, 0),
                ("r", -99, -99),
                (1, 1, 0),
                ("k", -99, -99),
                ("r", -99, -99),
                (1, 1, 0),
                ("r", -99, -99),
                (1, 1, 0),
                ("r", -99, -99),
            ],
            "transition_type": [1, 1, -1, 1, 11, -1, 1, -1, 21, -20],
            "source_level_idx": [0, 0, 0, 1, 1, 1, 2, 2, 3, 3],
            "destination_level_idx": [1, 2, -1, 0, 3, -1, 0, -1, 0, -1],
        }
    )
    rng = np.random.default_rng(2026)
    columns = {}
    for cell in range(num_cells):
        raw = rng.uniform(0.1, 1.0, size=len(metadata))
        probs = pd.Series(raw, dtype=np.float64)
        totals = probs.groupby(metadata.source_level_idx).transform("sum")
        columns[cell] = (probs / totals).to_numpy()
    return pd.DataFrame(columns), metadata


def _install_superlu_concurrency_probe(
    monkeypatch: pytest.MonkeyPatch,
    hold_seconds: float = 0.02,
) -> dict[str, int]:
    """Wrap SuperLU factorization and solve to detect overlapping calls.

    Parameters
    ----------
    monkeypatch : pytest.MonkeyPatch
        Pytest monkeypatch fixture.
    hold_seconds : float, optional
        Brief dwell inside each SuperLU phase so overlapping threads collide.

    Returns
    -------
    dict[str, int]
        Counters recording peak concurrent calls and total calls.
    """
    real_splu = absorbing_markov_chain.splu
    probe_lock = threading.Lock()
    stats = {"active": 0, "max_concurrent": 0, "calls": 0}

    def enter_superlu() -> None:
        with probe_lock:
            stats["active"] += 1
            stats["calls"] += 1
            stats["max_concurrent"] = max(
                stats["max_concurrent"], stats["active"]
            )

    def exit_superlu() -> None:
        with probe_lock:
            stats["active"] -= 1

    class _TrackedSuperLU:
        def __init__(self, factor: object) -> None:
            self._factor = factor

        def solve(
            self, rhs: npt.NDArray[np.float64]
        ) -> npt.NDArray[np.float64]:
            enter_superlu()
            try:
                time.sleep(hold_seconds)
                return self._factor.solve(rhs)
            finally:
                exit_superlu()

    def tracked_splu(*args: object, **kwargs: object) -> _TrackedSuperLU:
        enter_superlu()
        try:
            time.sleep(hold_seconds)
            factor = real_splu(*args, **kwargs)
        finally:
            exit_superlu()
        return _TrackedSuperLU(factor)

    monkeypatch.setattr(absorbing_markov_chain, "splu", tracked_splu)
    return stats


@pytest.mark.parametrize(
    ("mode", "elements"),
    [
        ("full", ()),
        ("partial", ("H",)),
    ],
)
def test_create_absorbing_probs_serializes_superlu_with_max_workers(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    mode: str,
    elements: tuple[str, ...],
) -> None:
    """Verify multi-worker requests never overlap SuperLU calls and match serial."""
    transition_probabilities, metadata = _build_multicell_stochastic_network(
        num_cells=4
    )
    serial = create_absorbing_probs(
        transition_probabilities,
        metadata,
        mode=mode,
        elements=elements,
        max_workers=1,
    )

    stats = _install_superlu_concurrency_probe(monkeypatch)
    with caplog.at_level(
        logging.WARNING, logger=absorbing_markov_chain.__name__
    ):
        result = create_absorbing_probs(
            transition_probabilities,
            metadata,
            mode=mode,
            elements=elements,
            max_workers=4,
        )

    assert stats["calls"] == 8
    assert stats["max_concurrent"] == 1
    assert any("serially" in record.message for record in caplog.records)
    np.testing.assert_array_equal(result.matrix, serial.matrix)
    pd.testing.assert_frame_equal(
        result.residual_probabilities, serial.residual_probabilities
    )


def test_solve_cell_functions_serialize_concurrent_superlu_calls(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verify direct concurrent calls to solve_cell_* serialize SuperLU."""
    rng = np.random.default_rng(7)
    internal_matrices: list[sparse.coo_matrix] = []
    exit_rate_vectors: list[npt.NDArray[np.float64]] = []
    for _ in range(4):
        dense = rng.uniform(0.0, 0.2, size=(6, 6))
        np.fill_diagonal(dense, 0.0)
        internal_matrices.append(sparse.coo_matrix(dense))
        exit_rate_vectors.append(1.0 - dense.sum(axis=1))

    expected_full = [solve_cell_full(mat) for mat in internal_matrices]
    expected_partial = [
        solve_cell_partial(mat, rates)
        for mat, rates in zip(internal_matrices, exit_rate_vectors, strict=True)
    ]

    stats = _install_superlu_concurrency_probe(monkeypatch)
    with ThreadPoolExecutor(max_workers=4) as executor:
        actual_full = list(executor.map(solve_cell_full, internal_matrices))
        actual_partial = list(
            executor.map(
                solve_cell_partial, internal_matrices, exit_rate_vectors
            )
        )

    assert stats["calls"] == 16
    assert stats["max_concurrent"] == 1
    for actual, expected in zip(actual_full, expected_full, strict=True):
        np.testing.assert_array_equal(actual, expected)
    for actual, expected in zip(actual_partial, expected_partial, strict=True):
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize(
    "corrupted_value",
    [-0.156, 1.08, np.nan, np.inf, -np.inf],
)
def test_create_absorbing_probs_rejects_corrupted_probabilities(
    monkeypatch: pytest.MonkeyPatch,
    corrupted_value: float,
) -> None:
    """Verify corrupted SuperLU solutions raise ValueError instead of passing silently."""
    transition_probabilities, metadata = _build_multicell_stochastic_network(
        num_cells=2
    )
    real_splu = absorbing_markov_chain.splu

    class _CorruptedSuperLU:
        def __init__(self, factor: object) -> None:
            self._factor = factor

        def solve(
            self, rhs: npt.NDArray[np.float64]
        ) -> npt.NDArray[np.float64]:
            result = self._factor.solve(rhs)
            result[0, 0] = corrupted_value
            return result

    def corrupted_splu(*args: object, **kwargs: object) -> _CorruptedSuperLU:
        return _CorruptedSuperLU(real_splu(*args, **kwargs))

    monkeypatch.setattr(absorbing_markov_chain, "splu", corrupted_splu)
    with pytest.raises(ValueError, match="Absorbing Markov chain solve"):
        create_absorbing_probs(transition_probabilities, metadata, mode="full")


def test_solve_cell_allows_roundoff_and_signed_coefficients(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verify tiny float roundoff and signed algebraic inputs remain accepted."""
    internal_matrix = sparse.coo_matrix(
        np.array([[0.0, 0.2], [0.3, 0.0]], dtype=np.float64)
    )
    real_splu = absorbing_markov_chain.splu

    class _RoundoffSuperLU:
        def __init__(self, factor: object) -> None:
            self._factor = factor

        def solve(
            self, rhs: npt.NDArray[np.float64]
        ) -> npt.NDArray[np.float64]:
            result = self._factor.solve(rhs)
            result[0, 0] = -1e-12
            result[1, 1] = 1.0 + 1e-12
            return result

    monkeypatch.setattr(
        absorbing_markov_chain,
        "splu",
        lambda *args, **kwargs: _RoundoffSuperLU(real_splu(*args, **kwargs)),
    )
    result = solve_cell_full(internal_matrix)
    assert result[0, 0] == -1e-12
    assert result[1, 1] == 1.0 + 1e-12

    monkeypatch.setattr(absorbing_markov_chain, "splu", real_splu)
    signed_matrix = sparse.coo_matrix(
        np.array([[0.0, 0.1, -0.1], [0.0, 0.0, 0.5], [0.0, 0.0, 0.0]])
    )
    signed_solution = solve_cell_partial(
        signed_matrix, np.array([1.0, 0.5, 1.0], dtype=np.float64)
    )
    assert signed_solution[0, 2] < 0.0

    class _NaNSuperLU:
        def solve(
            self, rhs: npt.NDArray[np.float64]
        ) -> npt.NDArray[np.float64]:
            out = np.zeros_like(rhs)
            out[0, 0] = np.nan
            return out

    monkeypatch.setattr(
        absorbing_markov_chain,
        "splu",
        lambda *args, **kwargs: _NaNSuperLU(),
    )
    with pytest.raises(ValueError, match="non-finite"):
        solve_cell_partial(
            signed_matrix, np.array([1.0, 0.5, 1.0], dtype=np.float64)
        )


def test_create_absorbing_probs_multicell_parity_across_workers(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Verify multi-cell full and partial solves match serial across worker counts."""
    rng = np.random.default_rng(123)
    num_states = 24
    num_cells = 6
    rows = []
    for src in range(num_states):
        elem = 1 if src < 12 else 2
        level = src if src < 12 else src - 12
        for offset in (1, 2, 3):
            dst = (src + offset) % num_states
            rows.append((src, dst, 1, (elem, 0, level)))
        rows.append((src, -1, -1, (elem, 0, level)))
    metadata = pd.DataFrame(
        rows,
        columns=[
            "source_level_idx",
            "destination_level_idx",
            "transition_type",
            "source",
        ],
    )
    prob_cols = {}
    for cell in range(num_cells):
        raw = rng.uniform(0.05, 1.0, size=len(metadata))
        series = pd.Series(raw, dtype=np.float64)
        prob_cols[cell] = (
            series / series.groupby(metadata.source_level_idx).transform("sum")
        ).to_numpy()
    probabilities = pd.DataFrame(prob_cols)

    with caplog.at_level(
        logging.WARNING, logger=absorbing_markov_chain.__name__
    ):
        serial_full = create_absorbing_probs(
            probabilities, metadata, mode="full", max_workers=1
        )
    assert not caplog.records

    multi_full = create_absorbing_probs(
        probabilities, metadata, mode="full", max_workers=4
    )
    np.testing.assert_array_equal(multi_full.matrix, serial_full.matrix)
    assert np.all(np.isfinite(multi_full.matrix))
    assert multi_full.matrix.min() >= -1e-12
    assert multi_full.matrix.max() <= 1.0 + 1e-12
    np.testing.assert_allclose(
        multi_full.matrix.sum(axis=2), 1.0, rtol=1e-13, atol=1e-13
    )

    serial_partial = create_absorbing_probs(
        probabilities,
        metadata,
        mode="partial",
        elements=("H",),
        max_workers=1,
    )
    multi_partial = create_absorbing_probs(
        probabilities,
        metadata,
        mode="partial",
        elements=("H",),
        max_workers=4,
    )
    np.testing.assert_array_equal(multi_partial.matrix, serial_partial.matrix)
    assert multi_partial.matrix.min() >= -1e-12
    assert multi_partial.matrix.max() <= 1.0 + 1e-12
    np.testing.assert_allclose(
        multi_partial.matrix.sum(axis=2), 1.0, rtol=1e-13, atol=1e-13
    )
