"""
Test file primarily to test the partial absorbing markov chain implementation.
Checks hybrid blocks against the fully expliict macro atom.
"""

import numpy as np
import numpy.typing as npt
import pandas as pd
import pytest
from numba import njit

from tardis.opacities.continuum.continuum_state_numba import (
    ContinuumOpacityStateNumba,
)
from tardis.opacities.macro_atom.absorbing_markov_chain import (
    create_absorbing_probs,
)
from tardis.opacities.opacity_state_numba import OpacityStateNumba
from tardis.transport.montecarlo.macro_atom import macro_atom_interaction_iip


@njit
def sample_emissions(
    opacity: OpacityStateNumba,
    continuum: ContinuumOpacityStateNumba,
    activation: int,
    count: int,
    seed: int,
) -> npt.NDArray[np.int64]:
    """Draw independent packets through the production compiled interaction."""
    np.random.seed(seed)
    outcomes = np.zeros(3, dtype=np.int64)
    for _ in range(count):
        channel, _ = macro_atom_interaction_iip(
            activation, 0, opacity, continuum
        )
        outcomes[channel] += 1
    return outcomes


@pytest.fixture(
    params=[
        ("full", False, False),
        ("partial", False, False),
        ("partial", True, False),
        ("partial", False, True),
        ("partial", True, True),
        ("explicit", False, False),
    ]
)
def two_visit_state(request: pytest.FixtureRequest) -> tuple:
    """H visits k/i, with thermal emission and re-entry through unselected He."""
    mode, include_thermal_pool, include_ionization_pool = request.param
    metadata = pd.DataFrame(
        {
            "source_level_idx": [0, 0, 1, 2, 2, 3, 3, 4, 5, 6],
            "destination_level_idx": [1, -1, 2, 5, -1, 4, -1, -1, 6, 3],
            "transition_type": [1, -1, 11, 22, -21, 1, -7, -1, 3, 1],
            "source": [(1, 0, 0)] * 2
            + [(1, 0, 1), ("k", -99, -99), ("k", -99, -99)]
            + [(1, 1, 0)] * 2
            + [(1, 1, 1), ("i", -99, -99), (2, 0, 0)],
        }
    )
    result = create_absorbing_probs(
        pd.DataFrame([0.5, 0.5, 1.0, 0.75, 0.25, 0.5, 0.5, 1.0, 1.0, 1.0]),
        metadata,
        mode=mode,
        elements=["H"] if mode == "partial" else [],
        include_thermal_pool=include_thermal_pool,
        include_ionization_pool=include_ionization_pool,
    )
    residual = result.residual_probabilities.to_numpy(copy=True)
    totals = np.bincount(metadata.source_level_idx, weights=residual[:, 0])
    np.divide(
        residual[:, 0],
        totals[metadata.source_level_idx],
        out=residual[:, 0],
        where=totals[metadata.source_level_idx] != 0,
    )
    opacity = OpacityStateNumba(
        electron_density=np.ones(1),
        t_electrons=np.ones(1),
        line_list_nu=np.ones(1),
        tau_sobolev=np.ones((1, 1)),
        transition_probabilities=residual,
        line2macro_level_upper=np.array([0], dtype=np.int64),
        macro_block_edge_index=np.array([0, 2, 3, 5, 7, 8, 9, 10], dtype=np.int64),
        transition_type=metadata.transition_type.to_numpy(dtype=np.int64, copy=True),
        destination_level_id=metadata.destination_level_idx.to_numpy(dtype=np.int64),
        transition_line_id=np.array([0, 0, 0, 0, 2, 0, 1, 2, 0, 0], dtype=np.int64),
    )
    continuum = ContinuumOpacityStateNumba(
        bf_threshold_list_nu=np.ones(1),
        p_fb_deactivation=np.ones((1, 1)),
        photo_ion_nu_threshold_mins=np.ones(1),
        photo_ion_nu_threshold_maxs=np.ones(1),
        photo_ion_block_references=np.array([0, 1], dtype=np.int64),
        chi_bf=np.ones((1, 1)),
        x_sect=np.ones(1),
        phot_nus=np.ones(1),
        ff_opacity_factor=np.ones(1),
        emissivities=np.ones((1, 1)),
        photo_ion_activation_idx=np.array([5], dtype=np.int64),
        k_packet_idx=2,
        absorbing_markov_probabilities=result.matrix,
        macro_level_to_reduced_idx=result.macro_level_to_reduced_idx,
        reduced_to_macro_level_idx=result.reduced_to_macro_level_idx,
    )
    return opacity, continuum


def test_compiled_reentry_emission_distribution(two_visit_state: tuple) -> None:
    """Check emission outcomes when packets leave and return to reduced states.

    Packets can emit from the thermal pool, or pass through the ionization
    pool and helium before returning to hydrogen. Every reduction mode and
    pool selection should give the same emission mix: 50%, 18.75%, and 31.25%
    across the three channels. Also check packets starting in either pool.
    Allow for the random variation expected from a finite sample of packets.
    """
    opacity, continuum = two_visit_state
    count = 60000
    expected = np.array([0.5, 0.1875, 0.3125])
    actual = sample_emissions(opacity, continuum, 0, count, 1741) / count
    assert np.all(
        np.abs(actual - expected)
        <= 6 * np.sqrt(expected * (1 - expected) / count)
    ), actual
    # A k activation can emit directly; i goes through He before re-entering H.
    for activation, pool_expected in (
        (2, np.array([0.0, 0.375, 0.625])),
        (5, np.array([0.0, 0.5, 0.5])),
    ):
        pool_outcomes = (
            sample_emissions(opacity, continuum, activation, 20000, 972) / 20000
        )
        np.testing.assert_allclose(
            pool_outcomes,
            pool_expected,
            atol=6 * np.sqrt(0.25 / 20000),
            rtol=0,
        )
    assert macro_atom_interaction_iip.nopython_signatures
