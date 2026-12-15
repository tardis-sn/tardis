"""Tests for packet interaction analysis."""

import numpy as np
import numpy.testing as npt
import pandas as pd

from tardis.analysis import LastLineInteraction


def test_count_last_interactions_by_line_id() -> None:
    """Count repeated packet interactions with nonconsecutive line IDs."""
    line_index = pd.MultiIndex.from_tuples(
        [(14, 1, 0, 1), (14, 1, 1, 2)],
        names=[
            "atomic_number",
            "ion_number",
            "level_number_lower",
            "level_number_upper",
        ],
    )
    lines = pd.DataFrame(
        {"line_id": [101, 907], "wavelength": [5000.0, 6000.0]},
        index=line_index,
    )

    interactions = LastLineInteraction(
        last_line_interaction_in_id=np.array([0, 0, 1]),
        last_line_interaction_out_id=np.array([1, 1, 0]),
        last_line_interaction_shell_id=np.zeros(3, dtype=np.int64),
        output_nu=np.array([5e14, 5e14, 6e14]),
        input_nu=np.array([6e14, 6e14, 5e14]),
        lines=lines,
    )

    npt.assert_array_equal(
        interactions.last_line_in_table["wavelength"], [5000.0, 5000.0, 6000.0]
    )
    npt.assert_array_equal(interactions.last_line_in_table["count"], [2, 2, 1])
    npt.assert_array_equal(
        interactions.last_line_out_table["wavelength"], [6000.0, 6000.0, 5000.0]
    )
    npt.assert_array_equal(interactions.last_line_out_table["count"], [2, 2, 1])
