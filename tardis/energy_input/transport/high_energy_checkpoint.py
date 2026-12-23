"""Save and load complete high-energy transport states at solved boundaries."""

import logging
from pathlib import Path

import numba
import numpy as np

import tardis
from tardis.energy_input.transport.high_energy_state import HighEnergyState
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.packets.packet_collections import (
    GX_PACKET_FIELDS,
    GXPacketCollection,
)
from tardis.transport.time_dependence import TransportBoundary

logger = logging.getLogger(__name__)

CHECKPOINT_SCHEMA_VERSION = 1


def save_high_energy_checkpoint(
    path: Path, boundary: TransportBoundary[HighEnergyState]
) -> None:
    """Save the solved transport state and its provenance.

    The archive is written next to `path` and then renamed over it, so an
    interrupted write leaves the previous checkpoint intact.

    Parameters
    ----------
    path : pathlib.Path
        Destination of the checkpoint.
    boundary : TransportBoundary
        Solved boundary with its packets, estimators, and tracker records.
    """
    state = boundary.state
    entries = {
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "tardis_version": tardis.__version__,
        "numba_threads": numba.get_num_threads(),
        "boundary_idx": boundary.idx,
        "time_boundaries": state.time_grid.boundaries,
        "effective_times": state.time_grid.effective_times,
        "energy_bins": state.energy_bins,
        "tracker_records": state.packet_tracker.records,
    }
    entries.update(
        (field, getattr(state.packet_collection, field))
        for field in GX_PACKET_FIELDS
    )
    entries.update(
        (f"estimator_{field}", values)
        for field, values in state.estimators._asdict().items()
    )
    partial_path = path.with_name(f"{path.name}.partial")
    with partial_path.open("wb") as checkpoint:
        np.savez(checkpoint, **entries)
    partial_path.replace(path)


def load_high_energy_checkpoint(
    path: Path, state: HighEnergyState
) -> TransportBoundary[HighEnergyState]:
    """Restore a solved boundary for the prepared run inputs.

    Parameters
    ----------
    path : pathlib.Path
        File produced by `save_high_energy_checkpoint`.
    state : HighEnergyState
        Prepared state that supplies the geometry and opacities. It is not
        modified.

    Returns
    -------
    TransportBoundary
        Restored state with the saved packets, estimators, and tracker
        records.

    Raises
    ------
    ValueError
        If the schema version, time grid, or spectrum energy bins differ
        from the prepared run.
    """
    with np.load(path, allow_pickle=False) as archive:
        if archive["schema_version"].item() != CHECKPOINT_SCHEMA_VERSION:
            raise ValueError(
                "High-energy checkpoint schema version "
                f"{archive['schema_version'].item()} is not "
                f"{CHECKPOINT_SCHEMA_VERSION}."
            )
        if not (
            np.array_equal(
                archive["time_boundaries"], state.time_grid.boundaries
            )
            and np.array_equal(
                archive["effective_times"], state.time_grid.effective_times
            )
        ):
            raise ValueError(
                "High-energy checkpoint time boundary grid differs from the "
                "prepared grid."
            )
        if not np.array_equal(archive["energy_bins"], state.energy_bins):
            raise ValueError(
                "High-energy checkpoint energy bins differ from the prepared "
                "spectrum grid."
            )
        # Continuation is only bitwise identical in the same environment.
        if archive["tardis_version"].item() != tardis.__version__:
            logger.warning(
                "High-energy checkpoint was written by TARDIS %s.",
                archive["tardis_version"].item(),
            )
        if archive["numba_threads"].item() != numba.get_num_threads():
            logger.warning(
                "High-energy checkpoint was written with %s Numba threads.",
                archive["numba_threads"].item(),
            )
        restored = HighEnergyState(
            GXPacketCollection(*(archive[field] for field in GX_PACKET_FIELDS)),
            state.geometry_state_numba,
            state.opacity_state_numba,
            state.time_grid,
            state.energy_bins,
            HighEnergyEstimators._make(
                archive[f"estimator_{field}"]
                for field in HighEnergyEstimators._fields
            ),
        )
        restored.packet_tracker.records[...] = archive["tracker_records"]
        return TransportBoundary(archive["boundary_idx"].item(), restored)
