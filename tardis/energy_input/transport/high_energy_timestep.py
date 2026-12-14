"""Solve and validate an individual high-energy transport interval."""

import numba
import numpy as np

from tardis.energy_input.transport.gamma_packet_loop import (
    gamma_packet_loop,
)
from tardis.energy_input.transport.GXPacket import GXPacketStatus
from tardis.energy_input.transport.high_energy_state import HighEnergyState
from tardis.transport.montecarlo.packets.packet_collections import (
    GX_PACKET_FIELDS,
    GXPacketCollection,
)
from tardis.transport.time_grid import TransportTimeStep


class HighEnergyTimeStepSolver:
    """Propagate and validate high-energy packet transport one step at a time."""

    def __init__(self) -> None:
        """Record the Numba thread count used to reduce estimators."""
        self.nthreads = numba.get_num_threads()

    def solve(
        self, transport_state: HighEnergyState, interval: TransportTimeStep
    ) -> HighEnergyState:
        """Propagate a time step on trial copies and commit after validation.

        Parameters
        ----------
        transport_state : HighEnergyState
            Packets, tracker and estimators at the interval start. They are
            replaced by the trial values only after every check passes, so a
            failed validation leaves them unchanged.
        interval : TransportTimeStep
            Physical lab-frame interval in seconds.

        Returns
        -------
        HighEnergyState
            State advanced through the time step.
        """
        time_idx = interval.idx
        if numba.get_num_threads() != self.nthreads:
            raise ValueError(
                "High-energy transport requires a fixed Numba thread count."
            )
        solved_packets = transport_state.packet_collection
        active = np.flatnonzero(
            (solved_packets.time_index <= time_idx)
            & (solved_packets.status == GXPacketStatus.IN_PROCESS)
        )
        if not active.size:
            return transport_state

        # Transport never writes packet identity or emission fields, so the
        # trial shares them with the solved packets.
        packets = GXPacketCollection(
            *(
                getattr(solved_packets, field)
                if field in ("time_index", "source_isotopes", "packet_seeds")
                else getattr(solved_packets, field).copy()
                for field in GX_PACKET_FIELDS
            )
        )
        estimators = transport_state.estimators.copy()
        records = transport_state.packet_tracker.records.copy()
        solved_step_estimators = transport_state.estimators.for_time_step(
            time_idx
        )
        step_estimators = estimators.for_time_step(time_idx)
        gamma_packet_loop(
            packets,
            active,
            interval,
            transport_state.geometry_state_numba,
            transport_state.opacity_state_numba.for_interval(time_idx),
            transport_state.energy_bins,
            step_estimators,
            records,
        )
        for field, values in step_estimators._asdict().items():
            if not np.isfinite(values).all():
                raise ValueError(
                    f"Nonfinite high-energy tally in {field} at step {time_idx}."
                )

        if not np.isfinite(records[active]).all():
            raise ValueError(
                f"Nonfinite high-energy packet diagnostics at step {time_idx}."
            )
        active_status = packets.status[active]
        active_time_start = packets.time_start[active]
        if np.any(
            active_time_start[active_status == GXPacketStatus.IN_PROCESS]
            != interval.end
        ):
            raise ValueError(
                f"In process packet times differ from time boundary {time_idx + 1}."
            )
        expected_energy = (
            solved_step_estimators.total_energy
            + step_estimators.energy_deposited_gamma
            - solved_step_estimators.energy_deposited_gamma
        )
        if not np.allclose(
            step_estimators.total_energy, expected_energy, rtol=1e-12, atol=0.0
        ):
            raise ValueError(
                f"Inconsistent deposited energy at time step {time_idx}."
            )

        transport_state.packet_collection = packets
        transport_state.estimators = estimators
        transport_state.packet_tracker.records = records
        return transport_state
