"""Solve and validate an individual high-energy transport interval."""

import numba
import numpy as np

from tardis.energy_input.transport.gamma_packet_loop import (
    gamma_packet_loop,
)
from tardis.energy_input.transport.GXPacket import GXPacketStatus
from tardis.energy_input.transport.high_energy_state import (
    HEPacketUpdates,
    HighEnergyState,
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
        """Propagate a time step and apply updates after validation.

        Parameters
        ----------
        solved : HighEnergyState
            Committed packets, tracker and estimators at the interval start.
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
                "High-energy evolution requires a fixed Numba thread count."
            )
        packets = transport_state.packet_collection
        active = np.flatnonzero(
            (packets.time_index <= time_idx)
            & (packets.status == GXPacketStatus.IN_PROCESS)
        )
        if not active.size:
            return transport_state

        packet_updates = HEPacketUpdates.allocate(packets, active.size)
        current_step_estimators = transport_state.estimators.for_time_step(
            time_idx
        )
        step_estimators = current_step_estimators.copy()
        diagnostics = transport_state.packet_tracker.records[active]
        gamma_packet_loop(
            packets,
            active,
            interval,
            transport_state.geometry_state_numba,
            transport_state.opacity_state_numba.for_interval(time_idx),
            transport_state.energy_bins,
            step_estimators,
            diagnostics,
            packet_updates,
        )
        for field, values in step_estimators._asdict().items():
            if not np.isfinite(values).all():
                raise ValueError(
                    f"Nonfinite high-energy tally in {field} at step {time_idx}."
                )

        if not np.isfinite(diagnostics).all():
            raise ValueError(
                f"Nonfinite high-energy packet diagnostics at step {time_idx}."
            )
        in_process_packets = packet_updates.status == GXPacketStatus.IN_PROCESS
        if np.any(
            packet_updates.time_start[in_process_packets] != interval.end
        ):
            raise ValueError(
                f"In process packet times differ from time boundary {time_idx + 1}."
            )
        expected_energy = (
            current_step_estimators.total_energy
            + step_estimators.energy_deposited_gamma
            - current_step_estimators.energy_deposited_gamma
        )
        if not np.allclose(
            step_estimators.total_energy, expected_energy, rtol=1e-12, atol=0.0
        ):
            raise ValueError(
                f"Inconsistent deposited energy at time step {time_idx}."
            )

        packet_updates.apply(packets, active)
        transport_state.packet_tracker.records[active] = diagnostics
        # write the updated estimators into the whole-simulation estimators
        for current_step_estimator, updated_estimators in zip(
            current_step_estimators, step_estimators, strict=True
        ):
            current_step_estimator[...] = updated_estimators
        return transport_state
