import logging
from dataclasses import dataclass
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from numba import set_num_threads
from numpy.typing import NDArray

from tardis.energy_input.gamma_ray_channel import (
    calculate_total_decays,
    create_inventories_dict,
    create_isotope_decay_df,
    create_isotope_dicts,
    time_evolve_cumulative_decay,
)
from tardis.energy_input.gamma_ray_transport import (
    calculate_ejecta_velocity_volume,
)
from tardis.energy_input.transport.high_energy_state import HighEnergyState
from tardis.energy_input.transport.high_energy_transport_solver import (
    HighEnergyTransportSolver,
)
from tardis.io.atom_data import AtomData
from tardis.io.configuration.config_reader import Configuration
from tardis.io.hdf_writer_mixin import HDFWriterMixin
from tardis.model import SimulationState
from tardis.opacities.high_energy.opacity_solver import HighEnergyOpacitySolver
from tardis.transport.montecarlo.estimators.high_energy import (
    HighEnergyEstimators,
)
from tardis.transport.montecarlo.packet_source.high_energy import (
    GammaRayPacketSource,
    calculate_positron_deposition,
)
from tardis.transport.montecarlo.progress_bars import (
    refresh_packet_pbar,
    reset_packet_pbar,
)
from tardis.transport.time_grid import TransportTimeGrid

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO)


class TARDISHEWorkflow:
    def __init__(
        self,
        atom_data: AtomData,
        configuration: Configuration,
        config_type: str = "yaml",
    ) -> None:
        self.atom_data = atom_data

        if config_type == "csvy":
            self.simulation_state = SimulationState.from_csvy(configuration)
        else:
            self.simulation_state = SimulationState.from_config(
                configuration, atom_data
            )

        self.nthreads = configuration.montecarlo.nthreads
        self.opacity_solver = HighEnergyOpacitySolver()

        self.gamma_ray_lines = atom_data.decay_radiation_data

        self.shell_masses = (
            self.simulation_state.volume * self.simulation_state.density
        )

        self.isotopic_mass_fraction = (
            self.simulation_state.composition.isotopic_mass_fraction
        )

    def calculate_total_decays(self, time_start, time_end):
        """
        Calculate the total number of decays for each isotope in the simulation
        state between t_start and t_end for each shell.

        Parameters
        ----------
        time_start : float
            The start time in days.
        time_end : float
            The end time in days.

        Returns
        -------
        total_decays : dataframe
            A dataframe containing the total number of decays for each isotope
            in the simulation state between t_start and t_end for each shell.
        """
        isotopes = create_isotope_dicts(
            self.isotopic_mass_fraction, self.shell_masses
        )
        inventories = create_inventories_dict(isotopes)

        total_decays = calculate_total_decays(
            inventories, time_end - time_start
        )

        return total_decays

    def run(
        self,
        time_start: float,
        time_end: float,
        number_of_packets: int,
        time_steps: int,
        time_space: str,
        seed: int,
        fp: float,
        spectrum_bins: int,
        grey_opacity: float = -1,
        checkpoint_path: Path | None = None,
        resume: bool = False,
    ) -> TARDISHEWorkflowResult:
        """Run the high-energy transport simulation.

        Parameters
        ----------
        time_start : float
            The start time in days.
        time_end : float
            The end time in days.
        number_of_packets : int
            The number of packets to simulate.
        time_steps : int
            Number of intervals between `time_start` and `time_end`.
        time_space : str
            Time grid spacing, either "linear" or "log".
        seed : int
            The random seed for the simulation.
        fp : float
            Fraction of positrons that form positronium.
        spectrum_bins : int
            Number of points in the escaping photon energy grid.
        grey_opacity : float
            Grey opacity in cm²/g. A negative value selects detailed opacity.
        checkpoint_path : pathlib.Path, optional
            File to update at each solved high-energy boundary.
        resume : bool, optional
            Resume from saved packets with the original model and parameters.
            Diagnostics and estimators start at the saved boundary.

        Returns
        -------
        TARDISHEWorkflowResult
            Decay data, escaping spectra, packet diagnostics, and deposition.
        """
        grid_days = TransportTimeGrid.from_spacing(
            time_start, time_end, time_space, time_steps
        )
        total_decays = self.calculate_total_decays(time_start, time_end)
        decay_isotopes = create_isotope_decay_df(
            total_decays, self.gamma_ray_lines
        )
        decay_over_time = time_evolve_cumulative_decay(
            self.isotopic_mass_fraction,
            self.shell_masses,
            self.gamma_ray_lines,
            grid_days.boundaries,
        )

        seconds_per_day = u.d.to(u.s)
        grid = TransportTimeGrid(
            grid_days.boundaries * seconds_per_day,
            grid_days.effective_times * seconds_per_day,
        )
        np.random.seed(seed)
        ejecta_velocity_volume = calculate_ejecta_velocity_volume(
            self.simulation_state
        )
        inv_volume_time = (
            1.0 / ejecta_velocity_volume[:, np.newaxis]
        ) / grid.effective_times**3.0
        opacity = self.opacity_solver.solve(
            self.simulation_state,
            self.atom_data,
            inv_volume_time,
            grey_opacity,
        )
        energy_bins = np.logspace(2, 3.8, spectrum_bins)
        set_num_threads(self.nthreads)
        geometry_state_numba = self.simulation_state.geometry.to_numba()
        packet_source = GammaRayPacketSource(
            cumulative_decays_df=decay_over_time,
            isotope_decay_df=decay_isotopes,
            positronium_fraction=fp,
            inner_velocities=geometry_state_numba.v_inner,
            outer_velocities=geometry_state_numba.v_outer,
            times=grid.boundaries,
            effective_times=grid.effective_times,
            base_seed=seed,
        )
        logger.info("Creating packets")
        packet_collection = packet_source.create_packets(
            decay_over_time, number_of_packets
        )
        positron_energy = calculate_positron_deposition(
            packet_collection,
            decay_isotopes,
            opacity.mass_density.shape,
        )
        logger.info(
            "Total energy deposited by the positrons is %s",
            positron_energy.sum().sum(),
        )
        estimators = HighEnergyEstimators.initialize(
            energy_bins, positron_energy
        )

        logger.info("Entering the high-energy transport loop")
        logger.info(
            "Total CMF energy is %s", packet_collection.energy_cmf.sum()
        )
        logger.info("Total RF energy is %s", packet_collection.energy_rf.sum())

        reset_packet_pbar(number_of_packets)
        transport_state = HighEnergyState(
            packet_collection,
            geometry_state_numba=geometry_state_numba,
            opacity_state_numba=opacity,
            time_grid=grid,
            energy_bins=energy_bins,
            estimators=estimators,
        )
        transport_solver = HighEnergyTransportSolver(transport_state)
        solved_state = transport_solver.solve(
            checkpoint_path=checkpoint_path, resume=resume
        )
        refresh_packet_pbar()
        positron_energy[:, : transport_solver.start_boundary_idx] = 0.0
        return TARDISHEWorkflowResult.from_transport(
            solved_state,
            decay_over_time,
            inv_volume_time,
            positron_energy,
        )


@dataclass
class TARDISHEWorkflowResult(HDFWriterMixin):
    """Labeled diagnostics, spectra, and deposition from a high-energy run."""

    hdf_properties = [
        "decay_radiation",
        "escape_energy",
        "escape_energy_cosi",
        "packets_escaped",
        "gamma_ray_deposited_energy",
        "gamma_ray_deposition_estimator",
        "total_deposited_energy",
        "positron_energy",
    ]

    decay_radiation: pd.DataFrame
    escape_energy: pd.DataFrame
    escape_energy_cosi: pd.DataFrame
    packets_escaped: pd.DataFrame
    gamma_ray_deposited_energy: pd.DataFrame
    gamma_ray_deposition_estimator: pd.DataFrame
    total_deposited_energy: pd.DataFrame
    positron_energy: pd.DataFrame

    @classmethod
    def from_transport(
        cls,
        transport_state: HighEnergyState,
        decay_radiation: pd.DataFrame,
        inv_volume_time: NDArray[np.float64],
        positron_energy: NDArray[np.float64],
    ) -> TARDISHEWorkflowResult:
        """Label and normalize the high-energy transport results.

        The escaping spectrum is a luminosity density in erg/s/Hz and the
        escaping photon rate is per second per keV. Both use photon energy
        edges in keV as row labels. The last edge has no bin above it and
        its output row is zero.

        Parameters
        ----------
        transport_state : HighEnergyState
            Completed transport state with its tracker and estimators.
        decay_radiation : pandas.DataFrame
            Time dependent decay data used to sample the source.
        inv_volume_time : numpy.ndarray
            Inverse shell volumes in cm^-3 by shell and interval.
        positron_energy : numpy.ndarray
            Locally deposited positron energy in ergs.

        Returns
        -------
        TARDISHEWorkflowResult
            Labeled spectra, packet diagnostics, and deposition results.
        """
        grid = transport_state.time_grid
        times = grid.boundaries[:-1]
        energy_bins = transport_state.energy_bins
        estimators = transport_state.estimators
        total_energy = pd.DataFrame(estimators.total_energy, columns=times)
        logger.info(
            "Total energy deposited by gamma rays and positrons is %s",
            total_energy.sum().sum(),
        )
        return cls(
            decay_radiation=decay_radiation,
            escape_energy=pd.DataFrame(
                estimators.energy_out, columns=times, index=energy_bins
            ),
            escape_energy_cosi=pd.DataFrame(
                estimators.energy_out_cosi, columns=times, index=energy_bins
            ),
            packets_escaped=transport_state.packet_tracker.to_dataframe(),
            gamma_ray_deposited_energy=pd.DataFrame(
                estimators.energy_deposited_gamma, columns=times
            ),
            gamma_ray_deposition_estimator=pd.DataFrame(
                estimators.energy_deposition_estimator
                * inv_volume_time
                / grid.widths,
                columns=times,
            ),
            total_deposited_energy=total_energy / grid.widths,
            positron_energy=pd.DataFrame(positron_energy, columns=times),
        )
