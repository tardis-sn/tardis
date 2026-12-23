"""Estimators for time-dependent high-energy transport."""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

type FloatArray = NDArray[np.float64]


class HighEnergyEstimators(NamedTuple):
    """Store spectra and deposition for a run or for one time step.

    `energy_out` and `energy_out_cosi` have axes (energy grid, time step)
    and store spectral luminosity in erg/s/Hz and photon rate in 1/s/keV,
    respectively. The deposition arrays have axes (shell, time step) and
    store energies in ergs. `total_energy` includes local positron deposition.
    A selected time step contains one-dimensional views of these arrays.
    """

    energy_out: FloatArray
    energy_out_cosi: FloatArray
    energy_deposited_gamma: FloatArray
    total_energy: FloatArray
    energy_deposition_estimator: FloatArray

    @classmethod
    def initialize(
        cls,
        energy_bins: FloatArray,
        positron_energy: FloatArray,
    ) -> HighEnergyEstimators:
        """Allocate estimators for the spectrum grid and time steps.

        Parameters
        ----------
        energy_bins : numpy.ndarray
            Escaping spectrum energy grid in keV.
        positron_energy : numpy.ndarray
            Local positron deposition in ergs by shell and interval.

        Returns
        -------
        HighEnergyEstimators
            Empty estimators and total deposition seeded by positron energy.
        """
        spectrum_shape = (len(energy_bins), positron_energy.shape[1])
        return cls(
            energy_out=np.zeros(spectrum_shape),
            energy_out_cosi=np.zeros(spectrum_shape),
            energy_deposited_gamma=np.zeros_like(positron_energy),
            total_energy=positron_energy.copy(),
            energy_deposition_estimator=np.zeros_like(positron_energy),
        )

    def for_time_step(self, time_idx: int) -> HighEnergyEstimators:
        """Select the estimator columns for one time step.

        Parameters
        ----------
        time_idx : int
            Index of the interval to update.

        Returns
        -------
        HighEnergyEstimators
            Writable views of the selected estimator columns.
        """
        return HighEnergyEstimators(
            self.energy_out[:, time_idx],
            self.energy_out_cosi[:, time_idx],
            self.energy_deposited_gamma[:, time_idx],
            self.total_energy[:, time_idx],
            self.energy_deposition_estimator[:, time_idx],
        )

    def copy(self) -> HighEnergyEstimators:
        """Copy the estimator arrays.

        Returns
        -------
        HighEnergyEstimators
            Estimators with independent array storage.
        """
        return HighEnergyEstimators._make(array.copy() for array in self)
