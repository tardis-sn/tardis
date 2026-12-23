"""Shell coefficients and interaction prescriptions for high-energy transport."""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class HighEnergyOpacityState(NamedTuple):
    """Store shell coefficients and interaction prescriptions for transport.

    Electron number density is in cm⁻³, the Kasen coefficient is the
    atomic-number-to-the-fifth weighted elemental density in cm⁻³, and mass
    density is in g/cm³. These arrays have axes (shell, time step) for the full
    run and (shell,) for a selected step. The Kasen array is empty when unused.
    The iron-group mass fraction is dimensionless and indexed by shell.
    Grey opacity is in cm²/g.
    """

    electron_number_density: NDArray[np.float64]
    kasen_photoabsorption_density: NDArray[np.float64]
    mass_density: NDArray[np.float64]
    iron_group_fraction: NDArray[np.float64]
    grey_opacity: float = -1.0
    photoabsorption_opacity_type: str = "tardis"
    pair_creation_opacity_type: str = "tardis"

    def for_interval(self, time_idx: int) -> HighEnergyOpacityState:
        """Select the shell opacity coefficients for one physical interval.

        Parameters
        ----------
        time_idx : int
            Index of the interval whose coefficients are needed.

        Returns
        -------
        HighEnergyOpacityState
            One-dimensional shell coefficients and the run prescriptions.
        """
        kasen_density = self.kasen_photoabsorption_density
        return self._replace(
            electron_number_density=self.electron_number_density[:, time_idx],
            kasen_photoabsorption_density=(
                kasen_density[:, time_idx]
                if kasen_density.size
                else kasen_density.ravel()
            ),
            mass_density=self.mass_density[:, time_idx],
        )
