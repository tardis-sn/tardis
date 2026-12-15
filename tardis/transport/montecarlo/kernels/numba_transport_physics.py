"""Scalar physics selections passed to compiled transport."""

import numba as nb
from numba.experimental import jitclass

from tardis.transport.montecarlo.kernels.configuration_enums import (
    LineInteractionType,
    RelativityType,
)


@jitclass(
    [
        ("relativity", nb.typeof(RelativityType.PARTIAL)),
        ("line_interaction", nb.typeof(LineInteractionType.SCATTER)),
        ("electron_scattering_enabled", nb.boolean),
        ("continuum_processes_enabled", nb.boolean),
    ]
)
class NumbaTransportPhysics:
    """Store the four scalar selections consumed by compiled transport.

    Parameters
    ----------
    relativity : RelativityType
        Compiled relativity selection.
    line_interaction : LineInteractionType
        Compiled line-interaction selection.
    electron_scattering_enabled : bool
        Whether electron scattering contributes opacity and events.
    continuum_processes_enabled : bool
        Whether continuum processes contribute opacity and events.

    Notes
    -----
    Kinematics is represented by the selected packet propagator, not a scalar.
    Numba lowers each enum field to an integer scalar while retaining its type.
    """

    def __init__(
        self,
        relativity: RelativityType,
        line_interaction: LineInteractionType,
        electron_scattering_enabled: bool,
        continuum_processes_enabled: bool,
    ) -> None:
        self.relativity = relativity
        self.line_interaction = line_interaction
        self.electron_scattering_enabled = electron_scattering_enabled
        self.continuum_processes_enabled = continuum_processes_enabled
