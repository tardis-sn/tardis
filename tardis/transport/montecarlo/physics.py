"""Explicit host physics selections and their resolution to compiled transport."""

from dataclasses import dataclass
from enum import StrEnum

from numba.core.registry import CPUDispatcher

from tardis.model.geometry.radial1d_homologous import (
    NumbaHomologousRadial1DGeometry,
)
from tardis.transport.montecarlo.kernels.configuration_enums import (
    LineInteractionType,
    RelativityType,
)
from tardis.transport.montecarlo.kernels.driver import (
    propagate_homologous_packet,
    transport_real_packets,
)
from tardis.transport.montecarlo.kernels.numba_transport_physics import (
    NumbaTransportPhysics,
)


class Kinematics(StrEnum):
    """Select the explicit ejecta velocity law."""

    HOMOLOGOUS = "homologous"
    NONHOMOLOGOUS = "nonhomologous"


class Relativity(StrEnum):
    """Select the relativistic transport treatment."""

    PARTIAL = "partial"
    FULL = "full"


class LineInteraction(StrEnum):
    """Select the bound-bound interaction treatment."""

    NONE = "none"
    SCATTER = "scatter"
    DOWNBRANCH = "downbranch"
    MACROATOM = "macroatom"


@dataclass(frozen=True, slots=True)
class TransportPhysics:
    """Store all five explicitly required host physics selections.

    Parameters
    ----------
    kinematics : Kinematics
        Ejecta velocity law.
    relativity : Relativity
        Relativistic transport treatment.
    line_interaction : LineInteraction
        Bound-bound interaction treatment.
    electron_scattering : bool
        Whether electron scattering is enabled.
    continuum_processes : bool
        Whether continuum processes are enabled.
    """

    kinematics: Kinematics
    relativity: Relativity
    line_interaction: LineInteraction
    electron_scattering: bool
    continuum_processes: bool


# (kinematics, relativity, line interaction, continuum processes)
SUPPORTED_TRANSPORT_REGIMES = {
    ("homologous", "partial", "none", False),
    ("homologous", "partial", "scatter", False),
    ("homologous", "partial", "downbranch", False),
    ("homologous", "partial", "macroatom", False),
    ("homologous", "full", "none", False),
    ("homologous", "full", "scatter", False),
    ("homologous", "full", "downbranch", False),
    ("homologous", "full", "macroatom", False),
    ("homologous", "full", "macroatom", True),
    ("nonhomologous", "partial", "none", False),
    ("nonhomologous", "partial", "scatter", False),
    ("nonhomologous", "partial", "downbranch", False),
    ("nonhomologous", "partial", "macroatom", False),
}
SUPPORTED_TRANSPORT_PHYSICS: frozenset[TransportPhysics] = frozenset(
    TransportPhysics(
        Kinematics(kinematics),
        Relativity(relativity),
        LineInteraction(line_interaction),
        electron_scattering,
        continuum_processes,
    )
    for kinematics, relativity, line_interaction, continuum_processes in SUPPORTED_TRANSPORT_REGIMES
    for electron_scattering in (False, True)
)


def validate_transport_physics(physics: TransportPhysics) -> None:
    """Check component types and the supported real-transport capabilities.

    Parameters
    ----------
    physics : TransportPhysics
        Explicit transport selections to validate.

    Raises
    ------
    TypeError
        If the object, an enum component, or a boolean component is malformed.
    NotImplementedError
        If a well-typed combination is unsupported.
    """
    if not isinstance(physics, TransportPhysics):
        raise TypeError("physics must be a TransportPhysics")
    for name, enum_type in (
        ("kinematics", Kinematics),
        ("relativity", Relativity),
        ("line_interaction", LineInteraction),
    ):
        if not isinstance(getattr(physics, name), enum_type):
            raise TypeError(f"{name} must be a {enum_type.__name__}")
    for name in ("electron_scattering", "continuum_processes"):
        if type(getattr(physics, name)) is not bool:
            raise TypeError(f"{name} must be a bool")
    if physics not in SUPPORTED_TRANSPORT_PHYSICS:
        raise NotImplementedError(
            f"Unsupported transport physics: {physics}. "
            "Nonhomologous transport requires partial relativity and no "
            "continuum; continuum requires homologous full-relativity "
            "macroatom transport."
        )


@dataclass(frozen=True, slots=True)
class ResolvedTransportKernel:
    """Bundle selected compiled dispatchers and physics on the host only.

    Parameters
    ----------
    driver : numba.core.registry.CPUDispatcher
        Compiled real-packet transport driver.
    packet_propagator : numba.core.registry.CPUDispatcher
        Compiled propagator selected for the explicit kinematics.
    numba_physics : NumbaTransportPhysics
        Four scalar physics fields passed to compiled transport.
    """

    driver: CPUDispatcher
    packet_propagator: CPUDispatcher
    numba_physics: NumbaTransportPhysics


def resolve_transport_kernel(
    physics: TransportPhysics, geometry: NumbaHomologousRadial1DGeometry
) -> ResolvedTransportKernel:
    """Select the compiled driver and propagator for explicit physics.

    Parameters
    ----------
    physics : TransportPhysics
        Explicit transport selections.
    geometry : NumbaHomologousRadial1DGeometry
        Compiled geometry the packets will be transported through.

    Returns
    -------
    ResolvedTransportKernel
        Driver, kinematic propagator and compiled physics selections.

    Raises
    ------
    TypeError
        If ``physics`` is malformed or the geometry does not match the
        selected kinematics.
    NotImplementedError
        If the physics is unsupported, or is nonhomologous, which does not
        use the shared driver yet.
    """
    validate_transport_physics(physics)
    if physics.kinematics is Kinematics.NONHOMOLOGOUS:
        raise NotImplementedError(
            "Nonhomologous transport does not use the shared driver yet."
        )
    if not isinstance(geometry, NumbaHomologousRadial1DGeometry):
        raise TypeError(
            "Homologous transport requires a NumbaHomologousRadial1DGeometry, "
            f"got {type(geometry).__name__}."
        )
    numba_physics = NumbaTransportPhysics(
        RelativityType[physics.relativity.name],
        LineInteractionType[physics.line_interaction.name],
        physics.electron_scattering,
        physics.continuum_processes,
    )
    return ResolvedTransportKernel(
        transport_real_packets, propagate_homologous_packet, numba_physics
    )
