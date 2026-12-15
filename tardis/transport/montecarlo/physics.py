"""Explicit host physics selections and their capability validation."""

from dataclasses import dataclass
from enum import StrEnum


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
