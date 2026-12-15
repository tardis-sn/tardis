"""Resolve explicit host physics to compiled transport dispatchers."""

from dataclasses import dataclass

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
from tardis.transport.montecarlo.physics import (
    Kinematics,
    TransportPhysics,
    validate_transport_physics,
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
