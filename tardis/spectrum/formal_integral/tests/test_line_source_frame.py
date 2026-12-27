from typing import NamedTuple

import numpy as np
import numpy.testing as npt
import pytest
from astropy import units as u
from numba import cuda
from numpy.typing import NDArray

from tardis import constants as c
from tardis.model.geometry.radial1d_homologous import HomologousRadial1DGeometry
from tardis.opacities.continuum.continuum_state_numba import (
    ContinuumOpacityStateNumba,
)
from tardis.opacities.opacity_state_numba import OpacityStateNumba
from tardis.spectrum.formal_integral.formal_integral_cuda import (
    cuda_formal_integral,
)
from tardis.spectrum.formal_integral.formal_integral_numba import (
    numba_formal_integral,
)

GPUs_available = cuda.is_available()


class ThinLineRay(NamedTuple):
    """Inputs and analytic intensities for a ray through an emitting shell."""

    time_explosion: u.Quantity
    inner_radius: u.Quantity
    outer_radius: u.Quantity
    impact_parameters: NDArray[np.float64]
    ray_idx: int
    line_frequencies: NDArray[np.float64]
    observer_frequencies: NDArray[np.float64]
    line_source: NDArray[np.float64]
    expected_intensities: NDArray[np.float64]


@pytest.fixture
def thin_line_ray() -> ThinLineRay:
    """Set up a ray with prescribed emission and an independent packet oracle."""
    time_explosion = 1.1e5 * u.s
    inner_radius = np.array([1.0e14]) * u.cm
    outer_radius = np.array([2.0e14]) * u.cm
    impact_parameters = np.linspace(0.0, outer_radius[0].to_value(u.cm), 11)
    ray_idx = 6
    line_frequency = 1.0e15  # Hz
    observer_frequencies = line_frequency * np.array([0.97, 1.03])
    # The bracketing frequencies lie outside all ray resonances.
    line_frequencies = np.array([2.0e15, line_frequency, 0.5e15])
    emissivity = 1.0e-10  # erg s^-1 cm^-3 sr^-1, integrated over the line
    light_travel_scale = (c.c * time_explosion).to_value(u.cm)
    line_source = np.array(
        [0.0, emissivity * light_travel_scale / line_frequency, 0.0]
    )
    expected_intensities = (
        emissivity * light_travel_scale / observer_frequencies
    )
    return ThinLineRay(
        time_explosion,
        inner_radius,
        outer_radius,
        impact_parameters,
        ray_idx,
        line_frequencies,
        observer_frequencies,
        line_source,
        expected_intensities,
    )


def test_numba_transforms_thin_line_emission(
    thin_line_ray: ThinLineRay,
) -> None:
    """Check the frame transformation of an isolated emission line.

    Claim
    -----
    Numba recovers the lab-frame intensity implied by classic packet transport.

    Regime
    ------
    A ray outside the photosphere crosses a homologous shell with spatially
    constant comoving line emissivity, zero absorption, and zero scattering.
    The observer frequencies select a near-side and a far-side resonance.

    Verification
    ------------
    The frequency delta-function Jacobian cancels the packet energy factor
    1 / D, where D is the comoving-to-observer frequency ratio. Integrating
    the remaining resonance delta function along the ray supplies
    c * t / nu_observer. The tolerance allows floating-point rounding in the
    per-ray intensity before impact-parameter quadrature.
    """
    geometry = HomologousRadial1DGeometry(
        thin_line_ray.inner_radius / thin_line_ray.time_explosion,
        thin_line_ray.outer_radius / thin_line_ray.time_explosion,
        None,
        None,
        thin_line_ray.time_explosion,
    ).to_numba()
    mean_intensity = np.zeros_like(thin_line_ray.line_source)
    tau = np.zeros((thin_line_ray.line_frequencies.size, 1))
    electron_density = np.zeros(1)
    temperature = 10_000.0  # K
    unused_indices = np.empty(0, dtype=np.int64)
    opacity_state = OpacityStateNumba(
        electron_density,
        np.array([temperature]),
        thin_line_ray.line_frequencies,
        tau,
        np.empty((0, 1)),
        unused_indices,
        unused_indices,
        unused_indices,
        unused_indices,
        unused_indices,
        ContinuumOpacityStateNumba(
            np.empty(0),
            np.empty((0, 0)),
            np.empty(0),
            np.empty(0),
            np.empty(0, dtype=np.int64),
            np.empty((0, 0)),
            np.empty(0),
            np.empty(0),
            np.empty(0),
            np.empty((0, 0)),
            np.empty(0, dtype=np.int64),
            0,
            np.empty((0, 0, 0)),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int64),
        ),
    )
    _, intensities = numba_formal_integral(
        geometry,
        thin_line_ray.time_explosion.to_value(u.s),
        opacity_state,
        temperature,
        thin_line_ray.observer_frequencies,
        thin_line_ray.line_source,
        mean_intensity,
        mean_intensity,
        tau,
        electron_density,
        thin_line_ray.impact_parameters.size,
    )
    npt.assert_allclose(
        intensities[:, thin_line_ray.ray_idx] / thin_line_ray.impact_parameters[thin_line_ray.ray_idx],
        thin_line_ray.expected_intensities,
        rtol=1e-13,
        atol=0.0,
    )


@pytest.mark.skipif(
    not GPUs_available, reason="No GPU is available to test CUDA function"
)
def test_cuda_transforms_thin_line_emission(thin_line_ray: ThinLineRay) -> None:
    """Check the frame transformation in the CUDA ray kernel.

    Claim
    -----
    CUDA recovers the lab-frame intensity implied by classic packet transport.

    Regime
    ------
    Opposite-side line resonances on the same unocculted, transparent shell
    ray used by the Numba test.

    Verification
    ------------
    Compare the ray intensity with the independent packet result
    j_line * c * t / nu_observer. The tolerance allows floating-point rounding.
    """
    n_impact_parameters = thin_line_ray.impact_parameters.size
    mean_intensity = np.zeros_like(thin_line_ray.line_source)
    tau = np.zeros((thin_line_ray.line_frequencies.size, 1))
    electron_density = np.zeros(1)
    intensities = np.zeros((thin_line_ray.observer_frequencies.size, n_impact_parameters))
    intersections = np.zeros((n_impact_parameters, 2))
    shell_ids = np.zeros_like(intersections, dtype=np.int64)
    for frequency_idx in range(thin_line_ray.observer_frequencies.size):
        frequency_row = slice(frequency_idx, frequency_idx + 1)
        cuda_formal_integral[(1, 1), (1, n_impact_parameters)](
            thin_line_ray.inner_radius.to_value(u.cm),
            thin_line_ray.outer_radius.to_value(u.cm),
            thin_line_ray.time_explosion.to_value(u.s),
            thin_line_ray.line_frequencies,
            10_000.0,  # K
            thin_line_ray.observer_frequencies[frequency_row],
            1,
            thin_line_ray.line_source,
            mean_intensity,
            mean_intensity,
            tau,
            electron_density,
            n_impact_parameters,
            thin_line_ray.impact_parameters,
            np.exp(-tau.T.ravel()),
            intensities[frequency_row],
            intersections,
            shell_ids,
        )
    npt.assert_allclose(
        intensities[:, thin_line_ray.ray_idx] / thin_line_ray.impact_parameters[thin_line_ray.ray_idx],
        thin_line_ray.expected_intensities,
        rtol=1e-13,
        atol=0.0,
    )
