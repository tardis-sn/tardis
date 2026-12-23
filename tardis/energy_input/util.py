import astropy.units as u
import numpy as np
import numpy.typing as npt
from numba import njit
from numpy.typing import NDArray

import tardis.constants as const
from tardis.opacities.opacities import kappa_calculation
from tardis.transport.montecarlo import njit_dict_no_parallel

R_ELECTRON_SQUARED = (const.a0.cgs.value * const.alpha.cgs.value**2.0) ** 2.0
ELECTRON_MASS_ENERGY_KEV = (const.m_e * const.c**2.0).to("keV").value
BOUNDARY_THRESHOLD = 1e-7
KEV2ERG = (1000 * u.eV).to("erg").value
C_CGS = const.c.cgs.value
H_CGS_KEV = const.h.to("keV s").value


@njit(**njit_dict_no_parallel)
def spherical_to_cartesian(r, theta, phi):
    """Converts spherical coordinates to Cartesian

    Parameters
    ----------
    r : float64
        Radius
    theta : float64
        Theta angle in radians
    phi : float64
        Phi angle in radians

    Returns
    -------
    array
        x, y, z coordinates
    """
    x = r * np.cos(phi) * np.sin(theta)
    y = r * np.sin(phi) * np.sin(theta)
    z = r * np.cos(theta)
    return np.array([x, y, z])


@njit(**njit_dict_no_parallel)
def get_random_unit_vector(
    theta_random_sample: float,
    phi_random_sample: float,
) -> NDArray[np.float64]:
    """Generate a random unit vector.

    Parameters
    ----------
    theta_random_sample, phi_random_sample : float
        Independent uniform draws for the polar angle and azimuth.

    Returns
    -------
    numpy.ndarray
        Cartesian components of an isotropic unit direction.
    """
    theta = np.arccos(1.0 - 2.0 * theta_random_sample)
    phi = 2.0 * np.pi * phi_random_sample

    vector = spherical_to_cartesian(1, theta, phi)

    return normalize_vector(vector)


@njit(**njit_dict_no_parallel)
def get_random_unit_vectors(
    no_of_packets: int, seed: int | None
) -> NDArray[np.float64]:
    """Generate isotropic unit directions from a seeded stream.

    Parameters
    ----------
    no_of_packets : int
        Number of directions to generate.
    seed : int or None
        Seed passed to `numpy.random.seed`.

    Returns
    -------
    numpy.ndarray
        Cartesian components with shape (3, packet count).
    """
    directions = np.zeros((3, no_of_packets), dtype=np.float64)
    np.random.seed(seed)
    for i in range(no_of_packets):
        directions[:, i] = get_random_unit_vector(
            np.random.random(), np.random.random()
        )
    return directions


@njit(**njit_dict_no_parallel)
def doppler_factor_3d(direction_vector, position_vector, time):
    """Doppler shift for photons in 3D

    Parameters
    ----------
    direction_vector : array
    position_vector : array
    time : float

    Returns
    -------
    float
        Doppler factor
    """
    velocity_vector = position_vector / time
    direction_vector_contiguous = np.ascontiguousarray(direction_vector)
    velocity_vector_contiguous = np.ascontiguousarray(velocity_vector)
    return 1 - (
        np.dot(direction_vector_contiguous, velocity_vector_contiguous) / C_CGS
    )


@njit(**njit_dict_no_parallel)
def doppler_factor_3d_all_packets(
    direction_vectors: npt.NDArray[np.float64],
    position_vectors: npt.NDArray[np.float64],
    times: npt.NDArray[np.float64],
) -> npt.NDArray[np.float64]:
    """Doppler shift for photons in 3D

    Parameters
    ----------
    direction_vectors : array
    position_vectors : array
    times : array

    Returns
    -------
    array
        Doppler factors
    """
    velocity_vector = position_vectors / times
    vel_mul_dir = np.multiply(velocity_vector, direction_vectors)
    doppler_factors = 1 - (np.sum(vel_mul_dir, axis=0) / C_CGS)

    return doppler_factors


@njit(**njit_dict_no_parallel)
def angle_aberration_gamma(
    direction_vector: npt.NDArray[np.float64],
    position_vector: npt.NDArray[np.float64],
    time: float,
    inverse: bool = False,
) -> npt.NDArray[np.float64]:
    """Angle aberration formula for photons in 3D

    Parameters
    ----------
    direction_vector : array
    position_vector : array
    time : float
    inverse : bool, optional
        Apply the inverse transformation from the comoving frame.

    Returns
    -------
    array
        New direction after aberration
    """
    velocity_vector = position_vector / time
    if inverse:
        velocity_vector = -velocity_vector
    direction_vector_contiguous = np.ascontiguousarray(direction_vector)
    velocity_vector_contiguous = np.ascontiguousarray(velocity_vector)

    direction_dot_velocity = np.dot(
        direction_vector_contiguous, velocity_vector_contiguous
    )

    gamma = 1.0 / np.sqrt(
        1.0
        - (
            np.dot(velocity_vector_contiguous, velocity_vector_contiguous)
            / (C_CGS**2.0)
        )
    )

    factor_a = gamma * (1.0 - direction_dot_velocity / C_CGS)

    factor_b = (
        gamma - (gamma**2.0 * direction_dot_velocity / (gamma + 1.0) / C_CGS)
    ) / C_CGS

    output_vector = (direction_vector - (velocity_vector * factor_b)) / factor_a

    return output_vector


@njit(**njit_dict_no_parallel)
def euler_rodrigues(theta, direction):
    """
    Calculates the Euler-Rodrigues rotation matrix

    Parameters
    ----------
    theta : float
        angle of rotation in radians
    direction : One dimensional Numpy array, dtype float
        x, y, z direction vector

    Returns
    -------
    rotation matrix : Two dimensional Numpy array, dtype float

    """
    a = np.cos(theta / 2)
    b = direction[0] * np.sin(theta / 2)
    c = direction[1] * np.sin(theta / 2)
    d = direction[2] * np.sin(theta / 2)

    er11 = a**2.0 + b**2.0 - c**2.0 - d**2.0
    er12 = 2.0 * (b * c - a * d)
    er13 = 2.0 * (b * d + a * c)

    er21 = 2.0 * (b * c + a * d)
    er22 = a**2.0 + c**2.0 - b**2.0 - d**2.0
    er23 = 2.0 * (c * d - a * b)

    er31 = 2.0 * (b * d - a * c)
    er32 = 2.0 * (c * d + a * b)
    er33 = a**2.0 + d**2.0 - b**2.0 - c**2.0

    return np.array(
        [[er11, er12, er13], [er21, er22, er23], [er31, er32, er33]]
    )


@njit(**njit_dict_no_parallel)
def solve_quadratic_equation(position, direction, radius):
    """
    Solves the quadratic equation for the distance to the shell boundary

    Parameters
    ----------
    position : array
    direction : array
    radius : float

    Returns
    -------
    solution_1 : float
    solution_2 : float

    """
    a = np.sum(direction**2)
    b = 2.0 * np.sum(position * direction)
    c = -(radius**2) + np.sum(position**2)
    discriminant = b**2 - 4 * a * c
    solution_1 = -np.inf
    solution_2 = -np.inf
    if discriminant > 0.0:
        solution_1 = (-b + np.sqrt(discriminant)) / (2 * a)
        solution_2 = (-b - np.sqrt(discriminant)) / (2 * a)
    elif discriminant == 0:
        solution_1 = -b / (2 * a)

    return solution_1, solution_2


@njit(**njit_dict_no_parallel)
def solve_quadratic_equation_expanding(position, direction, time, radius):
    """
    Solves the quadratic equation for the distance to an expanding shell boundary

    Parameters
    ----------
    position : array
    direction : array
    time : float
    radius : float

    Returns
    -------
    solution_1 : float
    solution_2 : float

    """
    light_distance = time * C_CGS
    position_contiguous = np.ascontiguousarray(position)
    direction_contiguous = np.ascontiguousarray(direction)

    a = (
        np.dot(direction_contiguous, direction_contiguous)
        - (radius / light_distance) ** 2.0
    )
    b = 2.0 * (
        np.dot(position_contiguous, direction_contiguous)
        - radius**2.0 / light_distance
    )
    c = np.dot(position_contiguous, position_contiguous) - radius**2.0
    discriminant = b**2.0 - 4.0 * a * c
    solution_1 = -np.inf
    solution_2 = -np.inf
    if discriminant > 0.0:
        solution_1 = (-b + np.sqrt(discriminant)) / (2.0 * a)
        solution_2 = (-b - np.sqrt(discriminant)) / (2.0 * a)
    elif discriminant == 0:
        solution_1 = -b / (2.0 * a)

    return solution_1, solution_2


@njit(**njit_dict_no_parallel)
def klein_nishina(energy, theta_C):
    """
    Calculates the Klein-Nishina equation

    https://en.wikipedia.org/wiki/Klein%E2%80%93Nishina_formula

    .. math::
        \frac{r_e}{2} [1 + \\kappa (1 - \\cos\theta_C)]^{-2} \\left( 1 + \\cos^2\theta_C + \frac{\\kappa^2 (1 - \\cos\theta_C)^2}{1 + \\kappa(1 - \\cos\theta_C)}\right)

    where :math:`\\kappa = E / (m_e c^2)`

    Parameters
    ----------
    energy : float
        Packet energy
    theta_C : float
        Compton angle

    Returns
    -------
    float
        Klein-Nishina solution
    """
    kappa = kappa_calculation(energy)
    return (
        R_ELECTRON_SQUARED
        / 2
        * (1.0 + kappa * (1.0 - np.cos(theta_C))) ** -2.0
        * (
            1.0
            + np.cos(theta_C) ** 2.0
            + (kappa**2.0 * (1.0 - np.cos(theta_C)) ** 2.0)
            / (1.0 + kappa * (1.0 - np.cos(theta_C)))
        )
    )


@njit(**njit_dict_no_parallel)
def compton_theta_distribution(
    energy: float, sample_resolution: int = 100
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Calculate the Compton-scattering polar-angle CDF.

    Parameters
    ----------
    energy : float
        Photon energy in keV.
    sample_resolution : int
        Number of uniformly spaced polar-angle grid points.

    Returns
    -------
    theta_angles : numpy.ndarray
        Polar-angle grid in radians.
    norm_theta_distribution : numpy.ndarray
        Cumulative probability on the polar-angle grid.

    Notes
    -----
    The Klein--Nishina expression is a differential cross section per unit
    solid angle. Its polar-angle density therefore includes the spherical
    Jacobian ``sin(theta)`` from ``dOmega = 2 pi sin(theta) dtheta``.
    """
    theta_angles = np.linspace(0, np.pi, sample_resolution)

    angular_probability = klein_nishina(energy, theta_angles) * np.sin(
        theta_angles
    )
    theta_distribution = np.cumsum(angular_probability)
    norm_theta_distribution = theta_distribution / np.max(theta_distribution)

    return theta_angles, norm_theta_distribution


def convert_half_life_to_astropy_units(half_life_string):
    """Converts input half-life to use astropy units

    Parameters
    ----------
    half_life_string : str
        Half-life as a string

    Returns
    -------
    astropy Quantity
        Half-life in seconds
    """
    value, unit = half_life_string.split(" ")
    try:
        nominal_value, magnitude = value.split("×")
        base, exponent = magnitude.split("+")
        nominal_value = float(nominal_value) * float(base) ** float(exponent)
    except ValueError:
        nominal_value = float(value)
    if unit == "y":
        unit = "yr"
    half_life_with_unit = nominal_value * u.Unit(unit)
    return half_life_with_unit.to(u.s)


@njit(**njit_dict_no_parallel)
def normalize_vector(vector):
    """
    Normalizes a vector in Cartesian coordinates

    Parameters
    ----------
    vector : One-dimensional Numpy Array, dtype float
        Input vector

    Returns
    -------
    One-dimensional Numpy Array, dtype float
        Normalized vector
    """
    return vector / np.linalg.norm(vector)


@njit(**njit_dict_no_parallel)
def get_perpendicular_vector(
    original_direction: NDArray[np.float64],
    theta_random_sample: float,
    phi_random_sample: float,
) -> NDArray[np.float64]:
    """
    Generate a random vector perpendicular to the input vector.

    Parameters
    ----------
    original_direction : numpy.ndarray
        Input direction vector.
    theta_random_sample, phi_random_sample : float
        Independent uniform draws for the polar angle and azimuth.

    Returns
    -------
    numpy.ndarray
        Perpendicular vector to the input
    """
    random_vector = get_random_unit_vector(
        theta_random_sample, phi_random_sample
    )
    perpendicular_vector = np.cross(original_direction, random_vector)
    return normalize_vector(perpendicular_vector)


@njit(**njit_dict_no_parallel)
def get_index(value, array):
    """Get the index that places a value
    at array[i] < array <= vec[i+1]

    Parameters
    ----------
    value : float
        Value to locate
    array : array
        Array to search

    Returns
    -------
    int
        Index
    """
    if value <= array[0]:
        return 0
    elif value > array[-1]:
        return len(array) - 1

    i = 0
    while value > array[i + 1]:
        i += 1

    return i


def make_isotope_string_tardis_like(isotope_dict):
    """Converts isotope string to TARDIS format
        Ni-56 -> Ni56, Co-56 -> Co56
    Parameters
    ----------
    isotope : str
        Isotope string

    Returns
    -------
    str
        TARDIS-like isotope string
    """

    new_isotope_dict = {}

    for key in isotope_dict.keys():
        new_key = key.replace("-", "")
        new_isotope_dict[new_key] = isotope_dict[key]

    return new_isotope_dict
