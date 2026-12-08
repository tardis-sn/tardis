import astropy.units as u
import numpy as np
import numpy.testing as npt
import pandas as pd
import pandas.testing as pdt
import pytest

from tardis.io.atom_data import AtomData
from tardis.plasma.electron_energy_distribution import (
    ThermalElectronEnergyDistribution,
)
from tardis.plasma.equilibrium.evaluator import (
    calculate_nlte_level_number_density_residual,
    calculate_relative_level_residual,
)
from tardis.plasma.equilibrium.inputs import (
    LevelEquationRates,
    ShellNumberDensity,
    SobolevInputs,
)
from tardis.plasma.equilibrium.ion_number_densities import (
    FixedElectronDensityIonNumberDensitySolver,
)
from tardis.plasma.equilibrium.level_number_densities import (
    LevelNumberDensitySolver,
)
from tardis.plasma.equilibrium.rate_matrix import (
    AnalyticIonRateMatrix,
    RateMatrix,
)
from tardis.plasma.equilibrium.rates import (
    AnalyticPhotoionizationRateSolver,
    CollisionalIonizationRateSolver,
    RadiativeRatesSolver,
    ThermalCollisionalRateSolver,
)
from tardis.plasma.equilibrium.tests.test_evaluator import (
    ZeroElectronRateSolver,
)
from tardis.plasma.properties.atomic import IonizationData, Levels
from tardis.plasma.properties.general import BetaRadiation, GElectron
from tardis.plasma.properties.ion_number_density import (
    IonNumberDensity,
    PhiSahaLTE,
)
from tardis.plasma.properties.level_number_density import LevelNumberDensity
from tardis.plasma.properties.partition_function import (
    LevelBoltzmannFactorLTE,
    PartitionFunction,
)
from tardis.plasma.radiation_field import (
    DilutePlanckianRadiationField,
)


class TestLevelNumberDensitySolver:
    @pytest.fixture(autouse=True)
    def setup(
        self,
        rate_solvers,
        new_chianti_atomic_dataset_si,
        collisional_simulation_state,
    ):
        rate_matrix_solver = RateMatrix(
            *rate_solvers, new_chianti_atomic_dataset_si.levels
        )

        rad_field = DilutePlanckianRadiationField(
            collisional_simulation_state.t_radiative,
            dilution_factor=np.zeros_like(
                collisional_simulation_state.t_radiative
            ),
        )
        electron_dist = ThermalElectronEnergyDistribution(
            0, collisional_simulation_state.t_radiative, 1e6 * u.g / u.cm**3
        )

        rates_matrices = rate_matrix_solver.solve(rad_field, electron_dist)
        self.solver = LevelNumberDensitySolver(
            rates_matrices, new_chianti_atomic_dataset_si.levels
        )

    def test_calculate_level_number_density_simple(self):
        """Test solving a 2-level ion."""
        rates_matrix = np.array([[1, 1], [2, -2]])
        expected_number_density = np.array([0.5, 0.5])
        result = self.solver._calculate_level_number_density(rates_matrix)
        np.testing.assert_array_almost_equal(result, expected_number_density)

    def test_calculate_level_number_density_empty(self):
        """Test empty rate matrix."""
        rates_matrix = np.array([[]])
        with pytest.raises(np.linalg.LinAlgError):
            self.solver._calculate_level_number_density(rates_matrix)

    def test_calculate_level_number_density_zeros(self):
        """Test zero rate matrix."""
        rates_matrix = np.array([[0, 0], [0, 0]])
        with pytest.raises(np.linalg.LinAlgError):
            self.solver._calculate_level_number_density(rates_matrix)

    def test_solve(self, regression_data):
        """Test the solve method."""
        result = self.solver.solve()
        reference_path = (
            regression_data.regression_data_path
            / "tardis/plasma/equilibrium/tests/test_level_populations"
            / "test_level_population_solver"
            / f"{regression_data.fname_prefix}.h5"
        )
        expected_number_densities = pd.read_hdf(reference_path, key="data")
        pdt.assert_frame_equal(result, expected_number_densities, atol=0, rtol=1e-15)

        for species_id in self.solver.rates_matrices.index:
            species_matrices = self.solver.rates_matrices.loc[species_id]
            species_number_densities = result.loc[species_id]
            for shell in result.columns:
                matrix = species_matrices[shell]
                number_density = species_number_densities[shell].to_numpy()
                balance = np.zeros(matrix.shape[0])
                balance[0] = 1.0

                np.testing.assert_allclose(
                    matrix @ number_density, balance, rtol=1e-12, atol=1e-14
                )
                np.testing.assert_allclose(
                    number_density.sum(), 1.0, rtol=1e-12, atol=1e-14
                )
                assert np.all(number_density >= 0.0)
                assert np.isfinite(np.linalg.cond(matrix))


def test_reduced_nlte_residual_recomputes_q_and_beta() -> None:
    """The reduced equation eliminates q at each candidate fraction."""
    level_index = pd.MultiIndex.from_tuples(
        [(1, 0, 0), (1, 0, 1)],
        names=["atomic_number", "ion_number", "level_number"],
    )
    line_index = pd.MultiIndex.from_tuples(
        [(1, 0, 0, 1)],
        names=[
            "atomic_number",
            "ion_number",
            "level_number_lower",
            "level_number_upper",
        ],
    )
    level_fractions = np.array([0.5, 0.5])
    gamma_vector = np.array([2.0, 0.0])
    recombination_vector = np.array([0.0, 4.0])
    remaining_rates = np.zeros((2, 2))
    level_rates = LevelEquationRates(
        gamma_vector, recombination_vector, remaining_rates
    )
    rate_matrix_solver = RateMatrix(
        RadiativeRatesSolver(
            pd.DataFrame(
                {"A_ul": [2.0], "B_ul": [0.0], "B_lu": [1.0], "nu": [1.0]},
                index=line_index,
            )
        ),
        ZeroElectronRateSolver(),
        pd.DataFrame(
            {"energy": [0.0, 1.0], "g": [2.0, 4.0]}, index=level_index
        ),
    )
    j_blues = pd.DataFrame([1.0], index=line_index)
    electron_distribution = ThermalElectronEnergyDistribution(
        0.0 * u.erg,
        np.array([1.0e4]) * u.K,
        np.array([1.0e9]) / u.cm**3,
    )
    number_density = ShellNumberDensity(
        1.0e10, np.array([1.0e10, 0.0]), np.array([0, 1])
    )
    sobolev = SobolevInputs(
        np.array([0]),
        np.array([1]),
        np.array([2.0]),
        np.array([4.0]),
        np.array([False]),
        np.array([True]),
        np.array([1.0e-20]),
        np.array([0]),
        line_index,
    )

    residual, beta_sobolev, q_ratio, _ = (
        calculate_nlte_level_number_density_residual(
            level_fractions,
            level_rates,
            rate_matrix_solver,
            j_blues,
            electron_distribution,
            (1, 0),
            number_density,
            sobolev,
        )
    )

    npt.assert_allclose(q_ratio, 0.25)
    npt.assert_allclose(residual, np.array([0.0, 0.5]))
    npt.assert_allclose(beta_sobolev, np.array([1.0]))

    _, _, perturbed_q_ratio, _ = calculate_nlte_level_number_density_residual(
        np.array([0.25, 0.75]),
        level_rates,
        rate_matrix_solver,
        j_blues,
        electron_distribution,
        (1, 0),
        number_density,
        sobolev,
    )
    npt.assert_allclose(perturbed_q_ratio, 0.125)


def test_relative_level_residual_does_not_depend_on_rate_unit() -> None:
    """Judge level closure relative to the rates that flow through each level.

    Claim: Dividing each level equation by its total rate makes the residual
    independent of the unit of time, while the absolute residual scales with
    it.
    Regime: Two-level atom with one radiative line and an open continuum,
    away from equilibrium.
    Verification: Metamorphic. Multiplying every rate by k = 1e6 multiplies
    each rate equation by k and leaves the normalization row unchanged. The
    rtol of 1e-12 covers floating-point rounding.
    """
    rate_scale = 1.0e6
    level_index = pd.MultiIndex.from_tuples(
        [(1, 0, 0), (1, 0, 1)],
        names=["atomic_number", "ion_number", "level_number"],
    )
    line_index = pd.MultiIndex.from_tuples(
        [(1, 0, 0, 1)],
        names=[
            "atomic_number",
            "ion_number",
            "level_number_lower",
            "level_number_upper",
        ],
    )
    sobolev = SobolevInputs(
        np.array([0]),
        np.array([1]),
        np.array([2.0]),
        np.array([4.0]),
        np.array([False]),
        np.array([True]),
        np.array([1.0e-20]),
        np.array([0]),
        line_index,
    )

    relative_residuals = {}
    for scale in (1.0, rate_scale):
        rate_matrix_solver = RateMatrix(
            RadiativeRatesSolver(
                pd.DataFrame(
                    {
                        "A_ul": [2.0 * scale],
                        "B_ul": [0.0],
                        "B_lu": [1.0 * scale],
                        "nu": [1.0],
                    },
                    index=line_index,
                )
            ),
            ZeroElectronRateSolver(),
            pd.DataFrame(
                {"energy": [0.0, 1.0], "g": [2.0, 4.0]}, index=level_index
            ),
        )
        residual, _, ionized_to_neutral_ratio, total_rate = (
            calculate_nlte_level_number_density_residual(
                np.array([0.3, 0.7]),
                LevelEquationRates(
                    np.array([2.0, 3.0]) * scale,
                    np.array([0.0, 4.0]) * scale,
                    -np.diag(np.array([2.0, 3.0])) * scale,
                ),
                rate_matrix_solver,
                pd.DataFrame([1.0], index=line_index),
                ThermalElectronEnergyDistribution(
                    0.0 * u.erg,
                    np.array([1.0e4]) * u.K,
                    np.array([1.0e9]) / u.cm**3,
                ),
                (1, 0),
                ShellNumberDensity(
                    1.0e10, np.array([1.0e10, 0.0]), np.array([0, 1])
                ),
                sobolev,
            )
        )

        # q = (Gamma_0 b_0 + Gamma_1 b_1) / (alpha_0 + alpha_1), with
        # Gamma = (2, 3), b = (0.3, 0.7), and alpha = (0, 4).
        expected_ionized_to_neutral_ratio = (2.0 * 0.3 + 3.0 * 0.7) / 4.0
        # For level 1, R_0->1 = B_lu J = 1 and R_1->0 = A_ul = 2, so
        # total rate = |R_0->1 b_0| + |(-R_1->0 - Gamma_1) b_1| + |alpha_1 q|.
        expected_total_rate = np.array(
            [
                1.0,
                (
                    abs(1.0 * 0.3)
                    + abs((-2.0 - 3.0) * 0.7)
                    + abs(4.0 * expected_ionized_to_neutral_ratio)
                )
                * scale,
            ]
        )
        npt.assert_allclose(
            ionized_to_neutral_ratio, expected_ionized_to_neutral_ratio
        )
        npt.assert_allclose(total_rate, expected_total_rate, rtol=1e-12)
        relative_residuals[scale] = calculate_relative_level_residual(
            residual, total_rate
        )

    # Rescaling every rate changes its time unit, not the relative closure.
    npt.assert_allclose(
        relative_residuals[rate_scale], relative_residuals[1.0], rtol=1e-12
    )


def test_equilibrium_rate_matrices_converge_to_equilibrium_lte(
    nlte_atomic_dataset: AtomData,
) -> None:
    """Verify all equilibrium rate matrices recover their own LTE limit."""
    atomic_data = nlte_atomic_dataset
    species = (1, 0)
    selected_atoms = pd.Index([species[0]], name="atomic_number")
    temperatures = np.array([10000.0, 20000.0]) * u.K
    # Use the collision-dominated limit while keeping ionization and
    # recombination active in the ion rate matrix.
    elemental_number_density = pd.DataFrame(
        1.0e25,
        index=selected_atoms,
        columns=range(len(temperatures)),
    )

    radiation_field = DilutePlanckianRadiationField(
        temperatures,
        dilution_factor=np.ones(len(temperatures)),
    )
    levels, excitation_energy, _, statistical_weights = Levels(None).calculate(
        atomic_data,
        selected_atoms,
    )
    beta_radiation = BetaRadiation(None).calculate(temperatures.to_value(u.K))
    lte_boltzmann_factors = LevelBoltzmannFactorLTE(None).calculate(
        excitation_energy,
        statistical_weights,
        beta_radiation,
        levels,
    )
    lte_partition_function = PartitionFunction(None).calculate(
        lte_boltzmann_factors
    )
    ionization_data = IonizationData(None).calculate(
        atomic_data,
        selected_atoms,
    )
    saha_factor = PhiSahaLTE(None).calculate(
        GElectron(None).calculate(beta_radiation),
        beta_radiation,
        lte_partition_function,
        ionization_data,
    )
    hydrogen_saha_factor = saha_factor.loc[
        (species[0], species[1] + 1)
    ].to_numpy()
    hydrogen_density = elemental_number_density.loc[species[0]].to_numpy()
    electron_densities = pd.Series(
        2.0
        * hydrogen_density
        / (1.0 + np.sqrt(1.0 + 4.0 * hydrogen_density / hydrogen_saha_factor))
    )
    lte_ion_number_densities, _ = IonNumberDensity(
        None,
        electron_densities=electron_densities,
    ).calculate(saha_factor, lte_partition_function, elemental_number_density)
    lte_electron_densities = (
        lte_ion_number_densities
        * lte_ion_number_densities.index.get_level_values("ion_number").to_numpy()[
            :, None
        ]
    ).sum()
    lte_level_number_densities = LevelNumberDensity(None).calculate(
        lte_boltzmann_factors,
        lte_ion_number_densities,
        levels,
        lte_partition_function,
    )

    radiative_transitions = atomic_data.lines.loc[
        (species[0], species[1], slice(None), slice(None)),
        :,
    ]
    collision_strengths = atomic_data.yg_data.loc[
        (species[0], species[1], slice(None), slice(None)),
        :,
    ]
    level_rate_matrix = RateMatrix(
        RadiativeRatesSolver(radiative_transitions),
        ThermalCollisionalRateSolver(
            atomic_data.levels,
            radiative_transitions,
            atomic_data.collision_data_temperatures,
            collision_strengths,
            collision_strengths_type="cmfgen",
        ),
        atomic_data.levels,
    )
    electron_distribution = ThermalElectronEnergyDistribution(
        0 * u.erg,
        temperatures,
        electron_densities.to_numpy() / u.cm**3,
    )
    level_matrices = level_rate_matrix.solve(
        radiation_field,
        electron_distribution,
    )
    fractional_nlte_level_number_density = (
        LevelNumberDensitySolver(
            level_matrices,
            atomic_data.levels,
        )
        .solve()
        .loc[species]
    )
    fractional_lte_level_number_density = lte_level_number_densities.loc[species].divide(
        lte_ion_number_densities.loc[species],
        axis=1,
    )

    np.testing.assert_allclose(
        fractional_nlte_level_number_density.to_numpy(),
        fractional_lte_level_number_density.to_numpy(),
        # Independent rate and Boltzmann calculations agree to about 5e-8.
        # Increased to deal with Mac vs Linux numerical differences
        rtol=5e-7,
        atol=0.0,
    )

    estimated_level_number_densities = lte_level_number_densities.copy()
    estimated_level_number_densities.loc[species] = (
        fractional_nlte_level_number_density.multiply(
            lte_ion_number_densities.loc[species],
            axis=1,
        ).to_numpy()
    )
    photoionization_data = atomic_data.photoionization_data.loc[
        (species[0], species[1], slice(None)),
        :,
    ].sort_values("nu")
    ion_rate_matrix = AnalyticIonRateMatrix(
        AnalyticPhotoionizationRateSolver(photoionization_data),
        CollisionalIonizationRateSolver(photoionization_data),
    )
    nlte_ion_number_densities, nlte_electron_densities = (
        FixedElectronDensityIonNumberDensitySolver(ion_rate_matrix).solve(
            radiation_field,
            electron_distribution,
            elemental_number_density,
            lte_level_number_densities,
            estimated_level_number_densities,
            lte_ion_number_densities,
            lte_ion_number_densities.copy(),
            lte_partition_function,
            lte_boltzmann_factors,
        )
    )

    np.testing.assert_allclose(
        nlte_ion_number_densities.to_numpy(),
        lte_ion_number_densities.to_numpy(),
        rtol=1e-8,
        atol=0.0,
    )
    np.testing.assert_allclose(
        nlte_electron_densities.to_numpy(),
        lte_electron_densities.to_numpy(),
        rtol=1e-8,
        atol=0.0,
    )
