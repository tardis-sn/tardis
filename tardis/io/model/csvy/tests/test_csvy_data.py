from pathlib import Path

import numpy.testing as npt
import pandas as pd
import pytest
from astropy import units as u

from tardis.io.model.csvy.data import CSVYData
from tardis.io.model.csvy.readers import (
    load_csv_from_csvy,
    load_csvy,
    load_yaml_from_csvy,
)
from tardis.io.model.csvy.writers import write_csvy


@pytest.fixture
def csvy_data() -> CSVYData:
    return load_csvy(Path(__file__).parent / "data" / "csvy_geometry.csvy")


@pytest.fixture(params=[False, True], ids=["shell_densities", "inner_density"])
def exported_csvy(tmp_path: Path, request: pytest.FixtureRequest) -> Path:
    """Export three narrow shells with optional density inside the inner edge."""
    density = [1e-13, 2e-13, 3e-13]
    if request.param:
        density.insert(0, 4e-13)

    return write_csvy(
        path=tmp_path / "model.csvy",
        density_t_0=2 * u.day,
        isotope_t_0=0 * u.day,
        velocity=[10000.0, 10000.125, 10000.25, 10000.5] * u.km / u.s,
        density=density * u.g / u.cm**3,
        abundance=pd.DataFrame([[1.0, 1.0, 1.0]]),
        elements=["H"],
    )


def test_write_csvy_preserves_required_metadata(exported_csvy: Path) -> None:
    """Keep the model version and the density epoch in the CSVY header."""
    metadata = load_yaml_from_csvy(exported_csvy)

    assert metadata["tardis_model_config_version"] == "v1.0"
    assert metadata["model_density_time_0"] == 2 * u.day


def test_write_csvy_preserves_shell_boundaries(exported_csvy: Path) -> None:
    """Preserve distinct shell boundaries separated by fractions of a km/s."""
    table = load_csv_from_csvy(exported_csvy)

    npt.assert_array_equal(
        table["velocity"].to_numpy(), [10000.0, 10000.125, 10000.25, 10000.5]
    )


def test_write_csvy_aligns_shell_densities(exported_csvy: Path) -> None:
    """Store each shell density on the row for its outer boundary."""
    table = load_csv_from_csvy(exported_csvy)

    npt.assert_allclose(
        table["density"].to_numpy()[1:], [1e-13, 2e-13, 3e-13], rtol=1e-15
    )


def test_to_geometry_splits_velocity_boundaries_into_shells(csvy_data):
    geometry = csvy_data.to_geometry(time_explosion=13 * u.day)

    npt.assert_allclose(geometry.v_inner.to("km/s").value, [10000, 11000])
    npt.assert_allclose(geometry.v_outer.to("km/s").value, [11000, 12000])


def test_to_nonhomologous_geometry_radii_follow_homologous_expansion(
    csvy_data,
):
    time_explosion = 13 * u.day
    geometry = csvy_data.to_nonhomologous_geometry(
        time_explosion=time_explosion
    )

    expected_r_inner = ([10000, 11000] * u.km / u.s * time_explosion).cgs
    npt.assert_allclose(geometry.r_inner.cgs.value, expected_r_inner.value)
