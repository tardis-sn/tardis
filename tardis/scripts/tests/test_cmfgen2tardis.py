"""Tests for the CMFGEN command-line converter."""

from tardis.scripts.cmfgen2tardis import convert_format


def test_units_follow_output_columns(tmp_path):
    """Temperature moves ahead of the density columns in the output."""
    model = tmp_path / "model"
    model.write_text(
        "data points 2\nTime 1\n"
        "Velocity (km/s)\n5 1\n\n"
        "Density (gm/cm^3)\n6 1\n\n"
        "Electron density (/cm^3)\n8 1\n\n"
        "Temperature (K)\n7 1\n\n"
    )

    _, frame, _, units = convert_format(model)

    assert dict(zip(frame.columns, units, strict=True)) == {
        "velocity": "km/s",
        "temperature": "K",
        "densities": "g/cm^3",
        "electron_densities": "/cm^3",
    }
    assert frame.iloc[1].tolist() == [5, 70000, 6, 8]
