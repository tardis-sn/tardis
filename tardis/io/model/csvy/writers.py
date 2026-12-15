"""Writers for CSVY model files."""

from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from astropy import units as u

from tardis.configuration.sorting_globals import SORTING_ALGORITHM

YAML_DELIMITER = "---"


def write_csvy(
    path: str | Path,
    density_t_0: u.Quantity,
    isotope_t_0: u.Quantity,
    velocity: u.Quantity,
    density: u.Quantity,
    abundance: pd.DataFrame,
    elements: list[str],
    overwrite: bool = False,
) -> Path:
    """Write a CSVY model file.

    Parameters
    ----------
    path : str or pathlib.Path
        Output path. The ``.csvy`` suffix is added or replaced.
    density_t_0 : astropy.units.Quantity
        Initial time for the density model.
    isotope_t_0 : astropy.units.Quantity
        Initial time for isotope decay.
    velocity : astropy.units.Quantity
        Shell boundary velocities.
    density : astropy.units.Quantity
        Shell densities, optionally preceded by the density inside the
        innermost boundary.
    abundance : pandas.DataFrame
        Abundance values indexed by shell and species.
    elements : list of str
        Species names corresponding to the abundance columns.
    overwrite : bool, optional
        Whether to overwrite an existing file. Defaults to False.

    Returns
    -------
    pathlib.Path
        The path of the written CSVY file.

    Raises
    ------
    FileExistsError
        If the output exists and ``overwrite`` is False.
    """
    path = Path(path).with_suffix(".csvy")
    if path.exists() and not overwrite:
        raise FileExistsError(
            "The file already exists. Click the 'overwrite' checkbox to overwrite it."
        )

    metadata = {
        "model_density_time_0": density_t_0,
        "model_isotope_time_0": isotope_t_0,
        "tardis_model_config_version": "v1.0",
        "datatype": {
            "fields": [
                {"name": "velocity", "unit": "km/s"},
                {"name": "density", "unit": "g/cm^3"},
                *[
                    {"name": element, "desc": f"fractional {element} abundance"}
                    for element in elements
                ],
            ]
        },
        "v_inner_boundary": velocity[0],
        "v_outer_boundary": velocity[-1],
    }

    velocity_values = velocity.to_value("km/s")
    density_values = density.to_value("g/cm^3")
    if len(density_values) == len(velocity_values) - 1:
        density_values = np.insert(density_values, 0, 0.0)

    with path.open("w") as file:
        yaml.dump(metadata, file, explicit_start=True, sort_keys=False)
        file.write(f"{YAML_DELIMITER}\n")

        data = abundance.T.copy()
        data.columns = elements
        data.loc[-1] = [0] * len(elements)
        data.index += 1
        data = data.sort_index(kind=SORTING_ALGORITHM)

        data.insert(0, "velocity", velocity_values)
        data.insert(1, "density", density_values)
        data.to_csv(file, index=False)

    return path
