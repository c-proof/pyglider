from pathlib import Path

import gsw
import numpy as np
import pytest
import xarray as xr
import yaml

import pyglider.utils as utils

library_dir = Path(__file__).parent.parent.absolute()
example_dir = library_dir / 'tests/example-data/'

test_data = xr.open_dataset(
    library_dir
    / 'tests/data/l0-timeseries/dfo-eva035-20190718.nc'
)
deploymentyaml = (
    example_dir / 'example-seaexplorer-legato-flntu-arod-ad2cp/deploymentRealtime.yml'
)
with open(deploymentyaml) as fin:
    deployment = yaml.safe_load(fin)
metadata = deployment['metadata']
ncvar = deployment['netcdf_variables']

ds_unchanged = test_data.copy()
ds_out = utils.oxygen_concentration_correction(test_data, ncvar)
vars = list(ds_out)
vars.remove('oxygen_concentration')


@pytest.mark.parametrize('var', vars)
def test_oxygen_concentration_correction_variables_unchanged(var):
    # Test that each variable and its coordinates match
    assert ds_out[var].equals(ds_unchanged[var])


def test_oxygen_concentration_correction():
    oxygen_difference = np.nanmean(ds_out['oxygen_concentration'].values) - np.nanmean(
        ds_unchanged['oxygen_concentration'].values
    )
    assert np.abs(oxygen_difference + 32.328) < 1e-2


@pytest.mark.parametrize('units, scale', [('mS cm-1', 1), ('S m-1', 10)])
def test_get_derived_eos_raw_density(units, scale):
    # practical salinity, in-situ temperature [degC], pressure [dbar]
    sp = np.array([32.0, 34.0, 34.5, 35.0])
    t = np.array([12.0, 6.0, 4.0, 2.5])
    p = np.array([0.0, 150.0, 700.0, 1000.0])
    lat = np.array([48.0, np.nan, 48.2, 48.4])
    lon = np.array([-126.0, np.nan, -126.2, -126.4])
    ds = xr.Dataset(
        {
            'conductivity': ('time', gsw.C_from_SP(sp, t, p) / scale),
            'temperature': ('time', t),
            'pressure': ('time', p),
            'latitude': ('time', lat),
            'longitude': ('time', lon),
        },
        coords={'time': np.arange(4)},
    )
    ds['conductivity'].attrs['units'] = units
    ds = utils.get_derived_eos_raw(ds)

    # in-situ density from the full TEOS-10 Gibbs function
    lon = np.nan_to_num(lon, nan=np.nanmean(lon))
    lat = np.nan_to_num(lat, nan=np.nanmean(lat))
    sa = gsw.SA_from_SP(sp, p, lon, lat)
    np.testing.assert_allclose(ds['density'], gsw.rho_t_exact(sa, t, p), atol=2e-3)
    # at the surface in-situ and potential density are the same
    np.testing.assert_allclose(ds['density'][0], ds['potential_density'][0], atol=1e-6)
