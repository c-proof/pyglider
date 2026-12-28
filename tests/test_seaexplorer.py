import os
import shutil
from pathlib import Path

import numpy as np
import polars as pl
import pytest
import xarray as xr
import yaml

os.system('rm tests/data/realtime_rawnc/*')
library_dir = Path(__file__).parent.parent.absolute()
example_dir = library_dir / 'tests/example-data/'

import pyglider.seaexplorer as seaexplorer


def test__outputname():
    fnout, filenum = seaexplorer._outputname(
        'tests/data/realtime_raw/sea035.12.pld1.sub.36', 'tests/data/realtime_rawnc/'
    )
    assert fnout == 'tests/data/realtime_rawnc/sea035.0012.pld1.sub.0036.parquet'
    assert filenum == 36


def test_raw_to_rawnc():
    # Default settings on a clean folder
    result_default = seaexplorer.raw_to_rawnc(
        'tests/data/realtime_raw/', 'tests/data/realtime_rawnc/', None
    )
    assert result_default is True
    # Test the reprocess flag works
    result_reprocess = seaexplorer.raw_to_rawnc(
        'tests/data/realtime_raw/',
        'tests/data/realtime_rawnc/',
        None,
        incremental=False,
    )
    assert result_reprocess is True

    # Check that reprocessing not preformed by default
    result_no_new_files = seaexplorer.raw_to_rawnc(
        'tests/data/realtime_raw/', 'tests/data/realtime_rawnc/', None
    )
    assert result_no_new_files is False

    # Reject all payload files with fewer than 10000 lines
    result_strict = seaexplorer.raw_to_rawnc(
        'tests/data/realtime_raw/',
        'tests/data/realtime_rawnc/',
        None,
        incremental=False,
        min_samples_in_file=10000,
    )
    assert result_strict is False


def test__needsupdating():
    ftype = 'pld1'
    fin = 'tests/data/realtime_raw/sea035.12.pld1.sub.36'
    fout = 'tests/data/realtime_rawnc/sea035.0012.pld1.sub.0036.parquet'
    result_badpath = seaexplorer._needsupdating(ftype, fin, 'baz')
    result_goodpath = seaexplorer._needsupdating(ftype, fin, fout)
    assert result_badpath is True
    assert result_goodpath is False


def test_merge_rawnc():
    result_default = seaexplorer.merge_parquet(
        'tests/data/realtime_rawnc/',
        'tests/data/realtime_rawnc/',
        str(example_dir / 'example-seaexplorer/deploymentRealtime.yml'),
    )

    result_sub = seaexplorer.merge_parquet(
        'tests/data/realtime_rawnc/',
        'tests/data/realtime_rawnc/',
        str(example_dir / 'example-seaexplorer/deploymentRealtime.yml'),
        kind='sub',
    )
    assert result_default is False
    assert result_sub is True


def _convert_and_merge(tmp_path, gli_names):
    # Process the example segment with its gli.sub file copied to each of gli_names
    raw = Path('tests/data/realtime_raw')
    rawdir = tmp_path / 'raw'
    rawncdir = tmp_path / 'rawnc'
    rawdir.mkdir(parents=True)
    shutil.copy(raw / 'sea035.12.pld1.sub.36', rawdir)
    for name in gli_names:
        shutil.copy(raw / 'sea035.12.gli.sub.36', rawdir / name)

    assert seaexplorer.raw_to_rawnc(f'{rawdir}/', f'{rawncdir}/', None)
    assert seaexplorer.merge_parquet(
        f'{rawncdir}/',
        f'{rawncdir}/',
        str(example_dir / 'example-seaexplorer/deploymentRealtime.yml'),
        kind='sub',
    )
    (merged,) = rawncdir.glob('*-rawgli.parquet')
    return pl.read_parquet(merged)


def test_merge_gli_raw(tmp_path):
    # Some gliders write gli.raw instead of gli.sub navigation files. This is the
    # gli.sub example file renamed, not real gli.raw data.
    from_sub = _convert_and_merge(tmp_path / 'sub', ['sea035.12.gli.sub.36'])
    from_raw = _convert_and_merge(tmp_path / 'raw', ['sea035.12.gli.raw.36'])
    assert len(from_raw) > 0
    assert from_raw.equals(from_sub)


def test_merge_gli_mixed(tmp_path, caplog):
    # gli.sub is used if present, with a warning for segments that only have gli.raw
    names = ['sea035.12.gli.sub.36', 'sea035.12.gli.raw.36', 'sea035.12.gli.raw.37']
    with caplog.at_level('WARNING', logger='pyglider.seaexplorer'):
        merged = _convert_and_merge(tmp_path, names)
    assert merged['fnum'].unique().to_list() == [36]
    assert 'skipping 1 gli.raw files' in caplog.text
    assert 'sea035.0012.gli.raw.0037.parquet' in caplog.text
    assert 'sea035.0012.gli.raw.0036.parquet' not in caplog.text


def test__remove_fill_values():
    # This should convert values equallling 9999 in the original df to nan
    df_in = pl.read_parquet(
        'tests/data/realtime_rawnc/sea035.0012.pld1.sub.0036.parquet'
    )
    df_out = seaexplorer._remove_fill_values(df_in)
    assert (df_in.select('GPCTD_DOF').to_numpy()[:, 0] == 9999).all()
    assert np.isnan(df_out.select('GPCTD_DOF').to_numpy()[:, 0]).all()


def test__interp_gli_to_pld():
    # function should interpolate values from the glider dataset to sampling frequency of payload dataset
    glider = pl.read_parquet(
        'tests/data/realtime_rawnc/sea035.0012.gli.sub.0036.parquet'
    )
    ds = pl.read_parquet('tests/data/realtime_rawnc/sea035.0012.pld1.sub.0036.parquet')
    val = glider.select('Pitch').to_numpy()[:, 0]
    pitch_interp = seaexplorer._interp_gli_to_pld(glider, ds, val, None)
    assert len(pitch_interp) == ds.shape[0]


def test_raw_to_timeseries():
    # Test default, will fail as we have sub data, not raw data
    with pytest.raises(FileNotFoundError) as missing_file_exc:
        result_default = seaexplorer.raw_to_timeseries(
            'tests/data/realtime_rawnc/',
            'tests/data/l0-profiles/',
            str(example_dir / 'example-seaexplorer/deploymentRealtime.yml'),
        )
    result_sub = seaexplorer.raw_to_timeseries(
        'tests/data/realtime_rawnc/',
        'tests/data/l0-profiles/',
        str(example_dir / 'example-seaexplorer/deploymentRealtime.yml'),
        kind='sub',
    )
    assert 'No such file or directory' in str(missing_file_exc)
    assert result_sub == 'tests/data/l0-profiles/dfo-eva035-20190718.nc'


def test_missing_bad_timebase():
    # Prepare yaml files with bad timebase and no timebase
    with open(example_dir / 'example-seaexplorer/deploymentRealtime.yml') as fin:
        deployment = yaml.safe_load(fin)
    deployment['netcdf_variables']['timebase']['source'] = 'non existing sensor'
    with open(example_dir / 'example-seaexplorer/bad_timebase.yml', 'w') as fin:
        yaml.dump(deployment, fin)
    deployment['netcdf_variables'].pop('timebase')
    with open(example_dir / 'example-seaexplorer/no_timebase.yml', 'w') as fin:
        yaml.dump(deployment, fin)
    with pytest.raises(ValueError) as bad_timebase_exc:
        result_bad_timebase = seaexplorer.raw_to_timeseries(
            'tests/data/realtime_rawnc/',
            'tests/data/l0-profiles/',
            str(example_dir / 'example-seaexplorer/bad_timebase.yml'),
            kind='sub',
        )
    with pytest.raises(ValueError) as no_timebase_exc:
        result_no_timebase = seaexplorer.raw_to_timeseries(
            'tests/data/realtime_rawnc/',
            'tests/data/l0-profiles/',
            str(example_dir / 'example-seaexplorer/no_timebase.yml'),
            kind='sub',
        )
    assert 'sensor not found in pld1 columns' in str(bad_timebase_exc)
    assert 'Must specify timebase' in str(no_timebase_exc)


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_raw_to_timeseries_og10():
    """OG 1.0 output: N_MEASUREMENTS dimension, uppercase variable names."""
    import xarray as xr

    result = seaexplorer.raw_to_timeseries(
        'tests/data/realtime_rawnc/',
        'tests/data/l0-timeseries-og10/',
        str(example_dir / 'example-seaexplorer/deploymentRealtime_og10.yml'),
        kind='sub',
    )
    assert result == 'tests/data/l0-timeseries-og10/dfo-eva035-20190718.nc'

    ds = xr.open_dataset(result)
    # OG 1.0 uses N_MEASUREMENTS as the primary dimension
    assert 'N_MEASUREMENTS' in ds.dims
    assert 'time' not in ds.dims
    # Core OG 1.0 variable names
    for var in ('TIME', 'LATITUDE', 'LONGITUDE', 'PRES', 'TEMP', 'CNDC',
                 'PSAL', 'DEPTH', 'PROFILE_NUMBER'):
        assert var in ds, f'{var} missing from OG 1.0 output'
