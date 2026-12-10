import tarfile

import pooch

# The example data is a versioned tarball on the cproof web server.  The
# data version is independent of the pyglider version: bump it (and the hash)
# only when the example data changes.  See tests/_make_example_tarball.py.
EXAMPLE_DATA_BASE_URL = 'https://cproof.uvic.ca/pyglider/'
EXAMPLE_DATA_VERSION = 'v1'
EXAMPLE_DATA_SHA256 = 'a05c0e4e0efd56aa98f75262c7ed0febe1e460afa9d1156ebd3f8c638cf004eb'


def get_example_data(outdir='./'):
    """
    Get example data sets and configuration files.

    Downloads ``example-data-<version>.tar.gz`` from the cproof web server
    (verifying its checksum, and caching it locally) and extracts it into
    *outdir*, creating ``outdir/example-data/``.

    Parameters
    ----------
    outdir : str or Path, optional
        Location to extract the example files into.  They will be put at
        ``outdir/example-data/``.  Default is to unpack in the
        current directory.
    """
    fname = f'example-data-{EXAMPLE_DATA_VERSION}.tar.gz'
    known_hash = f'sha256:{EXAMPLE_DATA_SHA256}' if EXAMPLE_DATA_SHA256 else None
    tarball = pooch.retrieve(
        EXAMPLE_DATA_BASE_URL + fname,
        known_hash=known_hash,
        fname=fname,
        path=pooch.os_cache('pyglider'),
    )

    with tarfile.open(tarball, 'r:gz') as tf:
        if hasattr(tarfile, 'data_filter'):
            tf.extractall(outdir, filter='data')
        else:
            tf.extractall(outdir)


__all__ = ['get_example_data']
