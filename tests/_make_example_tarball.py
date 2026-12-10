"""
Build the example-data tarball that ``pyglider.example_data.get_example_data``
downloads, and print its SHA256.

    python tests/_make_example_tarball.py [outdir]

The tarball is reproducible (sorted entries, zeroed mtimes/owners, gzip mtime
of 0), so the same ``tests/example-data`` tree always gives the same hash.
It contains only the git-tracked raw inputs and configuration; pipeline
outputs (see ``GENERATED``) are left out so users process the data themselves.

Workflow when the example data changes:

1. Bump ``EXAMPLE_DATA_VERSION`` in ``pyglider/example_data.py`` (a new file
   name means old pyglider releases keep fetching the data they expect).
2. Run this script and paste the printed hash into ``EXAMPLE_DATA_SHA256``.
3. Publish a release (or run the "Upload example data" workflow by hand) to
   copy the tarball to the web server.
"""

import gzip
import hashlib
import io
import re
import subprocess
import sys
import tarfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / 'tests' / 'example-data'

# Directories produced by the processing pipeline; never shipped.
GENERATED = {
    'L0-timeseries',
    'L0-timeseries-test',
    'L0-timeseries-test-interp',
    'L0-timeseries-og10',
    'L0-gridfiles',
    'L0-gridfiles-og10',
    'L0-profiles',
    'realtime_rawnc',
    'delayed_rawnc',
    'adjusted_output',
    '.dinkumcache',
    '.github',
}
EXCLUDE_TOP = {'report.json', '.github', '.gitignore'}


def _version():
    text = (REPO / 'pyglider' / 'example_data.py').read_text()
    return re.search(r"EXAMPLE_DATA_VERSION\s*=\s*['\"]([^'\"]+)['\"]", text).group(1)


def tracked_files():
    out = subprocess.run(
        ['git', 'ls-files', '-z', '--', str(SRC)],
        cwd=REPO, check=True, capture_output=True,
    ).stdout.decode()
    files = []
    for rel in filter(None, out.split('\0')):
        p = REPO / rel
        parts = p.relative_to(SRC).parts
        if parts[0] in EXCLUDE_TOP or GENERATED.intersection(parts[1:]):
            continue
        files.append(p)
    return sorted(files)


def build(outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    name = f'example-data-{_version()}.tar.gz'
    out = outdir / name
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w', format=tarfile.PAX_FORMAT) as tf:
        for p in tracked_files():
            info = tf.gettarinfo(str(p), arcname='example-data/' + p.relative_to(SRC).as_posix())
            info.mtime = 0
            info.uid = info.gid = 0
            info.uname = info.gname = ''
            info.mode = 0o755 if info.mode & 0o111 else 0o644
            with open(p, 'rb') as f:
                tf.addfile(info, f)
    with open(out, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
            gz.write(buf.getvalue())
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


if __name__ == '__main__':
    out = build(sys.argv[1] if len(sys.argv) > 1 else '.')
    print(out)
    print(f'sha256: {sha256(out)}')
