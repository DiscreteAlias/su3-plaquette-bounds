"""Run every numerical check and reconstruct all supplied projection data."""
import hashlib, gzip
import subprocess
from pathlib import Path
import sys
import tempfile
import os
if not __debug__ or os.getenv("PYTHONOPTIMIZE"):raise SystemExit("Use normal assertions.")
here=Path(__file__).resolve().parent
if (here/'SHA256SUMS').exists():
    for line in (here/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        if hashlib.sha256((here/name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
    print('Manifest verified.',flush=True)
with tempfile.TemporaryDirectory(dir=here) as td:
    dest=Path(td)/'data'
    for args in [['cube.py'],['linkrows.py'],['wing.py','--export',dest],['blocks.py',dest,'--export'],['bridge.py',dest]]:
        subprocess.run([sys.executable,'-B',*args],cwd=here,check=True)
    names=sorted(p.name for p in dest.iterdir())
    assert len(names)==5
    for n in names:
        with gzip.open(dest/n) as src,gzip.open(here/'sparse'/n) as ref:
            assert src.read()==ref.read(),n
    print('Matched all five decompressed sparse files. No Wilson optimum has been computed.')

