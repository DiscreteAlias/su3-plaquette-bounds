"""Entry point for exact verification. No third party software required."""
from pathlib import Path
import sys,subprocess,hashlib,os
if not __debug__ or os.getenv("PYTHONOPTIMIZE"):raise SystemExit("Run with assertions enabled.")
root=Path(__file__).resolve().parent
for d in (root,root/'archive',root/'archive'/'adjacent',root/'next'):
    f=d/'SHA256SUMS'
    if d==root and not f.exists():continue
    for line in f.read_text().splitlines():
        h,file=line.split('  ',1)
        assert hashlib.sha256((d/file).read_bytes()).hexdigest()==h,file
    print('Checked hashes',d.name,len(f.read_text().splitlines()),flush=True)
def run(*command):
    print('Running',' '.join(command),flush=True)
    subprocess.run([sys.executable,'-B',*command],cwd=root,check=True)
run('fresh/geometry/cube_certificate.py')
run('fresh/conditional/independent.py')
run('calc/verifynew.py')
if '--full' in sys.argv:
    run('next/replay.py')
    run('fresh/geometry/geometry_checks.py')
    run('fresh/transfer/check_transfer.py','next')
    run('fresh/blocks/audit.py','--compare','next','--sparse','next/sparse','--archive','archive')
    run('fresh/blocks/examples.py')
    run('fresh/blocks/extras.py','archive')
if '--prior' in sys.argv:run('archive/check.py')
print('PASS for the selected arithmetic checks. Analytical arguments are reviewed separately.')
