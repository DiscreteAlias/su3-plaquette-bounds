"""Run exact verifications without scientific libraries."""
from hashlib import sha256
from pathlib import Path
import sys,subprocess
root=Path(__file__).resolve().parent
def checkfiles(path):
    if not (path/'SHA256SUMS').exists():return
    lines=(path/'SHA256SUMS').read_text().splitlines()
    for line in lines:
        sig,name=line.split('  ',1)
        if sha256((path/name).read_bytes()).hexdigest()!=sig:raise ValueError(name)
    print('Checked',len(lines),'manifest entries.',flush=True)
def run(*cmd):
    print('\n---',' '.join(cmd),'---',flush=True)
    subprocess.run([sys.executable,'-B',*cmd],cwd=root,check=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not run with optimization')
    checkfiles(root);checkfiles(root/'adjacent')
    if '--new-only' not in sys.argv:
        run('adjacent/check.py')
        run('fresh_geometry/incidence.py','adjacent/src')
        run('fresh_geometry/periodic.py')
        run('fresh_geometry/corner.py','adjacent/src')
        run('fresh_operator/fourier.py')
        run('fresh_witness/audit.py','adjacent')
        run('fresh_witness/separators.py','adjacent')
    run('src/reject.py')
    run('src/periodic.py')
    if '--reviews' not in sys.argv:
        run('src/certify.py')
        run('src/expanded.py')
    print('\nPASS for the specified arithmetic tests. The operator arguments require separate review.')
