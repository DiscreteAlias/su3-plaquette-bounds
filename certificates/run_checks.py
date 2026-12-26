"""Run from an unpacked copy, using Python 3.11 or newer with assertions."""
from pathlib import Path
import argparse,hashlib,shutil,sys,subprocess,tempfile
root=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Enable assertions for these proofs.")
def integrity():
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    print("SHA-256 digest list verified.",flush=True)
def launch(*args):
    print('Checking',args[0],flush=True)
    subprocess.run([sys.executable,'-B',*args],cwd=root,check=True)
def independent(dual=True):
    launch('review/analytic/check.py')
    launch('review/analytic/simultaneous_check.py')
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        for item in (root/'review/point').glob('*.py'):shutil.copy2(item,p/item.name)
        launch(p/'check_point.py',root/'conditional')
        assert (p/'minors.csv').read_bytes()==(root/'review/point/minors.csv').read_bytes()
        launch(p/'check_occupied.py',root/'conditional')
    launch('review/dual/check.py',root/'conditional')
    if dual:launch('review/dual/later.py',root,root/'conditional',root/'evidence','5')
    print('Secondary checks passed.',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--independent',action='store_true')
    p.add_argument('--history',action='store_true')
    p.add_argument('--integrity-only',action='store_true')
    a=p.parse_args()
    integrity()
    if not a.integrity_only:
        if a.independent:independent()
        if a.history:launch('conditional/run_checks.py')
        launch('proof.py')
        print('PASS',flush=True)
