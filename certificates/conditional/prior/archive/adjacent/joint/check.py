"""Run all new exact checks and validate the source chain. Standard library only."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import subprocess,sys
base=Path(__file__).resolve().parent
def verify_source():
    with ZipFile(base/'source/Lunars-SU3-Star-Checks.zip') as z:
        entries=z.read('SHA256SUMS').decode().splitlines()
        if len(entries)!=50:raise ValueError('Star manifest')
        for line in entries:
            digest,name=line.split('  ',1)
            data=z.read(name)
            if sha256(data).hexdigest()!=digest:raise ValueError(name)
            path=base/'star'/name
            if path.is_file() and path.read_bytes()!=data:raise ValueError('modified subset '+name)
        print('Star archive: all 50 SHA-256 entries agree. Copied Star sources agree.',flush=True)
if __name__=='__main__':
    verify_source()
    for file in ['su3_path.py','weyl.py','mixed.py','exclude.py','constants.py','ablation.py','verify.py','positive.py','controls.py']:
        print('\n---',file,'---',flush=True)
        subprocess.run([sys.executable,'-B',str(base/file)],cwd=base,check=True)
    print('\nAll new arithmetic checks passed. The analytic derivations require mathematical review.')
