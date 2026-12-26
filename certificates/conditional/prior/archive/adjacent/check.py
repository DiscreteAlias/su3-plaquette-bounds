"""End-to-end arithmetic replay. Use Python 3.10+ without -O."""
from pathlib import Path
from hashlib import sha256
import subprocess,sys
root=Path(__file__).resolve().parent
def manifest(base):
    lines=(base/'SHA256SUMS').read_text().splitlines()
    for row in lines:
        code,name=row.split('  ',1)
        if sha256((base/name).read_bytes()).hexdigest()!=code:raise ValueError(name)
    print('Checked',len(lines),'files in',base.name,flush=True)
def same_model():
    for file in ['model.py','mixed.py','constants.py','extra.txt','forms.txt','star/rows.py','star/anchors.txt','star/witnesses.txt','star/previous/base/moments.py','star/previous/spectrum.py','star/previous/system.py']:
        if (root/'src'/file).read_bytes()!=(root/'joint'/file).read_bytes():raise ValueError(file)
    print('Joint inputs and imported source agree.',flush=True)
def call(*args):
    print('\n---',' '.join(args),'---',flush=True)
    subprocess.run([sys.executable,'-B',*args],cwd=root,check=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use ordinary Python without optimization flags.')
    if (root/'SHA256SUMS').exists():manifest(root)
    manifest(root/'joint')
    same_model()
    if '--adjacent-only' not in sys.argv:
        call('joint/check.py')
        call('obstruction_audit/verify_independent.py')
        call('wing_audit/constant.py')
        call('seam_audit/separator.py','joint')
    call('src/geometry.py')
    call('src/verify.py')
    call('src/full.py','bgcshrpwf')
    print('\nPASS for the specified finite tests. Analytic inclusion needs mathematical review.')
