"""The primary replay command. There is no network or solver dependency."""
from replay import *
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--independent',action='store_true',help='Run independent checks before standard replay.')
    ap.add_argument('--history',action='store_true',help='Also replay the previous cube package.')
    args=ap.parse_args()
    integrity()
    if args.independent:independent()
    if args.history:subprocess.run([sys.executable,'-B','replay.py'],cwd=home/'prior',check=True)
    a,m,B,mats,data=floor()
    witness(a,m,B,mats,data)
    print('PASS')
if __name__=='__main__':main()
