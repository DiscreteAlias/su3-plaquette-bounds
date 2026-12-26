"""Additional integer cuts on existing reflected forms."""
from upgrade import *
import cuts
sys.path.append(str(root/"archive"/"adjacent"/"src"/"star"))
def deep(d,B,mats,data,pack):
    for base400,rows in pack:
        extend400(d,B,mats,data,[base400])
        assert all(z[0] in ('M','O','Q','P') for z in rows)
        cuts.load(d[0],rows,lambda r,t:row(d,r,t))
    print('All new inequalities',len(d[2]),Counter(d[5][55960:]))

