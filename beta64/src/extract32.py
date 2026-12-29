"""Emit exact tab-separated rows with zero-based indices and reproducible values."""
import sys,json
from short32 import *
import outer32
from graph19 import read
def describe(R,z):
    labels=read('keys30')
    assert max(R)<len(labels)
    print('index','coordinate','coefficient','value_numerator','value_denominator',sep='\t')
    for i,c in sorted(R.items()):
        print(i,json.dumps(labels[i],separators=(',',':')),c,z[i],z[2889],sep='\t')
    assert sum(z[i]*v for i,v in R.items())<0
def main(k):
    if not __debug__:raise SystemExit('Enable assertions')
    s=Quick()
    if k=='incoming':
        s.limits=[1]*len(s.k)
        from contextlib import redirect_stdout
        with redirect_stdout(sys.stderr):
            live31.append(s,live31.plans(s))
            tensor32.append(s,[read('tensorgram32')[4]])
        plan=[[i-118607 if i<120089 else 593,q]for i,q in read('cut32')[2]]
        describe(eliminate32.reduce(s,plan),read('witrich31'))
    elif k=='minor33':
        import challenge33, gram30
        plans = [(name, item) for name, group in challenge33.plans_at_six() for item in group]
        name, rec = plans[6197]
        assert name == 'gram30' and rec[:3] == ['J', 0, 2]
        assert [(i, x) for i, x in enumerate(rec[3]) if x] == [(19, 19649), (74, -10000000)]
        row = gram30.row(s, rec)
        assert row == {17928: 19649**2, 23318: -2*19649*10**7, 33226: 10**14}
        describe(row, read('witouter32'))
    elif k=='tensor33':
        record = read('skew33')[0]
        tensor32.append(s, [record])
        row, = s.rows
        assert len(row)==109 and max(row)<41924
        describe(row, read('witouter32'))
    else:
        assert k in ('mask1','mask5')
        rec,=[a for a in read('beyondpsd32')if a[1]==int(k[4:])]
        describe(outer32.row(s,outer32.p.patch.positions(s),rec),read('witouter32'))
if __name__=='__main__':main(sys.argv[1])
