"""Recompute the exact stages over the conditional model, without an optimizer.
Usage: python3 -B later.py WORK_DIR CONDITIONAL_DIR STAGES_DIR [last_level]
The parent extended the level limit to include d5 following the d4 two-source rows.
"""
import sys
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from io import StringIO
from contextlib import redirect_stdout
import simultaneous as sim
from face_debit import primitive
import rows_audit as rows

def simple_expected(k):
    for j in (1,2):
        paths=sim.fused('J',0,j)
        assert set(paths)==({6,7} if j==1 else {4,7})
        h=Q(9,100)
        rate=h*sim.sp.LOW2-h*h*sum(paths.values())
        assert rate>Q(1,20)
    for g,h in product(sim.G,repeat=2):
        r=Counter()
        for j in (1,2):r[k[sim.cell('J',0,j,0,0,g,h)]]-=1
        for j in (0,2,3):r[k[sim.cell('J',1,j,1,1,g,h)]]+=20
        yield 'twoSource',dict(primitive(r))

def expected_base(d,B,mats,data,Ms):
    import gram
    k,e=d[:2]
    forms=list(rows.form_choices(k))
    pairs=list(rows.pair_choices(k))
    projectors=list(rows.projector_choices(k))
    oldforms=list(gram.tests(k))
    events,dc,_,_=rows.caps(k,e,data,mats)
    def part(block):
        V,(legacy,K,tests,arms,slices),other=block
        assert legacy==[]
        seen=set()
        for i,v in V:
            assert type(i)==int and 0<=i<6400 and len(v)==4 and any(v)
            r=primitive(rows.matrix_q(Ms[i],v))
            if r and r not in seen:
                yield 'conditional6400',dict(r)
                seen.add(r)
        seen=set()
        for z,l,kind in K:
            assert type(z)==int and 0<=z<400
            q=rows.blend(zip(rows.GAINS[kind],dc['J',z]))
            q.subtract(rows.blend(zip(rows.support(kind,l),events['J',z][3:6])))
            r=primitive(q)
            if r and r not in seen:
                yield 'DCsupport',dict(r)
                seen.add(r)
        seen=set()
        for tag,z,cfg in tests:
            assert type(z)==int and (tag,z) in events
            r=primitive(rows.split_test(events,dc,tag,z,cfg))
            if r and r not in seen:
                yield 'split'+tag+str(cfg[0]),dict(r)
                seen.add(r)
        for i,v in arms:
            assert type(i)==int and 0<=i<34
            q=rows.quadratic(list(B.values())[i],v)
            yield 'arm',dict(primitive({39934+j:w for j,w in q.items()}))
        for i,v in slices:
            assert type(i)==int and 0<=i<34
            yield 'slice',dict(primitive(rows.quadratic(mats[i],v)))
        groups=defaultdict(lambda:defaultdict(list))
        for kind,i,v in other:
            assert type(i)==int and i>=0 and kind in ('M','Q','O','P')
            groups[kind][i].append(v)
        for kind in 'MQOP':
            for i in (sorted(groups[kind]) if kind!='P' else groups[kind]):
                for v in groups[kind][i]:
                    if kind=='M':label,r=rows.form(k,forms[i],v)
                    if kind=='Q':label,r=rows.channel_test(pairs[i],v)
                    if kind=='P':label,r=rows.channel_test(projectors[i],v)
                    if kind=='O':
                        label,size,entries=oldforms[i]
                        assert len(v)==size and all(type(x)==int for x in v)
                        r=Counter()
                        for (x,y,key),factor in entries.items():r[key]+=v[x]*v[y]*factor
                    if primitive(r):yield label,dict(primitive(r))
    return part

def run(work,condition,stages,level=3):
    assert 1<=level<=5
    sys.path[:0]=[str(Path(z).resolve())for z in (work,condition)]
    # Import the local independent checker before other modules named check.
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import check as core
    core.SOURCE=Path(condition).resolve()
    import charge as live
    sim.verify_spectrum(live)
    with redirect_stdout(StringIO()):d,B,mats,data,_=core.setup()
    k,e,a,c,t,n=d
    Ms,reps,owner=sim.atlas(live,k)
    tables=core.probability.tables(d)
    expected=expected_base(d,B,mats,data,Ms)
    previous=[]
    for i in range(1,level+1):
        pack,sel,z=sim.read(Path(stages)/('d%d.gz'%i))
        if i==3:previous=[]
        assert pack[:-1]==previous
        previous=pack
        block,spec=(pack[-1],[]) if i<3 else pack[-1]
        before=len(a)
        with redirect_stdout(StringIO()):
            live.extra(d,B,mats,data,Ms,block)
        assert list(zip(n[before:],a[before:]))==list(expected(block))
        if spec:
            proposed=sim.audit(live,k,spec)
            sim.controls(live,k,spec)
            start=len(a)
            live.price_rows(d,spec)
            assert proposed==list(zip(n[start:],a[start:]))
        if i==4:
            from simple import simple_rows
            start=len(a)
            simple_rows(d)
            assert list(simple_expected(k))==list(zip(n[start:],a[start:]))
        print('Stage',i,'matched',len(a)-before,'additional rows.')
        y,u,y1,u1,y2,u2,used=core.verify(d,sel,z,tables)
        for name,s in [('selected',sel),('positive',used)]:
            axes=Counter()
            for j in s:
                if n[j]=='conditional6400':
                    p,={owner[q] for q in a[j]}
                    axes[p]+=1
            if name=='selected':assert len(axes)==1676
            prices=Counter(n[j] for j in s if n[j] in ('combinedJ','combinedseven','twoSource'))
            print(name,'axial directions',sum(axes.values()),'orbits',len(axes),
                  'ordered matrices',sum(M[0][0]in axes for M in Ms),'simultaneous',dict(prices))
        _,_,A,tail=sim.sp.spectrum()
        thi=(A[1,0]+tail)/(3*A[0,0])
        if i==3:
            assert Q('.32368008759884188')<y2<Q('.32368008759884189')
            assert Q('.47223337995718510')<u2<Q('.47223337995718511')
            assert y2/(72*thi**6)>Q('.79000067')
        if i==4:
            assert Q('.32402504436586358')<y<Q('.32402504436586359')
            assert Q('.32402504436597833')<y2<Q('.32402504436597834')
            assert Q('.47228634866863392')<u2<Q('.47228634866863393')
            assert y2/(72*thi**6)>Q('.79084260')
            groups={owner[j] for idx in used if n[idx]=='conditional6400' for j in a[idx]}
            missing=[idx for idx,M in enumerate(Ms) if M[0][0] not in groups]
            assert missing==[339,396]
            for idx in missing:
                assert 51891 in used and n[51891]=='half400'
                assert primitive(rows.matrix_q(Ms[idx],[1,-1,-1,-1]))==primitive(a[51891])
                assert 36078 in used and n[36078]=='JAxial'
                assert primitive(rows.matrix_q(Ms[idx],[0,1,-1,0]))==primitive(a[36078])
            print('All 6400 represented with inherited half400 row 51891 or JAxial row 36078.')
        print('Projected share of target, floor in units of 1e-18',int(y2*10**18/(72*thi**6)))
    print('PASS')

if __name__=='__main__':
    if len(sys.argv) not in (4,5):raise SystemExit(__doc__)
    run(*sys.argv[1:4],int(sys.argv[4]) if len(sys.argv)>4 else 3)
