"""Exact reduction of a residual by existing projections, without an optimizer."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from face_debit import face_debit,square_groups

def projected_debit(d,res,tables):
    """Return one exact residual debit, replacing the entire conventional loss.

    Inputs are the generator's model, res=bT+E'h+A'w-D e_y as a list or
    dictionary of integers, and disjoint certified mass tables (including DC).
    The model may have appended rows. An unknown positively charged column
    raises an error rather than being ignored. The result is before division by D.
    """
    k,e,a,c,t,n=d
    assert tables['sq']==t
    assert len(set().union(*tables.values()))==sum(map(len,tables.values()))
    fam={j:key[0] if isinstance(key[0],str) else 'sq' for key,j in k.items()}
    r={j:res[j] for j in fam}
    by=defaultdict(list)
    for row in e:by[frozenset(fam[j]for j in row)].append(row)
    def rows(ch,pa):return by[frozenset((ch,pa))]
    def subtract(row,mult):
        for j,v in row.items():r[j]-=mult*v
    # Existing inequalities with a nonnegative multiplier dominate both
    # cap charges at each histogram pair by a single charge on the base event.
    for row,label in zip(a,n):
        if label!='DCmass':continue
        p,=[j for j in row if fam[j]=='J']
        i,h=k['DC',0,p],k['DC',1,p]
        assert row=={p:1,i:-1,h:-1}
        subtract(row,-max(0,r[i],r[h]))
    assert max(r[j]for j in tables['DC'])<=0
    # First move four coarse-table coefficients to their finer cells.
    for ch,pa in [('J','near'),('R','shared'),('X','bridge'),('position','cnt')]:
        for row in rows(ch,pa):
            p,=[j for j in row if fam[j]==pa]
            subtract(row,Q(r[p],row[p]))
    # Reduce finer coefficients to nonpositive values, passing a charge to
    # the coarser event. Split a coefficient evenly over all its incidences.
    for ch,pa in [('U','R'),('J','X'),('R','X'),('seven','X'),('X','sq')]:
        lines=rows(ch,pa)
        count=Counter(j for row in lines for j in row if fam[j]==ch)
        old=r.copy()
        for row in lines:
            s=1 if next(v for j,v in row.items() if fam[j]==ch)>0 else -1
            assert all((fam[j]==ch)==(v*s>0) for j,v in row.items())
            z=max(Q(old[j],s*v*count[j])for j,v in row.items() if fam[j]==ch)
            subtract(row,s*z)
        assert max(r[j] for j in tables[ch])<=0
    # For a square word take the largest residual over its four vacancy
    # counts. Combine words having equal total mass by symmetry equations.
    group=square_groups(k,e,t)
    coeff=Counter()
    mult=Counter()
    for key,j in k.items():
        if j in t and key[4]==0:
            ids=[k[key[:4]+(q,)] for q in range(4)]
            assert all(group[i]==group[j] and t[i]==t[j] for i in ids)
            coeff[group[j]]+=max(r[i]for i in ids)
            mult[group[j]]+=t[j]
    loss=max(Q(coeff[g],m) for g,m in mult.items())
    # Use the signed-face debit for all 126 faces plus old.one.
    loss+=face_debit(d,r)
    for tag,T in tables.items():
        if tag!='sq':loss+=max([Q(0)]+[Q(r[j],v) for j,v in T.items()])
    for key,j in k.items():
        if fam[j] in tables or fam[j]=='faces' or key==('old','one'):continue
        if fam[j]=='sl':
            assert not r[j]
        elif r[j]>0:
            assert fam[j] in {'old','floor','y'}
            loss+=r[j]
    return loss
