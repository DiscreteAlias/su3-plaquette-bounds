"""Exact reconstruction of selected integer tests on the actual joint laws."""
from law import *
from channels import split,row as rootrow
def configs(keys):
    tags={k[0] for k in keys}
    for tag,I,A in [('X',H,K),('J',H,G),('R',H,P),('seven',Z,K),('U',H,U)]:
        if tag not in tags:continue
        conv=bar if tag=='seven' else hb
        states=list(it.product(I,A))
        col=lambda i,g,j,h,a,b:keys[state(tag,i,j,a,b,g,h)]
        for a,b in it.combinations_with_replacement(I,2):
            if (a,b)>tuple(sorted((conv[a],conv[b]))):continue
            yield tag+'Seam',[[col(i,g,j,h,a,b) for j,h in states] for i,g in states]
        for (i,g),(j,h) in it.combinations_with_replacement(states,2):
            if tag=='U'and not(g[1]and h[1]): continue
            data=(i,j,0,0,g,h)
            if data!=state(tag,*data)[1]:continue
            yield tag+'Axial',[[col(i,g,j,h,a,b)for b in I]for a in I]
def charge(keys):
    tags={k[0]for k in keys}
    for tag,I,A in [('X',H,K),('J',H,G),('R',H,P),('seven',Z,K),('U',H,U)]:
        if tag not in tags:continue
        states=list(it.product(range(6 if tag=='seven' else 3),A))
        for (i,g),(j,h) in it.combinations_with_replacement(states,2):
            if tag=='U'and not(g[1]and h[1]): continue
            def v(r,s,a,b):return keys[state(tag,r,s,a,b,g,h)]
            yield (tag+'Pair',v(i,j,0,0),[(v(a,b,1,1),x*y) for a,x in split(i,tag!='seven') for b,y in split(j,tag!='seven')])
            if i==j==0:
                for d in range(1,6 if tag=='seven' else 3):
                    yield (tag+'LegPair',v(0,0,d,d),[(v(1,1,a,b),x*y) for a,x in split(d,tag!='seven') for b,y in split(d,tag!='seven')])
def load(keys,extra,row):
    bytype=defaultdict(lambda:defaultdict(list))
    for kind,p,v in extra:
        if kind not in ('M','Q','O','P','V') or type(p)!=int:raise ValueError('test kind')
        bytype[kind][p].append(v)
    if bytype['M']:
        for p,(label,A) in enumerate(configs(keys)):
            for u in bytype['M'].pop(p,[]):
                if len(u)!=len(A) or any(type(i)!=int for i in u):raise ValueError('Gram vector')
                d=Counter()
                for i,a in enumerate(u):
                    if a:
                        for j,b in enumerate(u):
                            if b:d[A[i][j]]+=a*b
                row(d,label)
    if bytype['Q']:
        for p,(label,j,out) in enumerate(charge(keys)):
            for v in bytype['Q'].pop(p,[]):row(rootrow(j,out,v),label)
    if bytype['O']:
        from gram import loadtests
        loadtests(keys,[(p,v) for p,vs in bytype.pop('O').items()for v in vs],row)
    if bytype['P']:
        from channels import load as loadold
        loadold(keys,[(p,v) for p,vs in bytype.pop('P').items()for v in vs],row)
    if bytype['V']:
        from vertex_gram import rows
        rows(keys,[(p,v)for p,vs in bytype.pop('V').items()for v in vs],row)
    if any(bytype.values()):raise ValueError('unknown test index')
