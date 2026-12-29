from law import *
def strengthen(keys,row,features):
    def s(tag,*u):return keys[state(tag,*u)]
    one=keys['old','one']
    # z = B (bent positive), straight, B' (bent negative)
    # the e triples are oriented backward (-x), the c triples forward.
    if 'D' in features:
        edges=((0,0),(1,0),(0,1),(-1,0),(0,-1),(1,1),(2,0),(1,-1))
        def canonical(sub):
            def can(s):
                mx,my=min(x for x,y in s),min(y for x,y in s)
                return tuple(sorted((x-mx,y-my) for x,y in s))
            return min(can([(i*p[j],k*p[1-j]) for p in sub]) for i,k in it.product([-1,1],repeat=2)for j in B)
        ref={}
        for mask in range(1,256):
            indices=[i for i in range(8)if mask>>i&1]
            if len(indices)>6:continue
            c=canonical([edges[i]for i in indices])
            d=Counter()
            for e,f,u,v in it.product(B,B,P,P):
                word=(e,f,*u,*v)
                if all(word[i]for i in indices):
                    for t in range(3):d[keys[shared(e,f,t,u,v)]]+=1
            if c in ref:
                d.subtract(ref[c]);row(d)
            else:ref[c]=d
    # Conditional on the precise common labels and the six exterior labels,
    # force the same zero-input channel and the four one-input transitions.
    if 'C' in features:
        for tag,items in [('X',K),('R',P),('J',G)]:
            if tag!='X' and tag not in features:continue
            for g,h in it.product(items,repeat=2):
                mirror=lambda x:hg(x) if tag=='J' else x
                if (g,h)>min((h,g),(mirror(g),mirror(h)),(mirror(h),mirror(g))):continue
                def entry(e,c,a,b):
                    return s(tag,e,c,a,b,g,h)
                q=entry(0,0,0,0)
                for i in [1,2]:
                    row({entry(i,i,i,i):10**8,q:-5121516},tag+'Loop')
                    if tag!='J' or i==1:
                        d=Counter({one:1})
                        for a,b in it.product(H,H):
                            d[entry(i,i,a,b)]+=10**9
                            d[entry(0,0,a,b)]-=51200000
                        row(d,tag+'Rotate')
                row({entry(3,3,3,3):10**8,q:-162280},tag+'Higher')
                for i in [1,2]:
                    j=3-i
                    for swap in (0,1):
                        def v(r,t):return entry(t,r,t,t) if swap else entry(r,t,t,t)
                        src=v(i,0)
                        for r,hh,z,w in [(10000,30000,15000,2900),(590,59,0,27),(1000,0,0,121)]:
                            d=Counter({src:-w})
                            d[v(j,i)]+=r
                            if hh:d[v(3,j)]+=hh;d[v(3,i)]+=hh
                            else:d[v(3,i)]+=3108
                            if z:d[v(0,j)]+=z
                            row(d,tag+'Filter')
