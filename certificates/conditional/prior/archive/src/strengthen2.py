"""Joint exterior vacancy and direct projected separator rows."""
from law import *
def linked(keys,row):
    # Signed histogram reflection test.
    d=Counter({keys[sq(2,1,0,1,2)]:-12})
    for g,a,b in [((2,0,0,1),12,3),((2,0,1,0),1,36),((2,1,0,0),36,1)]:
        d[keys[near(2,1,0,g)]]+=a
        d[keys[near(2,1,1,g)]]+=b
    row(d,'signedLeg')
    # Site reflection odd fundamental.
    from vertex_gram import rows
    rows(keys,[(0,[0,1,-1,0,0,0,0])],row)
    for u,v in it.product(P,P):
        def t(e,c,a,b):return keys[state('U',e,c,a,b,(u,1),(v,1))]
        q=t(0,0,0,0)
        row({t(1,1,1,1):10**8,q:-5121516},'ULoop')
        row({t(3,3,3,3):10**8,q:-162280},'UHigher')
        for e,c in it.product(H,H):
            d=Counter()
            for a,b in it.product(H,H):d[t(e,c,a,b)]+=(-3 if a else 1)*(-3 if b else 1)
            row(d,'ULeg')
        for w in [1,3]:
            d=Counter({t(1,0,0,0):-404-673*w-477})
            for j,m in [(t(2,1,1,1),10000),(t(3,1,1,1),10000*w),(t(3,2,2,2),10000*w),(t(0,2,2,2),15000)]:d[j]+=m
            row(d,'UFilter')
        row({t(1,0,0,0):-121,t(2,1,1,1):1000,t(3,1,1,1):3108},'USplit')
