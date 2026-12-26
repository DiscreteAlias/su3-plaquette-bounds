"""Additional signed gain proposals separating the allocation witness."""
from charge import *
def more(d,x):
    descriptors=unpack(folder/'evidence/probe.gz')
    assert len(descriptors)==216
    stub=[d[0],[],[],None,d[4],[]]
    price_rows(stub,descriptors)
    N=dot(d[4],x)
    misses=Counter()
    for row,tag in zip(stub[2],stub[5]):
        if dot(row,x)<0:misses[tag]+=1
    print('Additional price proposals',len(descriptors),'distinct rows',len(stub[2]),'exact violations',misses)
    print('First unscaled violation',Q(dot(price(d,*descriptors[0]),x),10**13*N),'for',descriptors[0])
    assert misses=={"combinedJ":103,"combinedseven":9} and len(stub[2])==112
