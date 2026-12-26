"""Test the five additional 16 by 16 matrices of binary leg patterns.
This construction is a sufficient extension at a witness only."""
from model import *
from math import factorial,lcm
def allocations(keys):
    # n first wings have vacant opposites. Each leg has two statuses.
    def shape(w):
        return tuple(w.count(i) for i in (0,1,2))
    def group(g):
        return (g[0],g[1]+g[6],g[3]),(g[2]+g[7],g[4],g[5])
    counts=defaultdict(list)
    for name,j in keys.items():
        if name[0]=='cnt':counts[group(name[1])].append(j)
    for n in range(5):
        def cells(i,j):
            active=[((i>>l)&1)+((j>>l)&1) for l in range(4)]
            return shape(active[:n]),shape(active[n:])
        freq=Counter(cells(i,j) for i,j in it.product(range(16),repeat=2))
        # Scale by a common denominator instead of dividing the count masses.
        d=lcm(*freq.values())
        yield [[(counts[cells(i,j)],d//freq[cells(i,j)]) for j in range(16)] for i in range(16)]
def verify_binary(keys,x,pivots):
    for rows in allocations(keys):
        A=[[sum(x[j] for j in js)*w for js,w in row] for row in rows]
        pivots(A)
    print('PASS. Five 16 by 16 binary four-wing matrices positive definite.')
