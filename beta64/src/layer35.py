"""Moment and reflection cuts on shared temporal and cube blocks."""
import cube34
import coherent35
import delete35
import gradient35
import paired35
import color34
import proved
import pair19
import gram30
import blocks21
import challenge33

START = 165453


def impose(s, data):
    assert len(s.rows) == START
    ends = [START]
    cube34.append(s, data['cube'])
    ends.append(len(s.rows))
    coherent35.append(s, data['coherent'])
    ends.append(len(s.rows))
    delete35.append(s, data['plane'])
    ends.append(len(s.rows))
    paired35.append(s, data['paired'])
    ends.append(len(s.rows))
    gradient35.append(s, data['gradient'])
    ends.append(len(s.rows))
    pair19.support(s, data['pair'])
    for p, indices, side in data['triple']:
        assert side in (0, 1)
        s.ge('color35.triple', color34.triple(s, p, indices)[side])
    ends.append(len(s.rows))
    proved.setkeys(s.k)
    s.addplane(data['axis'], sd=False)
    ends.append(len(s.rows))
    blocks = blocks21.original(s) + blocks21.additional(s)
    blocks21.impose_blocks(s, blocks, data['rp'])
    ends.append(len(s.rows))
    gram30.append(s, data['gram'])
    ends.append(len(s.rows))
    challenge33.blocks(s, data['adaptive'])
    ends.append(len(s.rows))
    return ends


END = 170833
EDGES = (START, 165480, 165701, 165829, 165903, 166108, 166128, 166185, 167365, 167547, END)


def dot(row, values):
    return sum(x*values[k] for k, x in row.items())


def append(s):
    from graph19 import read
    from fractions import Fraction as Q
    import projection35
    import crosscheck35
    import boundary35

    data = read('plans35')
    trial = read('trial35')
    assert len(trial) == len(s.k) == 46052 and len(s.eq) == 10570
    assert all(type(x) is int and x >= 0 for x in trial)
    assert trial[s.one] == 10**14 and trial[s.y] == 39605969520630
    assert len(data['pair']) == 1 and len(data['triple']) == 19
    assert len(data['gradient']) == 205
    assert sum('D' in layout for layout, _ in data['gradient']) == 120
    ends = impose(s, data)
    assert tuple(ends) == EDGES and len(s.rows) == len(s.tags) == END
    assert (len(s.k),len(s.eq)) == (46052,10570)

    def counts(z):
        return tuple(sum(dot(r, z) < 0 for r in s.rows[a:b]) for a, b in zip(ends, ends[1:]))

    assert counts(trial) == (9, 214, 128, 74, 205, 20, 57, 1180, 182, 3286)
    assert counts(read('witouter32')) == (2, 221, 41, 14, 38, 0, 0, 97, 4, 231)
    print('New rows 5380, negative on rounded cube trial 5355, earlier assignment 648')

    base = read('plans34')
    cert = read('projection35')
    projection = projection35.verify(s, base['cube'], base['joint'], data['cube'],
                                     data['coherent'], cert)
    mass, factor, nearby, _, _ = cert
    assert max(abs(Q(factor*v, sum(mass))-Q(trial[j], trial[s.one]))
               for j, v in nearby) < Q(1, 10**12)
    assert dot(projection, trial) < 0
    assert len({tuple(sorted(r.items())) for r in s.rows[165480:165701]}) == 221
    crosscheck35.check_cube(s, data['coherent'], s.rows[165480:165701])
    crosscheck35.strictness()
    boundary35.check(s.k, s.rows[165701:165829])
    print('Coherence exclusion PASS (144 eliminated, 1167 retained)')
    print('Boundary interpolation and gradient checks PASS', flush=True)
    return s
