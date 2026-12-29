"""Integer checks on successive prefixes of the augmented comparison list."""
from copy import copy
from fractions import Fraction as Q
from graph19 import read
import verify24
import verify27

CHECKPOINTS = (('joint33', 153767, '0.50153090475060'), ('first33', 151386, '0.50159516875173'), ('active33', 153774, '0.50210852911363'))


def verify(s):
    assert len(s.rows) == 159814 and len(s.eq) == 10570 and len(s.k) == 46052
    best = Q("0.50138151809077")
    for tag, end, floor in CHECKPOINTS:
        state = copy(s)
        state.rows = s.rows[:end]
        state.tags = s.tags[:end]
        a = read('dual'+tag)
        assert len(a) == 10571+end and all(type(x) is int for x in a)
        assert min(a[10571:]) >= 0
        # Verify with two independent implementations of upward rounding.
        y = verify24.price(state, tag)
        assert y == verify27.check2(state, tag)
        lower = verify24.t[0]+verify24.delta[0]*y
        assert lower > Q(floor) > best
        assert int(lower * 10**14) == Q(floor)*10**14
        best = lower
        print("Positive prices on new rows", sum(v > 0 for v in a[10571+131138:]))
        print("Verified at 32/5", tag, floor, flush=True)
    assert CHECKPOINTS
    print("PASS at beta=6.4, strict lower bound", CHECKPOINTS[-1][2])
