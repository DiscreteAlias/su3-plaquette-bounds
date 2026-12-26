"""Count ordered input collisions before symmetry. Python 3, no dependencies."""
from collections import Counter, defaultdict
from itertools import product

VAC, POS, NEG, SIX, SIXBAR, ADJ = ((0,0), (1,0), (0,1), (2,0), (0,2), (1,1))
J = (VAC, POS, NEG)
SEVEN = J + (SIX, SIXBAR, ADJ)


def fusion(r, negative=False):
    p,q = r[::-1] if negative else r
    for u,v in ((p+1,q),(p-1,q+1),(p,q-1)):
        if min(u,v) >= 0:
            yield (v,u) if negative else (u,v)


def count(inputs, negative=False):
    def coarse(rep):
        return rep if rep in inputs else "higher"
    targets = defaultdict(set)
    fine = defaultdict(set)
    for i,j in product(inputs,repeat=2):
        for I,K in product(fusion(i,negative),fusion(j,negative)):
            q = coarse(I),coarse(K)
            # Each source has at most one fine path into this ordered cell.
            assert (i,j) not in targets[q]
            targets[q].add((i,j))
            fine[I,K].add((i,j))
    def sizes(mapping):
        return dict(sorted(Counter(map(len,mapping.values())).items()))
    if inputs == SEVEN and not negative:
        assert fine[POS,POS] == set(product((VAC,ADJ),repeat=2))
        assert fine[ADJ,ADJ] == set(product((NEG,SIX),repeat=2))
    return sizes(fine),sizes(targets)


def check_corners():
    # Ordered cyclic square e,a,c,b. For each trial compare exact ordered
    # output cells and tuples of local irreps at the four square corners.
    for reverse_mark, reverse_leg in product((False,True),repeat=2):
        m = NEG if reverse_mark else POS
        l = NEG if reverse_leg else POS
        conflicts = set()
        for i,j,d in product(SEVEN,repeat=3):
            if d==VAC:
                continue
            if not (l in fusion(i,reverse_mark) and l in fusion(j,reverse_mark)
                    and m in fusion(d,reverse_leg)):
                continue
            marks = i,i[::-1],j,j[::-1]
            legs = d[::-1],d,d[::-1],d
            if marks == legs:
                conflicts.add((i,j,d))
        if m == l:
            expected = {(ADJ,ADJ,ADJ)}
        elif m == POS:
            expected = {(POS,POS,NEG),(SIXBAR,SIXBAR,SIX)}
        else:
            expected = {(NEG,NEG,POS),(SIX,SIX,SIXBAR)}
        assert conflicts == expected
    print("Shared corner sectors for mark and equal-leg trials pass.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for name,src,expected in [
        ("J",J,({1:25},{1:9,2:6,4:1})),
        ("seven",SEVEN,({1:36,2:36,4:9},{1:9,2:18,3:6,4:9,6:6,9:1}))]:
        assert count(src) == count(src,True) == expected
        print(name, "fine",expected[0],"stored",expected[1])
    check_corners()
