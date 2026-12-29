"""Rebuild the original five rounds at six, retaining all homogeneous equations."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def reconstruct():
    sys.path.insert(0, str(ROOT / "certificates"))
    import proof
    for stage in proof.stages(5, fast=True):
        pass
    level, data, _, _, _, _, _, chosen, _ = stage
    keys, eq, inequalities, cost, mass, names = data
    assert level == 5 and (len(keys), len(eq), len(inequalities)) == (44720, 12602, 87929)
    assert chosen == sorted(set(chosen)) and len(chosen) == 23584
    assert list(keys.values()) == list(range(44720))
    one, y = keys["old", "one"], keys["y",]
    assert (one, y) == (2889, 2888) and cost == {y: 10000}
    assert one not in mass and eq[0] == {one: 1, **{j: -v for j, v in mass.items()}}
    intervals = (proof.T_LO, proof.T_HI, proof.GAP_LO / 6, proof.GAP_HI / 6)
    return keys, eq, inequalities, names, chosen, intervals, proof.strength("seven", 0)
