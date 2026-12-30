"""Reconstruct the final four-path program at beta=32/5, in certificate order."""
from fractions import Fraction

if not __debug__:
    raise SystemExit("Assertions must be enabled")

import graph19
from graph19 import read
import verify24
import verify27
import verify28 as paths
import verify29 as signed
import verify30 as faces
import verify31 as exchange
import verify32 as tensor
import combo26, base26
import cornerlaw32
import junction32
import open31
import outer32
import slice32
from stream30 import Wide


def count(state, expected):
    print("Reconstructed", len(state.rows), "inequalities", flush=True)
    assert len(state.rows) == len(state.tags) == expected


def reconstruct():
    graph19.geometry_bytes()
    print("Geometry regeneration PASS", flush=True)
    state, aux = verify27.reconstruction()
    count(state, 62879)
    base26.first25(state, aux, 66567)
    base26.rows2(state)
    combo26.add26(state)
    verify27.more26(state)
    count(state, 76734)

    verify27.attach(state, read("plana27"))
    verify27.attach(state, read("planb27"))
    verify27.addoff(state, read("offb27"))
    count(state, 91028)
    paths.addpairs27.append_checked(state)
    count(state, 91100)
    paths.H.append(state)
    paths.P.append_product(state)
    paths.T.append(state)
    paths.O.append(state)
    paths.O.mixed(state)
    paths.N.attach(state)
    paths.U.append(state)
    paths.A.append(state)
    count(state, 93526)
    return state


def pencils(state):
    group = (signed.V, signed.M, signed.W)
    for modules, tag in [(group, "gena29"), (group + (signed.D, signed.Z), "genb29")]:
        for module, plan in zip(modules, read(tag), strict=True):
            module.append(state, plan)
    count(state, 97978)
    signed.four29.append(state)
    blocks = Wide().build()
    for k in (2, 1):
        row, _ = signed.Z.price(state, blocks, k, blocks.valid[k])
        state.ge("wide29." + str(k), row)
    for family in ("outside2", "finaltest2"):
        for k in (1, 2):
            signed.Z.append(state, read(family + str(k) + "29"))
    count(state, 97988)


def adjacent(state):
    layers = [(faces.V, faces.M, faces.W, faces.D),
              (faces.conditional30, faces.heavy30, faces.gram30, faces.adjacent30)]
    for modules, tag in zip(layers, ("prior30", "gena30"), strict=True):
        for module, plan in zip(modules, read(tag), strict=True):
            module.append(state, plan)
    faces.leap30.append(state, read("leap30"))
    faces.common30.append(state, read("cw30"))
    faces.charged30.append(state, read("charged30"))
    for letter in "dabr":
        faces.flow30.append(state, read("flow" + letter + "30"))
    faces.defect30.append(state, read("defect30"))
    for tag in ("envelope30", "extrash30"):
        faces.env.append(state, read(tag))
    count(state, 108328)
    assert len(state.k) == 41924 and len(state.eq) == 10570


def transfers(state):
    exchange.check_path31.geometry()
    def emit(module, prefix=""):
        module.append(state, read(prefix + module.__name__))
    for module in (exchange.reserve31, exchange.crossgeo31, exchange.path31):
        emit(module)
    for module in (faces.V, faces.M, faces.W, faces.D, faces.conditional30,
                   faces.heavy30, faces.gram30, faces.adjacent30, faces.leap30, faces.charged30):
        emit(module, "added31")
    for module in (exchange.pathrp31, exchange.swap31, exchange.splice31,
                   exchange.bent31, exchange.centergeo31, exchange.envelope31):
        emit(module)
    count(state, 118607)
    assert state.k == {graph19.tu(key): j for j, key in enumerate(read("keys30"))}
    exchange.live31.append(state, exchange.live31.plans(state))
    exchange.force31.addfloor(state)
    for tag in ("axialh30", "axialwide31"):
        exchange.force31.append(state, read(tag))
    for tag in ("openh30", "opendiag31"):
        open31.append(state, read(tag))
    open31.high(state)
    count(state, 120089)
    assert len(state.k) == 46052


def four_paths(state):
    z = read("witrich31")
    exchange.trial(state, "rich31")
    tensor.short32.corner(state, z)
    tensor.multipath32.check(state, z)
    for name in ("alpha32", "beta32"):
        tensor.group(state, z, name)
    count(state, 129994)
    assert tensor.insert(state, z, tensor.tensor32, "tensordirect32", False) == 13
    assert tensor.insert(state, z, tensor.tensor32, "tensorgram32") == 12
    row = tensor.eliminate32.reduce(state, read("cut32")[2])
    assert len(row) == 136 and tensor.short32.ratio(row, z, True) > Fraction(10949, 10000)
    assert tensor.insert(state, z, tensor.eliminate32, "cut32") == 4
    assert tensor.insert(state, z, tensor.linked32, "linked32") == 22
    assert tensor.insert(state, z, tensor.erase32, "erase32", False) == 0
    assert slice32.verify(state, read("witrepair32"))
    assert len(slice32.subset(state)) == 120156
    tensor.group(state, read("wita32"), "gamma32")
    count(state, 131101)
    for name, tag in read("rho32"):
        {"outer32": outer32, "junction32": junction32}[name].append(state, read(tag))
    for tag in ("rmcut320", "lookmore32", "lookpsd32"):
        outer32.append(state, read(tag))
    count(state, 131138)
    assert (len(state.k), len(state.eq), state.one, state.y) == (46052, 10570, 2889, 2888)


def finish(state):
    y = faces.price30(state, "goodx32", len(state.rows))
    assert y == Fraction(38908773888356113962441, 10**23)
    lower = verify24.t[0] + verify24.delta[0] * y
    assert lower > Fraction("0.50138151809077")
    print("Lower bound PASS", verify24.dec(lower), flush=True)

    z = read("witouter32")
    point = exchange.trial(state, "outer32")
    assert point == Fraction(9611997732409174399451071031, 24000000000000050559000000000)
    upper = verify24.t[1] + verify24.delta[1] * point
    assert lower < upper < Fraction("0.50295197378003") < verify24.goal[0]
    assert exchange.force31.check(state, z) and slice32.test(state, z)
    assert cornerlaw32.check(state, z, "outerlaw32")
    print("Finite relaxation witness PASS", verify24.dec(upper), flush=True)

    # These two constraints are deliberately outside the 131,138-row program.
    data = outer32.p.patch.positions(state)
    records = read("beyondpsd32")
    assert [rec[:2] for rec in records] == [[2, 1], [2, 5]]
    for rec in records:
        row = outer32.row(state, data, rec)
        assert tensor.short32.ratio(row, z, True) > 1
    print("Both further conditional exclusions PASS", flush=True)



if __name__ == "__main__":
    state = reconstruct()
    pencils(state)
    adjacent(state)
    transfers(state)
    four_paths(state)
    finish(state)
    import challenge33, crosscheck33, results33
    challenge33.append(state)
    crosscheck33.crosscheck(state)
    import layer34, crosscheck34
    layer34.append(state)
    crosscheck34.check(state)
    import layer35
    layer35.append(state)
    import follow35
    follow35.check(state.k)
    import cone36
    cone36.previous(state.k)
    import benchmark36
    benchmark36.previous(state)
    import upper37
    upper37.check(state)
    import upper38
    upper38.check(state)
    import solution36
    solution36.append(state)
    import exp36
    exp36.check(state.k)
    import opposite36
    opposite36.check(state.k)
    import two37
    two37.append(state)
    upper37.prices(state)
    # This independent exclusion is outside the two-face program.
    import third37
    third37.check(state.k)
    import plane38
    plane38.append(state)
    upper38.prices(state)
    # This comparison uses phase data beyond the four real traces.
    import phase38
    phase38.check(state.k)
    import trace39
    trace39.append(state)
    import edge39
    edge39.append(state)
    edge39.after_refit(state)
    results33.verify(state)
    print("FOUR PATHS PASS", flush=True)
