"""Integer checks on successive prefixes of the augmented comparison list."""
from copy import copy
from fractions import Fraction as Q
from graph19 import read, index_files
import bind33
import layer35
import solution36
import verify24
import verify27

CHECKPOINTS = (
    ('joint33', 153767, '0.50153090475060'),
    ('first33', 151386, '0.50159516875173'),
    ('follow33', 158984, '0.50180152053460'),
    ('active33', 153774, '0.50210852911363'),
    ('minor33', 159814, '0.50219845060722'),
    ('all33', 158984, '0.50222066402605'),
    ('project33', 160801, '0.50222392044256'),
    ('early34', 165301, '0.50224126856269'),
    ('cube34', 165453, '0.50234085921456'),
    ('block35', 170833, '0.50248147720298'),
    ('direct36', 170834, '0.50248205622270'),
    ('measure36', 170835, '0.50248342584122'),
    ('first37', 170836, '0.50248344269722'),
    ('wider37', 170837, '0.50248352130064'),
    ('broad37', 170838, '0.50248370125505'),
    ('full37', 170839, '0.50248465977416'),
    ('early38', 170953, '0.50248482514342'),
    ('net38', 170954, '0.50248491653358'),
    ('fine38', 170955, '0.50248495471409'),
    ('full38', 170956, '0.50248527210125'),
    ('prelim39', 171007, '0.50248794925187'),
    ('joint39', 171079, '0.50248833705790'),
    ('edge39', 171154, '0.50248840850002'),
    ('full39', 171239, '0.50249207414271'),
    ('fine39', 171312, '0.50249267916273'),
)


def negative_controls(state, weights):
    """Both evaluators must reject a wrong length and a negative inequality price."""
    wrong_sign = weights.copy()
    wrong_sign[len(state.eq)+1] = -1
    for bad in (weights[:-1], wrong_sign):
        for evaluate in (verify24.pair_price, verify27.pair_weights):
            try:
                evaluate(state, "negative control", bad)
            except AssertionError:
                continue
            raise ArithmeticError("Invalid price vector accepted")
    print("Rejected truncated and negative inequality prices", flush=True)


def verify(s):
    assert len(s.rows) == layer35.END+479 and len(s.eq) == 10570 and len(s.k) == 46052
    bind33.check(s)
    archived = {key for key in index_files() if key.startswith('dual')}
    expected = {'dualgoodx32.json'} | {'dual'+tag+'.json' for tag, _, _ in CHECKPOINTS}
    assert len(expected) == 1+len(CHECKPOINTS) and archived == expected
    print("All archived duals accounted for", len(archived), flush=True)
    best = Q("0.50138151809077")
    for tag, end, floor in CHECKPOINTS:
        state = copy(s)
        state.rows = s.rows[:end]
        state.tags = s.tags[:end]
        assert end in bind33.PREFIXES and len(state.rows) == end
        a = read('dual'+tag)
        assert len(a) == 10571+end and all(type(x) is int for x in a)
        assert min(a[10571:]) >= 0
        if tag == 'project33':
            edges = [0, 131138, 141974, 141976, 151386, 153767, 153774, 158984, 159814, 160801]
            counts = [sum(w > 0 for w in a[10571+i:10571+j]) for i, j in zip(edges, edges[1:])]
            assert counts == [117520, 10680, 2, 9349, 2375, 7, 5155, 830, 987]
            print("Positive inequality prices by block", counts, flush=True)
        # Verify with two independent implementations of upward rounding.
        y = verify24.price(state, tag)
        assert y == verify27.check2(state, tag)
        if tag == 'project33':
            assert y == Q(1718301291978238501901, 4347826086980032722894)
        if tag == 'early34':
            assert y == Q(39533536416147211490441, 100000000485324992698357)
            edges = [160801, 161043, 161483, 161896, 165301]
            assert [sum(w > 0 for w in a[10571+i:10571+j])
                    for i, j in zip(edges, edges[1:])] == [242, 440, 327, 3348]
        if tag == 'cube34':
            assert y == Q(6600984437893148766376, 16666666666620378116035)
            edges = [0, 131138, 141974, 141976, 151386, 153767, 153774, 158984, 159814,
                     160801, 161043, 161483, 161896, 165301, 165400, 165452, 165453]
            counts = [sum(w > 0 for w in a[10571+i:10571+j]) for i, j in zip(edges, edges[1:])]
            assert counts == [117583, 10680, 2, 9349, 2375, 7, 5155, 830, 987, 240, 440, 413, 3345, 99, 50, 1]
            assert sum(counts) == 151556
            print("Unrestricted refit, positive prices by block", counts, flush=True)
        if tag == 'block35':
            assert y == Q(39708090721267143796035, 99999999999845288050306)
            edges = (0, *layer35.EDGES)
            counts = [sum(w > 0 for w in a[10571+i:10571+j]) for i, j in zip(edges, edges[1:])]
            assert counts == [151556, 26, 221, 128, 74, 205, 20, 52, 1164, 0, 3256]
            assert sum(counts) == 156702 and sum(counts[1:]) == 5146
            print("Block refit, positive prices by group", counts, flush=True)
        if tag in ('direct36', 'measure36'):
            direct = tag == 'direct36'
            num = 39708511482860067266910 if direct else 39709506755438721868206
            assert y == Q(num, 100000000000623779418343)
            assert a[-1] > 0 and (direct or a[-2] == 0)
            assert sum(w > 0 for w in a[10571:]) == (156702 if direct else 156701)
            assert Q(floor) > solution36.OLD_UPPER
        if tag == 'first37':
            assert y == Q(39709519004329921091130, 100000000000623779418343)
            assert a[-1] > 0 and a[-3:-1] == [0, 0]
            assert sum(w > 0 for w in a[10571:]) == 156701
        if tag == 'wider37':
            assert y == Q(19854788061584447208526, 49999999999564549916125)
            assert a[-1] > 0 and a[-4:-1] == [0, 0, 0]
            assert sum(w > 0 for w in a[10571:]) == 156701
            assert Q(floor)-solution36.UPPER == Q('0.00000003341802')
        if tag == 'broad37':
            assert y == Q(39709706893069550050016, 100000000001312781581215)
            assert a[-1] > 0 and not any(a[-5:-1])
            assert sum(w > 0 for w in a[10571:]) == 156682
            assert Q(floor)-solution36.UPPER == Q('0.00000021337243')
        if tag == 'full37':
            assert y == Q(39710403428099494582092, 100000000000381312507205)
            assert a[-1] > 0 and not any(a[-6:-1])
            assert sum(w > 0 for w in a[10571:]) == 156707
            assert Q(floor)-solution36.UPPER == Q('0.00000117189154')
        if tag in ('early38', 'net38', 'fine38', 'full38'):
            import upper37
            assert all(w>0 for w in a[181410:181523]) and a[-1]>0
            if tag == 'early38':
                assert y == Q(39710523598448610690880, 100000000000466792701927)
                assert not any(a[181404:181410])
                assert sum(w>0 for w in a[10571:]) == 156820
                assert Q(floor)-upper37.UPPER == Q('0.00000004173577')
            elif tag == 'net38':
                assert y == Q(1240955937796997132133, 3124999999997221011635)
                assert not any(a[181404:181407]) and a[-2]==0
                assert sum(w>0 for w in a[10571:]) == 156823
                assert Q(floor)-upper37.UPPER == Q('0.00000013312593')
                print('Four-face gain over two-face minimum exceeds 0.00000013312593 PASS')
            elif tag == 'fine38':
                assert y == Q(39710617754705048487366, 100000000000506108808787)
                assert not any(a[181404:181407]) and a[-3:-1]==[0, 0]
                assert sum(w>0 for w in a[10571:]) == 156823
                assert Q(floor)-upper37.UPPER == Q('0.00000017130644')
                print('Four-face gain over two-face minimum exceeds 0.00000017130644 PASS')
            else:
                assert y == Q(2481928024577673724866, 6250000000040760878267)
                assert not any(a[181404:181407]) and a[-4:-1]==[0, 0, 0]
                assert sum(w>0 for w in a[10571:]) == 156827
                assert Q(floor)-upper37.UPPER == Q('0.00000048869360')
                assert Q(floor)-Q('0.50248465977416') == Q('0.00000061232709')
                print('Full four-face gain over two-face minimum exceeds 0.00000048869360 PASS')
        if tag in ('prelim39', 'joint39', 'edge39'):
            import upper38
            num, count, positive, change = {
                'prelim39': (19856396910634939309976, 51, 156723, '0.00000093276816'),
                'joint39': (19856537815823183626904, 72, 156741, '0.00000132057419'),
                'edge39': (19856563773556200200040, 75, 156744, '0.00000139201631')
            }[tag]
            assert y == Q(num, 50000000000019462763379)
            assert sum(w>0 for w in a[10571:]) == positive
            assert all(w>0 for w in a[-count:])
            assert Q(floor)-upper38.UPPER == Q(change)
            print('Complex four-face gain over real minimum exceeds', change, 'PASS')
        if tag=='full39':
            import upper38
            assert y==Q(1805263240521789358059,4545454545454721073394)
            assert sum(w>0 for w in a[10571:])==156762
            assert all(w>0 for w in a[-85:])
            assert Q(floor)-upper38.UPPER==Q('0.00000505765900')
            print('Refitted complex minimum gain exceeds 0.00000505765900 PASS')
        if tag=='fine39':
            import upper38
            assert y==Q(4964528868358135892907,12500000000074956012422)
            assert sum(w>0 for w in a[10571:])==156757
            assert all(w>0 for w in a[-73:])
            assert Q(floor)-upper38.UPPER==Q('0.00000566267902')
            print('Refitted complex minimum gain exceeds 0.00000566267902 PASS')
        lower = verify24.t[0]+verify24.delta[0]*y
        assert lower > Q(floor) > best
        assert int(lower * 10**14) == Q(floor)*10**14
        best = lower
        print("Positive prices on new rows", sum(v > 0 for v in a[10571+131138:]))
        print("Verified at 32/5", tag, floor, flush=True)
    assert CHECKPOINTS
    negative_controls(state, a)
    import tensor39
    tensor39.projected(s, CHECKPOINTS)
    import feasible39
    feasible39.check(s)
    import overlap40
    overlap40.check(s.k,s)
    feasible39.bracket({tag: Q(floor) for tag, _, floor in CHECKPOINTS})
    solution36.bracket({tag: Q(floor) for tag, _, floor in CHECKPOINTS})
    import upper37
    upper37.bracket({tag: Q(floor) for tag, _, floor in CHECKPOINTS})
    import upper38
    upper38.bracket({tag: Q(floor) for tag, _, floor in CHECKPOINTS})
    print("PASS at beta=6.4, strict lower bound", CHECKPOINTS[-1][2])
