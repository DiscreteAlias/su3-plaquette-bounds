"""Integer multipliers on max-norm scaled rows. No solver in this module."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED, ZipInfo

THRESHOLD = Q("0.47301626454220")
SCALE = 10**23


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def digest(keys, equations, rows):
    h = sha256()
    h.update(encode(["six-v1", list(keys), len(equations), len(rows)]))
    for group in (equations, rows):
        for row in group:
            h.update(encode(sorted(row.items())))
            h.update(b"\n")
    return h.hexdigest()


def save(path, prices, fingerprint):
    # Exclusive creation prevents accidentally replacing the published witness.
    payload = {"beta": 6, "sha256": fingerprint, "scale": SCALE, "prices": prices}
    with ZipFile(path, "x") as z:
        z.writestr(ZipInfo("multipliers.json"), encode(payload), compress_type=ZIP_DEFLATED)


def read(path, fingerprint):
    with ZipFile(path) as z:
        assert z.namelist() == ["multipliers.json"]
        data = json.loads(z.read("multipliers.json"))
    assert set(data) == {"beta", "sha256", "scale", "prices"}
    assert data["beta"] == 6 and data["scale"] == SCALE
    assert data["sha256"] == fingerprint, "ordered matrix mismatch"
    return data["prices"]


def integer_prices(duals, n_eq):
    # The numerical normalization equation is redundant in the exact bound.
    return [round(SCALE * (float(w) if i < n_eq else max(0., float(w))))
            for i, w in enumerate(duals) if i != n_eq]


def check(keys, equations, rows, prices):
    """Round every column contribution up before charging positive residuals."""
    n = len(equations)
    assert type(prices) is list and len(prices) == n + len(rows)
    assert all(type(v) is int for v in prices)
    assert min(prices[n:]) >= 0
    col = [0] * len(keys)
    for w, row in zip(prices, equations + rows, strict=True):
        if w == 0:
            continue
        m = max(map(abs, row.values()))
        assert type(m) is int and m > 0
        for j, a in row.items():
            assert type(a) is int
            col[j] -= (-w*a) // m
    y, one = keys["y",], keys["old", "one"]
    assert col[y] > 0
    debit = sum((10000 if k[0] == "sl" else 1) * max(0, col[j])
                for k, j in keys.items() if j not in (y, one))
    return min(Q(1), Q(-col[one] - debit, col[y])), Q(debit, col[y])


def crosscheck(keys, equations, rows, prices):
    """Use whole coefficients on the original rows with the archived checker."""
    import verify
    assert Path(verify.__file__).resolve() == (Path(__file__).resolve().parents[1] /
           "certificates/conditional/prior/archive/adjacent/src/verify.py")
    full = equations + rows
    scales = [max(map(abs, row.values())) for row in full]
    factor = 10 ** (len(str(max(scales))) + 12)
    weights = {str(i): w * factor // m
               for i, (w, m) in enumerate(zip(prices, scales, strict=True)) if w}
    y, one = keys["y",], keys["old", "one"]
    # Recompute the y coefficient and constant separately. The archived
    # verifier constructs its own residual and charges every positive error.
    def coefficient(j):
        return sum(full[int(i)].get(j, 0) * v for i, v in weights.items())
    den, b = coefficient(y), -coefficient(one)
    data = keys, equations, rows, {y: 1}, {one: 1}, []
    return verify.dual(data, (den, b, weights))


def decimals(q, places=17):
    n = q * 10**places // 1
    return f"{n // 10**places}.{n % 10**places:0{places}}"
