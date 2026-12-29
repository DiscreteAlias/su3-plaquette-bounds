"""Offline verification of the beta=32/5 conditional plaquette certificate."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
from fractions import Fraction
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
SOURCES = HERE / "src"
GRAPH = REPO / "certificates/conditional/prior/archive/adjacent/src"
TESTS = (
    ("incoming", 136, "coordinates", "witrich31"),
    ("mask1", 284, "certificate", "witouter32"),
    ("mask5", 143, "certificate", "witouter32"),
    ("tensor33", 109, "certificate", "witouter32"),
    ("minor33", 3, "certificate", "witouter32"),
)


def integrity():
    checked = set()
    for entry in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = entry.split("  ", 1)
        path = REPO / name
        if path.resolve() != path or not (path.is_relative_to(HERE) or path.is_relative_to(GRAPH)):
            raise ValueError(f"Unexpected path {name}")
        if path in checked or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Duplicate entry or incorrect digest for {name}")
        checked.add(path)
    for folder, patterns in [(SOURCES, ("*.py",)), (HERE / "data", ("*.zip",)),
                             (HERE / "separators", ("*.tsv",)), (GRAPH, ("*.py", "*.txt", "*.json"))]:
        for pattern in patterns:
            for path in folder.rglob(pattern):
                if path not in checked:
                    raise ValueError(f"Unlisted input {path}")
    for path in sorted((HERE / "data").glob("*.zip")):
        with ZipFile(path) as archive:
            if archive.testzip() is not None:
                raise ValueError(f"Damaged data in {path.name}")
    print(f"Integrity PASS ({len(checked)} files)")


def record(group, name):
    with ZipFile(HERE / "data" / (group + ".zip")) as archive:
        return json.loads(archive.read(name + ".json"))


def arithmetic():
    """Check the printed inequalities against the integer vectors, using no model code."""
    keys = record("coordinates", "keys30")
    assert len(keys) == 41924 and keys[2889] == ["old", "one"]
    for tag, size, group, witness_name in TESTS:
        witness = record(group, witness_name)
        with (HERE / "separators" / (tag + ".tsv")).open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == size
        paid = needed = largest = 0
        seen = set()
        for row in rows:
            j = int(row["index"])
            assert 0 <= j < len(keys) and j not in seen
            assert json.loads(row["coordinate"]) == keys[j]
            assert int(row["value_numerator"]) == witness[j] >= 0
            assert int(row["value_denominator"]) == witness[2889] > 0
            seen.add(j)
            a = int(row["coefficient"])
            assert a != 0
            largest = max(largest, abs(a))
            paid += max(0, a) * witness[j]
            needed += max(0, -a) * witness[j]
        assert needed > paid > 0
        if tag == "incoming":
            assert 10000 * needed > 10949 * paid
        if tag == "tensor33":
            assert 10000 * needed > 10586 * paid
        if tag == "minor33":
            assert seen == {17928, 23318, 33226}
            x, y, z = (witness[i] for i in (17928, 23318, 33226))
            assert y*y > 228537*x*z > 0
            assert x - 64*y + 1024*z < 0
            assert 100*needed > 3142*paid
        deficit = Fraction(needed - paid, largest * witness[2889])
        print(f"{tag}: {size} terms, normalized deficit {float(deficit):.12g}")
    print("Five integer pairings PASS")


def matrices():
    """Generate the rows from tensor and allocation parameters, including the signs."""
    import contextlib
    import io
    import extract32
    import short32

    short32.proof()
    for tag, *_ in TESTS:
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            extract32.main(tag)
        assert buffer.getvalue().encode() == (HERE / "separators" / (tag + ".tsv")).read_bytes()
    print("Reconstructed tables PASS")


def main():
    if not __debug__:
        raise SystemExit("Python assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--integrity-only", action="store_true", help="Check hashes and ZIP integrity")
    group.add_argument("--quick", action="store_true", help="Also check the four explicit integer pairings")
    group.add_argument("--short", action="store_true", help="Also reconstruct the three rows from the model")
    args = parser.parse_args()
    integrity()
    if args.integrity_only:
        return
    arithmetic()
    if args.quick:
        return
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SOURCES))
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    matrices()
    if not args.short:
        runpy.run_path(str(SOURCES / "replay.py"), run_name="__main__")


if __name__ == "__main__":
    main()
