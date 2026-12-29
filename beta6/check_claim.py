"""Compare the public result table to the bound just replayed by CI."""
from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parents[1]
table = (root / "README.md").read_text(encoding="utf-8")
log = Path(sys.argv[1]).read_text(encoding="utf-8")
reported = re.findall(r"^\| \$6\$ \| \$u_L>(0\.\d{14})\$ \|", table, re.M)
verified = re.findall(r"^PASS at beta=6, strict lower bound (0\.\d{14})$", log, re.M)
if len(reported) != 1 or reported != verified:
    raise SystemExit(f"README bound {reported} disagrees with replay {verified}")
print("Public table matches the reproduced bound", verified[0])

# Use the replayed floor as input to the finite-volume pressure comparison.
from fractions import Fraction
import runpy

folder = root / "pressure"
support = runpy.run_path(str(folder / "pressure.py"))
if Fraction(verified[0]) < support["u6"]:
    raise SystemExit("Pressure comparison requires a larger lower bound at six")
for name in ("curvature.py", "color_curvature.py", "check_pointwise.py", "check_envelopes.py",
             "check_moments.py"):
    runpy.run_path(str(folder / name), run_name="__main__")
