"""The numeric claim on the project front page must match the CI replay."""
from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parents[1]
table = (root / "README.md").read_text(encoding="utf-8")
log = Path(sys.argv[1]).read_text(encoding="utf-8")
reported = re.findall(r"^\| \$32/5=6\.4\$ \| \$u_L>(0\.\d{14})\$ \|", table, re.M)
verified = re.findall(r"^PASS at beta=6\.4, strict lower bound (0\.\d{14})$", log, re.M)
if len(reported) != 1 or reported != verified:
    raise SystemExit(f"README bound {reported} disagrees with replay {verified}")
print("Public table matches the reproduced bound", verified[0])
