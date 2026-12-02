#!/usr/bin/env python3
"""Live exact parity against a separately installed GAP3/CHEVIE; stores no fixtures."""
import argparse
import json
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument("gap_dir", type=Path, help="External gap3-jm checkout")
parser.add_argument("probe_json", type=Path, help="JSON stdout from the installed ParityProbe example")
args = parser.parse_args()
gap = args.gap_dir.resolve()
rows = json.loads(args.probe_json.read_text())
comparisons = []
for row in rows:
    terms = [f"({c})*E({row['conductor']})^{i}" for i, c in enumerate(row['coefficients'])]
    actual = "+".join(terms) or "0"
    comparisons.append(f"({actual})=E({row['n']})^({row['k']})")
source = f'LOADED_PACKAGES:=rec(chevie:="{gap}/pkg/chevie/");;\n'
source += f'Read("{gap}/pkg/chevie/init.g");;\n'
source += "checks:=[" + ",\n".join(comparisons) + "];;\n"
source += 'Print("CHEVIE_PARITY ",Length(checks)," ",ForAll(checks,x->x),"\\n");\nquit;\n'
result = subprocess.run([str(gap / "bin/gap.linux"), "-l", str(gap / "lib") + "/", "-q"],
                        input=source, text=True, capture_output=True, timeout=120)
expected = f"CHEVIE_PARITY {len(comparisons)} true"
if result.returncode != 0 or expected not in result.stdout:
    raise SystemExit(result.stdout + result.stderr)
print(expected)
