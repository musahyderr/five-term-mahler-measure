"""Run every verification program and compare its output with expected/.

    python run_all.py              # run all and compare (about 5-10 minutes on a laptop)
    python run_all.py --quick      # skip the two slowest runs
    python run_all.py --generate   # rewrite expected/ (maintainers only)

Timing figures are removed before comparison.  Exit status 0 means every output matched.
"""
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = HERE / "expected"

# (name, arguments, slow)
RUNS = [
    ("check", ["check.py"], False),                         # exact finite proof at T = 1.23, standard library only
    ("adverse", ["adverse.py"], False),                     # corrupted copies of check.py must be rejected
    ("mutations", ["mutations.py", "check.py"], False),     # 24 further corruptions, named rejections
    ("cutoffs", ["cutoffs.py", "123/100", "1231/1000", "5/4"], False),
    ("fourterm_torsion", ["fourterm_torsion.py", "80"], False),
    ("direct", ["direct.py"], False),                       # dense FLINT cross-check at T = 1.23
    ("enumerate_1.23", ["enumerate.py", "123", "100"], False),
    ("enumerate_1.231", ["enumerate.py", "1231", "1000"], False),
    ("enumerate_5-4", ["enumerate.py", "5", "4", "23", "32", "18"], True),
    ("screen_5-4", ["screen.py"], True),                    # root squaring + Arb at T = 5/4
    ("proofcheck", ["proofcheck.py", "47"], False),         # constants and torsion inventory, two ways
]

TIMING = re.compile(r"\(\s*\d+(\.\d+)?\s*s\)|\b\d+(\.\d+)?\s*s\b(?=\)?\s*$)")


def normalise(text):
    lines = []
    for line in text.replace("\r\n", "\n").split("\n"):
        line = TIMING.sub("(time)", line).rstrip()
        if "IntegrationWarning" in line or "warnings.warn" in line:
            continue
        lines.append(line)
    while lines and not lines[-1]:
        lines.pop()
    return "\n".join(lines) + "\n"


def main():
    generate = "--generate" in sys.argv
    quick = "--quick" in sys.argv
    only = next((a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")), None)
    EXPECTED.mkdir(exist_ok=True)
    failures = []
    for name, args, slow in RUNS:
        if only is not None and name not in only:
            continue
        if quick and slow:
            print(f"SKIP  {name}")
            continue
        t0 = time.time()
        proc = subprocess.run([sys.executable, "-B", "-E", "-s", *args], cwd=HERE,
                              capture_output=True, text=True, encoding="utf-8")
        out = normalise(proc.stdout)
        dt = time.time() - t0
        target = EXPECTED / f"{name}.txt"
        if proc.returncode != 0:
            failures.append(name)
            print(f"FAIL  {name}: exit {proc.returncode}\n{proc.stderr[-2000:]}")
            continue
        if generate:
            target.write_text(out, encoding="utf-8", newline="\n")
            print(f"WROTE {name} ({dt:.0f}s)")
        elif target.read_text(encoding="utf-8") == out:
            print(f"OK    {name} ({dt:.0f}s)")
        else:
            failures.append(name)
            (HERE / f"{name}.actual.txt").write_text(out, encoding="utf-8", newline="\n")
            print(f"DIFF  {name}: output differs; see {name}.actual.txt")
    if failures:
        print("FAILED:", ", ".join(failures))
        sys.exit(1)
    print("ALL OUTPUTS MATCH" if not generate else "expected/ regenerated")


if __name__ == "__main__":
    main()
