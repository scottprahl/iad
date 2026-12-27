"""Check the search and the answer for every combination of measurements and constraints.

usage: check_search_cases.py iad_executable search_cases.txt

The sample has a=0.8, b=2, g=0.5, n=1.4, and is 1 mm thick.  Each case is done twice, once
with measurements for this sample and once with measurements for a different one.
"""

import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TRUTH = {"a": 0.8, "b": 2.0, "g": 0.5, "A": 0.4, "F": 1.6, "j": 0.8}
AGREE = {"r": 0.11018, "t": 0.32195, "u": 0.12792}
DIFFER = {"r": 0.09780, "t": 0.16075, "u": 0.07759}  # a=0.7, b=2.5, g=0.3


def run(iad, known, measured, data):
    """Return the search, the mark, and the numbers in the result."""
    command = [iad, "-V", "1", "-x", "32", "-M", "0", "-S", "0", "-n", "1.4", "-d", "1"]
    for name in measured:
        command += ["-" + name, str(data[name])]
    for name in known:
        command += ["-" + name, str(TRUTH[name])]
    done = subprocess.run(command, capture_output=True, text=True, timeout=60, stdin=subprocess.DEVNULL, check=False)
    search = re.search(r"final choice for search = FIND_(\w+)", done.stderr)
    rows = [line.split() for line in done.stdout.splitlines() if re.match(r"\s*\d+\s", line)]
    if not rows:
        return "-", "stopped", None
    return search[1] if search else "-", rows[-1][8], [float(x) for x in rows[-1][1:8]]


def problem(case, answers):
    """Return what is wrong with a case, or an empty string."""
    known, measured, kind, expected_search = case
    for data, (search, mark, values) in zip((AGREE, DIFFER), answers):
        if search != expected_search:
            return f"used {search}"
        if kind == "refuse":
            if mark != "N":
                return f"should be refused but is '{mark}'"
            continue
        if data is AGREE and mark != "*":
            return f"no answer, '{mark}'"
        if data is DIFFER and kind == "over" and mark == "*":
            return "contradictory values are marked '*'"
        if mark != "*":
            continue

        _, r_fit, _, t_fit, mu_a, mu_sp, g = values
        mu_s = mu_sp / (1 - g)
        found = {"a": mu_s / (mu_a + mu_s), "b": mu_a + mu_s, "g": g, "A": mu_a, "F": mu_s, "j": mu_sp}
        for name in known:
            if abs(found[name] - TRUTH[name]) > 0.02 * TRUTH[name]:
                return f"constraint {name} is {found[name]:.4f}"
        for name, fit in (("r", r_fit), ("t", t_fit)):
            if name in measured and abs(fit - data[name]) > 0.001:
                return f"M_{name.upper()} is {fit}"
        if data is AGREE and kind not in ("assume", "two"):
            for name in "abg":
                if abs(found[name] - TRUTH[name]) > 0.02 * TRUTH[name]:
                    return f"{name} is {found[name]:.4f}"
    return ""


def main():
    """Compare all the cases with the table."""
    iad, table = sys.argv[1:3]
    cases, failing = [], []
    with Path(table).open(encoding="utf-8") as file:
        for line in file:
            if line.strip() and not line.startswith("#"):
                known, measured, kind, search, *note = line.split()
                cases.append(("" if known == "-" else known, measured, kind, search))
                failing.append(note == ["known-failure"])

    with ThreadPoolExecutor(4) as pool:
        jobs = [(case[0], case[1], data) for case in cases for data in (AGREE, DIFFER)]
        answers = list(pool.map(lambda job: run(iad, *job), jobs))

    bad = 0
    for i, (case, should_fail) in enumerate(zip(cases, failing)):
        message = problem(case, answers[2 * i : 2 * i + 2])
        if should_fail and not message:
            message = "works now, so remove known-failure from the table"
        elif should_fail:
            continue
        if message:
            bad += 1
            print(f"known={case[0] or '-'} measured={case[1]}: {message}")
    print(f"{len(cases)} cases, {sum(failing)} known failures, {bad} problems")
    sys.exit(bad > 0)


if __name__ == "__main__":
    main()
