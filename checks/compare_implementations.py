"""Compare the two implementations' results coefficient by coefficient.

    python3 checks/compare_implementations.py

results/result_q8.json comes from the first implementation (cpp/), second-implementation/result_q8.json from the
independent second one, and results/logs/result_q8_variant1.json from the first implementation rerun with different
triangulation and decomposition choices and different CRT primes.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
load = lambda p: json.loads((ROOT / p).read_text())
a = load("results/result_q8.json")
for name, path in [("second implementation", "second-implementation/result_q8.json"),
                   ("variant rerun", "results/logs/result_q8_variant1.json")]:
    b = load(path)
    same = ([int(x) for x in a["P"]] == [int(x) for x in b["P"]] and [int(x) for x in a["D"]] == [int(x) for x in b["D"]]
            and {int(k): int(v) for k, v in a["exponents"].items()} == {int(k): int(v) for k, v in b["exponents"].items()})
    print(f"{name}: P ({len(a['P'])} coefficients), D ({len(a['D'])}) and exponents identical: {same}")
    assert same
