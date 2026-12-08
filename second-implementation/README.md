# Clean-room eight-queens generating function

An independent implementation of SPEC.md: C++17 (standard library only) plus Python 3 (standard library only).
The design and its proofs are in NOTES.md.

## Build

```bash
cd second-implementation
mkdir -p bin data logs data/C
for p in classes brute_lattice test_polytopes ehrhart_all sample8 cvalues vimage; do
  clang++ -std=c++17 -O2 -Wall -o bin/$p src/$p.cpp
done
```

## Pipeline

| step | command | output |
|---|---|---|
| classes + Möbius, k ≤ K | `bin/classes K data/cK THREADS` | `data/cK/classes_k.txt`: `x y d a` partitions, \|Aut\|, codim, μ |
| Ehrhart sums | `bin/ehrhart_all data/cK/classes_k.txt k THREADS data/C/C_k.txt` | Σ orbit·μ·E_F, grouped by denominator signature |
| assembly | `python3 assemble.py q data/C [--ref reference/gf_qq.txt] [--json out.json] [--cgf cgf.json]` | reduced P/D, cyclotomic exponents |

## Validation ladder (SPEC §9)

1. Labelled lattice, brute force: `bin/classes 5 data/c5 4 && bin/brute_lattice 5 data/c5` → `logs/step1_brute_lattice.log`.
2. Lattice identities: Σμ = 0 and alternating characteristic polynomials (k ≤ 5, in `brute_lattice`).
   Multiplicativity of μ over components is how every disconnected labelled flat is checked in step 1. For
   k = 6..8 the top-flat identity (Σμ = 0 through the exponential formula) is used and cross-checked.
3. Single polytopes vs brute force: `bin/test_polytopes data/cK/classes_k.txt k PER_DIM NMAX`, and the negative test
   with an index-2 sublattice: `... NMAX 2` → `logs/step3_*.log`.
4. End to end q = 2..7: `python3 assemble.py q data/C --ref reference/gf_qq.txt` → `logs/step4_*.log`.
5. Scale check: `bin/sample8 data/c7/classes_7.txt 8 STRIDE THREADS` → `logs/step5_*.log`.
6. Eight queens: `bin/classes 8 data/c8 10`, `bin/ehrhart_all data/c8/classes_8.txt 8 10 data/C/C_8.txt`,
   `python3 assemble.py 8 data/C --json result_q8.json --cgf cgf_C1_C8.json`.
7. Acceptance: `python3 acceptance.py` (opens `reference/q8_terms.txt` and checks CHZ Part V, Cor. 5.1).

## Commands as actually run for q = 8

```bash
bin/classes 8 data/c8 9                                      # logs/classes_k8.log
python3 lattice_identities.py 8 data/c8                      # logs/step2_lattice_identities.log
./run_chunks.sh data/c8/classes_8.txt 8 10 data/C8parts 100000   # resumable; logs/ehrhart_k8.log
python3 merge_parts.py data/C8parts data/C2/C_8.txt
for k in 1 2 3 4 5 6 7; do bin/ehrhart_all data/c8/classes_$k.txt $k 4 data/C2/C_$k.txt; done
clang++ -std=c++17 -O2 -o bin/cvalues src/cvalues.cpp
bin/cvalues data/C2/C_8.txt 200864 10 data/C2/C_8_values.txt
python3 assemble.py 8 data/C2 --cvals 8:data/C2/C_8_values.txt --json result_q8.json --cgf cgf_C1_C8.json
python3 acceptance.py                                        # logs/step7_acceptance.log
clang++ -std=c++17 -O2 -o bin/vimage src/vimage.cpp          # class counts of all flats:
for k in 1 2 3 4 5 6 7 8; do bin/vimage data/c8/classes_$k.txt $k 10; done > data/vimage.txt; python3 count_all.py
```

Outputs: `result_q8.json`, `cgf_C1_C8.json`, `results_intermediate.json`; all logs in `logs/`. `data/` and `bin/`
are git-ignored (regenerable; data/c8 is ~200 MB).
