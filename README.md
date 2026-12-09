# Eight nonattacking queens on an n × n board

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24991427.svg)](https://doi.org/10.5281/zenodo.24991427)

Archived at Zenodo: [10.5281/zenodo.24991427](https://doi.org/10.5281/zenodo.24991427) always resolves to the latest
version. Version 1.0.3, [10.5281/zenodo.25012724](https://doi.org/10.5281/zenodo.25012724), credits Lemma 2 (inclusion–exclusion over flats) to Beck–Zaslavsky and Chaiken–Hanusa–Zaslavsky.
Version 1.0.2, [10.5281/zenodo.24991812](https://doi.org/10.5281/zenodo.24991812), revises the paper (background, a board figure, corrections from a review, the period
corollary); code and data are unchanged. Version 1.0.1 is
[10.5281/zenodo.24991447](https://doi.org/10.5281/zenodo.24991447); version 1.0.0, the one holding the runs reported in the
paper, is [10.5281/zenodo.24991428](https://doi.org/10.5281/zenodo.24991428).

The exact generating function Σ a₈(n) xⁿ = P(x)/D₈(x), where a₈(n) counts the ways to place eight mutually
nonattacking queens on an n × n board. The reduced denominator

D₈ = (1 − x)¹⁷ Φ₂¹² Φ₃¹⁰ Φ₄⁸ Φ₅⁸ Φ₆⁶ Φ₇⁶ Φ₈⁶ Φ₉⁴ Φ₁₀⁴ Φ₁₁⁴ Φ₁₂⁴ Φ₁₃⁴ Φ₁₄² ⋯ Φ₂₁²

has degree 477, so the least order of a linear recurrence for a₈ is 477, as Kotěšovec conjectured (OEIS A252593).
The numerator P has degree 476.

The paper is in [`paper/eight-queens.pdf`](paper/eight-queens.pdf). The companion result for seven queens is at
[Mind37/seven-queens](https://github.com/Mind37/seven-queens).

## Check the result in a second

```
python3 checks/verify_result.py
```

This needs only Python 3. It checks, from the data files alone, that:
- D is the stated product of cyclotomic polynomials, of degree 477, with Kotěšovec's exponents;
- P/D reproduces the engine's 4,763 coefficients a₈(0..4762) exactly;
- a₈(1..17) agree with OEIS A252593 and a₈(18..21) with the direct counts of `checks/count_direct.cpp`;
- a₈(0..10) agree with a direct backtracking count;
- each of the 21 cyclotomic factors of D has a modular witness that it does not divide P.

The script does not check that the coefficients are the true counts beyond those counted directly. That is what the
method, the two implementations and the paper establish.

There are two more checks:
- `python3 checks/compare_implementations.py` shows that the second implementation and the variant rerun give the
  identical P and D.
- `python3 checks/leading_coefficients.py` compares the top coefficients of the quasipolynomials for q = 3..8 with
  the formulas of Chaiken, Hanusa and Zaslavsky.

## Contents

| Path | What it is |
|---|---|
| `paper/` | The paper (PDF, LaTeX source, and the Markdown it is built from). |
| `cpp/canon_flats.cpp` | Classes of flats of the attack arrangement under S_q × V, and their Möbius values by averaged Weisner and class-level cover counts (paper, Sections 5–6). Writes `classes_q<k>.tsv`. |
| `cpp/ehrhart_engine.cpp` | Exact Ehrhart series of every connected class: block coordinates, integer kernel basis, double description, pulling triangulation, half-open cones, parallelepipeds (Section 7). Writes the per-key numerators of C_k. |
| `cpp/assemble_gf.cpp`, `python/assemble_gf.py` | Assembly (Section 8): the denominator bound, N_q(n) modulo five primes, CRT, the tail check, and reduction to lowest terms. |
| `cpp/reduce_stats.cpp` | Counts the distinct counting problems after merging coincident queens. |
| `python/canon_flats.py`, `python/ehrhart.py`, `python/stage2.py`, `python/assemble.py` | The Python reference implementation of the same steps (exact rationals), used to check the C++ code for q ≤ 6 and single polytopes. `ehrhart.py` also holds the brute-force polytope check that does not use the lattice basis. |
| `second-implementation/` | The independent second implementation, written from `SPEC.md` alone, with different algorithms at every step. `NOTES.md` gives its design, proofs and what its author saw beforehand; `logs/` has its validation ladder and eight-queen run. |
| `checks/` | `verify_result.py`, `compare_implementations.py`, `leading_coefficients.py`, the direct counter `count_direct.cpp`, and `a252593_terms.txt` (the OEIS terms and the direct counts). |
| `results/result_q8.json` | P, D and the cyclotomic exponents of D. |
| `results/queens8.json` | The same with the 21 witnesses, the 17 OEIS terms and the run summary. |
| `results/a_q8_M4763.txt` | a₈(0..4762), one per line, recovered by CRT from the production run's residues. |
| `results/engine_numerators/` | The engine's output for C₁ … C₈: one integer numerator per denominator key. With `assemble_gf` this repeats the assembly in a few minutes without the 10 CPU-hour counting run. |
| `results/lower_q/` | The generating functions for q = 2..7, which the method reproduces (q ≤ 6 as in the OEIS, q = 7 as published). |
| `results/logs/` | The production run (`engine_k8_run.log`, `assemble_gf_q8.log`), class enumeration (`test2_q8.*`), the variant rerun (`engine_v1_k8.*`, `assemble_gf_q8_v1.log`, `result_q8_variant1.json`), the direct counts, and `validation/` (q ≤ 7 reproduction, polytope checks, the labelled-lattice checks). |

## Build and run

Tested on macOS (Apple M4, 10 cores, 24 GB), Apple clang 17, Python 3.10. Only the C++ and Python standard libraries
are needed.

```
cd cpp
clang++ -O2 -std=c++17 -o canon_flats_cpp canon_flats.cpp
clang++ -O2 -std=c++17 -o ehrhart_engine ehrhart_engine.cpp
clang++ -O2 -std=c++17 -o assemble_gf assemble_gf.cpp

# Classes and Möbius values; writes classes_q<k>.tsv (about 4 minutes and 2.6 GB for k = 8, 226 MB file).
for k in 1 2 3 4 5 6 7 8; do ./canon_flats_cpp $k 8 dump; done

# Ehrhart series of every class; k = 8 takes about 66 minutes on 10 threads.
for k in 1 2 3 4 5 6 7 8; do ./ehrhart_engine classes_q$k.tsv 10 engine_k$k.txt; done

# Assembly: bound, CRT, reduction, comparison with Kotěšovec's denominator. Writes result_q8.json.
cp ../python/assemble_gf.py . && python3 assemble_gf.py 8
```

To repeat only the assembly from the archived numerators, decompress
`results/engine_numerators/engine_k8.txt.gz`, put `engine_k1.txt` … `engine_k8.txt` next to `assemble_gf` and
`assemble_gf.py`, and run `python3 assemble_gf.py 8`.

The variant rerun of the paper's Section 9 uses the same binaries:
`EH_PULL=high EH_YSEED=1 ./ehrhart_engine classes_q8.tsv 10 engine_v1_k8.txt`, then
`AG_PREFIX=engine_v1_k AG_TAG=_v1 AG_PRIME_START=1152921504606846975 python3 assemble_gf.py 8`.

The direct counter: `clang++ -O3 -std=c++17 -o count_direct checks/count_direct.cpp`, then
`./count_direct 8 18 10` (75 seconds for n = 18; each further n takes about 2.5 times as long).

The second implementation has its own build and run instructions in `second-implementation/README.md`.

## Notes on these files

- **Edits made for publication.** Comments only: a few header comments referred to internal planning notes, and
  were changed to refer to the paper. In `second-implementation/`, two paths to the original working folder were
  replaced by neutral wording. No code logic was changed. The second implementation's working folder was called
  `cleanroom/`, and its notes use that name.
- **Not included.** The class tables `classes_q<k>.tsv` (226 MB for k = 8; `canon_flats_cpp` regenerates them in
  minutes), the CRT residue files, and the second implementation's binaries and data folder (about 700 MB,
  regenerated by its pipeline).

## License and citation

Code: MIT License (see `LICENSE`). Data files: CC BY 4.0. The paper in `paper/` is © 2026 Bill Parker; it is
included so the archive is self-contained.

If you use this, please cite the paper and this archive (see `CITATION.cff`).

The software was developed with substantial assistance from Claude, an AI system by Anthropic. The author reviewed
the work and takes responsibility for it.
