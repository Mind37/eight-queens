# Clean-room specification: the eight-queen generating function

Written December 8, 2026. This is the brief for an **independent second implementation**, written in C++ in a fresh
session from this document alone. Its purpose is to confirm or refute a result already computed once, by
deliberately using different algorithms wherever a different choice exists. Agreement between two implementations that
share no code and few design choices is the evidence that the first result is right.

## 1. Rules of the clean room

**You may read:**
- this file and everything in `cleanroom/` (including `reference/`);
- published literature (arXiv, journals, books), for example the sources in §12;
- general documentation (C++ standard library, compiler, macOS).

**You must not read**, because they contain the first implementation, its design notes, or its answer:
- anything else in the original working folder (`connected/`, `outside/`, `paper/`, all `*.md` notes,
  `*.json` results);
- the website's queens pages and docs (`frontend/**/queens*`, `frontend/**/eight-queens*`, `frontend/**/seven-queens*`,
  `frontend/public/computational-worlds/results/queens*.json`);
- the Mind37/seven-queens GitHub repository (it holds the earlier code archive);
- any saved memory or notes describing how the first implementation works.

If you need a fact not given here, derive it or find it in the literature, and record where it came from in
`cleanroom/NOTES.md`. If you accidentally see forbidden material, write down what you saw in NOTES.md. Don't hide it.

**Other rules:**
- Language: C++17, built with the system `clang++`, using **only the C++ standard library**. Python 3 with **only the
  standard library** is allowed for assembly, checking and glue (no numpy, sympy, GMP, Normaliz, LattE, 4ti2 or
  polymake). Exact big integers: use Python `int`, or write your own in C++.
- All code and outputs go in `cleanroom/`. Put large files and binaries in a `cleanroom/.gitignore`.
- Don't commit or push unless the user asks. Don't deploy anything.
- The answer you produce will be compared afterwards with the first implementation's answer, by someone else.
  You will not be shown that answer.

## 2. The problem

a_q(n) is the number of ways to place q **unlabelled**, mutually nonattacking queens on an n × n board. Two queens
attack if they share a row, a column, a diagonal or an antidiagonal. (Two queens on the same square share a row, so
they attack.)

**Goal:** the exact generating function
  Σ_{n≥0} a_8(n) xⁿ = P(x)/D(x)
with P, D ∈ ℤ[x], **in lowest terms**, D(0) = 1, together with the factorisation of D into cyclotomic polynomials.
deg D is then the least order of a linear recurrence with constant coefficients satisfied by a_8 (for all n ≥ 0,
given P).

For q ≤ 7 the answers are known; they are in `reference/gf_q2.txt … gf_q7.txt` (format in `reference/README.md`). Use
them to validate your pipeline end to end (§9).

## 3. Inclusion–exclusion over flats (Beck–Zaslavsky; Chaiken–Hanusa–Zaslavsky Part I)

Label the queens 1..q and give queen i the position (x_i, y_i) ∈ {1..n}². The space is ℝ^{2q}. For each pair
i < j there are four hyperplanes:

  x_i = x_j,   y_i = y_j,   x_i − y_i = x_j − y_j,   x_i + y_i = x_j + y_j.

That makes 4·C(q,2) hyperplanes in all, forming the arrangement 𝒜_q. All of them are linear (through 0).

A **flat** is a nonempty intersection of some of these hyperplanes. The whole space is the empty intersection. The
flats, ordered by reverse inclusion, form a geometric lattice L(𝒜_q) with bottom element 0̂ = ℝ^{2q}. Write μ(F) for
μ(0̂, F), its Möbius function.

The number of **labelled** nonattacking placements is N_q(n) = q!·a_q(n). It equals the number of integer points of
the box [1,n]^{2q} on no hyperplane. By Möbius inversion:

  N_q(n) = Σ_{F ∈ L(𝒜_q)} μ(F) · L_F(n),   L_F(n) = #( F ∩ ℤ^{2q} ∩ [1,n]^{2q} ).

**Facts about flats** (verify them yourself; they are elementary):
- The four linear forms x, y, x − y and x + y give, for any flat F, four set partitions of the queens: i and j are in
  the same block of the x-partition iff F ⊆ {x_i = x_j}, and likewise for y, d = x − y and a = x + y. F is the
  intersection of the hyperplanes containing it, so F is determined by these four partitions.
- Not every 4-tuple of partitions is a flat. Closure is linear algebra. For example, x_i = x_j and y_i = y_j force
  d_i = d_j and a_i = a_j. Two diagonal equations can force further equations across other queens. Compute the closure
  of a set of hyperplanes as the set of all hyperplanes containing their intersection, using exact rational or integer
  linear algebra.
- The all-ones x-translation and y-translation vectors lie in every flat, so dim F ≥ 2.

## 4. Connected structure and the exponential formula

For a flat F, call queens i and j **linked** if some hyperplane of the pair (i, j) contains F. The connected
components of this graph split F as a product: F = Π_B F_B over the blocks B, where each F_B lives in the coordinates
of the queens in B.

Then:
- L_F(n) = Π_B L_{F_B}(n), because the box is a product.
- μ(F) = Π_B μ(F_B), because the interval [0̂, F] is the product of the intervals [0̂, F_B].

Let C_k(n) = Σ μ(F)·L_F(n) over the **connected** flats F on the k labelled queens {1..k}. The exponential formula
gives

  Σ_{q≥0} N_q(n) t^q / q! = exp( Σ_{k≥1} C_k(n) t^k / k! ),

which is equivalent to the recursion, pointwise in n,

  N_0 = 1,   N_q(n) = Σ_{j=1}^{q} C(q−1, j−1) · C_j(n) · N_{q−j}(n).

C_1(n) = n². You must compute C_1, …, C_8 yourself; don't take C_k for k ≤ 7 from the reference files. The reference
files serve as the check: your C_1..C_7 must rebuild gf_q2 … gf_q7.

A connected flat on k queens has codimension at least k − 1, because it needs a spanning tree of pair equations. So a
connected eight-queen flat has dimension at most 9.

## 5. Symmetry

The group S_q (relabelling queens) × D₄ (the 8 symmetries of the square board) acts on 𝒜_q and on L(𝒜_q). A board
symmetry is an affine map of [1,n]² onto itself, such as x ↦ n + 1 − x. Because every flat is linear and contains the
all-ones vectors, the induced action on flats is linear.

Both μ and L_F(n) are invariant under the group. So C_k(n) = Σ_{classes [F]} |[F]|·μ(F)·L_F(n), with |[F]| the
number of labelled flats in the class (the orbit size).

The 180° rotation, x ↦ n + 1 − x and y ↦ n + 1 − y, fixes every flat, so the group acting on flats has order 4·q!.
Prove this yourself before relying on it.

Using S_q at least is essential at k = 8: there are about 5·10¹¹ labelled flats on 8 queens.

## 6. Counting L_F(n): Ehrhart theory

Translate by the all-ones vector, which lies in F:

  L_F(n) = #( Λ_F ∩ (n−1)·Q_F ),   Λ_F = F ∩ ℤ^{2q},   Q_F = F ∩ [0,1]^{2q}.

Q_F is a rational polytope in F, of full dimension in F. Its Ehrhart series with respect to the lattice Λ_F,

  E_F(z) = Σ_{t≥0} #( tQ_F ∩ Λ_F ) z^t,

is rational. The poles of E_F are at roots of unity of order dividing the denominators of the vertices of Q_F,
measured in Λ_F coordinates. Then Σ_{n≥1} L_F(n) xⁿ = x·E_F(x). Remember that Λ_F is F ∩ ℤ^{2q}, which is generally
not spanned by the obvious parametrisation of F. Getting the lattice wrong gives wrong counts, and the checks below
are designed to catch it.

## 7. Assembly and the final rational function

You need N_8(n) as an exact rational function, then reduced to lowest terms. Derive and record a rigorous argument
for whatever assembly method you use. The points to settle:
- the set R of possible pole orders m (primitive m-th roots of unity) of the final series, and a bound on the
  multiplicity of each. Note that a pointwise product of quasi-polynomials can have a period that is the lcm of the
  factors' periods, larger than any single vertex denominator;
- why the number of exact terms or values you use determines the function;
- how you reduce to lowest terms, and a check that the result is reduced.

For an eight-queen run, expect total degree ≤ 16 in n (pole order at x = 1 at most 17) and vertex denominators in the
tens. Use your own data to determine R; don't assume it.

## 8. What must be different from the first implementation

The first implementation made the choices in the left column. **Make a different choice for each row.** The right
column gives acceptable alternatives; others are fine if they are recorded and justified in NOTES.md.

| Step | First implementation (avoid) | Acceptable alternatives |
|---|---|---|
| Class generation | Built classes upward from smaller flats by adding one hyperplane ("upper covers"), breadth-first by rank. | Orderly generation or canonical augmentation (McKay), generating from a different end (for example, contracting from the finest flats), or generating classes of connected flats directly by component structure. |
| Canonical form | Four partitions; colour refinement, then enumeration of the permutations of the refined cells. | Individualisation–refinement of your own design on a different encoding (for example, a graph on queens and hyperplanes), or a minimum-over-group-image method with strong invariants for pruning. It must handle the full 4·q! group. |
| Möbius weights | Weisner's theorem averaged over all hyperplanes containing F, with class-level lower-cover counts obtained by double counting from upper covers. | Weisner's theorem for **one fixed** hyperplane per flat, with lower covers enumerated directly for each representative. Or the defining recursion over the interval, with memoisation by class, where feasible. Or another standard identity, as long as it is proved. Cross-check two methods at small k. |
| Lattice Λ_F | Kernel basis by unimodular column operations. | Hermite or Smith normal form of your own implementation, or a basis from a different construction, checked by computing the index. |
| Vertices | Extreme rays of the homogenised cone by double description. | Basis enumeration (solve every choice of tight constraints, keep the feasible ones) or reverse search. |
| Triangulation | Pulling triangulation. | Placing (beneath–beyond) triangulation, or a regular triangulation from generic lifting heights. Or avoid triangulating Q_F: Brion / vertex cones with a signed decomposition. |
| No double counting | Half-open decomposition (Köppe–Verdoolaege) with a lexicographically perturbed generic point. | A disjoint union of the relative interiors of all faces of the triangulation (Stanley), with open parallelepiped counts. Or inclusion–exclusion over the face poset of the triangulation. |
| Parallelepiped points | Enumerated through a Hermite-normal-form box. | Through the Smith normal form of the simplex's generator matrix (the group ℤ^d / generators), or by another proved enumeration. |
| Assembly | Modular arithmetic: series to a fixed length modulo primes near 2⁶¹, then Chinese remaindering. | Exact big-integer arithmetic throughout (Python `int` or your own C++ big integers). |
| Lowest terms | Exact division by candidate cyclotomic factors. | Exact Berlekamp–Massey on enough exact terms (with the length justified by your bound), or a polynomial gcd over ℤ/ℚ of your own. |

Other freedoms:
- You may merge flats that give identical polytopes, for example flats where queens are forced onto the same square.
  This is optional: prove the merge correct if you use it.
- Multithreading is up to you.

## 9. Validation ladder (each step must pass before the next)

1. **Labelled lattice, k ≤ 4.** Build L(𝒜_k) by brute force, labelled with no symmetry, and compute μ by the defining
   recursion. Your classes, orbit sizes and weights must reproduce every labelled flat's μ. The orbit sizes must sum
   to the number of labelled flats.
2. **Lattice identities, all k ≤ 8.** Σ μ(F) over all labelled flats = 0. Every μ is an integer. μ is multiplicative
   over components. The characteristic polynomial's coefficients alternate in sign.
3. **Single polytopes.** For a sample of classes in every dimension 2..9, compare L_F(n) from your Ehrhart series with
   a brute-force count of integer points of F in [1,n]^{2q} for several small n. The brute force must enumerate the
   box directly, **not** through your lattice basis, so that a wrong lattice is caught. Show that it catches one: for
   example, deliberately use an index-2 sublattice once and see the check fail.
4. **End to end, q = 2..7.** Your C_1..C_7 and the recursion must reproduce `reference/gf_q2.txt` … `gf_q7.txt`
   exactly, P and D coefficient by coefficient after reduction. q = 7 is the main gate.
5. **Scale check.** Before the eight-queen run, measure your k = 7 run and a capped k = 8 sample, and estimate the k = 8
   time and memory (§11). Don't start a run you project to exceed the budget. Report the projection instead.
6. **Eight queens.** Run, assemble, reduce.
7. **Acceptance.** Only now open `reference/q8_terms.txt`. The series must reproduce all 21 terms. Also check the top
   coefficients of the quasi-polynomial u_8(n) = Σ γᵢ n^{16−i} (unlabelled count) against Chaiken–Hanusa–Zaslavsky
   Part V (arXiv:1609.00853), Corollary 5.1: γ₀ = 1/8!, γ₁ = −(5/3)/6!,
   γ₂ = (1/(2!·6!))·((25/9)(6)₂ + (61/6)·6 + 3), γ₃ = −(1/(3!·6!))·((125/27)(6)₄ + (305/6)(6)₃ + (681/5)(6)₂ + 73·6 + 2),
   where (x)_k is the falling factorial. Also: γ₀–γ₄ are constant in n, and γ₅ has period 2.

If a step fails, find the cause. Never adjust anything to make a later check pass.

## 10. Deliverables (all in `cleanroom/`)

- **Source code**, plus `README.md` with exact build and run commands for every step.
- **`NOTES.md`:**
  - every design decision and how it differs from §8's left column;
  - the arguments for §5's group claims, the §7 assembly bound and the reduction;
  - sources consulted;
  - anything forbidden that you saw;
  - timings and memory.
- **`result_q8.json`:** `{"q": 8, "P": [...], "D": [...], "exponents": {m: e_m}}`. Coefficients as decimal strings,
  from x⁰ upward. D(0) = 1, lowest terms, D = Π Φ_m^{e_m} up to sign.
- **Intermediate results, for comparison afterwards:**
  - the exact generating functions of C_1(n) … C_8(n);
  - for each k ≤ 8, the number of classes and connected classes, and connected classes by dimension;
  - the number of distinct polytopes counted;
  - the largest vertex denominator (and where it occurs);
  - for the decomposition, the total pieces and points counted.
- **Logs** of the validation steps and of the eight-queen run.

## 11. Resources and budget

- **Machine:** this Mac, 10 cores, 24 GB RAM. Keep peak memory under about 16 GB. Other work may be running.
- **Machine time:** aim for under 10 hours for the eight-queen run. The hard limit is 72 hours, including assembly.
  Run long jobs in the background, with progress output and the ability to resume if practical.
- **Scale to expect:**
  - a few million classes of connected flats at k = 8, with polytopes of dimension up to 9;
  - with triangulation methods, billions of simplices and tens of billions of parallelepiped points in total;
  - so the per-polytope inner loops must be tight, with no per-simplex heap allocation and no big integers in the hot
    path, unless proven bounded.
- **Development time:** expect about 2–4 working days.

## 12. Literature

- M. Beck, T. Zaslavsky, *Inside-out polytopes*, Adv. Math. 205 (2006).
- S. Chaiken, C. R. H. Hanusa, T. Zaslavsky, *A q-queens problem*:
  - I. General theory, arXiv:1303.1879;
  - II. The square board, arXiv:1402.4880;
  - III. Nonattacking partial queens, arXiv:1402.4886;
  - IV. Attacking configurations and their denominators, arXiv:1807.04741;
  - V. Some of our favorite pieces, arXiv:1609.00853.
- R. P. Stanley, *Enumerative Combinatorics* vol. 1, ch. 3 (Möbius functions, Weisner's theorem) and ch. 4 (rational
  generating functions, quasi-polynomials, Ehrhart theory).
- M. Beck, S. Robins, *Computing the Continuous Discretely* (Ehrhart theory, triangulations, Brion's theorem).
- J. A. De Loera, J. Rambau, F. Santos, *Triangulations* (placing and regular triangulations).
- B. D. McKay, *Isomorph-free exhaustive generation*, J. Algorithms 26 (1998).
- OEIS A252593 (a_8) and the GFs for q ≤ 7 (A036464, A047659, A061994, A108792, A176186, A178721).

## 13. How to start (suggested)

1. Read §§2–9 and write NOTES.md's design section, choosing one alternative for each row of §8, before writing code.
2. Build validation step 1 (brute-force labelled lattice, k ≤ 4) first. Everything else is checked against it.
3. Build the counting engine and validation step 3 on small hand-made flats, before running on generated classes.
4. Get q ≤ 6 end to end in a simple form, then make it fast, then q = 7, then the k = 8 projection.
