# Clean-room implementation notes (A252593, eight queens)

Started 2026-12-08 from `SPEC.md` alone.

## 0. Forbidden material seen (SPEC §1: disclose, don't hide)

Before and while starting this session, the following reached my context without my opening any forbidden file:

1. **Saved-memory index line** (auto-loaded into every session from the user's Claude memory, not opened by me):
   "A252593 queens status — q=7 published; q=8 GF computed 2026-12-07, **least order 477 confirmed**; reproduction
   pending". So I know the first implementation's claimed deg D = 477. I did not read the memory file behind it.
2. **Git context** (auto-loaded): recent commit subjects, including "Eight queens: exact generating function, least
   recurrence order 477", "Eight queens: pilot measurements, hard blocks, and the connected-structure route",
   "Eight queens pilot: Omega step is the bottleneck; plan to reduce it". Also file *names* from `git status`:
   `connected/assemble_gf.{cpp,py}`, `connected/ehrhart_engine.cpp`, `q8-plan.md`, `status02.md`, and website
   files for queens pages. I have not opened any of them.
3. While looking for the spec I ran `find` from the repo root, which printed only the path of this `cleanroom/` folder.

Mitigation: nothing in this implementation uses the number 477. Every bound (§7) is derived from my own C_k data, and
the term count used for the reduction is computed from that bound, not from 477. Acceptance (§9 step 7) compares only
with `reference/q8_terms.txt` and CHZ Part V.

## 1. Design (SPEC §8: one alternative per row)

| Step | First implementation (avoided) | This implementation |
|---|---|---|
| Class generation | upper covers, BFS by rank | **Canonical augmentation (McKay) by adding one queen**, depth-first, staying inside *connected* flats. The canonical deletion is a non-cut queen of the link graph. |
| Canonical form | 4 partitions; colour refinement then permuting cells | **Individualisation–refinement** of my own design on the bipartite graph *queens ↔ blocks* (a block = a non-singleton class of one of the 4 forms, coloured by form), run under each of the 4 form permutations induced by D₄. Leaf = labelled code; canonical form = minimum leaf. All minimal leaves = the automorphism coset, giving the stabiliser order and queen orbits. |
| Möbius weights | averaged Weisner, double counting from upper covers | **Weisner with one fixed hyperplane H per flat**: μ(F) = −Σ μ(G) over the lower covers G of F with G ⊄ H. The lower covers are enumerated directly for each representative, by recursive hyperplane enumeration of the vector matroid of S_F = {hyperplanes ⊇ F}. μ(G) comes from the class table, multiplied over G's components. Cross-check: the defining recursion on the brute-force labelled lattice (k ≤ 4). |
| Lattice Λ_F | kernel basis by unimodular column operations | **RREF over ℚ, then a congruence lattice in the free coordinates via my own Smith normal form**: Λ_F ≅ {t ∈ ℤ^d : N t ≡ 0 (mod D)}. Checked by its index (product of the SNF factors) and by brute-force counts (§9 step 3). |
| Vertices | double description on the homogenised cone | **Basis enumeration by depth-first search over tight coordinates** (each vertex reached through its lexicographically first tight basis), pruned with a floating-point LP feasibility test; every vertex is verified in exact arithmetic. |
| Triangulation | pulling | **Placing (beneath–beyond)** triangulation. |
| No double counting | half-open decomposition (Köppe–Verdoolaege) | **Stanley: disjoint union of the relative interiors of all faces** of the triangulation, each with an open parallelepiped count. |
| Parallelepiped points | HNF box | **Smith normal form of the face's generator matrix**: points ↔ ⊕ ℤ/s_i. |
| Assembly | modular series + CRT | **Exact big integers throughout** (C++ `__int128` with overflow checks for accumulation, Python `int` for everything after). |
| Lowest terms | exact division by cyclotomic candidates | **Exact Berlekamp–Massey over ℚ** on a number of terms justified by a bound derived from my own data. As a cross-check, a polynomial gcd over ℚ of my own. |

Details and proofs follow in the sections below as each part is built.

## 2. Flats, symmetry and classes

**Representation.** A flat on k queens is stored as its four set partitions (forms x, y, d = x − y, a = x + y).
Closure of a set of hyperplanes: exact fraction-free echelon form of their normals (`Span`, int64 with gcd
normalisation and overflow checks), then every pair hyperplane is tested for membership in the row space.

**Group (SPEC §5), proved here.**
- A board symmetry g is an affine map p ↦ A p + b of [1,n]², with A in the 8-element group of signed permutation
  matrices and b ∈ {0, n+1}². It acts on placements queen by queen. A pair equation ℓ(p_i) = ℓ(p_j) (ℓ one of the four
  forms) maps to ℓ(A⁻¹(p_i − b)) = ℓ(A⁻¹(p_j − b)), i.e. (ℓ∘A⁻¹)(p_i) = (ℓ∘A⁻¹)(p_j): the translation cancels.
  ℓ∘A⁻¹ is ± one of the four forms: transpose (x,y) ↦ (y,x) sends x ↔ y, d ↦ −d, a ↦ a; reflection x ↦ n+1−x
  sends x ↦ −x, y ↦ y, d ↔ −a. So g permutes 𝒜_q, acting on forms by a permutation σ_g of {x,y,d,a}, and maps
  flats to flats (images of intersections are intersections of images), preserving the lattice order, hence μ.
- σ is a homomorphism from D₄ onto V = {id, (x y), (d a), (x y)(d a)}: the generators give (x y) and (d a),
  which commute. Its kernel has order 8/4 = 2 and contains the 180° rotation (x,y) ↦ (n+1−x, n+1−y), which
  sends every form ℓ to −ℓ, so σ = id. A flat is determined by its four partitions and g sends the partition of form
  ℓ to the partition of form σ_g(ℓ), so the rotation fixes every flat, and the group acting on flats is S_q × V,
  of order 4·q!.
- L_F(n) is invariant: the affine map p ↦ A p + b sends F ∩ ℤ^{2q} ∩ [1,n]^{2q} bijectively onto
  g(F) ∩ ℤ^{2q} ∩ [1,n]^{2q}. Here g(F) is the linear flat A·F, and the translation part b = (n+1)·(combination of the
  all-ones x and y vectors) lies in every flat.

**Canonical form.** Individualisation–refinement on the incidence structure queens ↔ blocks of the four
partitions. The refinement is iterated to stability. A queen's new colour is (old colour, and for each form the
multiset of colours of the other members of its block). Individualisation takes the first non-singleton cell and
branches on each member. A leaf (discrete ordering) gives the relabelled four partitions as a 96-bit code. This is
run for each of the 4 form permutations in V, and the canonical form is the minimum code. There is no automorphism
pruning, so all leaves are visited. The refinement and branching are isomorphism-invariant, so the set of leaves
attaining the minimum is exactly one coset of Aut(F) in S_k × V. The number of minimal leaves is therefore |Aut(F)|,
and the orbit size is 4·k!/|Aut(F)|.
*Twin pruning* (added for k = 8; class tables and μ identical to the unpruned version for k ≤ 6). Queens with
identical memberships in all four forms, i.e. on the same square, are *twins*. Every permutation of a twin class is
an automorphism, and these permutations form a normal subgroup T ⊴ Aut(F). When branching on a cell, the search
individualises only the first member of each twin class, so the explored leaves are exactly those whose twin
classes appear in increasing label order: one leaf per T-coset. Then |Aut| = (#minimal explored leaves)·Π(size!).
In the augmentation test the new queen's orbit is the union over its twins.

**Class generation by canonical augmentation (McKay 1998), adding a queen.** Facts used (proved):
1. *Restriction.* For a flat F on k queens and a queen v, the hyperplanes among the other queens that contain F
   form a closed set, i.e. a flat F' of 𝒜_{k−1}. (If h is among the other queens and contains ∩S', it contains
   the projection of F, hence F.) Its partitions are F's partitions with v deleted. F's link graph restricted to
   the others is F' 's link graph.
2. *Recovery.* F is the closure of F' plus v's memberships (v joins at most one block of F' per form). The child
   candidates of a parent class are therefore the ≤ Π_f (b_f + 1) choices, and a candidate is a flat iff its closure
   adds nothing.
3. Every connected graph has a non-cut vertex, so every connected flat on k queens has a connected parent.
   *Canonical deletion:* among the non-cut queens, the one with the largest canonical position. It is well defined
   on the orbit. A candidate is accepted iff the new queen lies in the Aut-orbit of the canonical deletion queen,
   i.e. some minimal leaf puts it at that position. Accepted children of one parent are deduplicated by canonical
   code, which removes the Aut(parent) duplicates. A global check confirms that no code repeats across parents.

## 3. Möbius function

**Weisner with one fixed atom.** For F ≠ 0̂ and an atom H ≤ F (a hyperplane containing F), Weisner's theorem
(Stanley EC1, Cor. 3.9.3) in [0̂, F] gives Σ_{x : x ∨ H = F} μ(0̂, x) = 0. By semimodularity x ∨ H = F forces
x = F or x a coatom of [0̂,F] with x ≱ H. So μ(F) = −Σ μ(G) over the lower covers G of F (flats G ⊋ F,
dim G = dim F + 1) with G ⊄ H. H is the first hyperplane of S_F in (form, i, j) order.

**Lower covers enumerated directly.** They are the matroid hyperplanes (rank r−1 flats) of the vector matroid on the
normals of S_F. Recursive enumeration: each hyperplane X is produced once, in the branch of its first element w_t.
Contract w_t (project the later vectors modulo w_t), mark w_0..w_{t−1} and H as forbidden (projected too), and
recurse with rank r−1. A branch dies as soon as a forbidden vector becomes 0 (it lies in the span already chosen).
Leaves are closed by testing every element of S_F against the span. μ(G) is then the product of class values over
G's link components (multiplicativity, SPEC §4), looked up by canonical code. Classes are processed by increasing
codimension, so every value needed already exists.

**The lattice top** (all queens on one square, orbit size 1) has a huge interval. For it I use the defining relation
Σ_{x∈L} μ(0̂,x) = 0 (k ≥ 2), summed through the exponential formula. Let m_j = Σ over connected labelled flats on j
queens of μ = Σ_classes orbit·μ, and T(n) = Σ over set partitions of [n] of Π m_{|B|}. Then T(k) = 0 gives m_k, and
μ(top) = m_k − Σ_{other k-classes} orbit·μ.
**Cross-check:** for k = 2..6 this value equals Weisner's for the top (computed both ways in `classes`). The whole
μ table for k ≤ 5 agrees with the defining recursion on the brute-force labelled lattice (validation step 1).

## 4. Ehrhart series

**Lattice.** RREF over ℚ of the equations gives free coordinates t ∈ ℤ^d with pivot coordinates M t. Then
Λ_F ≅ {t : M t ∈ ℤ^r} = {t : N t ≡ 0 (mod D)} with N = D·M integral. A diagonal form P N Q = diag(s) (my own
row/column reduction; the divisibility chain is not needed) gives Λ_F = Q·diag(D / gcd(D, s_i))·ℤ^d. The index
[ℤ^d : Λ'] is the product of these factors. Every basis vector is checked to satisfy the equations exactly. The
brute-force check of step 3 catches a wrong lattice: an index-2 sublattice fails on all 7 sampled classes
(`logs/step3_sublattice_negative.log`).

**Polytope.** Q = {u ∈ ℝ^d : 0 ≤ r_c·u ≤ 1} over the distinct coordinate rows r_c of the basis.

**Vertices: basis enumeration.** Depth-first over the rows in order. At a row independent of those chosen, branch
{tight at 0, tight at 1, strictly inside}; at a dependent row, no branching. A vertex v is reached exactly once,
along the lexicographically first basis inside its tight set. At a leaf (rank d) the point is solved exactly (i128
Gauss–Jordan) and kept iff it satisfies all bounds and its "inside" rows are strictly inside. Pruning: a reachability
rank test, and a floating-point phase-1 simplex LP that prunes only on clear infeasibility (> 1e−7), so it never
loses a vertex up to that tolerance. It is skipped when the last feasible point already satisfies the node's
constraints. Exactness of the vertex set is also covered by the brute-force comparisons.

**Triangulation: placing (beneath–beyond).** Homogeneous primitive vertex rays w_v = (h_v u_v, h_v). The first d+1
affinely independent vertices form the initial simplex. Each later vertex p is joined to every boundary facet it
sees strictly beyond, and the boundary is updated through horizon ridges. Facet normals are computed by exact
fraction-free (Bareiss) Gauss–Jordan, falling back to i128, and oriented by an interior reference point.

**No double counting: Stanley's decomposition into relatively open faces.** tQ is the disjoint union over the faces
σ of the triangulation, including the empty face, of relint(tσ). The cone over relint σ has lattice points
⊔_{p ∈ Π°(σ)} (p + Σ ℕ w_v), with Π°(σ) = {Σ λ_v w_v : 0 < λ_v ≤ 1} ∩ ℤ^{d+1}. So
E_Q(z) = Σ_σ Σ_{p ∈ Π°(σ)} z^{ht p} / Π_{v ∈ σ} (1 − z^{h_v}).

**Parallelepiped points: Smith/diagonal form of the generator matrix.** For a full simplex σ with generators W,
P W Q = diag(s). Lattice points of span(W) correspond to y ∈ ℤ^D (via P), and W ℤ^D to diag(s) ℤ^D, so
G_σ = (Λ ∩ span W)/W ℤ^D ≅ ⊕ ℤ/s_i. Coordinates λ = Q·(y/s), and the representative in [0,1)^D is the fractional
part. **Face lemma (used to avoid a Smith form per face):** for a face τ ⊆ σ, the points of Π°(τ) are in bijection
with {g ∈ G_σ : supp(g) ⊆ τ}, via λ_i(p) = λ_i(g) for i ∈ supp g and 1 for i ∈ τ ∖ supp g. Proof: reducing
p ∈ Π°(τ) modulo W ℤ^D gives a class supported in τ. Conversely, rep(g) + Σ_{τ∖supp} w_i ∈ Λ lies in Π°(τ), and
the two maps are inverse. The height is ht(g) + Σ_{i ∈ τ∖supp g} h_i.
**Face deduplication per placing step:** the new faces created when p is placed are exactly the faces containing
p (the others are faces of old boundary facets), so a face set cleared at every step suffices. Each face is counted
through the first new simplex that contains it.
**Cross-check:** an earlier per-face implementation (a Smith form per face, global face hash) gave byte-identical
C_4, C_5 and C_6.

**Products (optional merge, proved).** Take the matroid components of the coordinate rows, computed from
fundamental circuits relative to a greedy basis. If there are several, the coordinates split into groups C_j with
F = Π_j π_j(F), Λ_F = Π_j (π_j(F) ∩ ℤ^{C_j}) and Q = Π_j Q_j. Each factor's lattice is the column lattice of its
rows, with a basis from a diagonal form. So L_Q(t) = Π L_{Q_j}(t). The product series is rebuilt exactly: its
pole profile E_m comes from the factors' profiles by the lcm argument of §5 below, it is covered by
Π_r (1 − z^{h_r}) with h_r = lcm{m : E_m ≥ r}, and the numerator is that denominator times the series truncated
below its degree. This is exact because every Ehrhart series here is proper (see §5). Validated by brute force and
by q ≤ 6 end to end.

## 5. Assembly, bound and lowest terms (SPEC §7)

Ψ_1 = 1 − x and Ψ_m = Φ_m for m > 1, so 1 − x^h = Π_{m|h} Ψ_m and Ψ_m(0) = 1.

1. **Every L_F is a quasi-polynomial for all n ≥ 0.** For n ≥ 1, L_F(n) = Ehr_Q(n−1), a quasi-polynomial in
   t = n−1 ≥ 0 (Ehrhart, rational polytopes). At n = 0, L_F(0) = 0. By Ehrhart–Macdonald reciprocity,
   Ehr_Q(−1) = (−1)^d #(relint Q ∩ Λ_F). The centre (½,…,½) lies in F (it is ½ of the all-ones x and y vectors)
   and in the open cube, so relint Q = F ∩ (0,1)^{2k}, which contains no integer point. So Ehr_Q(−1) = 0 = L_F(0).
   Hence Σ_{n≥0} L_F(n) xⁿ = x·E_F(x) is a *proper* rational function, and so is every C_k GF.
2. **Pole profile of C_k.** The engine writes C_k = x·Σ_sig num_sig(x)/Π_{h∈sig}(1 − x^h). So
   e_m ≤ max_sig #{h ∈ sig : m | h} bounds the multiplicity of Ψ_m. Each C_k is then reduced exactly (item 4),
   and the reduced C_k's actual exponents are used from here on.
3. **Bound for N_q.** A proper rational function with denominator Π Ψ_m^{e_m} is, for all n ≥ 0,
   Σ_ζ p_ζ(n) ζⁿ with ζ running over the m-th roots of unity and deg p_ζ ≤ e_m − 1. A pointwise product of two such
   terms is (p p')(ζζ')ⁿ: the degrees add and the order of ζζ' divides lcm(ord ζ, ord ζ'). N_q is a sum of products
   C_{j1}···C_{js} with j1+…+js = q (the recursion of SPEC §4). So the multiplicity of Ψ_m in N_q's denominator is at
   most E_m = 1 + max Σ_i (e^{(j_i)}_{m_i} − 1), over integer partitions of q and over m_i ∈ R_{j_i} with
   m | lcm(m_i). It is computed by a DP over lcm values. a_q = N_q/q! is a quasi-polynomial for all n ≥ 0, so
   Σ a_q(n) xⁿ = P/D with D | D_bound = Π Ψ_m^{E_m} and deg P < deg D ≤ B = deg D_bound.
4. **Determination and lowest terms: exact Berlekamp–Massey.** The sequence has linear complexity L = deg D ≤ B
   (lowest terms, proper: no initial exceptions). By Massey (1969), 2L terms determine the minimal LFSR uniquely and
   BM finds it, so BM on 2B exact terms returns the connection polynomial D (D(0) = 1) of the reduced fraction.
   BM runs in integers (fraction-free update C ← b·C − d·x^m·B with gcd normalisation, equivalent to the
   rational form). Then P = D·A mod x^L. Checks:
   (i) the recurrence holds on all computed terms, 40 more than 2B;
   (ii) D factors completely into Ψ_m with exponents ≤ E_m. Exact division is used here only to *factor* the
   result, not to reduce it;
   (iii) P is not divisible by any Ψ_m dividing D (exact remainder over ℚ), so gcd(P, D) = 1;
   (iv) for q ≤ 7, P and D equal the reference coefficient by coefficient.

## 3b. Point-plus-one flats (added during the k = 8 run)

The first k = 8 Möbius run (`logs/classes_k8_attempt1_killed.log`) spent over 3.5 hours on two classes, still
unfinished, inside the lower-cover recursion. In both, seven queens sit on one square P and the eighth shares exactly
one form with P: column, or diagonal (row and antidiagonal are the same classes under V). I stopped it and used:

**Lemma.** Let F have k−1 queens on one square and queen v sharing exactly one form ℓ with them. Then
μ(F) = −(k−1)·μ(top_{k−1}).
*Proof.* [0̂, F] is the lattice of the localisation A_F = {H ⊇ F}: all of 𝒜_{k−1} on the other queens, plus the
k−1 hyperplanes ℓ(p_v) = ℓ(p_i). By the finite-field method (Crapo–Rota; Athanasiadis 1996), for all large primes p
χ_{A_F}(p) = #{points of F_p^{2k} off every H ∈ A_F}. Count that set: the other queens contribute χ_{𝒜_{k−1}}(p).
For such a point their ℓ-values are pairwise distinct (ℓ_i = ℓ_j is a hyperplane of 𝒜_{k−1}). Write ℓ and a second
coordinate (y if ℓ = x, x if ℓ = d) as coordinates of p_v, an invertible change over ℤ. Then ℓ(p_v) has p − (k−1)
choices and the other coordinate p choices. So χ_{A_F}(t) = χ_{𝒜_{k−1}}(t)·(t − (k−1))·t as polynomials. With
χ_A(t) = Σ_{X} μ(0̂,X) t^{dim X}, the lowest terms are μ(F)·t³ and μ(top_{k−1})·t² respectively. ∎
**Cross-check:** for k = 2..7 the lemma equals Weisner's value for both classes, and `classes` verifies this on
every run (e.g. k = 7: −393628320). It replaces Weisner only for k = 8.

## 5b. Assembly as actually run for q = 8

C_8 as written by the engine has 143,381 signature terms, and its signature-derived pole bound has degree 100,412.
The product polytopes produce layered denominators with large lcm periods (up to 20020); this bound is valid but
loose. Expanding it in Python was infeasible, so `bin/cvalues` expands C_8(n), n = 0..200,864, in C++. Expansion of
num/Π(1−x^h) is prefix sums only (additions), done in my own fixed-width 384-bit two's-complement integer. Every
final value is checked to be within 320 bits (actual: ≤ 58 decimal digits ≈ 193 bits), and intermediate values are
bounded by |num|·T^10 < 2^300. It reproduces Python's exact expansion of C_7 term for term. BM on 200,824 terms
then gives C_8 in lowest terms: deg D = 379, poles only at m ≤ 21. The large product periods all cancel. Its
exact profile feeds the q = 8 bound.

## 6. Results

**a_8 generating function** (`result_q8.json`): P/D in lowest terms, **deg D = 477**, deg P = 476, D(0) = 1,
D = Π Ψ_m^{e_m} with
e = {1:17, 2:12, 3:10, 4:8, 5:8, 6:6, 7:6, 8:6, 9:4, 10:4, 11:4, 12:4, 13:4, 14:2, …, 21:2} (each 14 ≤ m ≤ 21 with
exponent 2). The bound from my own data (§5) also had degree 477, so it is attained exactly. BM ran on 954 terms;
the recurrence was verified on 995 terms; no Ψ_m divides P. a_8(0..12) = 0,…,0, 92, 13848, 636524, 14803480,
207667564.

**Acceptance (step 7, `logs/step7_acceptance.log`): PASS.** a_8(1..21) equals all 21 terms of
`reference/q8_terms.txt`. γ₀ = 1/40320, γ₁ = −1/432, γ₂ = 221/2160 and γ₃ = −18439/6480 equal CHZ Part V Cor. 5.1.
γ₄ = 1084549/19440 is constant. γ₅ = −883967/1080 + (1/480)(−1)ⁿ has period 2.

**Intermediate results**: `cgf_C1_C8.json` (C_1..C_8 in lowest terms) and `results_intermediate.json`.

| k | classes of all flats | connected classes | labelled flats | connected classes by dim (2..k+1) |
|---|---|---|---|---|
| 5 | 632 | 509 | 178,276 | 1, 70, 207, 172, 59 |
| 6 | 8,274 | 7,283 | 17,202,935 | 1, 690, 2413, 2600, 1297, 282 |
| 7 | 154,011 | 142,308 | 2,522,481,093 | 1, 11084, 40725, 49566, 29805, 9652, 1475 |
| 8 | 3,886,592 | 3,683,371 | 531,693,817,124 | 1, 259078, 957775, 1234782, 823552, 323940, 75635, 8608 |

Classes of all flats are counted by Burnside over V from each connected class's stabiliser image in V
(`bin/vimage`, `count_all.py`). Labelled totals come from the exponential formula and equal brute force for k ≤ 5.

C_k denominators (reduced): C_1 Ψ₁³; C_2 Ψ₁⁴; C_3 Ψ₁⁵Ψ₂²; C_4 Ψ₁⁶Ψ₂³Ψ₃²; C_5 deg 29; C_6 deg 63; C_7 deg 157
(m ≤ 13); C_8 deg 379 (m ≤ 21).

**k = 8 Ehrhart totals:** 3,683,371 polytopes (one per connected class, no merging; product polytopes through
their factors), 1.19·10⁸ vertices, 1.56·10⁹ simplices, 5.32·10¹⁰ open faces, 1.24·10¹¹ parallelepiped points,
4.8·10⁹ LP calls. Largest vertex denominator 21, at the class x:01233552 y:01234515 d:01031366 a:01134534.

## 7. Timings and memory (this Mac, 10 cores)

| stage | wall | peak RSS |
|---|---|---|
| classes + μ, k ≤ 7 | 2.5 min | 0.7 GB |
| classes + μ, k = 8 (final run, with §3b) | 48 min (generation 4 min) | 6.5 GB |
| first k = 8 μ attempt (stopped, see §3b) | 4 h | — |
| Ehrhart k = 7: first engine / final engine | 26 min (8 thr) / 4.7 min (3 thr) | 0.8 GB / 0.1 GB |
| Ehrhart k = 8 (37 resumable chunks, 10 thr) | 1 h 51 min | < 1 GB |
| C_8 values (cvalues, 10 thr) | ~3.5 min wall (31 min CPU) | ~0.1 GB |
| assembly + BM q = 8 | 2.8 min | < 1 GB |

Scale check before the run (`logs/step5_*`): projected ~2 h for the k = 8 Ehrhart run (actual 1 h 51 min).

## 8. Sources consulted

Only SPEC.md, `reference/` (gf_q2..q7 during development; q8_terms.txt only at step 7) and standard facts:
Stanley EC1 (Weisner's theorem, Cor. 3.9.3; Rota's sign theorem; Ehrhart quasi-polynomials and Ehrhart–Macdonald
reciprocity; the decomposition of a cone into open faces); McKay 1998 (canonical augmentation); Massey 1969
(BM uniqueness with 2L terms); the finite-field method (Crapo–Rota; Athanasiadis 1996); Oxley (matroid connected
components from fundamental circuits); CHZ Part V Cor. 5.1 as quoted in SPEC §9. No web pages or code were
consulted.
