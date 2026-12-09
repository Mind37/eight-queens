---
title: "Eight nonattacking queens on an $n \\times n$ board: the exact generating function and a minimal recurrence of order 477"
author: '`Bill Parker\\[2pt]\small Mind37`{=latex}'
date: "December 8, 2026"
documentclass: article
classoption: [11pt]
geometry: margin=1in
numbersections: true
colorlinks: true
linkcolor: blue
urlcolor: blue
header-includes: |
  \usepackage{amsmath,amssymb,amsthm}
  \usepackage{booktabs,longtable}
  \usepackage{tikz}
  \usetikzlibrary{decorations.pathreplacing}
  \tikzset{queen/.pic={
    \fill[black] (-0.30,-0.32) rectangle (0.30,-0.20);
    \fill[black] (-0.26,-0.20) -- (-0.34,0.16) -- (-0.15,-0.02) -- (-0.08,0.26) -- (0,0.00) -- (0.08,0.26)
       -- (0.15,-0.02) -- (0.34,0.16) -- (0.26,-0.20) -- cycle;
    \foreach \x/\y in {-0.34/0.16,-0.08/0.26,0.08/0.26,0.34/0.16} \fill[black] (\x,\y+0.05) circle (0.055);
  }}
  \newtheorem{theorem}{Theorem}
  \newtheorem{lemma}{Lemma}
  \newtheorem{proposition}{Proposition}
  \newtheorem{corollary}{Corollary}
  \theoremstyle{definition}
  \newtheorem{definition}{Definition}
  \theoremstyle{remark}
  \newtheorem{remark}{Remark}
abstract: |
  Let $a_8(n)$ be the number of ways to place eight mutually nonattacking queens on an $n \times n$ chessboard.
  In 2014 Kotěšovec conjectured that $a_8$ satisfies a linear recurrence of order 477, with an explicit denominator
  (OEIS A252593). We compute the generating function exactly, as a rational function in lowest terms:
  $$\sum_{n \ge 0} a_8(n)\, x^n = \frac{P(x)}{D_8(x)}.$$
  The numerator $P$ has degree 476. The denominator has degree 477:
  $$D_8 = (1-x)^{17}\,\Phi_2^{12}\,\Phi_3^{10}\,\Phi_4^{8}\,\Phi_5^{8}\,\Phi_6^{6}\,\Phi_7^{6}\,\Phi_8^{6}\;
  \prod_{m=9}^{13} \Phi_m^{4} \; \prod_{m=14}^{21} \Phi_m^{2},$$
  where $\Phi_m$ is the $m$-th cyclotomic polynomial. Consequently the least order of an eventual linear recurrence
  satisfied by $a_8$ is 477, confirming the conjecture. The numerator, which to our knowledge has not been published
  before, determines every value $a_8(n)$.

  \medskip

  The method differs from our earlier computation for seven queens. Inclusion--exclusion over the intersection
  lattice of the 112 attack hyperplanes is reorganised by the exponential formula so that only *connected* flats
  are needed, one representative per symmetry class: 3,683,371 classes for eight queens. Their Möbius values are
  obtained exactly from Weisner's theorem and class-level cover counts, and their lattice-point counts from exact
  Ehrhart series of polytopes of dimension at most 9. An a priori denominator bound of degree 2,380, derived from the
  computed vertex denominators, reduces the certification to finitely many exact coefficients. The result is
  computer-assisted. A second implementation, written separately from a specification and using different
  algorithms at every step, reproduces the identical numerator and denominator; the counts $a_8(18), \dots, a_8(21)$,
  computed by direct enumeration, and the leading coefficients known from Chaiken, Hanusa and Zaslavsky agree with
  the result.
  \medskip

  \noindent\textbf{Keywords:} nonattacking queens, quasipolynomial, rational generating function, linear
  recurrence, intersection lattice, exponential formula, Ehrhart series, half-open decomposition.

  \noindent\textbf{MSC 2020:} 05A15 (primary); 05B35, 52B20, 68W30 (secondary).
---

# Introduction

The eight queens puzzle asks for a way to place eight queens on a chessboard so that no two attack each other,
that is, no two share a row, a column or a diagonal. The chess composer Max Bezzel posed it in 1848. Franz Nauck
published all 92 solutions in 1850 and asked the same question for $n$ queens on an $n \times n$ board, and the
problem soon drew the attention of Gauss [4]. It has since become a standard example in combinatorics and in
computer science, where it is a classic exercise in backtracking search. Even so, no formula is known that computes the
number of solutions for $n$ queens efficiently: it is known exactly only for $n \le 29$ (OEIS A000170 [16]), and its asymptotic rate
of growth was determined only in 2021 [17]. Bell and Stevens [4] survey the many variants that have been studied.

This paper is about one of those variants, in which the number of queens is fixed and the board grows. For a
fixed number $q$ of queens, let $a_q(n)$ be the number of ways to place $q$ queens on an $n \times n$ board so that
no two share a row, a column or a diagonal. The classical problem is the diagonal $q = n$; for example,
$a_8(8) = 92$. Figure \ref{fig:board} shows one placement on a larger board. For two queens the count is a polynomial, $a_2(n) = n(n-1)(n-2)(3n-1)/6$, which can be found by
hand; from three queens on it also depends on the residue of $n$ modulo a period that grows with $q$.

```{=latex}
\begin{figure}[t]
\centering
\begin{tikzpicture}[scale=0.42]
\fill[gray!22] (1,11) rectangle +(1,1);
\fill[gray!22] (3,11) rectangle +(1,1);
\fill[gray!22] (5,11) rectangle +(1,1);
\fill[gray!22] (7,11) rectangle +(1,1);
\fill[gray!22] (9,11) rectangle +(1,1);
\fill[gray!22] (11,11) rectangle +(1,1);
\fill[gray!22] (0,10) rectangle +(1,1);
\fill[gray!22] (2,10) rectangle +(1,1);
\fill[gray!22] (4,10) rectangle +(1,1);
\fill[gray!22] (6,10) rectangle +(1,1);
\fill[gray!22] (8,10) rectangle +(1,1);
\fill[gray!22] (10,10) rectangle +(1,1);
\fill[gray!22] (1,9) rectangle +(1,1);
\fill[gray!22] (3,9) rectangle +(1,1);
\fill[gray!22] (5,9) rectangle +(1,1);
\fill[gray!22] (7,9) rectangle +(1,1);
\fill[gray!22] (9,9) rectangle +(1,1);
\fill[gray!22] (11,9) rectangle +(1,1);
\fill[gray!22] (0,8) rectangle +(1,1);
\fill[gray!22] (2,8) rectangle +(1,1);
\fill[gray!22] (4,8) rectangle +(1,1);
\fill[gray!22] (6,8) rectangle +(1,1);
\fill[gray!22] (8,8) rectangle +(1,1);
\fill[gray!22] (10,8) rectangle +(1,1);
\fill[gray!22] (1,7) rectangle +(1,1);
\fill[gray!22] (3,7) rectangle +(1,1);
\fill[gray!22] (5,7) rectangle +(1,1);
\fill[gray!22] (7,7) rectangle +(1,1);
\fill[gray!22] (9,7) rectangle +(1,1);
\fill[gray!22] (11,7) rectangle +(1,1);
\fill[gray!22] (0,6) rectangle +(1,1);
\fill[gray!22] (2,6) rectangle +(1,1);
\fill[gray!22] (4,6) rectangle +(1,1);
\fill[gray!22] (6,6) rectangle +(1,1);
\fill[gray!22] (8,6) rectangle +(1,1);
\fill[gray!22] (10,6) rectangle +(1,1);
\fill[gray!22] (1,5) rectangle +(1,1);
\fill[gray!22] (3,5) rectangle +(1,1);
\fill[gray!22] (5,5) rectangle +(1,1);
\fill[gray!22] (7,5) rectangle +(1,1);
\fill[gray!22] (9,5) rectangle +(1,1);
\fill[gray!22] (11,5) rectangle +(1,1);
\fill[gray!22] (0,4) rectangle +(1,1);
\fill[gray!22] (2,4) rectangle +(1,1);
\fill[gray!22] (4,4) rectangle +(1,1);
\fill[gray!22] (6,4) rectangle +(1,1);
\fill[gray!22] (8,4) rectangle +(1,1);
\fill[gray!22] (10,4) rectangle +(1,1);
\fill[gray!22] (1,3) rectangle +(1,1);
\fill[gray!22] (3,3) rectangle +(1,1);
\fill[gray!22] (5,3) rectangle +(1,1);
\fill[gray!22] (7,3) rectangle +(1,1);
\fill[gray!22] (9,3) rectangle +(1,1);
\fill[gray!22] (11,3) rectangle +(1,1);
\fill[gray!22] (0,2) rectangle +(1,1);
\fill[gray!22] (2,2) rectangle +(1,1);
\fill[gray!22] (4,2) rectangle +(1,1);
\fill[gray!22] (6,2) rectangle +(1,1);
\fill[gray!22] (8,2) rectangle +(1,1);
\fill[gray!22] (10,2) rectangle +(1,1);
\fill[gray!22] (1,1) rectangle +(1,1);
\fill[gray!22] (3,1) rectangle +(1,1);
\fill[gray!22] (5,1) rectangle +(1,1);
\fill[gray!22] (7,1) rectangle +(1,1);
\fill[gray!22] (9,1) rectangle +(1,1);
\fill[gray!22] (11,1) rectangle +(1,1);
\fill[gray!22] (0,0) rectangle +(1,1);
\fill[gray!22] (2,0) rectangle +(1,1);
\fill[gray!22] (4,0) rectangle +(1,1);
\fill[gray!22] (6,0) rectangle +(1,1);
\fill[gray!22] (8,0) rectangle +(1,1);
\fill[gray!22] (10,0) rectangle +(1,1);
\fill[red!16] (2,11) rectangle +(1,1);
\fill[red!34] (7,11) rectangle +(1,1);
\fill[red!16] (3,10) rectangle +(1,1);
\fill[red!16] (7,10) rectangle +(1,1);
\fill[red!16] (11,10) rectangle +(1,1);
\fill[red!16] (4,9) rectangle +(1,1);
\fill[red!34] (7,9) rectangle +(1,1);
\fill[red!16] (10,9) rectangle +(1,1);
\fill[red!16] (5,8) rectangle +(1,1);
\fill[red!16] (7,8) rectangle +(1,1);
\fill[red!16] (9,8) rectangle +(1,1);
\fill[red!16] (6,7) rectangle +(1,1);
\fill[red!34] (7,7) rectangle +(1,1);
\fill[red!16] (8,7) rectangle +(1,1);
\fill[red!34] (0,6) rectangle +(1,1);
\fill[red!16] (1,6) rectangle +(1,1);
\fill[red!34] (2,6) rectangle +(1,1);
\fill[red!16] (3,6) rectangle +(1,1);
\fill[red!34] (4,6) rectangle +(1,1);
\fill[red!16] (5,6) rectangle +(1,1);
\fill[red!34] (6,6) rectangle +(1,1);
\fill[red!34] (8,6) rectangle +(1,1);
\fill[red!16] (9,6) rectangle +(1,1);
\fill[red!34] (10,6) rectangle +(1,1);
\fill[red!16] (11,6) rectangle +(1,1);
\fill[red!16] (6,5) rectangle +(1,1);
\fill[red!34] (7,5) rectangle +(1,1);
\fill[red!16] (8,5) rectangle +(1,1);
\fill[red!16] (5,4) rectangle +(1,1);
\fill[red!16] (7,4) rectangle +(1,1);
\fill[red!16] (9,4) rectangle +(1,1);
\fill[red!16] (4,3) rectangle +(1,1);
\fill[red!34] (7,3) rectangle +(1,1);
\fill[red!16] (10,3) rectangle +(1,1);
\fill[red!16] (3,2) rectangle +(1,1);
\fill[red!16] (7,2) rectangle +(1,1);
\fill[red!16] (11,2) rectangle +(1,1);
\fill[red!16] (2,1) rectangle +(1,1);
\fill[red!34] (7,1) rectangle +(1,1);
\fill[red!16] (1,0) rectangle +(1,1);
\fill[red!16] (7,0) rectangle +(1,1);
\draw[gray!70] (0,0) rectangle (12,12);
\pic[scale=0.42] at (3.5,11.5) {queen};
\pic[scale=0.42] at (5.5,10.5) {queen};
\pic[scale=0.42] at (11.5,8.5) {queen};
\pic[scale=0.42] at (7.5,6.5) {queen};
\pic[scale=0.42] at (0.5,4.5) {queen};
\pic[scale=0.42] at (9.5,3.5) {queen};
\pic[scale=0.42] at (10.5,1.5) {queen};
\pic[scale=0.42] at (2.5,0.5) {queen};
\end{tikzpicture}
\caption{Eight nonattacking queens on a $12 \times 12$ board, one of the $a_8(12) = 207{,}667{,}564$ placements.
The shaded squares are those attacked by the queen at their crossing: its row, its column and its two diagonals.
No other queen stands on them. This paper gives $a_8(n)$ for every $n$.}
\label{fig:board}
\end{figure}
```

Chaiken, Hanusa and Zaslavsky [6] showed, using the inside-out
polytopes of Beck and Zaslavsky [3], that for each $q$ the function $a_q(n)$ is a quasipolynomial in $n$ of degree
$2q$. Hence $\sum_n a_q(n) x^n$ is a rational function whose denominator is a product of cyclotomic polynomials,
and $a_q$ satisfies a linear recurrence with constant coefficients. The least order of such a recurrence is the
degree of the reduced denominator (Lemma \ref{lem:order}).

Kotěšovec [12] computed many terms of these sequences and conjectured their denominators. With Fibonacci numbers
$F_1 = F_2 = 1$, $F_3 = 2, \dots, F_8 = 21$, his pattern for $q$ queens is
$$D_q(x) = (1-x)^{2q+1} \prod_{k=3}^{q} \prod_{m = F_{k-1}+1}^{F_k} \Phi_m(x)^{2(q-k+1)},$$
with these degrees (OEIS A178717 [16]):

| $q$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\deg D_q$ | 3 | 5 | 9 | 17 | 37 | 81 | 197 | 477 |

For $q \le 6$ the generating functions are in the OEIS, and the case $q = 7$ (order 197) was settled in [15]. For
$q = 8$ the OEIS entry A252593 records order 477 as conjectured, with the 17 terms $a_8(1), \dots, a_8(17)$ and the
asymptotic formula
$$a_8(n) = \frac{n^{16}}{40320} - \frac{n^{15}}{432} + \frac{221\, n^{14}}{2160} + O(n^{13}).$$

\begin{theorem}\label{thm:main}
For every $n \ge 0$, $a_8(n)$ is the coefficient of $x^n$ in $P(x)/D_8(x)$, where
$$D_8 = (1-x)^{17}\,\Phi_2^{12}\,\Phi_3^{10}\,\Phi_4^{8}\,\Phi_5^{8}\,\Phi_6^{6}\,\Phi_7^{6}\,\Phi_8^{6}\;
\prod_{m=9}^{13} \Phi_m^{4} \; \prod_{m=14}^{21} \Phi_m^{2}$$
has degree 477 and $P = \sum_{k=8}^{476} p_k x^k$ is the polynomial listed in Appendix B. $P$ and $D_8$ are coprime.
Hence the least order of an eventual linear recurrence satisfied by $a_8$ is 477, and $D_8$ is Kotěšovec's
conjectured denominator.
\end{theorem}

\begin{corollary}\label{cor:period}
For all $n \ge 0$, $a_8(n)$ is a quasipolynomial in $n$ of degree 16 whose minimal period is
\[
\operatorname{lcm}(1, 2, \dots, 21) = 232{,}792{,}560.
\]
\end{corollary}

\begin{proof}
Since $\deg P < \deg D_8$, partial fractions give $a_8(n) = \sum_\zeta p_\zeta(n)\,\zeta^n$ for all $n \ge 0$,
the sum running over the roots $\zeta$ of $D_8$, with nonzero polynomials $p_\zeta$ because $P/D_8$ is in lowest
terms; $p_1$ has degree $17 - 1 = 16$. The functions $n^j \zeta^n$ are linearly independent, so a period $T$ must
satisfy $\zeta^T = 1$ for every root $\zeta$, and the least such $T$ is the least common multiple of the orders
$m = 1, \dots, 21$ of the roots.
\end{proof}

The theorem is computer-assisted. Sections 3--8 give the argument: each step is a lemma with a proof, and the
computation carries out the steps whose inputs are too large for hand calculation. Section 9 describes the
computation and its checks, including a second implementation that shares no code and almost no design choices
with the first and reproduces the identical $P$ and $D_8$.

**The method.** The seven-queen computation [15] sorted the queens by row and worked with gap vectors; at eight
queens its cost projected to months. Here we return to the original inclusion--exclusion over the flats of the
attack arrangement in $\mathbb{R}^{16}$. There are $5.3 \cdot 10^{11}$ flats, and we make the problem small in three
ways:

1. The exponential formula over connected components (Section 4) reduces it to flats in which all eight queens are
   tied together, the only genuinely new eight-queen contribution.
2. Symmetry (Section 5) reduces these to 3,683,371 classes.
3. Möbius values are computed from class-level cover counts by Weisner's theorem (Section 6), without ever
   enumerating an interval.

Each class then contributes an exact Ehrhart series of a polytope of dimension at most 9 (Section 7). The vertex
denominators observed in these polytopes give a denominator bound of degree 2,380 (Section 8), against about 14,400
for the method of [15] at this size.

As in [15], the numerator is the new object: an order-477 recurrence needs 477 initial values, and only 17 are
listed in the OEIS. The rational function $P/D_8$ gives every $a_8(n)$, for example the 60-digit value
$a_8(10^4)$, in a fraction of a second.

# Least recurrence order and reduced denominators

Say that a sequence $a$ satisfies an *eventual recurrence of order $e$* if there are rational $c_1, \dots, c_e$
and a threshold $N$ such that $a(n) = c_1 a(n-1) + \cdots + c_e a(n-e)$ for all $n \ge N$.

\begin{lemma}[{[15, Lemma 1]}]\label{lem:order}
Let $A(x) = \sum_{n \ge 0} a(n) x^n = P(x)/D(x)$ with $P, D \in \mathbb{Q}[x]$, $\gcd(P, D) = 1$ and $D(0) = 1$.
Then the least order of an eventual recurrence satisfied by $a$ is $\deg D$, and the recurrence of that order
with characteristic polynomial $x^{\deg D} D(1/x)$ holds for all $n > \deg P$.
\end{lemma}

\begin{proof}
Write $D(x) = 1 - d_1 x - \cdots - d_k x^k$ with $k = \deg D$. The coefficient of $x^n$ in $D \cdot A = P$ is
$a(n) - \sum_i d_i a(n-i)$, which vanishes for $n > \deg P$; so order $k$ is attained. Conversely, a recurrence of
order $e$ valid from $N$ on gives $E(x) = 1 - \sum_{i \le e} c_i x^i$ with $E \cdot A = Q$ a polynomial. Then
$E P = Q D$, and since $\gcd(P, D) = 1$, $D$ divides $E$. Hence $k \le \deg E \le e$.
\end{proof}

Since $\deg P = 476 < 477$ in Theorem \ref{thm:main}, the order-477 recurrence holds for all $n \ge 477$.

# Inclusion--exclusion over flats

Label the queens $1, \dots, q$ and give queen $i$ the position $(x_i, y_i)$. In $\mathbb{R}^{2q}$, each pair
$i < j$ gives four hyperplanes
$$x_i = x_j, \qquad y_i = y_j, \qquad x_i - y_i = x_j - y_j, \qquad x_i + y_i = x_j + y_j,$$
the *attack hyperplanes*: $4\binom{q}{2}$ in all (112 for $q = 8$), all through the origin. Two queens on the
same square lie on the first two. A *flat* is a nonempty intersection of attack hyperplanes, the whole space being
the empty intersection. Ordered by reverse inclusion, the flats form a geometric lattice $\mathcal{L}_q$ with least
element $\hat 0 = \mathbb{R}^{2q}$; we write $\mu(F) = \mu_{\mathcal{L}_q}(\hat 0, F)$ for its Möbius function. For a flat
$F$ and $n \ge 0$ let
$$L_F(n) = \#\bigl(F \cap \{1, \dots, n\}^{2q}\bigr),$$
the number of board points satisfying the equations of $F$, whether or not they satisfy more.

\begin{lemma}[{Beck and Zaslavsky [3]; Chaiken, Hanusa and Zaslavsky [6]}]\label{lem:ie}
The number of ordered placements of $q$ mutually nonattacking queens on the $n \times n$ board is
$$N_q(n) = q!\,a_q(n) = \sum_{F \in \mathcal{L}_q} \mu(F)\, L_F(n).$$
\end{lemma}

This is the inside-out polytope formula specialised to the board; we include the short proof for completeness.

\begin{proof}
A point $v \in \{1,\dots,n\}^{2q}$ is a nonattacking ordered placement exactly when it lies on no attack hyperplane.
Let $F(v)$ be the intersection of all attack hyperplanes containing $v$, a flat, and $f(G) = \#\{v : F(v) = G\}$. A
board point lies in $G$ exactly when $F(v) \subseteq G$, i.e. $F(v) \ge G$ in $\mathcal{L}_q$, so
$L_G(n) = \sum_{H \ge G} f(H)$. Möbius inversion from above gives $f(\hat 0) = \sum_{H} \mu(\hat 0, H) L_H(n)$, and
$f(\hat 0)$ counts the points on no hyperplane. Each set of $q$ squares in a nonattacking placement is counted $q!$
times.
\end{proof}

**The four partitions.** Each of the four linear forms $x$, $y$, $d = x - y$, $a = x + y$ gives, for a flat $F$, a
partition of the queens: $i$ and $j$ share a block when $F$ lies in the corresponding hyperplane of the pair. Since
$F$ is the intersection of the hyperplanes containing it, the four partitions determine $F$. Not every 4-tuple of
partitions arises: for example $x_i = x_j$ and $y_i = y_j$ force $d_i = d_j$ and $a_i = a_j$. Every flat contains the
vectors $\mathbf{1}_x$ and $\mathbf{1}_y$ that translate all queens by one column or one row, because every attack
equation is a difference of the same form at two queens.

# Connected flats and the exponential formula

For a flat $F$, call queens $i$ and $j$ *linked* if some attack hyperplane of the pair $(i,j)$ contains $F$. The
blocks of the connected components of this graph are the *components* of $F$, and $F$ is *connected* if there is
one component. For a set $B$ of queens and a flat $G$ of the arrangement on $B$ (in the coordinates of $B$), write
$\mathcal{L}_B$ for that lattice.

\begin{lemma}\label{lem:product}
Let $F$ have components $B_1, \dots, B_s$. Then $F = F_{B_1} \times \cdots \times F_{B_s}$, where $F_{B}$ is the
intersection of the hyperplanes containing $F$ whose pair lies in $B$, taken in the coordinates of $B$. Moreover:

(a) $L_F(n) = \prod_r L_{F_{B_r}}(n)$;

(b) the interval $[\hat 0, F]$ of $\mathcal{L}_q$ is isomorphic to $\prod_r [\hat 0, F_{B_r}]$, so
$\mu(F) = \prod_r \mu(F_{B_r})$;

(c) each $F_{B_r}$ is a connected flat on $B_r$.
\end{lemma}

\begin{proof}
Every hyperplane containing $F$ has its pair inside one component, so the set $M_F$ of hyperplanes containing $F$
is the disjoint union of the sets $M_r$ of those with pairs in $B_r$, and hyperplanes of $M_r$ involve only the
coordinates of $B_r$. Hence $F = \bigcap M_F = \prod_r \bigcap M_r$. (a) The box is a product over the queens. (b)
The interval $[\hat 0, F]$ is the lattice of flats of the arrangement $M_F$, which is the direct sum of the
arrangements $M_r$ on disjoint coordinate sets; the flats of a direct sum are the products of flats of the summands,
ordered componentwise. The Möbius function of a product of posets is the product of the Möbius functions. (c) The
hyperplanes of $\mathcal{L}_{B_r}$ containing $F_{B_r}$ are exactly $M_r$, whose link graph on $B_r$ is
connected by the definition of components.
\end{proof}

\begin{lemma}\label{lem:converse}
Conversely, if $\{B_1, \dots, B_s\}$ is a set partition of the queens and $G_r$ is a connected flat on $B_r$ for each
$r$, then $G = G_1 \times \cdots \times G_s$ is a flat of $\mathcal{L}_q$ whose components are exactly
$B_1, \dots, B_s$, with $G_{B_r} = G_r$.
\end{lemma}

\begin{proof}
$G$ is the intersection of the hyperplanes defining the $G_r$, so it is a flat. Within $B_r$ the queens are linked
in $G$ as in $G_r$. A hyperplane of a pair $i \in B_r$, $j \in B_t$ with $r \ne t$ does not contain $G$: the
translations of the queens of $B_r$ alone by $\mathbf{1}_x$ and by $\mathbf{1}_y$ lie in $G$ (every flat on $B_r$
contains them). The first changes $x_i$, $d_i$ and $a_i$ by 1 and the second changes $y_i$ by 1, while neither moves
queen $j$; so none of the four hyperplanes of the pair contains $G$, and no two blocks are linked.
\end{proof}

For $k \ge 1$ define the *connected contribution*
$$C_k(n) = \sum_{F \text{ connected flat on } \{1,\dots,k\}} \mu(F)\, L_F(n).$$
By relabelling, the same sum over connected flats on any $k$-element set of queens equals $C_k(n)$. For one queen
the only flat is $\mathbb{R}^2$, so $C_1(n) = n^2$.

\begin{proposition}\label{prop:exp}
For every $n$, with $N_0 = 1$,
$$\sum_{q \ge 0} N_q(n) \frac{t^q}{q!} = \exp\Bigl(\sum_{k \ge 1} C_k(n) \frac{t^k}{k!}\Bigr).$$
Equivalently, for $q \ge 1$,
$$N_q(n) = \sum_{j=1}^{q} \binom{q-1}{j-1} C_j(n)\, N_{q-j}(n).$$
\end{proposition}

\begin{proof}
By Lemmas \ref{lem:product} and \ref{lem:converse}, $F \mapsto (\{B_r\}, (F_{B_r}))$ is a bijection from
$\mathcal{L}_q$ to pairs consisting of a set partition of $\{1,\dots,q\}$ and a connected flat on each block, and
$\mu(F) L_F(n)$ is the product of the blocks' values. Summing over flats in Lemma \ref{lem:ie} gives, over set
partitions $\pi$ of the queens,
$$N_q(n) = \sum_{\pi} \prod_{B \in \pi} C_{|B|}(n),$$
which is the exponential formula
[18, Cor. 5.1.6]. The recursion follows by singling out the block containing queen 1.
\end{proof}

So $C_1, \dots, C_7$ determine $N_1, \dots, N_7$, and $N_8$ needs only one new quantity, $C_8$. A connected flat on
$k$ queens lies in at least $k-1$ independent hyperplanes (a spanning tree of pair equations involves every queen,
and the equations of a tree are independent), so it has dimension at most $2k - (k-1) = k+1$: at most 9 for $k = 8$.

# Symmetry and classes

Let $S_q$ permute the queen labels and let the dihedral group $D_4$ of the square act on every queen's position by
the affine maps $p \mapsto Ap + b$ of $\{1,\dots,n\}^2$ onto itself ($A$ a signed permutation matrix, $b \in \{0,
n+1\}^2$).

\begin{lemma}\label{lem:group}
The group $S_q \times D_4$ permutes the attack hyperplanes and acts on $\mathcal{L}_q$ by lattice automorphisms
that preserve $\mu$ and every $L_F(n)$. The half-turn acts trivially on flats, and the action on flats factors
through $S_q \times V$, where $V = \{\mathrm{id}, (x\,y), (d\,a), (x\,y)(d\,a)\}$ acts on the four forms; this group
has order $4 \cdot q!$.
\end{lemma}

\begin{proof}
An equation $\ell(p_i) = \ell(p_j)$ for a form $\ell$ becomes $\ell(A^{-1}(p_i - b)) = \ell(A^{-1}(p_j - b))$; the
translation cancels, and $\ell \circ A^{-1}$ is $\pm$ one of the four forms. The transpose swaps $x$ and $y$, fixes
$a$ and negates $d$; the reflection $x \mapsto n+1-x$ negates $x$, fixes $y$ and sends $d \mapsto -a$, $a \mapsto -d$.
So $D_4$ permutes the hyperplanes, acting on the forms through a homomorphism onto $V$, whose kernel contains the
half-turn (which negates every form). Since a flat is determined by its four partitions and the group maps the
partition of form $\ell$ to the partition of its image form, the kernel fixes every flat. The induced maps on flats
are linear and preserve inclusion, hence $\mu$. Finally $p \mapsto Ap + b$ maps the board points of $F$ bijectively to
those of its image, because $b$ is a combination of $\mathbf{1}_x, \mathbf{1}_y \in F$.
\end{proof}

Hence, summing over the classes $[F]$ of connected flats on $k$ queens, with $|[F]|$ the number of flats in the
class,
$$C_k(n) = \sum_{[F]} |[F]|\,\mu(F)\,L_F(n).$$

**Generating the classes.** In a geometric lattice every element of rank $r \ge 1$ covers an element of rank
$r-1$, and the upper covers of a flat $x$ are the flats $x \cap h$ for the hyperplanes $h \not\supseteq x$. So all
classes are reached rank by rank from $\hat 0$ by taking upper covers of one representative per class. Each flat is
stored by its four partitions, its closure (the set of all hyperplanes containing it) is computed exactly, and it
is put into canonical form: the least encoding of the four partitions over the group of Lemma \ref{lem:group},
after a colour refinement of the queens by invariants limits which relabellings must be tried. The same search
gives the stabiliser order and hence $|[F]|$. The numbers of classes are:

| $k$ | classes | connected classes | flats (labelled) |
|---:|---:|---:|---:|
| 4 | 85 | 63 | 3,027 |
| 5 | 632 | 509 | 178,276 |
| 6 | 8,274 | 7,283 | 17,202,935 |
| 7 | 154,011 | 142,308 | 2,522,481,093 |
| 8 | 3,886,592 | 3,683,371 | 531,693,817,124 |

The connected eight-queen classes have dimensions 2 (one class: all queens on one square) to 9, with 8,608 classes
of the largest dimension.

# Möbius values from class counts

The Möbius values must count actual flats: a class is not a flat, and treating it as one gives wrong values. We
use only covers.

\begin{lemma}[Weisner, averaged]\label{lem:weisner}
For a flat $F \ne \hat 0$ let $M_F$ be the set of hyperplanes containing $F$. Then
$$\mu(F) = -\frac{1}{|M_F|} \sum_{x \lessdot F} \mu(x)\,\bigl(|M_F| - |M_x|\bigr),$$
the sum over the lower covers $x$ of $F$.
\end{lemma}

\begin{proof}
Weisner's theorem [18, Cor. 3.9.3] states that for an atom $h \le F$ of a finite lattice,
$\sum_{x : x \vee h = F} \mu(\hat 0, x) = 0$. In a geometric lattice, if $h \not\le x$ and $x \vee h = F$ then $x \lessdot F$
(semimodularity), and conversely every lower cover $x$ of $F$ with $h \not\le x$ has $x \vee h = F$; the only other
term is $x = F$. Hence $\mu(F) = -\sum_{x \lessdot F,\ h \not\le x} \mu(x)$. Average over the $|M_F|$ atoms $h \le F$:
a lower cover $x$ is counted for the $|M_F| - |M_x|$ atoms not below it.
\end{proof}

\begin{lemma}[cover counts by class]\label{lem:covers}
For classes $[x]$ and $[F]$, the number $c([x], F)$ of lower covers of $F$ in $[x]$ is the same for every $F$ in its
class, and
$$c([x], F)\,|[F]| = |[x]|\,u(x, [F]),$$
where $u(x, [F])$ is the number of upper covers of $x$ that lie in $[F]$.
\end{lemma}

\begin{proof}
Both sides count the pairs $(x', F')$ with $x' \in [x]$, $F' \in [F]$ and $x' \lessdot F'$, grouped by $F'$ and by
$x'$; group elements preserve covering, so both counts are constant on classes.
\end{proof}

A connected flat may have disconnected lower covers, but not very disconnected ones. If $x \lessdot F$, then
$F = x \vee h$ for any hyperplane $h \le F$ with $h \not\le x$. The hyperplane $h$ is a single pair equation, so
it joins at most two components of $x$; hence if $F$ is connected, $x$ has at most two components. The $\mu$ of a
disconnected flat is the product of its components' values
(Lemma \ref{lem:product}), taken from the tables for fewer queens. So every class's $\mu$ follows from upper covers
only (at most 112 per representative), processed by increasing rank.

Checks:

- At $k = 8$, every $c([x], F)$ and every $\mu$ came out an integer.
- $\mu$ is multiplicative over the components of every disconnected class.
- $\sum \mu(F)$ over all $5.3 \cdot 10^{11}$ labelled flats (via orbit sizes) is $0$, as it must be in a lattice
  with more than one element.
- For $k \le 4$, every labelled flat's $\mu$, from the defining recursion on the brute-force lattice, equals its
  class value, and the orbit sizes sum to the number of labelled flats.

# The lattice-point series of a flat

**Block coordinates.** Fix a flat $F$ on $k$ queens. Use one coordinate per block of its $x$-partition and one per
block of its $y$-partition, $N \le 2k$ coordinates $z$ in all. The map $\varphi$ sending a point of $F$ to these
values is injective (it forgets only copies) and maps $F$ onto the solution space $\widetilde F = \{z : Az = 0\}$
of the integer equations given by the $d$- and $a$-partitions. It maps integer points to integer points and the box
$\{1,\dots,n\}^{2k}$ to $\{1,\dots,n\}^N$, in both directions. If two queens share a square, their coordinates
coincide in every form and they occupy the same two blocks, so deleting one of them gives the same $\widetilde F$;
flats with identical $\widetilde F$ (after canonical relabelling) are counted once with their weights added. This
leaves 2,945,135 distinct counting problems for the 3,683,371 connected eight-queen classes.

\begin{lemma}\label{lem:kernel}
Let $A \in \mathbb{Z}^{m \times N}$ and let $U \in GL_N(\mathbb{Z})$ be such that $AU = [H \mid 0]$ with $H$ of full
column rank. Then the last $N - \operatorname{rank} A$ columns of $U$ form a basis $K$ of the lattice
$\Lambda = \ker A \cap \mathbb{Z}^N$.
\end{lemma}

\begin{proof}
The columns lie in $\Lambda$. For $z \in \Lambda$ put $w = U^{-1}z \in \mathbb{Z}^N$; then $0 = Az = H w'$ with $w'$ the
first $\operatorname{rank} A$ entries of $w$, so $w' = 0$ and $z$ is an integer combination of the last columns.
\end{proof}

$U$ is obtained by unimodular column operations (column echelon form). This basis spans all integer points of
$\widetilde F$; a basis read off a rational parametrisation can span a sublattice and give wrong counts.

**The polytope and its Ehrhart series.** $\widetilde F$ contains the all-ones vector of the block coordinates
($\varphi(\mathbf{1}_x + \mathbf{1}_y)$), so subtracting it maps the board points $\{1,\dots,n\}^N$ to
$\{0, \dots, n-1\}^N$ within the same lattice. With $d = \dim F$, let
$$Q = \{\lambda \in \mathbb{R}^d : 0 \le K\lambda \le \mathbf{1}\}, \qquad
E_F(z) = \sum_{t \ge 0} \#(tQ \cap \mathbb{Z}^d)\, z^t,$$
the polytope and its Ehrhart series. Then $L_F(0) = 0$ and $L_F(n) = [z^{n-1}]\,E_F(z)$ for $n \ge 1$, so
$$\sum_{n \ge 0} L_F(n)\, z^n = z\,E_F(z).$$
$Q$ is a full-dimensional rational polytope: $K\lambda_0 = \tfrac12\mathbf{1}$ for some $\lambda_0$, which is interior.

**Vertices.** $E_F(z) = \sum z^t$ over the integer points $(\lambda, t)$ of the cone
$$C = \{(\lambda, t) \in \mathbb{R}^{d+1} : 0 \le K\lambda \le t\mathbf{1}\}.$$
$C$ is pointed and full-dimensional
because $Q$ is bounded and full-dimensional, and its extreme rays, computed exactly by the double-description method
[13], are $(t v, t)$ for the vertices $v$ of $Q$; for a primitive integer ray, $t$ is the *denominator* of the vertex
$v$ in the lattice. The largest vertex denominator over all eight-queen polytopes is $21 = F_8$.

**Triangulation.** $C$ is triangulated into simplicial cones spanned by extreme rays by a pulling triangulation
[9, Sect. 4.3]: for a face $G$ with least-numbered ray $v$, if $G$ is simplicial it is its own triangulation;
otherwise join $v$ to the triangulations of the facets of $G$ not containing $v$. Facets are found combinatorially (the
ray sets tight on one more inequality whose rank drops by exactly one), and each face is triangulated once and
memoised, so shared faces receive the same triangulation and the pieces meet properly.

\begin{lemma}[half-open decomposition, after Köppe and Verdoolaege {[11]}]\label{lem:halfopen}
Let $C = \bigcup_\sigma \sigma$ be a triangulation into full-dimensional simplicial cones, and let $y \in
\operatorname{int} C$ satisfy $\langle \nu, y \rangle \ne 0$ for every inner facet normal $\nu$ of every $\sigma$. Let
$\tilde\sigma$ be $\sigma$ with every facet $i$ with $\langle \nu_i, y \rangle < 0$ removed. Then $C$ is the
disjoint union of the $\tilde\sigma$.
\end{lemma}

\begin{proof}
Let $x \in C$. For small $\varepsilon > 0$, $x + \varepsilon y \in \operatorname{int} C$ and
$\langle \nu, x + \varepsilon y \rangle \ne 0$ for every facet normal $\nu$ of every $\sigma$; such a point lies in the
interior of exactly one $\sigma$, the same for all small $\varepsilon$. Now $x + \varepsilon y \in \operatorname{int}\sigma$
for all small $\varepsilon$ iff for every facet $i$ of $\sigma$ either $\langle \nu_i, x\rangle > 0$, or
$\langle \nu_i, x \rangle = 0$ and $\langle \nu_i, y \rangle > 0$; this is exactly $x \in \tilde\sigma$.
\end{proof}

The program takes $y$ to be the sum of the rays (an interior point) perturbed lexicographically:
$\langle \nu, y \rangle$ is read as the sign of the first nonzero entry of $(\langle \nu, y_0\rangle, \nu_1, \nu_2, \dots)$,
which is never zero. A real $y = y_0 + \delta e_1 + \delta^2 e_2 + \cdots$ with $\delta > 0$ small enough is interior
and realises these signs for the finitely many normals involved, so Lemma \ref{lem:halfopen} applies.

\begin{lemma}\label{lem:par}
Let $\tilde\sigma$ be a half-open simplicial cone with primitive integer generators $g_1, \dots, g_{d+1}$ (matrix
$G$), with the facets opposite to $g_i$ removed for $i \in I$. Then
$$\sum_{(\lambda,t) \in \tilde\sigma \cap \mathbb{Z}^{d+1}} z^t = \frac{\sum_{p \in \Pi \cap \mathbb{Z}^{d+1}} z^{t(p)}}{\prod_i (1 - z^{t(g_i)})},
\qquad \Pi = \Bigl\{\sum c_i g_i : c_i \in (0,1] \text{ for } i \in I,\ c_i \in [0,1) \text{ otherwise}\Bigr\},$$
and $\Pi \cap \mathbb{Z}^{d+1}$ is a system of representatives of $\mathbb{Z}^{d+1}/G\mathbb{Z}^{d+1}$, with $|\det G|$ elements.
\end{lemma}

\begin{proof}
Every point of $\tilde\sigma$ is uniquely $p + \sum m_i g_i$ with $m_i \in \mathbb{Z}_{\ge 0}$ and $p \in \Pi$
(split each coefficient into its integer part and a part in $[0,1)$, or $(0,1]$ on removed facets); $p$ is integral
iff the point is. Two points of $\Pi$ differing by an element of $G\mathbb{Z}^{d+1}$ have coefficients differing by
integers in a half-open unit interval, so they are equal; conversely every residue class has a representative in
$\Pi$ by the same splitting.
\end{proof}

The program enumerates the residues through the Hermite normal form of $G$ (a box of $|\det G|$ integer vectors),
maps each to its point of $\Pi$, and keeps only its last coordinate $t(p)$. Summing over all half-open cones and all
classes, with weights $|[F]|\mu(F)$, gives
$$\sum_{n \ge 0} C_k(n)\, z^n = z \sum_\kappa \frac{R_\kappa(z)}{\prod_{m \in \kappa}(1 - z^m)},$$
summed over *denominator keys* $\kappa$ (multisets of vertex denominators), with integer polynomials $R_\kappa$.

# The certified denominator and the exact coefficients

Write $\mathcal{M}_k$ for the set of vertex denominators $m$ occurring in the keys of $C_k$. The computation gives:

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\max \mathcal{M}_k$ | 1 | 1 | 2 | 3 | 5 | 8 | 13 | 21 |

\begin{lemma}\label{lem:bound}
Let $\mathcal{R}$ be the set of divisors of the numbers $\operatorname{lcm}(m_1, \dots, m_s)$ over all integer partitions
$k_1 + \cdots + k_s = q$ and all $m_r \in \mathcal{M}_{k_r}$, and let
$$D_{\mathrm{bound}} = \prod_{m \in \mathcal{R}} \Phi_m^{2q+1}.$$
Then there is a polynomial $P_{\mathrm{full}}$ with $\deg P_{\mathrm{full}} \le \deg D_{\mathrm{bound}}$ and
$$\sum_{n \ge 0} a_q(n)\, x^n = \frac{P_{\mathrm{full}}(x)}{D_{\mathrm{bound}}(x)}.$$
For $q = 8$, $\mathcal{R} = \{1, \dots, 21\}$ and
$$\deg D_{\mathrm{bound}} = 17 \sum_{m=1}^{21}\varphi(m) = 17 \cdot 140 = 2{,}380.$$
\end{lemma}

\begin{proof}
By Ehrhart's theorem for rational polytopes [2, Ch. 3], [18, Sect. 4.6], $\#(tQ \cap \mathbb{Z}^d)$ is a quasipolynomial in
$t \ge 0$, so $E_F$ is a proper rational function. Its poles are among the zeros of the denominators of its
representation in Lemma \ref{lem:par}, i.e. at roots of unity whose order divides a vertex denominator of $Q$. Hence,
for $n \ge 1$, $C_k(n) = \sum_\zeta p_\zeta(n) \zeta^n$ with $\operatorname{ord}\zeta$ dividing an element of
$\mathcal{M}_k$ and $\deg p_\zeta \le k+1$ (the dimension bound of Section 4). By Proposition \ref{prop:exp},
$N_q(n)$ for $n \ge 1$ is a sum of products $C_{k_1}(n) \cdots C_{k_s}(n)$ over set partitions; the product of the
terms $p(n)\zeta^n$ and $p'(n)\zeta'^n$ is $(pp')(n) (\zeta\zeta')^n$, where $\operatorname{ord}(\zeta\zeta')$ divides
$\operatorname{lcm}(\operatorname{ord}\zeta, \operatorname{ord}\zeta')$ and the degrees add, to at most
$\sum (k_r + 1) \le 2q$. So for $n \ge 1$, $a_q(n) = N_q(n)/q!$ agrees with a quasipolynomial
$\sum_\zeta p_\zeta(n)\zeta^n$ with $\operatorname{ord}\zeta \in \mathcal{R}$ and $\deg p_\zeta \le 2q$, whose generating
function is $R(x)/D_{\mathrm{bound}}(x)$ with $\deg R < \deg D_{\mathrm{bound}}$ [18, Prop. 4.4.1]. Since $a_q(0)$ may
differ from the quasipolynomial's value at 0, $\sum a_q(n)x^n = R/D_{\mathrm{bound}} + c$ for a constant $c$, which gives the
stated form. For $q = 8$ the computed sets $\mathcal{M}_k$ give $\mathcal{R} = \{1, \dots, 21\}$.
\end{proof}

\begin{lemma}\label{lem:terms}
In the situation of Lemma \ref{lem:bound}, $P_{\mathrm{full}}$ equals $D_{\mathrm{bound}} \cdot \sum_{n=0}^{B} a_q(n)x^n$
truncated at degree $B = \deg D_{\mathrm{bound}}$. So $a_q(0), \dots, a_q(B)$ determine the generating function.
\end{lemma}

\begin{proof}
$P_{\mathrm{full}} = D_{\mathrm{bound}} \cdot \sum_n a_q(n)x^n$, and its coefficients up to degree $B$ involve only
$a_q(0), \dots, a_q(B)$.
\end{proof}

**Exact coefficients.** The program evaluates $N_8(n)$ for $n = 0, \dots, 4{,}762 = 2B + 2$ modulo the five
largest primes below $2^{61}$,
$$2^{61} - 1, \quad 2^{61} - 31, \quad 2^{61} - 45, \quad 2^{61} - 229, \quad 2^{61} - 259,$$
by expanding every $C_k$ from its keys and applying the recursion of Proposition \ref{prop:exp}. The program finds
them by a Miller--Rabin test with the twelve prime bases $2, 3, \dots, 37$, which is deterministic for all
integers below $3.1 \cdot 10^{23}$. The product of the five primes exceeds $2^{304}$.

\begin{lemma}\label{lem:crt}
For every $n$, $0 \le N_8(n) \le n^{16}$. In particular $N_8(n) < 2^{195.5}$ for $n \le 4{,}762$, less than half
the product of the five primes, so the Chinese remainder theorem recovers each $N_8(n)$ exactly.
\end{lemma}

\begin{proof}
$N_8(n)$ counts placements of eight labelled queens on distinct squares, and each is one of the $(n^2)^8$
assignments of the eight queens to squares. Finally $16 \log_2 4762 < 195.48$.
\end{proof}

The program chose the number of primes from a cruder estimate, by the triangle inequality applied to the recursion
with the sums of absolute values of the numerator coefficients of the $C_k$; the lemma shows that five primes
suffice.

Each $N_8(n)$ is divisible by $8!$, which gives $a_8(n)$. By Lemma \ref{lem:terms} the first $B + 1 = 2{,}381$
terms determine $P_{\mathrm{full}}$. As a consistency check of the whole computation, the product
$$D_{\mathrm{bound}}(x) \cdot \sum_{n = 0}^{4762} a_8(n)\, x^n$$
has all its coefficients in degrees 2,381 to 4,762 equal to zero.

**Reduction.** Every irreducible factor of $D_{\mathrm{bound}}$ is some $\Phi_m$ (irreducible over $\mathbb{Q}$). The
program divides $P_{\mathrm{full}}$ and $D_{\mathrm{bound}}$ by $\Phi_m$, in exact integer arithmetic, as long as $\Phi_m$
divides the numerator exactly. What remains is $P/D_8$ with $\deg D_8 = 477$, and no remaining $\Phi_m$ divides $P$,
so $\gcd(P, D_8) = 1$. That last fact also has a short certificate:

\begin{lemma}[{[15, Lemma 4]}]\label{lem:witness}
$P$ has integer coefficients. If there are a prime $p$ and an integer $r$ with $\Phi_m(r) \equiv 0$ and
$P(r) \not\equiv 0 \pmod p$, then $\Phi_m \nmid P$ in $\mathbb{Q}[x]$.
\end{lemma}

\begin{proof}
$P = D_8 \cdot A$ with $D_8 \in \mathbb{Z}[x]$ and $A \in \mathbb{Z}[[x]]$, so $P \in \mathbb{Z}[x]$. If
$P = \Phi_m Q$ in $\mathbb{Q}[x]$, then $Q \in \mathbb{Z}[x]$ because $\Phi_m$ is monic with integer coefficients;
reducing modulo $p$ and evaluating at $r$ gives $P(r) \equiv 0$.
\end{proof}

The 21 witnesses $(m;\ p, r, P(r) \bmod p)$ are given in Appendix A. With Lemma \ref{lem:order} this proves
Theorem \ref{thm:main}, conditional on the correct execution of the computation, which we address next.

# Computation and verification

**The run** (Apple M4, 10 cores, 24 GB):

| Stage | Size | Time | Memory |
|---|---|---|---|
| Classes and Möbius values, $k \le 8$ | 3,886,592 classes | 257 s on 8 threads | 2.6 GB |
| Ehrhart series, 2,945,135 problems | 4,760,250,206 simplicial cones; 69,096,112,425 parallelepiped points | 66 min on 10 cores (10.5 CPU-hours) | 1.7 GB |
| Assembly, CRT and reduction | 4,763 coefficients | under 2 min | small |

All arithmetic in the counting is in machine integers with overflow checks; the numerators are accumulated exactly.

**Checks of the steps.**

- Single polytopes: for samples in every dimension 2 to 9, $L_F(n)$ from $E_F$ agrees with a brute-force count of the
  integer points of $F$ in the box for small $n$. The brute force enumerates the box directly, not through the basis
  $K$, and it detects a deliberately wrong lattice (an index-2 sublattice).
- Classes and weights: against the brute-force labelled lattice for $k \le 4$ (Section 6), and against a separate
  Python implementation of the same steps for $k \le 6$.
- Every smaller case: the same program reproduces the generating functions for $q = 2, \dots, 6$ (equal to those in
  the OEIS) and the proved seven-queen result [15] exactly, by a different method from [15]; for $q = 7$ the
  quasipolynomials agree at every $n \le 15 \cdot 360{,}360$, which suffices for equality.
- A rerun with different choices in the triangulation and the decomposition (the highest-numbered ray pulled first;
  $y$ a random positive combination of the rays with the reversed tie-break) and a disjoint set of CRT primes
  produced different pieces (5,631,951,593 cones, $1.48 \cdot 10^{11}$ points) and the identical $P$ and $D_8$.

**Comparison with independent data.**

- $a_8(1), \dots, a_8(17)$ equal the 17 terms in OEIS A252593.
- A separate brute-force counter (row-by-row backtracking with bit masks, the last two queens counted in closed form)
  reproduces those 17 terms and gives four more, all equal to the coefficients of $P/D_8$. These values were not
  used in the computation.

  | $n$ | $a_8(n)$, direct count = coefficient of $P/D_8$ |
  |---:|---:|
  | 18 | 7,087,475,143,808 |
  | 19 | 24,397,441,304,452 |
  | 20 | 76,956,020,126,072 |
  | 21 | 224,925,586,803,044 |

- Write $a_8(n) = \sum_i \gamma_i n^{16-i}$ for the quasipolynomial. The top coefficients from $P/D_8$ equal the
  closed formulas of Chaiken, Hanusa and Zaslavsky [8, Cor. 5.1] at $q = 8$ (the first three are Kotěšovec's
  asymptotic terms):

  | | $\gamma_0$ | $\gamma_1$ | $\gamma_2$ | $\gamma_3$ |
  |---|---:|---:|---:|---:|
  | from $P/D_8$ and from [8] | $1/40320$ | $-1/432$ | $221/2160$ | $-18439/6480$ |

  By the pole orders of $D_8$, $\gamma_0, \dots, \gamma_4$ are constant in $n$ and $\gamma_5$ has period 2, as
  proved there. Their structure theorem [5, Thm. 5.1] expresses $8!\,\gamma_4$ through five unknown constants.
  Solving for them from the cases $q = 3, \dots, 7$ predicts $\gamma_4(8) = 1084549/19440$, which is the value from
  $P/D_8$.

**An independent second implementation.** A second program was written in a separate session from a written
specification only, without access to the first program, its notes or its result, and with the requirement that it
make a different choice at every step where one exists. It shares the mathematics of Sections 3--5 and 8, but:

| Step | First program | Second program |
|---|---|---|
| Classes | upper covers, rank by rank | canonical augmentation [14], adding one queen at a time inside connected flats |
| Canonical form | colour refinement, then relabellings | its own individualisation--refinement on a graph of queens and partition blocks |
| Möbius values | Weisner averaged over all hyperplanes, class-level cover counts | Weisner for one fixed hyperplane, lower covers of each representative enumerated directly |
| Lattice basis | unimodular column operations | its own Smith normal form |
| Vertices | double description | enumeration of tight bases |
| Triangulation | pulling | placing |
| Double counting | half-open cones | relative interiors of all faces of the triangulation [18, Sect. 4.6] |
| Parallelepiped points | Hermite normal form | Smith normal form |
| Coincident queens | merged | not merged |
| Assembly | five primes and CRT | exact big integers |
| Lowest terms | division by cyclotomic factors | Berlekamp--Massey [10], with the number of terms justified by its own bound |

For the two classes in which seven queens share a square and the eighth shares exactly one line with them, where
the cover enumeration was too slow, it used a short lemma instead. Let $\mathcal{A}_{k-1}$ be the attack arrangement
of $k - 1$ labelled queens and $\hat 1_{k-1}$ its top flat, on which all $k - 1$ queens share one square. If $k - 1$
queens share a square and queen $v$ shares exactly one line, with coordinate $\ell$, with them, then
$$\mu(F) = -(k-1)\,\mu(\hat 1_{k-1}).$$
The interval $[\hat 0, F]$ is the lattice of the hyperplanes containing $F$: those of $\mathcal{A}_{k-1}$ on the other
queens, and the $k - 1$ hyperplanes $\ell(v) = \ell(i)$. By the finite-field method [1], for all sufficiently large
primes $p$ its characteristic polynomial $\chi(p)$ is the number of points of $\mathbb{F}_p^{2k}$ on none of these
hyperplanes. In such a point the other queens form a configuration counted by $\chi_{\mathcal{A}_{k-1}}(p)$, and
their values of $\ell$ are distinct, so $\ell(v)$ has $p - (k-1)$ choices and the second coordinate of $v$ has $p$.
Hence $\chi(t) = \chi_{\mathcal{A}_{k-1}}(t)\,(t - k + 1)\,t$. Since $\chi(t) = \sum_X \mu(X)\, t^{\dim X}$, the
lowest-degree terms on the two sides are $\mu(F)\,t^3$ and $-(k-1)\,\mu(\hat 1_{k-1})\,t^3$. The program checks the
lemma against Weisner's value for every $k \le 7$.

It used 1.56 billion simplicial cones, $5.3 \cdot 10^{10}$ open faces and $1.24 \cdot 10^{11}$ parallelepiped
points, about three hours in all. Its class counts for every $k \le 8$, its count of labelled flats and its largest vertex
denominator (21) agree with the first program, and its $P$ and $D_8$ are identical, coefficient by coefficient.

Its certification is its own. It computed every $C_k(n)$ in exact integers and reduced each $C_k$ to lowest terms
by Berlekamp--Massey over $\mathbb{Q}$, on twice the degree of a pole bound read off the engine's own denominators
(for $C_8$, 200,824 terms against a bound of degree 100,412). From the pole orders of the reduced $C_k$ it derived a
bound $B'$ for the denominator of $\sum a_8(n)x^n$, by the argument of Lemma \ref{lem:bound}; it came out at degree
477. A sequence whose generating function is a proper fraction with denominator of degree at most $B'$ is
determined, together with that reduced fraction, by its first $2B'$ terms [10], so Berlekamp--Massey on
$2B' = 954$ exact terms returns $D_8$, and $P$ follows by one multiplication. The program then checked that the
recurrence holds on 995 terms, that $D_8$ factors into the $\Phi_m$ within the exponents of $B'$, and, by exact
division over $\mathbb{Q}$, that no factor of $D_8$ divides $P$.

# Discussion

**Kotěšovec's pattern** holds for every $q$ now computed: for $q = 2, \dots, 8$ the reduced denominators equal
$D_q$, with the degrees in the table of the introduction. The largest vertex denominator of the connected $k$-queen
polytopes is $F_k$ for every $k \le 8$ (the table in Section 8). Chaiken, Hanusa and Zaslavsky [7] construct configurations with Fibonacci
denominators, which give lower bounds; that $F_k$ is the largest is conjectured. We have not proved the pattern in
general.

**What carries the proof.** The argument is a chain of standard lemmas whose inputs are computed: the classes and
their Möbius values, each polytope's Ehrhart series, the sets $\mathcal{M}_k$ of vertex denominators, and the exact
coefficients. Agreement of two implementations that share no code and few design choices, together with the
independently computed values $a_8(1), \dots, a_8(21)$ and the proved leading coefficients, is our evidence that the
computation was executed correctly.

**Scaling.** The connected-class method reduced eight queens from a projected months-long computation to about an
hour. For nine queens the number of connected classes and the dimension of the polytopes (up to 10) both grow;
we have not attempted it.

# Code and data availability

The numerator is listed in Appendix B. The programs, run logs and coefficient files are maintained on GitHub at
`\url{https://github.com/Mind37/eight-queens}`{=latex} and archived at Zenodo, doi:10.5281/zenodo.24991427 (all
versions). The code is released under the MIT license and the data under
CC BY 4.0. The archive contains both implementations, the brute-force counter, the checks of Section 9, the
engine's per-key numerators for every $C_k$ (from which the assembly of Section 8 can be repeated in minutes), and a
standalone script, `verify_result.py`, that checks from the data files alone that $D_8$ is the stated product of
cyclotomic polynomials, that $P/D_8$ reproduces $a_8(1), \dots, a_8(21)$ and direct counts for small boards, and
that every witness of Lemma \ref{lem:witness} holds. That script checks the stated result against the archived
coefficients; it does not repeat the enumeration of Sections 5--7, which requires rerunning the programs. The runs
reported here are those archived in version 1.0.0, doi:10.5281/\allowbreak zenodo.24991428; later versions change
only the paper and the documentation.

# Acknowledgments {.unnumbered}

The conjectured denominators and the small-board counts are due to Václav Kotěšovec, and the theory of these counts
to Seth Chaiken, Christopher Hanusa and Thomas Zaslavsky. The software, computations and drafting of this paper were
carried out with assistance from Anthropic Claude Opus 5.5. The author reviewed the work and takes full
responsibility for its content.

# References {.unnumbered}

\small

[1] C. A. Athanasiadis, Characteristic polynomials of subspace arrangements and finite fields, *Adv. Math.*
122 (1996), 193--233. doi:10.1006/aima.1996.0059.

[2] M. Beck and S. Robins, *Computing the Continuous Discretely*, 2nd ed., Springer, 2015.

[3] M. Beck and T. Zaslavsky, Inside-out polytopes, *Adv. Math.* 205 (2006), 134--162.

[4] J. Bell and B. Stevens, A survey of known results and research areas for $n$-queens, *Discrete Math.* 309(1)
(2009), 1--31. doi:10.1016/\allowbreak j.disc.2007.12.043.

[5] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. II. The square board, *J. Algebraic
Combin.* 41 (2015), 619--642. arXiv:1402.4880.

[6] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. I. General theory, *Electron. J. Combin.*
21(3) (2014), P3.33. arXiv:1303.1879.

[7] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. IV. Attacking configurations and their
denominators, *Discrete Math.* 343(2) (2020), 111649. arXiv:1807.04741.

[8] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. V. Some of our favorite pieces: queens,
bishops, rooks, and nightriders, *J. Korean Math. Soc.* 57(6) (2020), 1407--1433. arXiv:1609.00853.

[9] J. A. De Loera, J. Rambau and F. Santos, *Triangulations: Structures for Algorithms and Applications*,
Springer, 2010.

[10] J. L. Massey, Shift-register synthesis and BCH decoding, *IEEE Trans. Inform. Theory* 15 (1969), 122--127.

[11] M. Köppe and S. Verdoolaege, Computing parametric rational generating functions with a primal Barvinok
algorithm, *Electron. J. Combin.* 15 (2008), R16. arXiv:0705.3651.

[12] V. Kotěšovec, *Non-attacking chess pieces (chess and mathematics)*, 6th ed., 2013. Available at
<https://oeis.org/wiki/User:Vaclav_Kotesovec>.

[13] T. S. Motzkin, H. Raiffa, G. L. Thompson and R. M. Thrall, The double description method, in *Contributions to
the Theory of Games II*, Princeton University Press, 1953, 51--73.

[14] B. D. McKay, Isomorph-free exhaustive generation, *J. Algorithms* 26 (1998), 306--324.

[15] B. Parker, Seven nonattacking queens on an $n \times n$ board: the exact generating function and a minimal
recurrence of order 197, 2026. doi:10.5281/zenodo.24911089.

[16] OEIS Foundation Inc., *The On-Line Encyclopedia of Integer Sequences*, <https://oeis.org>: A000170 ($n$ queens on
the $n \times n$ board), A178717 (denominator degrees), A178721 (seven queens) and A252593 (eight queens, with V. Kotěšovec's conjectured denominator).

[17] M. Simkin, The number of $n$-queens configurations, *Adv. Math.* 427 (2023), 109127.
doi:10.1016/\allowbreak j.aim.2023.109127. arXiv:2107.13460.

[18] R. P. Stanley, *Enumerative Combinatorics*, vol. 1, 2nd ed., Cambridge University Press, 2012; vol. 2, 1999.

\normalsize

\appendix
\clearpage

# Appendix A: the coprimality witnesses {.unnumbered}

For each cyclotomic factor $\Phi_m$ of $D_8$, a prime $p$ and an integer $r$ with $\Phi_m(r) \equiv 0$ and
$P(r) \not\equiv 0 \pmod p$ (Lemma \ref{lem:witness}).

```{=latex}
\begin{center}
\small
\begin{tabular}{rrrr@{\hspace{2.5em}}rrrr}
\toprule
$m$ & $p$ & $r$ & $P(r) \bmod p$ & $m$ & $p$ & $r$ & $P(r) \bmod p$ \\
\midrule
1 & 23 & 1 & 2 & 12 & 13 & 2 & 7 \\
2 & 13 & 12 & 5 & 13 & 53 & 10 & 9 \\
3 & 13 & 3 & 11 & 14 & 29 & 4 & 24 \\
4 & 13 & 5 & 6 & 15 & 31 & 7 & 17 \\
5 & 11 & 3 & 5 & 16 & 17 & 3 & 15 \\
6 & 7 & 5 & 4 & 17 & 103 & 8 & 63 \\
7 & 29 & 7 & 16 & 18 & 19 & 3 & 3 \\
8 & 17 & 2 & 4 & 19 & 191 & 5 & 77 \\
9 & 19 & 4 & 4 & 20 & 41 & 2 & 35 \\
10 & 11 & 6 & 1 & 21 & 43 & 9 & 12 \\
11 & 23 & 2 & 14 & & & & \\
\bottomrule
\end{tabular}
\end{center}
```

`\newgeometry{margin=0.75in}`{=latex}

# Appendix B: the numerator {.unnumbered}

The numerator $P(x) = \sum_{k=8}^{476} p_k x^k$ of Theorem \ref{thm:main}; $p_0 = \cdots = p_7 = 0$, and every listed
coefficient is positive. Together with $D_8$ it determines $a_8(n)$ for every $n$.

```{=latex}
\begin{scriptsize}
\setlength{\tabcolsep}{2pt}
\begin{longtable}{rr@{\hspace{1.2em}}rr}
\toprule
$k$ & $p_k$ & $k$ & $p_k$ \\
\midrule
\endhead
8 & 92 & 9 & 15\,228 \\
10 & 855\,468 & 11 & 26\,106\,300 \\
12 & 517\,542\,472 & 13 & 7\,430\,439\,236 \\
14 & 83\,072\,404\,244 & 15 & 759\,921\,990\,232 \\
16 & 5\,892\,399\,535\,160 & 17 & 39\,755\,922\,354\,056 \\
18 & 238\,130\,827\,900\,808 & 19 & 1\,286\,434\,627\,118\,480 \\
20 & 6\,347\,776\,291\,528\,936 & 21 & 28\,907\,687\,201\,159\,148 \\
22 & 122\,543\,422\,244\,981\,832 & 23 & 487\,057\,214\,039\,803\,188 \\
24 & 1\,826\,155\,292\,656\,413\,796 & 25 & 6\,492\,872\,924\,775\,690\,340 \\
26 & 21\,990\,828\,493\,020\,168\,124 & 27 & 71\,229\,685\,871\,871\,941\,844 \\
28 & 221\,407\,747\,972\,157\,515\,396 & 29 & 662\,456\,135\,602\,685\,750\,044 \\
30 & 1\,913\,040\,777\,124\,412\,894\,120 & 31 & 5\,344\,865\,379\,446\,858\,066\,524 \\
32 & 14\,478\,650\,093\,476\,806\,345\,780 & 33 & 38\,101\,070\,674\,220\,028\,940\,632 \\
34 & 97\,571\,147\,470\,390\,669\,919\,884 & 35 & 243\,538\,069\,637\,062\,642\,899\,036 \\
36 & 593\,331\,256\,043\,490\,769\,060\,768 & 37 & 1\,412\,802\,129\,890\,083\,590\,964\,156 \\
38 & 3\,291\,846\,226\,894\,272\,050\,174\,448 & 39 & 7\,513\,618\,759\,879\,196\,799\,017\,608 \\
40 & 16\,817\,027\,385\,556\,140\,621\,354\,928 & 41 & 36\,944\,058\,657\,332\,630\,160\,003\,780 \\
42 & 79\,727\,739\,718\,276\,689\,491\,809\,264 & 43 & 169\,157\,157\,571\,671\,459\,704\,866\,928 \\
44 & 353\,109\,279\,823\,118\,826\,402\,360\,920 & 45 & 725\,713\,115\,233\,466\,205\,638\,934\,112 \\
46 & 1\,469\,388\,983\,234\,585\,986\,562\,736\,336 & 47 & 2\,932\,816\,581\,519\,418\,932\,643\,600\,488 \\
48 & 5\,773\,681\,317\,623\,767\,113\,009\,267\,896 & 49 & 11\,216\,788\,881\,097\,945\,361\,956\,990\,820 \\
50 & 21\,515\,232\,887\,320\,186\,906\,397\,987\,100 & 51 & 40\,764\,894\,542\,901\,317\,075\,107\,780\,352 \\
52 & 76\,327\,048\,214\,704\,416\,584\,915\,939\,828 & 53 & 141\,286\,492\,052\,529\,125\,215\,935\,552\,164 \\
54 & 258\,655\,018\,852\,313\,927\,392\,375\,342\,792 & 55 & 468\,487\,494\,002\,585\,111\,459\,718\,520\,748 \\
56 & 839\,811\,889\,859\,652\,489\,434\,248\,524\,608 & 57 & 1\,490\,441\,921\,122\,477\,168\,445\,469\,760\,108 \\
58 & 2\,619\,580\,719\,269\,850\,650\,250\,268\,113\,088 & 59 & 4\,560\,998\,866\,497\,164\,821\,587\,878\,938\,516 \\
60 & 7\,869\,025\,009\,861\,067\,451\,642\,007\,384\,260 & 61 & 13\,456\,434\,612\,231\,820\,422\,240\,064\,925\,460 \\
62 & 22\,813\,763\,942\,071\,752\,779\,552\,112\,689\,968 & 63 & 38\,355\,376\,381\,025\,200\,448\,096\,364\,546\,080 \\
64 & 63\,961\,337\,226\,046\,936\,450\,066\,231\,458\,488 & 65 & 105\,819\,530\,041\,075\,930\,359\,450\,758\,791\,464 \\
66 & 173\,724\,813\,420\,091\,772\,098\,225\,552\,826\,504 & 67 & 283\,068\,990\,113\,426\,183\,311\,146\,452\,566\,808 \\
68 & 457\,867\,733\,534\,768\,667\,559\,307\,089\,205\,288 & 69 & 735\,333\,577\,714\,313\,589\,971\,690\,965\,375\,356 \\
70 & 1\,172\,738\,859\,772\,369\,671\,271\,140\,002\,474\,824 & 71 & 1\,857\,648\,605\,818\,073\,908\,331\,241\,659\,119\,876 \\
72 & 2\,923\,081\,489\,738\,038\,170\,718\,392\,978\,949\,252 & 73 & 4\,569\,833\,030\,675\,195\,559\,626\,029\,687\,559\,492 \\
74 & 7\,099\,145\,300\,638\,433\,833\,852\,939\,156\,614\,148 & 75 & 10\,960\,234\,836\,214\,181\,352\,349\,385\,156\,347\,640 \\
76 & 16\,819\,034\,314\,931\,446\,373\,442\,360\,045\,644\,632 & 77 & 25\,657\,050\,259\,592\,040\,755\,439\,728\,987\,510\,288 \\
78 & 38\,912\,736\,865\,235\,130\,498\,575\,670\,457\,253\,884 & 79 & 58\,682\,563\,895\,860\,947\,123\,431\,228\,181\,356\,172 \\
80 & 88\,005\,447\,714\,409\,814\,424\,246\,343\,394\,736\,900 & 81 & 131\,262\,986\,468\,118\,233\,736\,814\,223\,697\,539\,960 \\
82 & 194\,739\,732\,798\,584\,304\,477\,785\,514\,336\,685\,248 & 83 & 287\,403\,508\,646\,423\,741\,641\,840\,040\,163\,083\,904 \\
84 & 421\,986\,752\,386\,302\,087\,163\,650\,231\,532\,912\,236 & 85 & 616\,477\,673\,207\,136\,361\,146\,888\,839\,442\,654\,048 \\
86 & 896\,166\,592\,807\,213\,637\,330\,062\,332\,813\,646\,640 & 87 & 1\,296\,440\,845\,660\,180\,760\,277\,578\,915\,394\,389\,768 \\
88 & 1\,866\,584\,225\,751\,489\,003\,174\,015\,267\,849\,201\,764 & 89 & 2\,674\,918\,279\,273\,080\,474\,506\,551\,921\,762\,088\,212 \\
90 & 3\,815\,727\,835\,665\,365\,712\,343\,040\,642\,667\,584\,324 & 91 & 5\,418\,548\,368\,921\,648\,397\,906\,154\,682\,207\,396\,912 \\
92 & 7\,660\,565\,913\,749\,575\,248\,934\,694\,894\,049\,977\,192 & 93 & 10\,783\,100\,962\,516\,726\,301\,146\,491\,448\,511\,265\,912 \\
94 & 15\,113\,427\,842\,082\,350\,290\,762\,557\,263\,659\,494\,084 & 95 & 21\,093\,534\,900\,767\,144\,282\,076\,886\,428\,397\,925\,392 \\
96 & 29\,317\,875\,871\,203\,871\,831\,321\,375\,685\,057\,078\,764 & 97 & 40\,582\,720\,065\,788\,018\,544\,622\,192\,455\,640\,365\,172 \\
98 & 55\,950\,403\,880\,311\,531\,007\,900\,326\,958\,857\,178\,248 & 99 & 76\,832\,648\,614\,007\,078\,107\,879\,430\,225\,790\,154\,036 \\
100 & 105\,098\,175\,730\,614\,212\,627\,266\,038\,265\,013\,760\,892 & 101 & 143\,211\,162\,789\,052\,463\,592\,237\,827\,555\,952\,269\,028 \\
102 & 194\,408\,691\,229\,392\,604\,523\,048\,713\,405\,520\,832\,940 & 103 & 262\,927\,299\,339\,038\,762\,602\,938\,198\,598\,115\,797\,952 \\
104 & 354\,291\,137\,906\,064\,292\,792\,476\,536\,907\,558\,348\,672 & 105 & 475\,677\,110\,807\,180\,482\,511\,159\,466\,341\,255\,304\,228 \\
106 & 636\,375\,858\,409\,552\,598\,802\,867\,544\,307\,871\,012\,044 & 107 & 848\,371\,611\,517\,088\,916\,422\,305\,172\,731\,311\,850\,600 \\
108 & 1\,127\,068\,925\,154\,479\,822\,288\,574\,842\,779\,703\,624\,780 & 109 & 1\,492\,200\,227\,531\,219\,115\,741\,589\,079\,100\,205\,903\,468 \\
110 & 1\,968\,955\,139\,151\,891\,751\,576\,997\,116\,980\,181\,078\,180 & 111 & 2\,589\,380\,796\,528\,929\,059\,451\,835\,614\,300\,769\,368\,004 \\
112 & 3\,394\,112\,138\,487\,935\,679\,915\,972\,449\,552\,255\,380\,528 & 113 & 4\,434\,502\,483\,111\,254\,312\,024\,595\,901\,353\,387\,309\,264 \\
114 & 5\,775\,237\,960\,778\,958\,682\,257\,759\,572\,678\,616\,149\,000 & 115 & 7\,497\,534\,712\,349\,413\,142\,380\,218\,227\,160\,152\,309\,048 \\
116 & 9\,703\,035\,467\,135\,977\,362\,799\,448\,555\,065\,128\,505\,344 & 117 & 12\,518\,542\,454\,322\,629\,031\,039\,225\,663\,271\,331\,324\,736 \\
118 & 16\,101\,746\,858\,303\,614\,424\,075\,518\,904\,879\,409\,011\,164 & 119 & 20\,648\,141\,497\,544\,474\,812\,656\,031\,264\,540\,994\,557\,376 \\
120 & 26\,399\,333\,388\,069\,671\,526\,962\,105\,974\,939\,579\,013\,700 & 121 & 33\,653\,006\,647\,081\,278\,858\,587\,805\,125\,483\,614\,580\,296 \\
122 & 42\,774\,824\,093\,784\,619\,984\,930\,569\,407\,315\,155\,249\,084 & 123 & 54\,212\,598\,193\,367\,609\,757\,943\,381\,485\,981\,267\,204\,920 \\
124 & 68\,513\,108\,922\,834\,747\,865\,193\,080\,387\,156\,951\,174\,284 & 125 & 86\,341\,997\,936\,153\,087\,623\,618\,269\,835\,887\,930\,071\,212 \\
126 & 108\,507\,225\,246\,071\,837\,522\,136\,817\,969\,951\,486\,006\,232 & 127 & 135\,986\,636\,635\,082\,287\,643\,586\,730\,029\,122\,948\,909\,188 \\
128 & 169\,960\,257\,195\,532\,059\,996\,627\,903\,385\,514\,034\,014\,668 & 129 & 211\,847\,998\,722\,069\,493\,796\,722\,152\,358\,444\,193\,551\,204 \\
130 & 263\,353\,545\,968\,786\,052\,101\,035\,573\,539\,548\,500\,259\,132 & 131 & 326\,515\,268\,736\,360\,955\,770\,436\,847\,139\,784\,004\,734\,032 \\
132 & 403\,765\,092\,915\,239\,140\,221\,642\,138\,934\,841\,482\,500\,300 & 133 & 497\,996\,353\,348\,093\,922\,340\,651\,193\,777\,223\,566\,055\,648 \\
134 & 612\,641\,743\,859\,901\,951\,127\,780\,606\,040\,811\,588\,259\,160 & 135 & 751\,762\,573\,989\,065\,692\,723\,478\,724\,135\,964\,864\,537\,364 \\
136 & 920\,150\,636\,550\,006\,327\,763\,028\,980\,309\,263\,124\,029\,584 & 137 & 1\,123\,444\,083\,618\,245\,999\,703\,420\,408\,733\,265\,254\,900\,228 \\
138 & 1\,368\,258\,799\,027\,090\,054\,156\,898\,176\,278\,204\,683\,768\,324 & 139 & 1\,662\,336\,840\,881\,805\,849\,128\,837\,425\,718\,871\,046\,740\,480 \\
140 & 2\,014\,713\,605\,510\,084\,424\,077\,362\,728\,382\,116\,745\,468\,892 & 141 & 2\,435\,905\,431\,943\,763\,913\,342\,664\,454\,758\,552\,180\,714\,904 \\
142 & 2\,938\,119\,420\,422\,512\,435\,362\,314\,601\,437\,895\,818\,884\,516 & 143 & 3\,535\,487\,276\,176\,554\,572\,808\,759\,573\,379\,576\,996\,058\,628 \\
144 & 4\,244\,325\,007\,242\,198\,498\,223\,595\,606\,929\,550\,688\,844\,356 & 145 & 5\,083\,420\,298\,381\,188\,052\,142\,885\,622\,483\,996\,105\,391\,780 \\
146 & 6\,074\,349\,348\,165\,558\,034\,935\,800\,390\,290\,338\,280\,731\,436 & 147 & 7\,241\,824\,888\,611\,218\,885\,294\,242\,604\,727\,562\,739\,195\,176 \\
148 & 8\,614\,077\,001\,911\,555\,173\,628\,014\,010\,643\,091\,165\,964\,120 & 149 & 10\,223\,268\,202\,275\,746\,869\,212\,947\,450\,409\,575\,166\,133\,608 \\
150 & 12\,105\,944\,058\,054\,650\,516\,551\,159\,051\,040\,874\,653\,901\,172 & 151 & 14\,303\,520\,385\,769\,220\,215\,038\,900\,387\,455\,453\,888\,287\,080 \\
152 & 16\,862\,807\,749\,063\,495\,429\,472\,951\,282\,653\,102\,528\,033\,124 & 153 & 19\,836\,573\,638\,011\,870\,853\,959\,554\,934\,232\,428\,213\,672\,324 \\
154 & 23\,284\,142\,284\,073\,408\,912\,454\,736\,332\,059\,098\,250\,846\,476 & 155 & 27\,272\,031\,580\,321\,874\,391\,215\,913\,521\,433\,396\,220\,785\,924 \\
156 & 31\,874\,626\,023\,111\,210\,883\,864\,441\,233\,391\,725\,409\,464\,580 & 157 & 37\,174\,883\,968\,637\,363\,620\,007\,496\,995\,959\,942\,367\,170\,872 \\
158 & 43\,265\,076\,805\,508\,216\,266\,355\,475\,420\,612\,125\,486\,038\,324 & 159 & 50\,247\,556\,883\,170\,570\,565\,254\,527\,557\,917\,700\,609\,100\,120 \\
160 & 58\,235\,550\,207\,910\,425\,726\,864\,930\,516\,909\,468\,696\,634\,280 & 161 & 67\,353\,969\,026\,635\,532\,169\,370\,485\,168\,872\,827\,204\,843\,052 \\
162 & 77\,740\,238\,468\,847\,945\,354\,755\,558\,865\,288\,136\,843\,819\,212 & 163 & 89\,545\,130\,415\,904\,910\,471\,422\,253\,572\,506\,755\,333\,998\,772 \\
164 & 102\,933\,596\,722\,440\,817\,762\,435\,609\,034\,691\,046\,156\,593\,644 & 165 & 118\,085\,592\,838\,156\,785\,446\,033\,001\,764\,688\,542\,340\,447\,308 \\
166 & 135\,196\,881\,781\,486\,339\,417\,633\,961\,518\,980\,614\,442\,018\,464 & 167 & 154\,479\,807\,314\,274\,175\,790\,812\,124\,205\,195\,840\,949\,909\,624 \\
168 & 176\,164\,024\,074\,848\,093\,981\,288\,558\,343\,956\,129\,206\,775\,340 & 169 & 200\,497\,171\,363\,877\,802\,771\,055\,167\,415\,594\,464\,949\,470\,856 \\
170 & 227\,745\,476\,263\,115\,994\,374\,518\,852\,142\,765\,353\,321\,774\,340 & 171 & 258\,194\,270\,823\,031\,935\,147\,420\,360\,729\,581\,703\,103\,893\,192 \\
172 & 292\,148\,407\,204\,404\,239\,609\,156\,188\,998\,542\,432\,550\,926\,180 & 173 & 329\,932\,553\,925\,213\,529\,877\,916\,639\,377\,288\,959\,157\,700\,824 \\
174 & 371\,891\,355\,772\,583\,515\,619\,476\,195\,632\,221\,660\,557\,401\,704 & 175 & 418\,389\,439\,515\,458\,345\,841\,456\,676\,455\,907\,733\,119\,911\,236 \\
176 & 469\,811\,247\,322\,646\,341\,368\,546\,729\,846\,447\,140\,114\,266\,012 & 177 & 526\,560\,679\,777\,897\,107\,495\,053\,165\,121\,623\,282\,673\,919\,500 \\
178 & 589\,060\,530\,613\,027\,813\,840\,219\,334\,037\,926\,530\,643\,726\,208 & 179 & 657\,751\,695\,774\,588\,250\,012\,066\,795\,040\,916\,990\,585\,805\,692 \\
180 & 733\,092\,140\,220\,004\,886\,277\,778\,144\,947\,008\,465\,322\,894\,128 & 181 & 815\,555\,606\,923\,886\,039\,809\,371\,923\,425\,025\,214\,479\,583\,140 \\
182 & 905\,630\,053\,979\,396\,010\,043\,362\,819\,157\,849\,301\,949\,839\,692 & 183 & 1\,003\,815\,807\,414\,804\,785\,486\,346\,722\,325\,760\,294\,650\,226\,020 \\
184 & 1\,110\,623\,419\,418\,710\,496\,255\,837\,298\,032\,778\,355\,423\,208\,964 & 185 & 1\,226\,571\,224\,081\,424\,369\,390\,873\,888\,300\,683\,556\,165\,996\,044 \\
186 & 1\,352\,182\,585\,511\,707\,527\,474\,462\,981\,901\,671\,710\,399\,062\,940 & 187 & 1\,487\,982\,836\,268\,814\,838\,803\,521\,853\,070\,876\,485\,353\,219\,708 \\
188 & 1\,634\,495\,907\,444\,876\,287\,164\,304\,868\,848\,017\,197\,076\,083\,312 & 189 & 1\,792\,240\,655\,420\,871\,246\,492\,356\,571\,420\,325\,998\,169\,351\,748 \\
190 & 1\,961\,726\,894\,273\,073\,274\,306\,491\,754\,006\,940\,272\,228\,774\,060 & 191 & 2\,143\,451\,146\,991\,436\,834\,149\,114\,293\,059\,838\,885\,386\,886\,644 \\
192 & 2\,337\,892\,133\,045\,902\,483\,910\,961\,240\,053\,564\,622\,437\,488\,844 & 193 & 2\,545\,506\,014\,353\,486\,361\,407\,241\,757\,413\,029\,171\,511\,937\,020 \\
194 & 2\,766\,721\,426\,304\,602\,304\,922\,045\,039\,050\,848\,789\,955\,904\,256 & 195 & 3\,001\,934\,325\,141\,929\,111\,442\,875\,746\,648\,341\,060\,606\,585\,504 \\
196 & 3\,251\,502\,687\,584\,734\,190\,902\,087\,983\,049\,800\,204\,912\,084\,172 & 197 & 3\,515\,741\,103\,086\,941\,506\,041\,619\,262\,403\,762\,777\,414\,651\,540 \\
198 & 3\,794\,915\,303\,435\,882\,276\,925\,609\,709\,386\,769\,687\,878\,168\,036 & 199 & 4\,089\,236\,678\,465\,531\,931\,925\,168\,090\,958\,400\,177\,366\,050\,648 \\
200 & 4\,398\,856\,830\,396\,611\,002\,439\,175\,268\,083\,488\,449\,518\,283\,276 & 201 & 4\,723\,862\,222\,649\,474\,588\,029\,586\,292\,226\,047\,407\,824\,507\,184 \\
202 & 5\,064\,268\,981\,828\,568\,428\,568\,926\,005\,064\,861\,961\,011\,138\,856 & 203 & 5\,420\,017\,913\,876\,162\,135\,989\,912\,544\,683\,993\,554\,055\,807\,740 \\
204 & 5\,790\,969\,797\,068\,705\,967\,693\,372\,797\,690\,564\,519\,894\,697\,528 & 205 & 6\,176\,901\,015\,517\,404\,024\,545\,865\,663\,608\,813\,168\,625\,173\,372 \\
206 & 6\,577\,499\,597\,078\,067\,611\,740\,073\,449\,986\,899\,095\,436\,670\,788 & 207 & 6\,992\,361\,719\,024\,713\,798\,314\,140\,582\,261\,981\,857\,403\,380\,080 \\
208 & 7\,420\,988\,743\,456\,823\,825\,553\,234\,155\,890\,762\,854\,238\,605\,736 & 209 & 7\,862\,784\,842\,162\,426\,402\,174\,783\,189\,435\,246\,495\,337\,931\,320 \\
210 & 8\,317\,055\,267\,530\,705\,804\,651\,715\,647\,937\,412\,405\,771\,017\,216 & 211 & 8\,783\,005\,322\,093\,811\,145\,474\,067\,883\,802\,213\,107\,149\,467\,952 \\
212 & 9\,259\,740\,074\,386\,552\,355\,702\,186\,680\,352\,060\,307\,511\,602\,536 & 213 & 9\,746\,264\,863\,067\,290\,724\,746\,774\,426\,248\,140\,397\,593\,124\,272 \\
214 & 10\,241\,486\,624\,680\,465\,024\,479\,217\,633\,024\,533\,811\,236\,611\,676 & 215 & 10\,744\,216\,073\,112\,137\,272\,109\,738\,346\,312\,956\,112\,203\,437\,428 \\
216 & 11\,253\,170\,750\,760\,221\,296\,055\,512\,602\,641\,811\,260\,378\,306\,740 & 217 & 11\,766\,978\,962\,789\,985\,915\,155\,767\,647\,720\,038\,406\,988\,366\,008 \\
218 & 12\,284\,184\,596\,665\,393\,820\,312\,985\,480\,691\,506\,972\,621\,645\,632 & 219 & 12\,803\,252\,819\,542\,338\,950\,057\,125\,187\,584\,792\,800\,768\,577\,032 \\
220 & 13\,322\,576\,636\,196\,235\,210\,096\,342\,176\,427\,011\,172\,736\,599\,444 & 221 & 13\,840\,484\,280\,058\,425\,183\,348\,893\,359\,321\,324\,812\,310\,361\,724 \\
222 & 14\,355\,247\,399\,785\,928\,104\,264\,763\,265\,996\,107\,002\,357\,205\,704 & 223 & 14\,865\,089\,993\,725\,300\,360\,674\,430\,521\,730\,154\,943\,074\,785\,564 \\
224 & 15\,368\,198\,034\,795\,681\,887\,494\,545\,340\,931\,220\,270\,770\,236\,556 & 225 & 15\,862\,729\,718\,851\,741\,025\,822\,017\,087\,336\,502\,451\,744\,578\,552 \\
226 & 16\,346\,826\,260\,636\,627\,467\,650\,474\,236\,523\,519\,015\,072\,144\,844 & 227 & 16\,818\,623\,153\,137\,358\,713\,385\,949\,286\,949\,939\,527\,691\,282\,828 \\
228 & 17\,276\,261\,798\,643\,804\,607\,851\,261\,414\,249\,702\,325\,764\,181\,840 & 229 & 17\,717\,901\,413\,213\,077\,298\,121\,124\,502\,832\,467\,156\,126\,254\,300 \\
230 & 18\,141\,731\,100\,668\,845\,442\,688\,027\,319\,518\,833\,406\,717\,568\,072 & 231 & 18\,545\,981\,987\,822\,553\,473\,350\,420\,518\,126\,586\,389\,736\,469\,040 \\
232 & 18\,928\,939\,309\,378\,937\,171\,110\,025\,514\,209\,070\,557\,770\,324\,512 & 233 & 19\,288\,954\,329\,053\,509\,395\,700\,638\,069\,633\,931\,886\,987\,054\,020 \\
234 & 19\,624\,455\,982\,838\,952\,058\,306\,078\,795\,569\,960\,888\,244\,982\,036 & 235 & 19\,933\,962\,131\,145\,625\,787\,098\,974\,306\,064\,661\,842\,115\,413\,268 \\
236 & 20\,216\,090\,308\,723\,711\,866\,345\,836\,061\,999\,245\,759\,594\,901\,880 & 237 & 20\,469\,567\,864\,845\,220\,420\,120\,489\,800\,928\,300\,843\,662\,563\,224 \\
238 & 20\,693\,241\,391\,156\,744\,107\,591\,923\,565\,634\,754\,657\,007\,959\,760 & 239 & 20\,886\,085\,340\,861\,151\,197\,075\,178\,723\,508\,876\,709\,517\,316\,404 \\
240 & 21\,047\,209\,750\,380\,854\,077\,691\,648\,928\,332\,261\,522\,782\,991\,872 & 241 & 21\,175\,866\,983\,309\,877\,751\,946\,587\,361\,249\,883\,849\,934\,985\,112 \\
242 & 21\,271\,457\,426\,171\,465\,068\,140\,631\,032\,069\,163\,993\,585\,506\,936 & 243 & 21\,333\,534\,076\,140\,459\,822\,865\,601\,178\,276\,125\,864\,523\,928\,016 \\
244 & 21\,361\,805\,972\,328\,405\,158\,763\,097\,062\,249\,623\,535\,202\,143\,696 & 245 & 21\,356\,140\,434\,314\,630\,201\,190\,229\,273\,139\,873\,665\,775\,589\,320 \\
246 & 21\,316\,564\,084\,178\,621\,380\,644\,330\,507\,271\,331\,958\,530\,876\,556 & 247 & 21\,243\,262\,641\,179\,885\,140\,075\,410\,536\,457\,362\,996\,531\,288\,636 \\
248 & 21\,136\,579\,491\,268\,350\,383\,459\,190\,031\,988\,247\,844\,197\,900\,240 & 249 & 20\,997\,013\,046\,615\,815\,458\,349\,531\,125\,574\,621\,160\,134\,084\,980 \\
250 & 20\,825\,212\,923\,162\,175\,058\,257\,852\,375\,058\,554\,712\,225\,430\,772 & 251 & 20\,621\,974\,976\,597\,630\,875\,235\,569\,810\,667\,083\,443\,148\,194\,996 \\
252 & 20\,388\,235\,249\,088\,330\,243\,578\,363\,844\,981\,270\,745\,529\,830\,124 & 253 & 20\,125\,062\,890\,241\,145\,911\,555\,456\,233\,393\,844\,180\,893\,797\,272 \\
254 & 19\,833\,652\,126\,148\,074\,779\,666\,535\,563\,788\,510\,629\,232\,587\,692 & 255 & 19\,515\,313\,359\,719\,950\,894\,269\,833\,198\,527\,925\,133\,026\,684\,384 \\
256 & 19\,171\,463\,493\,796\,312\,465\,836\,248\,221\,952\,815\,557\,675\,066\,100 & 257 & 18\,803\,615\,575\,604\,066\,197\,871\,208\,087\,451\,531\,888\,390\,717\,660 \\
258 & 18\,413\,367\,866\,951\,467\,380\,366\,754\,325\,883\,874\,145\,052\,333\,108 & 259 & 18\,002\,392\,449\,025\,056\,087\,833\,833\,037\,166\,616\,409\,897\,052\,792 \\
260 & 17\,572\,423\,473\,765\,220\,293\,250\,007\,011\,294\,536\,039\,375\,454\,024 & 261 & 17\,125\,245\,175\,511\,502\,173\,193\,859\,931\,994\,686\,490\,488\,262\,936 \\
262 & 16\,662\,679\,756\,932\,964\,768\,815\,505\,033\,852\,039\,497\,267\,512\,064 & 263 & 16\,186\,575\,262\,213\,693\,907\,536\,377\,534\,727\,563\,308\,708\,106\,468 \\
264 & 15\,698\,793\,548\,090\,364\,651\,915\,968\,792\,082\,624\,073\,570\,566\,088 & 265 & 15\,201\,198\,459\,697\,978\,054\,164\,624\,850\,289\,880\,309\,779\,202\,736 \\
266 & 14\,695\,644\,313\,348\,927\,337\,544\,879\,535\,491\,701\,025\,601\,007\,512 & 267 & 14\,183\,964\,782\,442\,737\,494\,430\,442\,733\,876\,283\,571\,111\,161\,188 \\
268 & 13\,667\,962\,275\,786\,228\,021\,378\,952\,359\,679\,813\,034\,277\,895\,840 & 269 & 13\,149\,397\,889\,815\,337\,689\,766\,494\,900\,576\,399\,972\,985\,421\,028 \\
270 & 12\,629\,982\,007\,678\,844\,507\,212\,172\,986\,974\,560\,056\,167\,321\,128 & 271 & 12\,111\,365\,609\,006\,372\,228\,289\,870\,355\,902\,547\,079\,570\,658\,216 \\
272 & 11\,595\,132\,344\,578\,909\,816\,582\,151\,410\,283\,804\,144\,110\,917\,100 & 273 & 11\,082\,791\,420\,192\,550\,636\,231\,129\,597\,063\,562\,520\,582\,091\,316 \\
274 & 10\,575\,771\,323\,898\,339\,504\,360\,279\,057\,949\,580\,151\,720\,309\,716 & 275 & 10\,075\,414\,420\,653\,845\,671\,507\,951\,271\,994\,493\,303\,897\,257\,572 \\
276 & 9\,582\,972\,428\,371\,816\,435\,925\,947\,097\,678\,994\,432\,173\,455\,240 & 277 & 9\,099\,602\,779\,528\,047\,309\,021\,948\,229\,557\,113\,320\,748\,871\,860 \\
278 & 8\,626\,365\,863\,016\,200\,676\,449\,928\,978\,725\,185\,041\,244\,913\,132 & 279 & 8\,164\,223\,131\,923\,582\,302\,939\,827\,224\,031\,544\,064\,532\,517\,032 \\
280 & 7\,714\,036\,054\,449\,404\,675\,891\,071\,166\,742\,671\,019\,031\,036\,616 & 281 & 7\,276\,565\,877\,383\,932\,502\,627\,273\,916\,688\,149\,414\,854\,828\,512 \\
282 & 6\,852\,474\,164\,487\,878\,743\,025\,981\,359\,228\,639\,140\,104\,340\,356 & 283 & 6\,442\,324\,065\,817\,295\,864\,098\,343\,169\,379\,836\,305\,674\,097\,580 \\
284 & 6\,046\,582\,268\,576\,469\,189\,850\,355\,322\,079\,571\,766\,606\,416\,676 & 285 & 5\,665\,621\,575\,482\,049\,683\,878\,700\,701\,305\,500\,746\,167\,086\,776 \\
286 & 5\,299\,724\,052\,903\,711\,714\,215\,170\,566\,452\,390\,655\,136\,106\,968 & 287 & 4\,949\,084\,688\,214\,010\,158\,321\,218\,618\,117\,719\,652\,694\,912\,304 \\
288 & 4\,613\,815\,493\,823\,663\,283\,687\,501\,816\,372\,541\,034\,189\,766\,664 & 289 & 4\,293\,949\,994\,276\,649\,934\,637\,413\,632\,100\,522\,789\,045\,702\,616 \\
290 & 3\,989\,448\,032\,499\,349\,342\,573\,309\,339\,589\,333\,675\,274\,768\,812 & 291 & 3\,700\,200\,831\,796\,300\,003\,345\,834\,053\,025\,880\,476\,124\,549\,144 \\
292 & 3\,426\,036\,251\,409\,862\,498\,056\,616\,444\,519\,399\,585\,266\,754\,272 & 293 & 3\,166\,724\,175\,352\,358\,075\,741\,854\,855\,008\,422\,170\,965\,419\,808 \\
294 & 2\,921\,981\,976\,711\,106\,340\,354\,305\,376\,720\,846\,114\,210\,854\,120 & 295 & 2\,691\,480\,002\,648\,384\,413\,838\,965\,163\,530\,538\,083\,262\,120\,764 \\
296 & 2\,474\,847\,028\,795\,484\,321\,265\,030\,479\,267\,086\,208\,246\,737\,232 & 297 & 2\,271\,675\,635\,596\,588\,331\,634\,742\,098\,108\,093\,779\,954\,514\,780 \\
298 & 2\,081\,527\,463\,317\,320\,723\,590\,263\,608\,831\,039\,904\,701\,125\,464 & 299 & 1\,903\,938\,306\,818\,424\,268\,193\,993\,758\,180\,820\,635\,896\,877\,968 \\
300 & 1\,738\,423\,015\,732\,735\,222\,629\,770\,515\,589\,046\,427\,395\,886\,264 & 301 & 1\,584\,480\,170\,302\,077\,274\,029\,945\,932\,214\,430\,092\,751\,276\,584 \\
302 & 1\,441\,596\,507\,762\,298\,278\,886\,159\,160\,516\,862\,780\,259\,964\,076 & 303 & 1\,309\,251\,078\,746\,536\,885\,143\,552\,005\,353\,384\,784\,151\,324\,840 \\
304 & 1\,186\,919\,117\,651\,378\,713\,967\,160\,610\,271\,000\,967\,489\,959\,216 & 305 & 1\,074\,075\,615\,226\,177\,174\,049\,964\,897\,010\,660\,842\,204\,970\,220 \\
306 & 970\,198\,585\,757\,085\,519\,674\,870\,640\,627\,167\,450\,541\,113\,440 & 307 & 874\,772\,025\,085\,424\,768\,798\,157\,853\,644\,457\,152\,946\,400\,468 \\
308 & 787\,288\,559\,292\,707\,502\,779\,510\,530\,094\,463\,746\,439\,571\,960 & 309 & 707\,251\,787\,176\,419\,681\,250\,463\,273\,292\,867\,446\,374\,700\,776 \\
310 & 634\,178\,322\,612\,540\,600\,664\,816\,096\,423\,243\,573\,228\,033\,472 & 311 & 567\,599\,545\,540\,080\,490\,140\,340\,275\,684\,659\,649\,922\,256\,844 \\
312 & 507\,063\,072\,602\,961\,613\,174\,183\,417\,606\,958\,742\,498\,079\,032 & 313 & 452\,133\,960\,444\,292\,521\,320\,190\,423\,305\,259\,815\,984\,576\,460 \\
314 & 402\,395\,656\,271\,560\,678\,544\,849\,898\,794\,223\,346\,226\,486\,832 & 315 & 357\,450\,711\,607\,202\,418\,296\,469\,499\,475\,118\,620\,415\,796\,204 \\
316 & 316\,921\,276\,120\,190\,154\,493\,604\,316\,552\,991\,466\,450\,244\,920 & 317 & 280\,449\,389\,117\,003\,605\,182\,626\,740\,455\,699\,164\,768\,424\,212 \\
318 & 247\,697\,086\,673\,848\,882\,334\,931\,786\,077\,655\,259\,511\,576\,052 & 319 & 218\,346\,342\,537\,823\,999\,887\,642\,611\,381\,320\,619\,953\,985\,144 \\
320 & 192\,098\,860\,836\,241\,304\,388\,925\,935\,585\,037\,890\,253\,680\,564 & 321 & 168\,675\,738\,335\,069\,626\,822\,092\,368\,668\,048\,088\,928\,436\,324 \\
322 & 147\,817\,013\,504\,719\,454\,592\,275\,796\,249\,867\,620\,587\,206\,476 & 323 & 129\,281\,119\,009\,654\,329\,463\,082\,399\,069\,085\,417\,718\,715\,780 \\
324 & 112\,844\,253\,462\,846\,924\,003\,876\,219\,233\,264\,136\,071\,938\,620 & 325 & 98\,299\,687\,401\,577\,953\,627\,155\,575\,575\,728\,350\,879\,664\,360 \\
326 & 85\,457\,017\,471\,220\,906\,415\,444\,700\,834\,063\,436\,919\,218\,728 & 327 & 74\,141\,381\,770\,947\,561\,516\,602\,924\,375\,861\,478\,745\,441\,256 \\
328 & 64\,192\,648\,240\,733\,512\,168\,435\,857\,429\,264\,655\,747\,909\,780 & 329 & 55\,464\,586\,871\,980\,328\,825\,069\,297\,306\,405\,857\,753\,231\,184 \\
330 & 47\,824\,035\,422\,040\,508\,463\,640\,380\,966\,769\,844\,160\,272\,392 & 331 & 41\,150\,067\,221\,578\,914\,202\,427\,648\,903\,865\,770\,884\,978\,296 \\
332 & 35\,333\,168\,596\,735\,680\,511\,362\,895\,075\,441\,429\,216\,935\,136 & 333 & 30\,274\,432\,397\,228\,432\,054\,305\,977\,741\,608\,098\,581\,324\,144 \\
334 & 25\,884\,773\,136\,684\,405\,518\,444\,268\,861\,428\,322\,631\,522\,788 & 335 & 22\,084\,168\,320\,603\,637\,220\,093\,169\,056\,297\,846\,387\,704\,388 \\
336 & 18\,800\,929\,666\,626\,295\,524\,496\,907\,579\,123\,843\,695\,104\,332 & 337 & 15\,971\,007\,115\,747\,273\,536\,811\,302\,496\,517\,556\,242\,285\,596 \\
338 & 13\,537\,327\,794\,784\,355\,993\,912\,653\,359\,588\,246\,524\,140\,768 & 339 & 11\,449\,171\,421\,353\,792\,065\,484\,084\,350\,541\,410\,791\,350\,928 \\
340 & 9\,661\,583\,043\,172\,737\,856\,353\,137\,166\,084\,618\,780\,202\,204 & 341 & 8\,134\,823\,472\,919\,532\,037\,799\,346\,381\,652\,661\,125\,342\,200 \\
342 & 6\,833\,857\,316\,414\,449\,783\,052\,858\,522\,438\,327\,490\,589\,268 & 343 & 5\,727\,878\,093\,007\,083\,507\,503\,155\,350\,347\,220\,178\,410\,720 \\
344 & 4\,789\,869\,609\,587\,006\,244\,204\,162\,519\,874\,278\,625\,778\,880 & 345 & 3\,996\,202\,469\,870\,002\,655\,608\,717\,702\,442\,416\,080\,688\,416 \\
346 & 3\,326\,264\,374\,464\,668\,602\,772\,078\,007\,599\,113\,546\,728\,548 & 347 & 2\,762\,122\,690\,339\,584\,491\,929\,868\,112\,797\,984\,062\,900\,100 \\
348 & 2\,288\,217\,636\,179\,219\,616\,193\,325\,855\,194\,101\,023\,127\,244 & 349 & 1\,891\,084\,338\,168\,115\,398\,565\,518\,701\,422\,408\,342\,484\,692 \\
350 & 1\,559\,101\,954\,435\,232\,788\,594\,358\,419\,846\,568\,599\,188\,696 & 351 & 1\,282\,268\,041\,280\,913\,961\,405\,476\,176\,791\,377\,655\,638\,480 \\
352 & 1\,051\,996\,336\,115\,903\,411\,409\,232\,713\,882\,152\,957\,489\,788 & 353 & 860\,936\,156\,694\,009\,336\,853\,595\,838\,301\,925\,050\,451\,600 \\
354 & 702\,811\,659\,895\,135\,587\,280\,100\,981\,851\,002\,636\,309\,028 & 355 & 572\,279\,262\,469\,105\,988\,425\,087\,227\,203\,025\,310\,207\,344 \\
356 & 464\,801\,597\,535\,336\,553\,300\,614\,807\,645\,989\,286\,014\,472 & 357 & 376\,536\,461\,309\,149\,366\,479\,187\,819\,095\,505\,459\,768\,260 \\
358 & 304\,239\,291\,863\,851\,505\,743\,705\,513\,739\,082\,555\,808\,336 & 359 & 245\,177\,813\,418\,674\,956\,027\,117\,651\,483\,094\,715\,960\,320 \\
360 & 197\,057\,573\,646\,821\,676\,983\,258\,913\,796\,410\,087\,224\,756 & 361 & 157\,957\,196\,093\,749\,886\,722\,528\,644\,767\,868\,200\,520\,788 \\
362 & 126\,272\,263\,524\,183\,680\,159\,413\,271\,879\,313\,824\,695\,188 & 363 & 100\,666\,839\,671\,490\,562\,202\,994\,628\,590\,524\,083\,040\,156 \\
364 & 80\,031\,725\,472\,753\,077\,121\,710\,594\,434\,639\,669\,740\,244 & 365 & 63\,448\,630\,676\,669\,244\,669\,785\,111\,947\,325\,523\,010\,800 \\
366 & 50\,159\,522\,138\,917\,895\,008\,814\,852\,335\,693\,702\,118\,080 & 367 & 39\,540\,485\,768\,412\,330\,090\,582\,625\,947\,666\,783\,907\,784 \\
368 & 31\,079\,509\,702\,087\,668\,202\,027\,067\,422\,914\,957\,156\,788 & 369 & 24\,357\,661\,735\,577\,808\,869\,531\,334\,241\,473\,797\,933\,500 \\
370 & 19\,033\,194\,298\,753\,610\,447\,716\,912\,465\,171\,852\,463\,120 & 371 & 14\,828\,165\,403\,171\,941\,568\,126\,710\,947\,374\,140\,449\,056 \\
372 & 11\,517\,214\,138\,974\,209\,336\,342\,804\,687\,108\,839\,619\,240 & 373 & 8\,918\,174\,653\,826\,834\,030\,560\,998\,516\,399\,765\,073\,072 \\
374 & 6\,884\,253\,340\,895\,838\,105\,372\,702\,626\,354\,622\,824\,480 & 375 & 5\,297\,530\,462\,028\,853\,119\,723\,969\,614\,698\,283\,413\,152 \\
376 & 4\,063\,579\,921\,969\,460\,886\,043\,243\,092\,309\,103\,389\,180 & 377 & 3\,107\,029\,686\,598\,661\,259\,465\,688\,023\,865\,049\,080\,152 \\
378 & 2\,367\,910\,703\,818\,376\,802\,349\,323\,975\,677\,928\,456\,544 & 379 & 1\,798\,664\,438\,421\,306\,927\,227\,681\,448\,732\,649\,494\,444 \\
380 & 1\,361\,698\,563\,562\,889\,542\,443\,292\,693\,043\,828\,728\,344 & 381 & 1\,027\,397\,241\,601\,569\,950\,591\,161\,865\,916\,005\,193\,720 \\
382 & 772\,507\,042\,436\,213\,583\,776\,786\,231\,279\,486\,692\,144 & 383 & 578\,832\,138\,306\,177\,861\,938\,556\,380\,278\,831\,330\,612 \\
384 & 432\,183\,213\,176\,061\,350\,156\,186\,479\,200\,559\,348\,208 & 385 & 321\,533\,746\,999\,783\,169\,809\,772\,250\,869\,336\,730\,180 \\
386 & 238\,345\,176\,668\,028\,233\,813\,670\,047\,401\,285\,179\,168 & 387 & 176\,029\,074\,419\,594\,312\,206\,381\,009\,183\,727\,483\,900 \\
388 & 129\,520\,081\,391\,756\,040\,920\,017\,825\,325\,070\,821\,956 & 389 & 94\,938\,032\,328\,497\,583\,323\,819\,988\,911\,342\,285\,476 \\
390 & 69\,321\,634\,810\,650\,849\,851\,667\,609\,178\,509\,229\,464 & 391 & 50\,419\,335\,356\,987\,005\,433\,764\,617\,430\,742\,256\,420 \\
392 & 36\,525\,714\,234\,371\,045\,316\,142\,613\,569\,141\,184\,072 & 393 & 26\,353\,987\,072\,352\,316\,589\,910\,061\,034\,695\,397\,528 \\
394 & 18\,937\,029\,242\,544\,309\,375\,296\,442\,075\,163\,750\,104 & 395 & 13\,550\,843\,001\,472\,277\,525\,489\,491\,585\,530\,503\,428 \\
396 & 9\,655\,613\,005\,063\,820\,521\,322\,415\,584\,081\,875\,960 & 397 & 6\,850\,490\,260\,449\,280\,958\,170\,638\,559\,933\,515\,284 \\
398 & 4\,839\,048\,019\,488\,713\,458\,412\,600\,412\,954\,712\,164 & 399 & 3\,402\,999\,430\,016\,417\,439\,817\,201\,586\,971\,757\,384 \\
400 & 2\,382\,284\,418\,298\,168\,314\,634\,456\,987\,459\,930\,352 & 401 & 1\,660\,046\,078\,392\,460\,933\,613\,240\,834\,482\,651\,568 \\
402 & 1\,151\,344\,581\,927\,882\,808\,797\,102\,355\,407\,332\,912 & 403 & 794\,715\,670\,305\,954\,504\,864\,946\,501\,064\,160\,640 \\
404 & 545\,884\,631\,207\,479\,942\,860\,175\,461\,032\,168\,556 & 405 & 373\,106\,334\,844\,504\,365\,368\,116\,167\,804\,222\,228 \\
406 & 253\,726\,412\,393\,626\,848\,680\,040\,646\,137\,349\,228 & 407 & 171\,655\,297\,732\,872\,646\,261\,742\,937\,582\,833\,396 \\
408 & 115\,521\,512\,786\,128\,979\,600\,060\,872\,003\,317\,832 & 409 & 77\,327\,984\,120\,359\,739\,571\,753\,750\,912\,122\,316 \\
410 & 51\,479\,110\,276\,598\,836\,644\,524\,485\,001\,859\,112 & 411 & 34\,079\,756\,802\,588\,989\,819\,589\,099\,927\,987\,368 \\
412 & 22\,432\,712\,043\,203\,062\,462\,703\,322\,431\,490\,312 & 413 & 14\,680\,258\,055\,294\,669\,767\,126\,719\,182\,944\,516 \\
414 & 9\,549\,858\,291\,777\,834\,661\,682\,248\,841\,982\,552 & 415 & 6\,174\,674\,115\,427\,809\,303\,661\,438\,867\,247\,800 \\
416 & 3\,967\,576\,375\,052\,291\,150\,580\,008\,098\,721\,760 & 417 & 2\,533\,194\,533\,591\,826\,329\,001\,108\,144\,688\,200 \\
418 & 1\,606\,863\,883\,901\,963\,561\,095\,551\,245\,417\,900 & 419 & 1\,012\,487\,237\,986\,623\,872\,263\,050\,548\,271\,992 \\
420 & 633\,621\,235\,625\,459\,380\,416\,644\,327\,479\,904 & 421 & 393\,755\,249\,753\,686\,641\,657\,064\,894\,333\,220 \\
422 & 242\,942\,243\,936\,281\,113\,978\,060\,555\,699\,788 & 423 & 148\,792\,133\,516\,646\,420\,031\,725\,207\,893\,916 \\
424 & 90\,442\,752\,608\,301\,371\,547\,503\,071\,738\,464 & 425 & 54\,550\,313\,032\,152\,557\,539\,650\,186\,015\,380 \\
426 & 32\,640\,676\,732\,635\,476\,688\,932\,139\,858\,984 & 427 & 19\,371\,530\,644\,387\,414\,871\,121\,251\,349\,272 \\
428 & 11\,400\,173\,157\,598\,023\,659\,553\,934\,468\,676 & 429 & 6\,651\,148\,321\,205\,234\,682\,412\,199\,456\,892 \\
430 & 3\,845\,999\,347\,026\,672\,279\,034\,808\,092\,168 & 431 & 2\,203\,602\,642\,716\,581\,598\,200\,684\,541\,140 \\
432 & 1\,250\,682\,266\,337\,400\,660\,651\,026\,701\,920 & 433 & 702\,946\,105\,570\,842\,581\,247\,047\,234\,656 \\
434 & 391\,131\,868\,709\,471\,415\,486\,746\,443\,220 & 435 & 215\,381\,258\,229\,571\,911\,203\,330\,463\,104 \\
436 & 117\,334\,457\,854\,350\,880\,552\,570\,499\,796 & 437 & 63\,214\,544\,308\,765\,740\,757\,013\,740\,640 \\
438 & 33\,667\,725\,382\,054\,916\,580\,848\,966\,140 & 439 & 17\,718\,925\,198\,924\,799\,456\,729\,161\,280 \\
440 & 9\,210\,823\,285\,751\,005\,041\,382\,658\,180 & 441 & 4\,727\,111\,591\,987\,042\,086\,069\,452\,080 \\
442 & 2\,393\,953\,032\,956\,992\,994\,044\,758\,052 & 443 & 1\,195\,720\,971\,471\,252\,116\,202\,081\,996 \\
444 & 588\,701\,814\,256\,349\,086\,918\,739\,548 & 445 & 285\,530\,443\,912\,544\,802\,346\,344\,960 \\
446 & 136\,339\,895\,191\,833\,652\,705\,884\,076 & 447 & 64\,048\,493\,300\,097\,387\,021\,823\,076 \\
448 & 29\,579\,456\,410\,281\,574\,190\,087\,936 & 449 & 13\,419\,066\,535\,414\,343\,634\,974\,564 \\
450 & 5\,974\,944\,322\,851\,428\,578\,195\,812 & 451 & 2\,608\,696\,387\,760\,369\,613\,841\,664 \\
452 & 1\,115\,723\,792\,957\,181\,050\,130\,184 & 453 & 466\,940\,425\,005\,976\,324\,684\,700 \\
454 & 190\,995\,992\,501\,886\,351\,047\,636 & 455 & 76\,257\,818\,494\,129\,371\,247\,480 \\
456 & 29\,677\,543\,538\,227\,144\,035\,616 & 457 & 11\,240\,367\,975\,046\,023\,797\,228 \\
458 & 4\,136\,169\,824\,094\,000\,182\,068 & 459 & 1\,475\,903\,056\,926\,443\,086\,472 \\
460 & 509\,615\,379\,437\,483\,532\,564 & 461 & 169\,874\,094\,300\,183\,864\,800 \\
462 & 54\,520\,168\,468\,360\,692\,184 & 463 & 16\,796\,643\,150\,369\,033\,580 \\
464 & 4\,950\,195\,305\,187\,515\,720 & 465 & 1\,390\,008\,869\,759\,617\,204 \\
466 & 370\,137\,757\,851\,111\,640 & 467 & 92\,941\,846\,278\,198\,748 \\
468 & 21\,855\,534\,292\,949\,252 & 469 & 4\,771\,242\,882\,009\,492 \\
470 & 956\,051\,891\,503\,764 & 471 & 173\,130\,881\,340\,948 \\
472 & 27\,709\,776\,532\,512 & 473 & 3\,788\,060\,106\,120 \\
474 & 417\,742\,177\,012 & 475 & 33\,301\,524\,520 \\
476 & 1\,455\,971\,868 & & \\
\bottomrule
\end{longtable}
\end{scriptsize}
```
