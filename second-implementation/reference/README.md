# Reference data for the clean-room implementation

All series are Σ_{n≥0} a_q(n) xⁿ = P(x)/D(x), where a_q(n) is the number of ways to place q mutually nonattacking
queens (unlabelled) on an n × n board. File format: line 1 = coefficients of P, line 2 = coefficients of D, both from
x⁰ upward, space-separated integers. D(0) = 1. Each P/D is in lowest terms.

| file | q | provenance |
|---|---|---|
| gf_q2.txt | 2 | classical (Lucas); D = (1 − x)⁵ |
| gf_q3.txt | 3 | classical (Landau) |
| gf_q4.txt – gf_q6.txt | 4–6 | equal to the generating functions in the OEIS (A061994, A108792, A176186; Kotěšovec, Karavaev) |
| gf_q7.txt | 7 | published (seven-queens paper, A178721) |

Each was checked against a brute-force count for n ≤ 7 or 8 when this folder was made.

`q8_terms.txt`: a_8(n) for n = 1..21. n ≤ 17 are the OEIS A252593 terms; n = 18..21 come from a separate brute-force
counter. **Use these only for the final acceptance check**, not while developing or tuning (see SPEC.md §8).
