# Audit of the original manuscript

**Original:** *Watson's summation and cyclotomic congruences for truncated Appell sums*, by Sumit Kumar Jha, 6 pages (`original/bailey_appell_watson_revised.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 8 pages).
**Checks:** `verification/`. There are 254 automated checks and all pass; run `python3 verification/run_all.py`, which takes about 2 minutes.

## Summary

**No mathematical error was found.** Every identity, lemma, theorem and corollary was recomputed independently in exact rational arithmetic, and all agree with the manuscript.

* **Theorems 1.1 and 1.2 are proved exactly, not just sampled, for 3 ≤ n ≤ 13 with c an indeterminate.** After clearing denominators in c, both sides are polynomials of degree at most 4m in c, with coefficients in Q[q]/(Φ_n²). They are compared at 4m+2 values of c.
* **Larger n:** the theorems are cross-checked modulo a large prime for every odd n ≤ 61.
* **What remains:** a few places where the argument was stated too briefly are expanded in the rewrite (Section B), and two small observations are listed in Section C.

## A. Independent confirmations

| Item | What was checked |
|---|---|
| (2.1), (2.2), (2.3) | Exact at 60 random rational parameter sets, for M ≤ 6 and 7 |
| Lemma 3.1, with (3.3)–(3.5) | Exact at random rational (q, c), all odd n ≤ 23 |
| Lemma 3.2, (3.6), (3.7), (3.9) | Exact in Q(ζ) = Q[x]/(Φ_n), with a = 1 + ε and ε² = 0; all odd n ≤ 21 |
| (4.1), (4.2), (4.3), and L_m as the log-derivative | Same setting as Lemma 3.2 |
| Theorem 1.1 (n ≡ 3 mod 4) | Exact over Q(c) modulo Φ_n² for n = 3, 7, 11; modulo a prime ℓ ≡ 1 (mod n) for n ≤ 61 |
| Theorem 1.2 (n ≡ 1 mod 4) | Exact over Q(c) for n = 5, 9, 13; modulo a prime for n ≤ 61 |
| (1.4) Ni's conjecture, (1.5), and c = q^s for s ≤ m+1 | Exact modulo Φ_n² for n ≤ 19 |
| Corollaries 1.3, 5.1, 5.2 | All primes p ≡ 3 (mod 4) with p < 90, all 1 ≤ s ≤ m+1 |
| q → 1 calculus | (5.2), the 12D² log T formula, D log [d] and D² log [d], and the values of Φ_p′(1) and Φ_p″(1). Also checked: G(1), 2DG(1) and 12D²G(1) equal the three sums exactly, for p ≤ 31 |

**Negative controls** (all behave as expected):

* For n ≡ 1 (mod 4), Ni's sum is not divisible by Φ_n².
* In Theorem 1.2, E_m alone is not enough; the L_m term is needed.
* Theorem 1.1 is sharp: Ni's sum is not divisible by Φ_n³ for n = 7, 11, 15. For n = 3 it happens to be.
* Corollary 1.3 fails for some s > m+1, for example s = 6 when p = 7.

**The conjecture itself:** checked against arXiv:2607.04583v2. Ni's Conjecture 3.1 has the same summand and range as (1.4), with the hypothesis n ≡ 3 (mod 4).

## B. Presentation issues fixed in the rewrite

| # | Location | Issue | Resolution |
|---|---|---|---|
| B1 | §1 | The q-Pochhammer symbol, Φ_n and the ring R_n were introduced in passing. | There is now a "Notation" subsection, and the meaning of a congruence in R_n is explained in words. |
| B2 | After (1.5) | "The indices in the denominator do not reach n" is not accurate: (q⁴;q⁴)_j has exponents up to 2n−2. | Replaced by the correct reason: all such exponents are even, and n is odd. |
| B3 | Theorem 1.2 | The claim that E_m and L_m lie in R_n was not justified for the factor (q^{4−2n};Q²)_r. | Added the one-line reason. |
| B4 | Proof of Theorem 1.2 | "Taylor expansion … in R_n" and "(4.3) identifies the second term modulo Φ_n²" were terse. | The rewrite says explicitly why ∂F/∂a(q^{−n}, q, c) and E_m L_m agree modulo Φ_n (they agree at every primitive root), and why multiplying by 1 − q^{−n} upgrades this to Φ_n². |
| B5 | Proof of Corollary 1.3 | "Cancel equal powers of 1 − q" left the limit A_{i,j}(s) as an exercise, and the p-integrality of H(q) was proved only later, in Corollary 5.1. | The five limits are written out. The integrality argument (Gauss's lemma for division by the monic Φ_p²) is now proved once, as (5.3), before all three corollaries. |
| B6 | Corollary 5.2 | The proof wrote only "the three values Φ_p(1), Φ_p′(1), Φ_p″(1) are divisible by p" and omitted the expansion of D²(Φ_p²H). | The four-term expansion of D²G is written out, and D²Φ_p(1) = Φ_p″(1) + Φ_p′(1) is noted. |
| B7 | Intro | There was no overview of the strategy. | Added §1.3, "Idea of the proof". |
| B8 | Declarations | Author address and contributions statement were incomplete; data availability said "Not applicable". | Full address and contributions statement added, and a link to the scripts. |

## C. Observations (not errors)

1. **Corollary 5.2 also holds for p = 3.** The paper excludes p = 3 because Φ₃″(1) = 2 is not divisible by 3. A direct computation (m = 1, s ∈ {1, 2}) shows that the second-moment sum is in fact divisible by 3⁴. The rewrite adds this as Remark 5.4, so Corollary 5.2 holds for every prime p ≡ 3 (mod 4).
2. **Consistency with Ni's result modulo Φ_n.** For n ≡ 1 (mod 4) and c = q, the scripts confirm that S_m(q,q) ≡ E_m(q,q) ≡ q^{3(n−1)/4}(q²;q⁴)_r²/(q⁴;q⁴)_r² (mod Φ_n) for n = 5, 9, 13, 17. This value matches Ni's Theorem 1.2 for n ≡ 1 (mod 4). The rewrite mentions this as Remark 1.3, stated as a check and not as a proved result.
3. **Citations.** The exact equation numbers for the q-Chu–Vandermonde and q-Watson summations in Gasper–Rahman were not given and were not checked here. The formulas themselves were verified (Section A).
