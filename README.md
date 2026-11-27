# Watson's summation and cyclotomic congruences for truncated Appell sums

**Sumit Kumar Jha**, Greater Noida, Uttar Pradesh, India (sumitkumarjha75@gmail.com)

This repository proves Ni's conjecture (arXiv:2607.04583, Conjecture 3.1), and a one-parameter extension of it, on a truncated double q-hypergeometric sum modulo Φ_n(q)². It contains the manuscript, an audit of the earlier version, and exact verification scripts.

## Results

Let n be odd, m = (n−1)/2 and Q = q². The sum studied is

S_m(q,c) = Σ_{i,j=0}^{m} (q;Q)_{i+j} (q;Q)_i (c,−c;Q)_j Q^{i+j} / ((Q;Q)_i² (Q;Q)_j (c²;Q)_j (−Q;Q)_j).

* **Theorem 1.1.** If n ≡ 3 (mod 4), then S_m(q,c) ≡ 0 (mod Φ_n(q)²). The case c = q is Ni's conjecture.
* **Theorem 1.2.** If n ≡ 1 (mod 4), then S_m ≡ E_m(1 + (1 − q^{−n}) L_m) (mod Φ_n(q)²), with E_m and L_m explicit.
* **Corollaries.** For primes p ≡ 3 (mod 4), letting q → 1 gives three supercongruences modulo p²: one unweighted and two weighted versions of the double hypergeometric sum.

**Method:** an auxiliary parameter a is added to the sum. At a = q^{−n} the sum is evaluated exactly with the terminating q-Chu–Vandermonde and q-Watson summations. This is then compared with the sum near a = 1 at roots of unity.

## Layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | Rewritten manuscript (8 pages) |
| `AUDIT.md` | Audit: confirmations, presentation fixes, observations |
| `original/` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |

## Running the checks

```bash
python3 verification/run_all.py
```

This runs 254 checks in about 2 minutes and needs no third-party packages.

| Script | What it checks |
|---|---|
| `check_A_summations.py` | the q-Chu–Vandermonde and q-Watson summations, (2.3), and Lemma 3.1 with its intermediate steps (exact, odd n ≤ 23) |
| `check_B_roots_of_unity.py` | Lemma 3.2 and the derivative formulas (4.1)–(4.3), exactly in Q(ζ), using dual numbers a = 1 + ε |
| `check_C_theorems.py` | Theorems 1.1 and 1.2 modulo Φ_n²: exact over Q(c) for n ≤ 13, and modulo a large prime for odd n ≤ 61. Also the specializations c = q, c = 0 and c = q^s, consistency with Ni's mod-Φ_n value, and negative controls |
| `check_D_corollaries.py` | Corollaries 1.3, 5.1 and 5.2 for p ≡ 3 (mod 4) with p < 90 and all s; the q → 1 derivative calculus; the case p = 3 |

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
