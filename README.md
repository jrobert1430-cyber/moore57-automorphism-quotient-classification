# Uniqueness of $\operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ at Record Order 375, Complete 1,582-Matrix Quotient Classification, and Automorphism Obstructions for the 57-Regular Moore Graph

[![GitHub Pages](https://img.shields.io/badge/GitHub%20Pages-Live%20Summary-38bdf8?style=flat-square&logo=github)](https://jrobert1430-cyber.github.io/moore57-automorphism-quotient-classification/)
[![Verification](https://img.shields.io/badge/verify.py-100%25%20Exact%20Arithmetic-4ade80?style=flat-square)](#assumptions-verification--how-to-challenge--reproduce)
[![License](https://img.shields.io/badge/License-Apache--2.0%20%2F%20CC--BY--4.0-a78bfa?style=flat-square)](LICENSE)

**Author:** Josh Roberts  
**License:** Dual Apache-2.0 (verification code & dataset) / CC-BY-4.0 (manuscript & docs)  
**Manuscript:** [`paper/main.tex`](paper/main.tex) / [`paper/main.pdf`](paper/main.pdf) (`math.CO`) · **Live Summary:** [GitHub Pages](https://jrobert1430-cyber.github.io/moore57-automorphism-quotient-classification/)

> [!IMPORTANT]
> **Plain-English Bottom Line:** Does the missing $57$-regular Moore graph $\Gamma = \mathrm{srg}(3250, 57, 0, 1)$ admit a maximum-order symmetry group of order $375$? Building on Mačaj–Širáň (2010, $|\operatorname{Aut}(\Gamma)| \le 375$) and Ishida (2026, `arXiv:2606.29183`, $|\operatorname{Aut}(\Gamma)|$ odd), we prove in **100% exact arithmetic** (zero floating-point operations) that **6 of the 7** groups of order $375$ are impossible, leaving $\operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ as the **unique** possible group of order $375$, and classify all **1,582** canonical $10 \times 10$ quotient matrices $Q_G$ for its free-$P$ action. We also eliminate $C_{125}$, $C_{25} \times C_5$, and $11$ odd cyclic groups ($12$ composite odd orders $\le 325$), and prove that any $C_{55} \le \operatorname{Aut}(\Gamma)$ fixes the $C_{11}$-pentagon pointwise.

![Overview](figures/overview.svg)

## Summary

Building on Mačaj–Širáň (2010, $|\operatorname{Aut}(\Gamma)| \le 375$) and Ishida (2026, `arXiv:2606.29183`, $|\operatorname{Aut}(\Gamma)|$ odd), we prove in 100% exact arithmetic (Python `int`, `Fraction`, SymPy exact cyclotomic rings, and Z3):

1. **Universal Spectral & Semiregular Bounds (Theorem 1):** $a_1(g) \le 500$ for every $g \in \operatorname{Aut}(\Gamma)$ of order $\ge 3$ ($\chi_1(h) \in [-1, 44]$ for order $5$), and every free odd abelian subgroup has order $n \le 81$ ($n \in \{1, 5, 13, 25\}$ after $C_{65}$ elimination).
2. **Unconditional Elimination of $C_{125}$ and $C_{25} \times C_5$ (Theorem 2):** Both free and non-free actions eliminated ($\chi_1(g^{25}) \equiv 104 \pmod{125}$ impossible in $[-1, 44]$; $\operatorname{Syl}_5(\operatorname{Aut}(\mathrm{HoSi})) \cong \operatorname{Heis}(\mathbb{F}_5)$ has exponent $5$, $25 \nmid 55$, and $125 \nmid 3200$).
3. **Uniqueness at Order 375 (Theorem 3):** All $5$ direct products $P \times C_3$ ($|C_G(c)| \mid 15$ via the fixed Petersen subgraph $F_c$) and $G_6 = (C_5^2 \rtimes C_3) \times C_5$ (all $5$ subcases eliminated; Burnside profile $(15, 0, 16)$ yields $0$ solutions in both Z3 `UNSAT` and independent exhaustive search) are eliminated; if $|\operatorname{Aut}(\Gamma)| = 375$, then $\operatorname{Aut}(\Gamma) \cong \operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ uniquely.
4. **Complete 1,582-Matrix Quotient Catalog (Theorem 4):** Exact Weil representation decomposition over $\mathbb{Q}(\zeta_5)$ ($\operatorname{Tr}(c) \in \{-1, -\omega, -\omega^2\}$, unique character tuple with $\operatorname{Tr}(Q_G) = 60$) + Rank-2 Schur complement over $350$ canonical vectors yields $3,513$ raw solutions collapsing to all **1,582** canonical $10 \times 10$ quotient matrices $Q_G$ ([`qg_375_unique.json`](qg_375_unique.json); $q_{01} \in \{1, 4, 7\}: 479, 751, 352$), exact-checked against $Q_G^2 + Q_G - 56 I_{10} = \mathbf{1}\mathbf{s}^T$.
5. **11 Odd Cyclic Groups & $C_{55}$ Fixed-Pentagon Rigidity (Theorem 5):** Eliminates $C_{33}, C_{39}, C_{57}, C_{65}, C_{77}, C_{91}, C_{95}, C_{133}, C_{143}, C_{209}, C_{247}$ (ruling out all groups of $12$ composite odd orders up to $325$: $33, 65, 77, 91, 95, 133, 143, 165, 195, 209, 247, 325$) and proves via $\mathbb{Q}$-Galois invariance that $C_{55} = C_5 \times C_{11}$ must fix the $C_{11}$-pentagon pointwise with $(a_1(x), a_1(y), a_1(xy)) = (385, 55, 55)$.

## Repository Structure

| Path | Description |
| :--- | :--- |
| [`verify.py`](verify.py) | Standalone 6-check exact-arithmetic verification suite (`int`, `Fraction`, SymPy $\mathbb{Q}(\zeta_5)$, Z3) |
| [`qg_375_unique.json`](qg_375_unique.json) | Complete catalog of all $1,582$ canonical $10 \times 10$ quotient matrices $Q_G$ for free-$P$ $\operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ |
| [`verify/verification_receipt.json`](verify/verification_receipt.json) | Machine-readable verification receipt (`status: PASS`) |
| [`paper/main.tex`](paper/main.tex) | Full LaTeX manuscript (`math.CO`) with Theorems 1–5 and proofs |
| [`paper/main.pdf`](paper/main.pdf) | Compiled PDF manuscript |
| [`paper/references.bib`](paper/references.bib) | BibTeX references (Hoffman–Singleton 1960, Aschbacher 1971, Higman 1988, Mačaj–Širáň 2010, Ishida 2026) |
| [`figures/overview.svg`](figures/overview.svg) | Dark-mode visual overview of the classification and obstructions |
| [`docs/index.html`](docs/index.html) | GitHub Pages interactive summary site |
| [`CITATION.cff`](CITATION.cff) | Citation metadata |

## Assumptions, Verification & How to Challenge / Reproduce

### Reproducible Verification

```bash
python3 verify.py
```

Or with isolated dependencies via `uv`:

```bash
uv run --with sympy --with z3-solver python3 verify.py
```

Requires Python 3, SymPy, and `z3-solver` (runtime ~4 s, exit code 0, zero floating-point arithmetic). You can also inspect the pre-recorded receipt in [`verify/verification_receipt.json`](verify/verification_receipt.json) or audit the $1,582$ quotient matrices directly in [`qg_375_unique.json`](qg_375_unique.json).

### Explicit Boundaries & Assumptions

- **Inherited prerequisites:** Order bound $|\operatorname{Aut}(\Gamma)| \le 375$ from Mačaj–Širáň (2010) and odd-order property ($2 \nmid |\operatorname{Aut}(\Gamma)|$, plus prime Brauer-quotient trace-rank identities for $p \in \{7, 11, 13, 19\}$) from Ishida (2026, `arXiv:2606.29183`).
- **What this work does NOT claim:** It does **not** prove $|\operatorname{Aut}(\Gamma)| < 375$ and does **not** settle the existence of $\Gamma = \mathrm{srg}(3250, 57, 0, 1)$.
- **Remaining open branches at order 375:** Lowering $|\operatorname{Aut}(\Gamma)| < 375$ requires (a) deciding liftability of the $1,582$ canonical $Q_G$ matrices in [`qg_375_unique.json`](qg_375_unique.json) to $8 \times 8$ Hermitian Eisenstein matrices $Q_\omega$ (an exact solver task), and (b) closing the two remaining non-free-$P$ branches `(50, 0)` and `(50, 50)`.
- **How to falsify / challenge:** Any claim here is refuted if (i) `verify.py` fails or relies on a hidden floating-point or incomplete-case step, (ii) a valid $(q_{01}, \mathbf{x}, \mathbf{y})$ canonical vector outside the $350$ enumerated Schur-complement candidates satisfies $Q_G^2 + Q_G - 56 I_{10} = \mathbf{1}\mathbf{s}^T$, or (iii) one of the inherited prerequisites (Mačaj–Širáň 2010 or Ishida 2026) is invalidated.

## AI-Assistance Disclosure

In preparing this research note, exact verification code, and quotient-matrix dataset, the author used custom locally trained reasoning models and an automated verification harness developed by the author, alongside general-purpose large language model assistants (Gemini and Claude), to assist with literature cross-checking, representation-theoretic calculations, and exact verification scripting. Every algebraic proof, Z3 UNSAT audit, Weil-representation trace, and quotient matrix in `qg_375_unique.json` is deterministically verified by `verify.py`; no LLM or external service is required to verify any result.
