# Uniqueness of $\operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ at Record Order 375, Complete 1,582-Matrix Quotient Classification, and Automorphism Obstructions for the 57-Regular Moore Graph

**Author:** Josh Roberts  
**License:** Dual Apache-2.0 (verification code & dataset) / CC-BY-4.0 (manuscript & docs)  
**Manuscript:** [`paper/main.tex`](paper/main.tex) / [`paper/main.pdf`](paper/main.pdf) (`math.CO`)

## Summary

Building on Mačaj–Širáň (2010, $|\operatorname{Aut}(\Gamma)| \le 375$) and Ishida (2026, `arXiv:2606.29183`, $|\operatorname{Aut}(\Gamma)|$ odd), we prove in 100% exact arithmetic (Python `int`, `Fraction`, SymPy exact cyclotomic rings, and Z3):

1. **Universal Spectral & Semiregular Bounds (Theorem 1):** $a_1(g) \le 500$ for every $g \in \operatorname{Aut}(\Gamma)$ of order $\ge 3$ ($\chi_1(h) \in [-1, 44]$ for order 5), and every free odd abelian subgroup has order $n \le 81$ ($n \in \{1, 5, 13, 25\}$).
2. **Unconditional Elimination of $C_{125}$ and $C_{25} \times C_5$ (Theorem 2):** Both free and non-free actions eliminated.
3. **Uniqueness at Order 375 (Theorem 3):** All 5 direct products $P \times C_3$ and $G_6 = (C_5^2 \rtimes C_3) \times C_5$ are eliminated; if $|\operatorname{Aut}(\Gamma)| = 375$, then $\operatorname{Aut}(\Gamma) \cong \operatorname{Heis}(\mathbb{F}_5) \rtimes C_3$ uniquely.
4. **Complete 1,582-Matrix Quotient Catalog (Theorem 4):** Exact Weil representation decomposition + Rank-2 Schur complement yields all **1,582** canonical $10 \times 10$ quotient matrices $Q_G$ (`qg_375_unique.json`; $q_{01} \in \{1, 4, 7\}: 479, 751, 352$).
5. **11 Odd Cyclic Groups & $C_{55}$ Fixed-Pentagon Rigidity (Theorem 5):** Eliminates $C_{33}, C_{39}, C_{57}, C_{65}, C_{77}, C_{91}, C_{95}, C_{133}, C_{143}, C_{209}, C_{247}$ (ruling out all groups of 12 composite odd orders up to 325) and proves $C_{55}$ must fix the $C_{11}$-pentagon pointwise.

## Reproducible Verification

```bash
python3 verify.py
```

Requires Python 3, SymPy, and `z3-solver` (runtime ~4 s, exit code 0, zero floating-point arithmetic).

## AI-Assistance Disclosure

In preparing this research note, exact verification code, and quotient-matrix dataset, the author used custom locally trained reasoning models and an automated verification harness developed by the author, alongside general-purpose large language model assistants (Gemini and Claude), to assist with literature cross-checking, representation-theoretic calculations, and exact verification scripting. Every algebraic proof, Z3 UNSAT audit, Weil-representation trace, and quotient matrix in `qg_375_unique.json` is deterministically verified by `verify.py`; no LLM or external service is required to verify any result.
