# The Universal Two-Prime Formula

**Closed-form determinant ratios and spectral structure of palindromic distance matrices on coprime residues.**

> Matos, A. P. (2026). *The Universal Two-Prime Formula and Spectral Structure of Palindromic Distance Matrices.* Preprint.
> DOI: [10.5281/zenodo.19210625](https://doi.org/10.5281/zenodo.19210625)

---

## Overview

For an odd integer *m* ≥ 3, the **palindromic distance ratio** R(m) = det(D₊)/det(D₋) measures the even-to-odd block determinant ratio of the symmetric distance matrix on coprime residues modulo *m*.

This repository contains the paper and all computational scripts proving:

**The Universal Two-Prime Formula.** For distinct odd primes *p*, *q* ≥ 3:

$$R(pq) = \frac{-3p(p-2)\,q^2 + 2p(3p-7)\,q + 3}{6}$$

Verified at all 29 two-prime products with φ(pq)/2 ≤ 60 (32 total), plus spectral analysis of the primorial tower up to *m* = 510,510 (46,080 × 46,080 eigendecomposition).

## Key Results

| Result | Status |
|--------|--------|
| Universal two-prime formula | **Verified** (32/32) |
| Universal recurrence R(ℓp) = ℓR(p) − g_ℓ(p) | **Proved** (47 cases) |
| Symmetry R(pq) = R(qp) | **Proved** |
| Denominator theorem | **Proved** |
| Boundary saturation: δ → δ_∞ ≈ 6.3651 × 10⁻⁵ | **Resolved** |
| Perron growth: C = 1/2 | **Verified** |
| Double Helix parity law | **Verified** (3 levels) |
| Irreconcilability coupling → √(2/3) | **Proved** |
| Chebyshev Cooling Law | **Verified** (8 levels) |

## Repository Structure

```
├── README.md
├── LICENSE
├── paper/
│   ├── TWO_PRIME_FORMULA.md      # Full paper (markdown)
│   ├── TWO_PRIME_FORMULA.tex     # LaTeX source
│   └── TWO_PRIME_FORMULA.pdf     # Compiled PDF
└── scripts/
    ├── reproduce_all.py          # Master verification (30 tests)
    ├── universal_formula_verify.py
    ├── recurrence_crack.py
    ├── denominator_hunt.py
    ├── theorem_A_collapse.py
    ├── theorem_A_precision.py
    ├── theorem_A_510510.py
    ├── double_helix_510510.py
    ├── prove_sqrt_2_3.py
    ├── prove_sqrt_2_3_analytic.py
    ├── chebyshev_bulletproof.py
    ├── chirality_composition.py
    └── ... (61 scripts total)
```

## Quick Start

```bash
# Clone
git clone https://github.com/fancyland-llc/two-prime-formula.git
cd two-prime-formula/scripts

# Run all verifications (m ≤ 30030, ~5 min)
python reproduce_all.py

# Include m = 510510 (~62 min, 36 GB RAM)
python reproduce_all.py --full
```

### Requirements

- Python 3.10+
- SymPy 1.12+
- NumPy 1.24+
- mpmath 1.3+

```bash
pip install sympy numpy mpmath
```

## Script Inventory

**Analytical Collapse** (Section 9.1):
`theorem_A_collapse.py`, `theorem_A_collapse_part2.py`, `definitive_degree_v2.py`, `pre_doi_verify.py`, `degree_collapse_probe.py`, `euler_product_probe.py`

**Arithmetic Structure**:
`multiplicativity_hunt.py`, `dirichlet_series_R.py`, `dirichlet_series_R_v2.py`, `v3_dissonance_scan.py`

**Spectral Verification**:
`recurrence_crack.py`, `universal_formula_verify.py`, `denominator_hunt.py`, `new_math_test.py`, `double_helix_510510.py`, `theorem_A_solve.py`, `theorem_A_precision.py`, `theorem_A_510510.py`, `spectral_fracture_30030.py`

**Irreconcilability and Group Theory** (Sections 9.5–9.7):
`group_axiom_test.py`, `what_does_the_data_say.py`, `irreconcilability_bulletproof.py`, `prove_sqrt_2_3.py`, `prove_sqrt_2_3_analytic.py`

**Chebyshev Cooling Law** (Section 9.8):
`displacement_variance.py`, `chirality_composition.py`, `chebyshev_bulletproof.py`, `kloosterman_test.py`, `cooling_rate_hunt.py`, `diagonal_artifact.py`

## Companion Paper

> Matos, A. P. (2026). *Primorial Thermodynamics: Gauss Sums, the IPB98 Scaling Law, and the Hierarchy Break at m = 30030.*
> DOI: [10.5281/zenodo.19188924](https://doi.org/10.5281/zenodo.19188924)
> GitHub: [fancyland-llc/primorial-thermodynamics](https://github.com/fancyland-llc/primorial-thermodynamics)

## Citation

```bibtex
@article{matos2026twoprime,
  title   = {The Universal Two-Prime Formula and Spectral Structure
             of Palindromic Distance Matrices},
  author  = {Matos, Antonio P.},
  year    = {2026},
  doi     = {10.5281/zenodo.19210625},
  note    = {Preprint}
}
```

## License

MIT License. See [LICENSE](LICENSE).

## Acknowledgments

This work was conducted using the Lattice OS axiomatic research protocol, in which the author proposed hypotheses and two large language models — Claude Opus 4 (Anthropic) and Gemini 3.1 Pro (Google DeepMind) — served as adversarial reviewers. All claims were resolved by computational execution, not by model assertion.

---

*Fancyland LLC — Lattice OS research infrastructure.*

*The rabbit has been caught.*
