```markdown
# Causal-Poset Research Portfolio (v2.0 Preprint Release)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24844085-blue.svg)](https://doi.org/10.5281/zenodo.24844085)
[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![License: CC BY 4.0](https://img.shields.io/badge/Docs%20License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Standard: ANSI C99](https://img.shields.io/badge/Standard-ANSI%20C99-00599C.svg)](https://en.wikipedia.org/wiki/C99)

### Standalone Mathematical-Physics Preprints & Zero-Dependency ANSI C99 Verification Suite

---

## 1. Scope & Verification Boundaries

This repository hosts the **v2.0 Preprint Release** of the **Causal-Poset Research Portfolio**—a modular collection of nine standalone mathematical-physics preprints, portfolio navigation documents, and three zero-dependency ANSI C99 computational verification harnesses.

* **Physical Scope:** Restricted strictly to theoretical physics, relativistic astrophysics, quantum information, non-commutative geometry, and scientific computing.
* **Core Mechanical Premise:** Models discrete Lorentzian spacetime structure as a locally finite causal poset $(\mathcal{P}, \prec)$ generated via Poisson sprinkling at invariant 4D density $\rho_0 = \ell_0^{-4}$ ($\ell_0 = \sqrt{8\pi G\hbar / c^3} = 8.102701 \times 10^{-35}\text{ m} > 0$), regulated by intensive relational access-work scaling ($\mathcal{A}(e; \Omega)$) and dynamic link capacity tearing ($\Omega_{\text{fiber}} \to 1^-$) into a non-propagating archival partition ($\mathcal{D}_{\text{frozen}}$).
* **Open Obligations:** Finite-volume C99 benchmarks certify algorithmic and numerical consistency under declared parameters only. The strict mathematical continuum limit ($\ell_0 \to 0$) and open experimental, laboratory, or observational tests ($\mathcal{O}_4$) remain explicitly open.
* **Falsification Pledge:** Every standalone preprint includes explicit executable/numerical and empirical/observational falsification criteria.

---

## 2. Repository Layout & Manifest

```text
.
├── README.md                                                     # This navigation document
├── LICENSE                                                       # Dual licensing terms (MIT + CC-BY 4.0)
├── Institutional_Cover_Letter_and_Submission_Manifest_v2_preprint.pdf
├── Executive_Portfolio_Dossier_Index_v2_preprint.pdf             # Master navigation matrix & scorecard
│
├── disclosures/                                                  # Nine Audited Standalone Preprints (v2.0)
│   ├── Directed_Disclosure_L1_K41_v2_preprint.pdf                # Topological QEC, 2D RBIM Nishimori & 300 K Gap
│   ├── Directed_Disclosure_L1_K28_v2_preprint.pdf                # Strong CP, 4D Q_top & 2-Form Gauge Protection
│   ├── Directed_Disclosure_L1_K26_K36_v2_preprint.pdf            # l_0-Locked Kerr-Newman 1/4 Area Law & Evaporation
│   ├── Directed_Disclosure_L1_K33_v2_preprint.pdf                # Single-Gen Spectral Triple, G_SM & Relative N_g = 3
│   ├── Directed_Disclosure_L1_K40_v2_preprint.pdf                # Isotropic Deceleration Sphalerons & Leptogenesis
│   ├── Directed_Disclosure_L1_K42_v2_preprint.pdf                # Discrete Holographic RG & Finite-Bond Petz/HKLL
│   ├── Directed_Disclosure_L1_K12_v2_preprint.pdf                # Linear QNM SVD Projector & BMS Memory Stacking
│   ├── Directed_Disclosure_L1_K16_v2_preprint.pdf                # SI Commutator [Lambda_eff, V_4] = i*l_0^2 & Dark Energy
│   └── Directed_Disclosure_L1_K13_v2_preprint.pdf                # 1D Flux Collimation, RG Scale Bridge & Mass Gap Floor
│
├── code/                                                         # Zero-Dependency ANSI C99 Verification Harnesses
│   ├── rbim_nishimori.c                                          # Module 2: 2D RBIM Monte Carlo Decoder
│   ├── ringdown_projector.c                                      # Module 3: Noise-Weighted SVD Overtone Projector
│   └── poisson_sprinkling.c                                      # Module 4: 4D Diamond Poisson Sampler & Spectral Flow
│
└── data/                                                         # Empirical Benchmark Certificates (PDF Readouts)
    ├── rbim_results.pdf                                          # Nishimori thresholds (10.91%, 7.80%, 4.23%)
    ├── ringdown_results.pdf                                      # Linear overtone leakage (< 1e-13, R = 0.0258)
    └── poisson_results.pdf                                       # UV spectral reduction (d_S(2) = 2.0000, <z> = 29.06)

```

---

## 3. Quick-Start: Zero-Dependency Verification Protocol

Any referee or independent evaluator can compile and execute all three C99 numerical harnesses in under two minutes using a standard C compiler (`gcc` or `clang`) and the math library (`-lm`), with no external libraries, Python environments, or GPUs required.

```bash
# Clone the repository
git clone [https://github.com/TimBoh2/causal-poset-portfolio.git](https://github.com/TimBoh2/causal-poset-portfolio.git)
cd causal-poset-portfolio/code

# 1. Verify Module 2: Topological QEC & 2D RBIM Nishimori Percolation Thresholds
gcc -std=c99 -Wall -Wextra -O3 rbim_nishimori.c -lm -o rbim_sim
./rbim_sim

# 2. Verify Module 3: Linear Kerr QNM Overtone SVD Projection & Variance Collapse
gcc -std=c99 -Wall -Wextra -O3 ringdown_projector.c -lm -o ringdown_sim
./ringdown_sim

# 3. Verify Module 4: 4D Poisson Sprinkling & UV Spectral Dimension Flow (d_S -> 2)
gcc -std=c99 -Wall -Wextra -O3 poisson_sprinkling.c -lm -o poisson_sim
./poisson_sim

```

### Empirical Verification Scorecard

* **Module 2 (`rbim_results.pdf` — Target L1.K41):** Extracts code-capacity 2D RBIM Nishimori thresholds ($400{,}000$ sweeps/point across $L \in \{8, 12, 16\}$):
* 4-valent square lattice: $p_{\text{th}} = 10.91\% \pm 0.30\%$
* 3-valent honeycomb lattice: $p_{\text{th}} \approx 7.80\%$
* Diluted heavy-hex lattice: $p_{\text{th}} \approx 4.23\%$
* *Status:* **Verified (PASS)**


* **Module 3 (`ringdown_results.pdf` — Target L1.K12):** Verifies noise-weighted SVD projection over linear Kerr QNM overtones ($n \le 3$):
* Projected overtone leakage: $|\langle \mathcal{P}_{\text{ortho}} h_{\text{ring}} \mid h_{\text{mem}} \rangle| = 6.78 \times 10^{-14} \ll 10^{-12}$
* Relative memory amplitude error: $0.68\%$
* Post-subtraction variance collapse ratio: $R = 0.0258 \ll 0.70$
* *Status:* **Verified (PASS)**


* **Module 4 (`poisson_results.pdf` — Targets L1.K34, L1.K16):** Verifies 4D causal-diamond Poisson sprinkling and spectral flow:
* UV spectral dimension at minimal link scale: $d_S(2) = 2.0000$
* Bounded mean Hasse link degree: $\langle z \rangle = 29.06$
* *Status:* **Verified (PASS)**



---

## 4. Standalone Preprint Routing Matrix (v2.0)

| Target ID | Audited Physical & Mathematical Focus | Primary Evaluator Audience | Preprint Filename |
| --- | --- | --- | --- |
| **Target L1.K41** | 2D RBIM Nishimori mapping ($\sinh(2\beta J) = (1-p)/p$; $10.91\%$, $7.80\%$, $4.23\%$); heralded erasure into $\mathcal{D}_{\text{frozen}}$; $300\text{ K}$ gap hardened to $\ge 260\text{ meV}$ ($10\,k_B T$) / $181\text{ meV}$ ($7\,k_B T$) under active syndrome cycles | Quantum Information, QEC Hardware, Condensed Matter | `Directed_Disclosure_L1_K41_v2_preprint.pdf` |
| **Target L1.K28** | Orthogonal 4D plaquette $Q_{\text{top}}(\sigma_4)$; discrete 2-form/3-form gauge invariance ($B_{(2)}$) + wormhole neck tearing; $\chi_{\text{top}}^{1/4} = 76.0724\text{ MeV}$; external $f_a \sim g_a$; n2EDM ($10^{-27}$) / SNS ($3\times 10^{-28}\ e\cdot\text{cm}$) gates | High-Energy Theory, Axion Haloscopes, nEDM | `Directed_Disclosure_L1_K28_v2_preprint.pdf` |
| **Targets L1.K26 & L1.K36** | $\ell_0$-locked $\Delta A_0 = 4\ell_0^2 = 2.626151 \times 10^{-68}\text{ m}^2$ ($\ell_0^2 = 8\pi\ell_P^2$); Kerr–Newman $1/4$ area law with $-1/2$ log correction; Hasse recoil & unitary evaporation ($S_{\text{vN}} \to 0$) | Black Hole Thermodynamics, LVK, CQG | `Directed_Disclosure_L1_K26_K36_v2_preprint.pdf` |
| **Target L1.K33** | Single-gen fiber $\mathcal{H}_{F,1}$ ($\dim = 32$); unimodular $G_{\text{SM}}$ ($\sum Y^3 = 0$); relative capacity-truncated Hasse homology ($N_g = 3$); power-law Yukawa hierarchy $(4-i)^{-\gamma/(2\alpha)}$; calibrated $\mathcal{O}_{ij}^{(f)}$ | Flavor Physics, Non-Commutative Geometry, Phenomenology | `Directed_Disclosure_L1_K33_v2_preprint.pdf` |
| **Target L1.K40** | Isotropic kinematic expansion deceleration (shear-free FRW); Lie-algebra $N_{\text{CS}}$; $\Delta B = \Delta L = 3\Delta N_{\text{CS}}$; $c_{\text{sph}} = 28/79 = 0.354430$, $s/n_\gamma = 7.04$, $\eta_B = 6.12 \times 10^{-10}$; calibrated $M_{N1}$ | Early-Universe Cosmology, BBN / CMB | `Directed_Disclosure_L1_K40_v2_preprint.pdf` |
| **Target L1.K42** | Radial decimation ($\sqsubset_{\text{RG}}$) Hamilton–Jacobi flow to $G_{\mu\nu}^{\text{BD}}$; approximate finite-bond MERA Petz/HKLL ($\le \varepsilon_{\text{MERA}}$, exact $= 0$ only in idealized $D_{\text{bond}} \to \infty$ limit); OPE crossing + $\Delta_{\text{gap}} \gg 1$ | AdS/CFT, Celestial Holography, HQEC | `Directed_Disclosure_L1_K42_v2_preprint.pdf` |
| **Target L1.K12** | Noise-weighted SVD $\mathcal{P}_{\text{ortho}}$ over linear Kerr QNM overtones ($n \le 3$) with memory-SNR attenuation trade-off; calibrated $\{w_j, R_j\}$; $\ln\mathcal{B} \ge 8.0$ ($4.0000\sigma$; $5.0\sigma$ at $\ln\mathcal{B} = 12.50$) for $\rho_{\text{mem}}^{\text{net}} | \Delta R | \ge 4.0000$ |
| **Target L1.K16** | Bare vacuum tearing into $\mathcal{D}_{\text{frozen}}$; SI canonical commutator $[\hat{\Lambda}_{\text{eff}}, \hat{V}_4] = i\ell_0^2$; stochastic fluctuations around zero ($\delta\Lambda_{\text{eff}} = 1.000000 \times 10^{-122}\,\ell_0^{-2} = 1.523142 \times 10^{-54}\text{ m}^{-2}$ at $N = 10^{244}$) | Dark Energy, Quantum Vacuum, DESI / Euclid / Rubin | `Directed_Disclosure_L1_K16_v2_preprint.pdf` |
| **Target L1.K13** | SI/natural $\hbar c$ lock ($\sigma_{\text{SI}} = 1.571916 \times 10^5\text{ N}$); RG transmutation over $1.483 \times 10^{38}$ Planck–QCD ratio; bare lower bound $\Delta m_{\text{lower}} = 0.8800\text{ GeV}$ (below dressed $0^{++}$ lattice $\sim 1.71\text{ GeV}$); calibrated $\kappa_{\text{gauge}}$ | Lattice QCD, Non-Perturbative QFT | `Directed_Disclosure_L1_K13_v2_preprint.pdf` |

---

## 5. Licensing

All preprints and documentation in this repository are released under **CC-BY 4.0**, and all ANSI C99 verification source code is released under the **MIT License**.

```

```
