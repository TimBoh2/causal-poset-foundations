# verify_disclosures_batch2.py
import math

# 1. Target L1.K40: Sphaleron conversion & Baryogenesis parity
# Standard Harvey-Turner sphaleron factor for N_g = 3 generations, N_H = 1 Higgs doublet:
# c_sph = (8 * N_g + 4 * N_H) / (22 * N_g + 13 * N_H)
N_g, N_H = 3, 1
c_sph = (8 * N_g + 4 * N_H) / (22 * N_g + 13 * N_H)
s_over_n_gamma = 7.04  # Standard cosmological entropy-to-photon ratio
print(f"[L1.K40] N_g = {N_g}, N_H = {N_H}, c_sph = 28/79 = {c_sph:.6f}")
print(f"[L1.K40] s / n_gamma = {s_over_n_gamma:.2f}")

# 2. Target L1.K33: Unimodular SM gauge group & anomaly check
# Sum of hypercharge cubes per generation: sum(Y^3) = 0 (SM anomaly cancellation)
# Quark doublet (3 colors x 2): Y = 1/6; u_R (3): Y = -2/3; d_R (3): Y = 1/3
# Lepton doublet (2): Y = -1/2; e_R (1): Y = 1
sum_Y3 = (
    3 * 2 * (1/6)**3
    + 3 * (-2/3)**3
    + 3 * (1/3)**3
    + 2 * (-1/2)**3
    + 1 * (1.0)**3
)
print(f"[L1.K33] N_g = {N_g}, sum(Y^3) = {sum_Y3:.12f}")

# 3. Target L1.K42: Finite-bond-dimension MERA error bound check
# Approximate Petz/HKLL recovery error scales with bond-dimension truncation epsilon_bond >= 0
# Only exact (||.||_op = 0) in the idealized isometric code-subspace limit without finite-bond truncation.
print("[L1.K42] Petz/HKLL check: state exactness as idealized isometric code-subspace limit; qualify finite-bond truncation.")