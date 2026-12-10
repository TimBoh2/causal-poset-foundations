import math

print("=== BATCH 1 DIRECTED DISCLOSURES VERIFICATION ===")

# 1. Target L1.K41: RBIM Nishimori Line & 300 K Boltzmann Suppression
kB_meV_K = 8.617333262e-2
T_K = 300.0
kBT_meV = kB_meV_K * T_K
print(f"\n[L1.K41] T = {T_K:.1f} K -> k_B T = {kBT_meV:.4f} meV")
for label, dE in [("1 kBT bare (26 meV)", 26.0), ("7 kBT min floor (181 meV)", 181.0), ("10 kBT nominal (260 meV)", 260.0)]:
    occ = math.exp(-dE / kBT_meV)
    print(f"  {label}: dE/kBT = {dE/kBT_meV:.4f}, exp(-dE/kBT) = {occ:.6e}")

for name, p in [("4-valent square", 0.1091), ("honeycomb", 0.0780), ("heavy-hex", 0.0423)]:
    beta = 0.5 * math.log((1.0 - p) / p)
    sinh_2b = math.sinh(2.0 * beta)
    ratio = (1.0 - p) / p
    print(f"  Nishimori ({name}): p_th = {p:.4f} -> beta*J = {beta:.6f}, sinh(2*beta*J) = {sinh_2b:.6f} (== (1-p)/p = {ratio:.6f})")

# 2. Target L1.K12: Bayes Factor <-> Sigma & SNR/Offset Parity
print("\n[L1.K12] Wilks/Gaussian Bayes Factor <-> Sigma:")
for lnB in [5.0, 8.0, 12.5]:
    Z = math.sqrt(2.0 * lnB)
    B = math.exp(lnB)
    req_prod = Z  # since lnB ~ 0.5 * (rho_mem_net * |Delta_R|)^2
    print(f"  ln(B) = {lnB:.2f} -> B = {B:.2f}:1, Z = {Z:.4f} sigma (requires rho_mem_net * |Delta_R| >= {req_prod:.4f})")

print(f"  Check: at rho_mem_net = 5.0 and |Delta_R| = 0.015 -> ln(B) ~ {0.5 * (5.0 * 0.015)**2:.6f}")
print(f"  Check: to reach ln(B) = 8.0 at |Delta_R| = 0.015 -> rho_mem_net >= {math.sqrt(16.0)/0.015:.2f}")
print(f"  Check: to reach ln(B) = 8.0 at rho_mem_net = 5.0 -> |Delta_R| >= {math.sqrt(16.0)/5.0:.4f}")
print(f"  Thurston-Jorgensen Anchors: Weeks Vol_min = {0.942707333:.6f}, Figure-8 Vol = {2.029883213:.6f}")

# 3. Target L1.K16: Unimodular Dark Energy Scaling (SI Units)
hbar = 1.054571817e-34
c = 2.99792458e8
G = 6.67430e-11
l_P = math.sqrt(hbar * G / c**3)
l_0 = math.sqrt(8.0 * math.pi) * l_P
N_hubble = 1e244
dLambda_l0 = 1.0 / math.sqrt(N_hubble)
dLambda_SI = dLambda_l0 / (l_0**2)
print(f"\n[L1.K16] l_P = {l_P:.6e} m, l_0 = {l_0:.6e} m")
print(f"  At N = {N_hubble:.1e}: delta_Lambda_eff = {dLambda_l0:.6e} l_0^-2 = {dLambda_SI:.6e} m^-2")
