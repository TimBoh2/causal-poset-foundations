import math

# Physical constants (CODATA SI)
hbar = 1.054571817e-34   # J*s
c = 2.99792458e8         # m/s
G = 6.67430e-11          # m^3 kg^-1 s^-2
k_B = 1.380649e-23       # J/K
eV_to_J = 1.602176634e-19
GeV_to_J = 1.602176634e-10
fm_to_m = 1e-15

# Derived Planck & reduced discreteness scales
ell_P = math.sqrt(hbar * G / c**3)
ell_0 = math.sqrt(8.0 * math.pi) * ell_P
hbar_c_GeV_fm = (hbar * c) / (GeV_to_J * fm_to_m)  # ~0.197327 GeV*fm

print("=== L1.K13 (QCD Confinement & Glueball Mass Gap) ===")
# String tension in natural units: sqrt(sigma) ~ 0.440 GeV -> sigma ~ 0.1936 GeV^2
sqrt_sigma_GeV = 0.440
sigma_GeV2 = sqrt_sigma_GeV**2
# SI force units: [sigma_SI] = J/m = N = (sigma_GeV2 * GeV_to_J^2) / (hbar * c)
sigma_SI_N = (sigma_GeV2 * GeV_to_J**2) / (hbar * c)
# Bare 2*sqrt(sigma) gap vs lattice 0++ scalar glueball (~1.65-1.73 GeV)
m_gap_bare_GeV = 2.0 * sqrt_sigma_GeV
print(f"ell_P = {ell_P:.6e} m, ell_0 = {ell_0:.6e} m")
print(f"hbar*c = {hbar_c_GeV_fm:.6f} GeV*fm")
print(f"sigma (natural) = {sigma_GeV2:.6f} GeV^2 -> sigma (SI) = {sigma_SI_N:.6e} N (J/m)")
print(f"Bare poset gap 2*sqrt(sigma) = {m_gap_bare_GeV:.4f} GeV (vs. lattice 0++ ~1.71 GeV)")
print(f"Planck-to-QCD scale ratio (ell_0^-2 / Lambda_QCD^2, Lambda_QCD=0.2 GeV): "
      f"{((hbar * c / (ell_0 * GeV_to_J))**2 / 0.2**2):.3e}")

print("\n=== L1.K28 (Strong CP & Discrete Axion Monodromy) ===")
# GMOR / Di Vecchia-Veneziano topological susceptibility
m_pi_MeV = 134.9768
f_pi_MeV = 92.2
m_u_MeV, m_d_MeV = 2.16, 4.67
chi_top_MeV4 = (m_pi_MeV**2 * f_pi_MeV**2 * m_u_MeV * m_d_MeV) / ((m_u_MeV + m_d_MeV)**2)
chi_top_quarter_MeV = chi_top_MeV4**0.25
print(f"chi_top^(1/4) = {chi_top_quarter_MeV:.4f} MeV (chi_top = {chi_top_MeV4:.4e} MeV^4)")

print("\n=== L1.K26 & L1.K36 (Kerr-Newman Area Law & Evaporation) ===")
# Area quantum strictly locked to ell_0^2 = 8*pi*ell_P^2 (Delta A_0 = 4 * ell_0^2)
Delta_A0 = 4.0 * ell_0**2
# Check 1/4 prefactor consistency: S_lead / k_B = N_link * ln(2) ?
# Note: Do NOT mix ln(2) and ell_0^2 without explicit 4*ln(2) normalization!
# Under Delta_A0 = 4 * ell_0^2 * ln(2) OR log_2 microstate count with Delta_A0 = 4 * ell_0^2:
ratio_8pi = (ell_0**2) / (ell_P**2)
print(f"ell_0^2 / ell_P^2 = {ratio_8pi:.6f} (8*pi = {8.0*math.pi:.6f})")
print(f"Delta_A0 (4*ell_0^2) = {Delta_A0:.6e} m^2")