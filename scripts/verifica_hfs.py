#!/usr/bin/env python3
"""Verifica numericamente Delta E_hfs, A_10 e C a partir de constantes CODATA.

A_10 e C saem de scripts/constantes.py (g_e = 2, nu_0 medido). O valor
2.869e-15 e o C tabulado 1.823e18 aparecem só como comparação.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import A10_CITADO, A10_S, C_COL, C_TABULADO, C_column

# CODATA 2018 / valores usados no artigo
alpha = 7.2973525693e-3
m_e = 9.1093837015e-31
m_p = 1.67262192369e-27
c = 299792458.0
h = 6.62607015e-34
k_B = 1.380649e-23
e = 1.602176634e-19
mu_0 = 1.25663706212e-6
g_p = 5.5856946893
a_e = 1.15965218128e-3
g_e_dirac = 2.0
g_e = 2.0 * (1.0 + a_e)
m_r = m_e * m_p / (m_e + m_p)

def delta_E_J(g_e_val, use_mr=True):
    mass = m_r if use_mr else m_e
    # (2/3) g_e g_p alpha^4 (m_r^3 /(m_e m_p)) c^2
    return (2.0/3.0) * g_e_val * g_p * alpha**4 * (mass**3) / (m_e * m_p) * c**2

nu_exp = 1420.405751768e6  # Hz, Hellwig et al.

print("=== desdobramento hiperfino ===")
for label, ge, mr in [
    ("Dirac puro (g_e=2, m_e)", g_e_dirac, False),
    ("+ massa reduzida", g_e_dirac, True),
    ("+ momento anomalo", g_e, True),
]:
    dE = delta_E_J(ge, mr)
    nu = dE / h
    ppm = (nu - nu_exp) / nu_exp * 1e6
    print(f"{label:28s}  {dE/e*1e6:8.5f} ueV   {nu/1e6:10.3f} MHz   {ppm:+7.0f} ppm")
print(f"{'experimental':28s}  {h*nu_exp/e*1e6:8.5f} ueV   {nu_exp/1e6:10.3f} MHz")

print("\n=== radio ===")
print(f"A_10 (g_e=2, calculado) = {A10_S:.4e} s^-1")
print(f"A_10 citado 2.869e-15   = {A10_CITADO:.4e} s^-1"
      f"   diferenca {(A10_S - A10_CITADO) / A10_CITADO * 100:+.3f} %")
print(f"C    (deste A_10)       = {C_COL:.4e} cm^-2 (K km/s)^-1")
print(f"C    se A_10=2.869e-15  = {C_column(A10_CITADO):.4e}")
print(f"C    tabulado           = {C_TABULADO:.4e}"
      f"   este calculo fica {(C_COL - C_TABULADO) / C_TABULADO * 100:+.3f} %")
