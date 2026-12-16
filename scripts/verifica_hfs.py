#!/usr/bin/env python3
"""Verifica numericamente Delta E_hfs, A_10 e C a partir de constantes CODATA.

A_10 é calculado pela Eq. (54) com g_e = 2 (scripts/constantes.py). O valor
de C adotado no artigo, 1.823e18, aparece ao lado da avaliação direta.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import (  # noqa: E402
    A10, A10_CITADO, A10_S, A_E, C_CALCULADO, C_COL, C_LIGHT, C_column,
)

# CODATA 2018
alpha = 7.2973525693e-3
m_e = 9.1093837015e-31
m_p = 1.67262192369e-27
c = C_LIGHT
h = 6.62607015e-34
e = 1.602176634e-19
g_p = 5.5856946893
a_e = A_E
g_e_dirac = 2.0
g_e = 2.0 * (1.0 + a_e)
m_r = m_e * m_p / (m_e + m_p)
nu_exp = 1420.405751768e6  # Hz, Hellwig et al.


def delta_E_J(g_e_val, use_mr=True):
    """(2/3) g_e g_p alpha^4 (m^3 / (m_e m_p)) c^2, com m = m_r ou m_e."""
    mass = m_r if use_mr else m_e
    return (2.0 / 3.0) * g_e_val * g_p * alpha ** 4 * mass ** 3 / (m_e * m_p) * c ** 2


print("=== desdobramento hiperfino (Tabela 1) ===")
ppm_final = None
for label, ge, mr in [
    ("Dirac puro (g_e=2, m_e)", g_e_dirac, False),
    ("+ massa reduzida", g_e_dirac, True),
    ("+ momento anômalo", g_e, True),
]:
    dE = delta_E_J(ge, mr)
    nu = dE / h
    ppm_final = (nu - nu_exp) / nu_exp * 1e6
    print(f"{label:28s}  {dE / e * 1e6:8.5f} ueV   {nu / 1e6:10.3f} MHz"
          f"   {ppm_final:+7.0f} ppm")
print(f"{'experimental':28s}  {h * nu_exp / e * 1e6:8.5f} ueV   {nu_exp / 1e6:10.3f} MHz")

print("\n=== termos que o modelo omite, em forma fechada ===")
gamma = math.sqrt(1.0 - alpha ** 2)
breit = (1.0 / (gamma * (2.0 * gamma - 1.0)) - 1.0) * 1e6
radiativo = alpha ** 2 * (math.log(2.0) - 2.5) * 1e6
print(f"Breit, 1/[gamma(2 gamma - 1)]   {breit:+7.1f} ppm")
print(f"radiativo, alpha^2 (ln 2 - 5/2) {radiativo:+7.1f} ppm")
print(f"soma                            {breit + radiativo:+7.1f} ppm")
print(f"resíduo do modelo               {ppm_final:+7.1f} ppm"
      "   (menor, em módulo, que cada termo acima)")

print("\n=== as duas linhas adicionais da Tabela 1 ===")
dE_modelo = delta_E_J(g_e, True)
for label, fator in [
    ("+ Breit", 1.0 + breit * 1e-6),
    ("+ Breit + radiativo", 1.0 + (breit + radiativo) * 1e-6),
]:
    dE = dE_modelo * fator
    nu = dE / h
    print(f"{label:28s}  {dE / e * 1e6:8.5f} ueV   {nu / 1e6:10.3f} MHz"
          f"   {(nu - nu_exp) / nu_exp * 1e6:+7.0f} ppm")

print("\n=== zero da escala de velocidade ===")
dv = ppm_final * 1e-6 * c / 1e3
print(f"nu_0 derivado no lugar do medido desloca v em {dv:.1f} km/s"
      f" = {dv / 1.2882:.1f} canais do HI4PI")

print("\n=== rádio ===")
a10_anomalo = A10(g_e)
print(f"A_10 (Eq. 54, g_e=2)       = {A10_S:.4e} s^-1")
print(f"A_10 citado no texto       = {A10_CITADO:.4e} s^-1"
      f"   diferença {(A10_S - A10_CITADO) / A10_CITADO * 100:+.3f} %")
print(f"A_10 com g_e=2(1+a_e)      = {a10_anomalo:.4e} s^-1")
print(f"C calculado (g_e=2)        = {C_CALCULADO:.4e} cm^-2 (K km/s)^-1")
print(f"C com g_e=2(1+a_e)         = {C_column(a10_anomalo):.4e}"
      f"   {(C_column(a10_anomalo) / C_CALCULADO - 1) * 100:+.2f} %")
print(f"C adotado (literatura)     = {C_COL:.4e}"
      f"   {(C_COL / C_CALCULADO - 1) * 100:+.3f} % em relação ao calculado")
