#!/usr/bin/env python3
"""Verifica numericamente Delta E_hfs, A_10 e C a partir de constantes CODATA.

A primeira seção reproduz a Tabela 1 do artigo na mesma ordem: os três
modelos da Eq. (51), as duas linhas que incluem termos omitidos e o valor
experimental. A segunda seção explica essas duas correções.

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


def delta_E_J(g_e_val, use_mr=True, fator=1.0):
    """Energia da Eq. (51) com m_r ou m_e e fator de correção opcional."""
    mass = m_r if use_mr else m_e
    energia = (2.0 / 3.0) * g_e_val * g_p * alpha ** 4 * mass ** 3 / (m_e * m_p) * c ** 2
    return energia * fator


def linha(rotulo, dE, experimental=False):
    nu = dE / h
    ppm = (nu - nu_exp) / nu_exp * 1e6
    desvio = "---" if experimental else f"{ppm:+.0f} ppm"
    print(f"{rotulo:42s}  {dE / e * 1e6:8.5f}   {nu / 1e6:10.3f}   {desvio:>11s}")
    return ppm


# Termos de forma fechada que a Eq. (51) não contém (Karshenboim 2005).
gamma = math.sqrt(1.0 - alpha ** 2)
breit = 1.0 / (gamma * (2.0 * gamma - 1.0)) - 1.0
radiativo = alpha ** 2 * (math.log(2.0) - 2.5)

print("=== Tabela 1: avaliação numérica da Eq. (51) ===")
print(f"{'Modelo':42s}  {'dE [ueV]':>8s}   {'nu [MHz]':>10s}   {'Desvio':>11s}")
linha("Dirac puro (g_e=2, m_r -> m_e)", delta_E_J(g_e_dirac, use_mr=False))
linha("  + massa reduzida", delta_E_J(g_e_dirac))
ppm_modelo = linha("  + momento anômalo (g_e=2(1+a_e))", delta_E_J(g_e))
linha("  + correção relativística de Breit", delta_E_J(g_e, fator=1.0 + breit))
ppm_final = linha("  + termo radiativo alpha^2(ln2-5/2)",
                  delta_E_J(g_e, fator=1.0 + (breit + radiativo)))
linha("Experimental", h * nu_exp, experimental=True)

print("\n=== de onde vêm as duas últimas linhas ===")
print(f"Breit, 1/[gamma(2 gamma - 1)] - 1    {breit * 1e6:+7.1f} ppm")
print(f"radiativo, alpha^2 (ln 2 - 5/2)      {radiativo * 1e6:+7.1f} ppm")
print(f"soma                                 {(breit + radiativo) * 1e6:+7.1f} ppm")
print(f"resíduo da Eq. (51) sozinha          {ppm_modelo:+7.0f} ppm")
print("Cada termo supera o resíduo em módulo: ele é um cancelamento parcial")
print("entre termos ausentes, não uma medida do que falta ao modelo.")
print(f"Com os dois incluídos o desvio cai para {ppm_final:+.0f} ppm; o restante")
print("cabe à QED de ordem superior e à estrutura do próton (Karshenboim 2005).")

print("\n=== zero da escala de velocidade ===")
dv = ppm_modelo * 1e-6 * c / 1e3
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
