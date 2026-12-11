"""Constante única de coluna de HI, compartilhada pelos três roteiros.

A_10 é calculada (não fixada em 2.869e-15) com g_e = 2, o momento
magnético de Dirac do elétron, e com nu_0 medido (Hellwig et al.).
mu = (g_e/2) mu_B. O valor tabulado 1.823e18 fica só como comparação.
"""
from math import pi

H = 6.62607015e-34
C_LIGHT = 299792458.0
K_B = 1.380649e-23
E_CHARGE = 1.602176634e-19
M_E = 9.1093837015e-31
MU_0 = 1.25663706212e-6
NU0 = 1420.405751768e6  # Hz

MU_B = E_CHARGE * H / (4.0 * pi * M_E)

# Comparação com o valor arredondado que o texto cita, não usado no cálculo.
A10_CITADO = 2.869e-15
C_TABULADO = 1.823e18


def A10(ge=2.0, nu0=NU0):
    """Taxa de emissão espontânea (s^-1), dipolo magnético, Eq. (54)."""
    mu2 = (ge / 2.0) ** 2 * MU_B ** 2
    return 16.0 * pi ** 3 * nu0 ** 3 * MU_0 / (3.0 * H * C_LIGHT ** 3) * mu2


def C_column(A=None, nu0=NU0):
    """N_HI [cm^-2] por (K km/s). C_SI em m, depois 1e3 (km/s) e 1e-4 (cm^-2)."""
    if A is None:
        A = A10()
    c_si = 32.0 * pi * K_B * nu0 ** 2 / (3.0 * H * C_LIGHT ** 3 * A)
    return c_si * 1e3 * 1e-4


A10_S = A10()
C_COL = C_column()
