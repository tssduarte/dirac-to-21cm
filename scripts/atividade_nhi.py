#!/usr/bin/env python3
"""
atividade_nhi.py — Etapas 1-4 da atividade computacional da Secao 7.

Aplica C calculado em constantes.py (g_e = 2) a um espectro de 21 cm.
A integral usa a janela explicita [-180, 180] km/s, a mesma da figura.

Uso (a partir da raiz do repositório):
    python3 scripts/atividade_nhi.py --demo
        perfil SINTETICO (verifica o encadeamento de unidades).

    python3 scripts/atividade_nhi.py --fits cubo.fits --ra 276.42 --dec -12.33
        cubo HI4PI: a posicao e obrigatoria. O pixel central do tile
        nao e a linha de visada da tabela.

Requer: numpy. O modo --fits requer astropy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import C_COL, C_LIGHT, NU0

# numpy >= 2.0 usa trapezoid; versoes anteriores, trapz
_trapz = getattr(np, "trapezoid", None) or np.trapz
C_LUZ = C_LIGHT
JANELA = (-180.0, 180.0)


def freq_para_velocidade(nu_hz):
    """Etapa 1: frequencia -> velocidade radial (km/s), CONVENCAO RADIO
    (v = c(nu0-nu)/nu0, a adotada pelo HI4PI; a convencao optica seria
    v = c(nu0-nu)/nu)."""
    return C_LUZ * (NU0 - nu_hz) / NU0 / 1e3      # o /1e3 e' o fator critico


def coluna_hi(v_kms, tb_k, vmin=JANELA[0], vmax=JANELA[1]):
    """Etapa 2: N_HI = C * integral T_B dv, so na janela, sem canais invalidos."""
    v_kms = np.asarray(v_kms, dtype=float)
    tb_k = np.asarray(tb_k, dtype=float)
    m = np.isfinite(v_kms) & np.isfinite(tb_k) & (np.abs(tb_k) < 1e10)
    m &= (v_kms >= vmin) & (v_kms <= vmax)
    if int(np.count_nonzero(m)) < 2:
        raise SystemExit(f"janela [{vmin}, {vmax}] km/s sem canais validos")
    ordem = np.argsort(v_kms[m])
    integral = _trapz(tb_k[m][ordem], v_kms[m][ordem])
    return C_COL * integral, integral


def checagem_dimensional(integral, n_hi):
    """Etapa 2 (cont.): alerta de ordem de grandeza. A faixa do aviso e a citada."""
    print(f"  integral T_B dv = {integral:10.2f} K km/s")
    print(f"  N_HI            = {n_hi:10.3e} cm^-2")
    # A visada do plano no artigo fica em ~2e22, acima de 1e22.
    # O teto 5e22 cobre as duas linhas e ainda acusa o fator 1e3 (que cai em ~1e25).
    if not (1e19 <= n_hi <= 5e22):
        print("  [ALERTA] N_HI fora da faixa 1e19 a alguns 1e22 cm^-2 do MIS.")
        print("           Verifique o fator 1e3 entre m/s e km/s.")
    else:
        print("  [OK] ordem de grandeza compativel com o meio interestelar.")


def massa_hi(n_hi_cm2, area_sr, dist_kpc):
    """Etapa 4: massa de HI em massas solares."""
    KPC_CM, M_H_G, MSOL_G = 3.0857e21, 1.6735e-24, 1.989e33
    area_cm2 = area_sr * (dist_kpc * KPC_CM) ** 2
    return n_hi_cm2 * area_cm2 * M_H_G / MSOL_G


def espectro_demo():
    """Perfil SINTETICO — nao sao dados reais. So testa o caminho de codigo."""
    v = np.linspace(-150.0, 150.0, 400)                 # km/s
    tb = (60.0 * np.exp(-0.5 * ((v - 5.0) / 7.0) ** 2)  # componente fria
          + 12.0 * np.exp(-0.5 * ((v + 30.0) / 25.0) ** 2))  # componente morna
    return v, tb


def espectro_fits(caminho, ra=None, dec=None):
    """Le um espectro. Cubo 3D exige --ra e --dec; o centro do tile nao serve."""
    try:
        from astropy.io import fits
        from astropy.wcs import WCS
        import astropy.units as u
    except ImportError:
        sys.exit("astropy nao instalado: pip install astropy")
    with fits.open(caminho, memmap=True) as hdul:
        dados, hdr = hdul[0].data, hdul[0].header
        wcs = WCS(hdr)
        if dados.ndim == 3:
            if ra is None or dec is None:
                sys.exit(
                    "cubo 3D: passe --ra e --dec. "
                    "O pixel central do tile nao e a linha de visada da tabela."
                )
            nv, ny, nx = dados.shape
            x, y = wcs.celestial.world_to_pixel_values(ra, dec)
            i, j = int(np.rint(x)), int(np.rint(y))
            if not (0 <= i < nx and 0 <= j < ny):
                sys.exit(f"RA={ra}, Dec={dec} cai fora do cubo (pixel {i}, {j}).")
            tb = np.array(dados[:, j, i], dtype=float)
            eixo = wcs.pixel_to_world_values(
                np.full(nv, float(i)), np.full(nv, float(j)),
                np.arange(nv, dtype=float),
            )[2]
            ctype = str(hdr.get("CTYPE3", "")).upper()
            cunit = str(hdr.get("CUNIT3", "m/s")).strip() or "m/s"
        else:
            tb = np.array(dados, dtype=float).ravel()
            eixo = wcs.pixel_to_world_values(np.arange(tb.size, dtype=float))[0]
            ctype = str(hdr.get("CTYPE1", "")).upper()
            cunit = str(hdr.get("CUNIT1", "m/s")).strip() or "m/s"
    eixo = np.asarray(eixo, dtype=float)
    unit = u.Unit(cunit)
    if "FREQ" in ctype:
        v = freq_para_velocidade((eixo * unit).to(u.Hz).value)
    else:
        v = (eixo * unit).to(u.km / u.s).value
    invalido = ~np.isfinite(tb) | (np.abs(tb) > 1e10)
    if int(np.count_nonzero(invalido)):
        print(f"  canais mascarados: {int(np.count_nonzero(invalido))}")
    tb = np.where(invalido, np.nan, tb)
    return v, tb


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fits", help="espectro ou cubo HI4PI (FITS)")
    p.add_argument("--ra", type=float, default=None, help="RA (graus) se --fits for cubo")
    p.add_argument("--dec", type=float, default=None, help="Dec (graus) se --fits for cubo")
    p.add_argument("--vmin", type=float, default=JANELA[0])
    p.add_argument("--vmax", type=float, default=JANELA[1])
    p.add_argument("--demo", action="store_true", help="perfil sintetico")
    p.add_argument("--area-sr", type=float, default=1e-6)
    p.add_argument("--dist-kpc", type=float, default=1.0)
    a = p.parse_args()

    if a.fits:
        v, tb = espectro_fits(a.fits, a.ra, a.dec)
        rotulo = f"HI4PI: {a.fits}"
    elif a.demo:
        v, tb = espectro_demo()
        rotulo = "PERFIL SINTETICO (nao e' um dado real)"
    else:
        p.error("escolha --demo ou --fits ARQUIVO")

    print(f"\n{rotulo}")
    print(f"  canais: {v.size}   faixa: {np.nanmin(v):.1f} a {np.nanmax(v):.1f} km/s")
    print(f"  janela de integracao: [{a.vmin:.0f}, {a.vmax:.0f}] km/s")
    print(f"  T_B maximo: {np.nanmax(tb):.2f} K\n")

    n_hi, integral = coluna_hi(v, tb, a.vmin, a.vmax)
    checagem_dimensional(integral, n_hi)

    m = massa_hi(n_hi, a.area_sr, a.dist_kpc)
    print(f"\n  Etapa 4: para {a.area_sr:.1e} sr a {a.dist_kpc:.1f} kpc"
          f"  ->  M_HI = {m:.3e} M_sol")
    print("\n  Etapa 3: o mapa de N_HI do proprio levantamento usa o mesmo")
    print("  C e o mesmo limite opticamente fino. O acordo testa a extracao,")
    print("  a janela e as unidades. Nao testa a hipotese de opticamente fino.")
    print("  Esse teste e a absorcao contra um continuo.\n")


if __name__ == "__main__":
    main()
