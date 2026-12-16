#!/usr/bin/env python3
"""
atividade_nhi.py — Etapas 1 a 4 da atividade computacional da Seção 7.

Aplica a constante C do artigo a um espectro de 21 cm. A integral usa a
janela explícita [-180, 180] km/s, a mesma da figura e da tabela.

Uso (a partir da raiz do repositório):
    python3 scripts/atividade_nhi.py --demo
        perfil SINTÉTICO, para auditar o encadeamento de unidades.

    python3 scripts/atividade_nhi.py --linha plano
    python3 scripts/atividade_nhi.py --linha intermediaria
        as duas linhas de visada da tabela, lidas de data/. Não exige
        baixar nada e reproduz os números do artigo.

    python3 scripts/atividade_nhi.py --fits cubo.fits --ra 276.42 --dec -12.33
        outro ponto de um cubo HI4PI. A posição é obrigatória: o pixel
        central do recorte não é uma linha de visada da tabela.
        Com --mapa-nhi NHI_HPX.fits a Etapa 3 também é executada.

Requer: numpy. Dados reais requerem astropy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import C_COL, C_LIGHT, NU0  # noqa: E402
import hi4pi  # noqa: E402

# Faixa anunciada no alerta. A linha do plano do artigo fica em 2.2e22,
# por isso o teto não é 1e22. Um fator 1e3 esquecido leva as duas linhas
# do artigo a 4.8e23 e 2.2e25, fora da faixa.
FAIXA_NHI = (1e19, 5e22)


def freq_para_velocidade(nu_hz):
    """Frequência -> velocidade radial (km/s), convenção rádio.

    v = c (nu0 - nu) / nu0, a adotada pelo HI4PI. A convenção óptica seria
    v = c (nu0 - nu) / nu. O nu0 é o medido.
    """
    return C_LIGHT * (NU0 - nu_hz) / NU0 / 1e3


def checagem_dimensional(integral, n_hi):
    """Etapa 2: alerta de ordem de grandeza, com a mesma faixa que anuncia."""
    print(f"  integral T_B dv = {integral:10.2f} K km/s")
    print(f"  N_HI            = {n_hi:10.3e} cm^-2")
    if FAIXA_NHI[0] <= n_hi <= FAIXA_NHI[1]:
        print("  [OK] ordem de grandeza compatível com o meio interestelar.")
    else:
        print(f"  [ALERTA] N_HI fora da faixa {FAIXA_NHI[0]:.0e} a "
              f"{FAIXA_NHI[1]:.0e} cm^-2 do meio interestelar.")
        print("           Verifique o fator 1e3 entre m/s e km/s.")


def massa_hi(n_hi_cm2, area_sr, dist_kpc):
    """Etapa 4: massa de HI em massas solares, para uma distância adotada."""
    KPC_CM, M_H_G, MSOL_G = 3.0857e21, 1.6735e-24, 1.989e33
    area_cm2 = area_sr * (dist_kpc * KPC_CM) ** 2
    return n_hi_cm2 * area_cm2 * M_H_G / MSOL_G


def espectro_demo():
    """Perfil SINTÉTICO. Não são dados reais; só testa o caminho de código."""
    v = np.linspace(-150.0, 150.0, 400)
    tb = (60.0 * np.exp(-0.5 * ((v - 5.0) / 7.0) ** 2)
          + 12.0 * np.exp(-0.5 * ((v + 30.0) / 25.0) ** 2))
    return v, tb


def espectro_fits(caminho, ra=None, dec=None):
    """Espectro de um FITS. Cubo exige --ra e --dec."""
    from astropy.io import fits

    with fits.open(caminho, memmap=True) as hdul:
        ndim = hdul[0].data.ndim
        hdr = hdul[0].header
        if ndim != 3:
            from astropy.wcs import WCS
            tb = np.array(hdul[0].data, dtype=float).ravel()
            eixo = WCS(hdr).pixel_to_world_values(
                np.arange(tb.size, dtype=float))[0]
            tb = np.where(~np.isfinite(tb) | (np.abs(tb) > 1e10), np.nan, tb)
            return {
                "origem": Path(caminho).name, "ra": None, "dec": None,
                "ctype": str(hdr.get("CTYPE1", "")),
                "cunit": str(hdr.get("CUNIT1", "")),
                "eixo": np.asarray(eixo, dtype=float), "tb": tb,
            }
    if ra is None or dec is None:
        sys.exit("cubo 3D: passe --ra e --dec. O pixel central do recorte "
                 "não é uma linha de visada da tabela.")
    return hi4pi.extrair_do_cubo(caminho, ra, dec)


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--demo", action="store_true", help="perfil sintético")
    p.add_argument("--linha", choices=tuple(hi4pi.LINHAS),
                   help="linha de visada da tabela, lida de data/")
    p.add_argument("--fits", help="espectro ou cubo HI4PI (FITS)")
    p.add_argument("--ra", type=float, default=None, help="RA em graus (cubo)")
    p.add_argument("--dec", type=float, default=None, help="Dec em graus (cubo)")
    p.add_argument("--data-dir", type=Path, default=None,
                   help="pasta dos recortes CAR, se houver")
    p.add_argument("--vmin", type=float, default=hi4pi.JANELA[0])
    p.add_argument("--vmax", type=float, default=hi4pi.JANELA[1])
    p.add_argument("--linha-de-base", choices=("nenhuma", "constante"),
                   default="nenhuma")
    p.add_argument("--mapa-nhi", type=Path, default=None,
                   help="NHI_HPX.fits do HI4PI, para a Etapa 3")
    p.add_argument("--area-sr", type=float, default=1e-6)
    p.add_argument("--dist-kpc", type=float, default=1.0)
    a = p.parse_args()

    esp = None
    if a.linha:
        esp = hi4pi.obter_espectro(a.linha, a.data_dir, "auto")
        rotulo = f"HI4PI, {hi4pi.LINHAS[a.linha]['rotulo']}  [{esp['origem']}]"
    elif a.fits:
        esp = espectro_fits(a.fits, a.ra, a.dec)
        rotulo = f"HI4PI: {a.fits}"
    elif a.demo:
        v, tb = espectro_demo()
        rotulo = "PERFIL SINTÉTICO (não é um dado real)"
    else:
        p.error("escolha --demo, --linha ou --fits")

    print(f"\n{rotulo}")
    if esp is not None:
        # Etapa 1: o eixo já vem em velocidade radial; resta a unidade.
        if not esp["cunit"]:
            sys.exit("o cabeçalho não declara a unidade do eixo espectral")
        print(f"  Etapa 1: eixo {esp['ctype']} em {esp['cunit']}"
              "  ->  km/s pela unidade declarada")
        v = hi4pi.velocidade_kms(esp["eixo"], esp["ctype"], esp["cunit"])
        tb = esp["tb"]

    r = hi4pi.integrar(v, tb, a.vmin, a.vmax, a.linha_de_base)
    print(f"  canais válidos: {r['n_validos']}"
          f"   faixa: {r['v_valido'][0]:.1f} a {r['v_valido'][1]:.1f} km/s"
          f"   mascarados: {r['n_invalidos']}")
    print(f"  janela de integração: [{a.vmin:.0f}, {a.vmax:.0f}] km/s"
          f"  ({r['n_canais']} canais)   linha de base: {r['linha_de_base']}")
    print(f"  T_B máximo: {r['tb_max']:.2f} K\n")

    print(f"  Etapa 2: C = {C_COL:.3e} cm^-2 (K km/s)^-1")
    checagem_dimensional(r["integral"], r["n_hi"])
    if np.isfinite(r["sigma_int"]):
        print(f"  ruído propagado: {r['sigma_int']:.2f} K km/s"
              f" ({r['sigma_int'] / r['integral'] * 100:.3f} %),"
              f" com rms = {r['rms_fora'] * 1e3:.0f} mK fora da janela")
        print(f"  resíduo de linha de base: {r['vies_base']:+.2f} K km/s"
              f" ({r['vies_base'] / r['integral'] * 100:+.3f} %)")

    print("\n  Etapa 3: verificação de implementação")
    mapa = None
    if esp is None:
        print("  não se aplica ao perfil sintético.")
    elif a.mapa_nhi is not None and esp.get("ra") is not None:
        glon, glat = hi4pi.para_galacticas(esp["ra"], esp["dec"])
        mapa = hi4pi.nhi_do_mapa(a.mapa_nhi, glon, glat)
    elif a.linha:
        mapa = hi4pi.ler_gabarito_mapa().get(a.linha)
    if mapa is not None:
        hi4pi.relatar_etapa3(r["n_hi"], mapa)
    elif esp is not None:
        print("  não executada: passe --mapa-nhi NHI_HPX.fits.")

    m = massa_hi(r["n_hi"], a.area_sr, a.dist_kpc)
    print(f"\n  Etapa 4: para {a.area_sr:.1e} sr a {a.dist_kpc:.1f} kpc"
          f"  ->  M_HI = {m:.3e} M_sol")
    print("  A distância é adotada. No plano ela é cinemática e admite duas")
    print("  soluções, perto e longe; a massa é uma ordem de grandeza.\n")


if __name__ == "__main__":
    main()
