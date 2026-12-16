"""Leitura, integração e comparação comuns aos roteiros de dados.

Os dois roteiros de dados (`extract_hi4pi_sightlines.py` e
`atividade_nhi.py`) usam estas funções, para que a janela, a máscara, a
unidade do eixo e a constante sejam as mesmas nos dois.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from constantes import C_COL, C_LIGHT, NU0

_trapz = getattr(np, "trapezoid", None) or np.trapz

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
JANELA = (-180.0, 180.0)
DOI_DADOS = "https://doi.org/10.26093/cds/vizier.35940116"
GABARITO_MAPA = "nhi_mapa_hi4pi.csv"

LINHAS = {
    "plano": {
        "tile": "CAR_D14.fits", "ra": 276.42, "dec": -12.33,
        "rotulo": "(a) plano galáctico",
        "arquivo": "espectro_plano.csv",
    },
    "intermediaria": {
        "tile": "CAR_D09.fits", "ra": 170.00, "dec": -15.00,
        "rotulo": "(b) latitude intermediária",
        "arquivo": "espectro_latitude_intermediaria.csv",
    },
}


# ----------------------------------------------------------------------
# Eixo espectral
# ----------------------------------------------------------------------
def velocidade_kms(eixo, ctype, cunit):
    """Eixo espectral -> km/s. A unidade é a declarada, não presumida.

    Frequência entra pela convenção rádio, v = c (nu0 - nu) / nu0, com o
    nu0 medido. O nu0 derivado no artigo difere em +56 ppm, o que desloca
    o zero da escala em 16.9 km/s (13 canais do HI4PI).
    """
    import astropy.units as u

    eixo = np.asarray(eixo, dtype=float)
    unidade = u.Unit(str(cunit).strip())
    if "FREQ" in str(ctype).upper():
        nu = (eixo * unidade).to(u.Hz).value
        return C_LIGHT * (NU0 - nu) / NU0 / 1e3
    return (eixo * unidade).to(u.km / u.s).value


def para_galacticas(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    g = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").galactic
    return float(g.l.deg), float(g.b.deg)


# ----------------------------------------------------------------------
# Espectros: do cubo ou do arquivo versionado
# ----------------------------------------------------------------------
def extrair_do_cubo(caminho, ra, dec):
    """Uma linha de visada de um cubo FITS. Fora do recorte, interrompe."""
    from astropy.io import fits
    from astropy.wcs import WCS

    caminho = Path(caminho)
    with fits.open(caminho, memmap=True) as hdul:
        hdr = hdul[0].header
        cubo = hdul[0].data
        if cubo is None or cubo.ndim != 3:
            raise SystemExit(f"{caminho.name}: esperado cubo 3D no HDU 0")
        nv, ny, nx = cubo.shape
        wcs = WCS(hdr)
        cel = wcs.celestial
        x, y = cel.world_to_pixel_values(ra, dec)
        i, j = int(np.rint(x)), int(np.rint(y))
        if not (0 <= i < nx and 0 <= j < ny):
            raise SystemExit(
                f"{caminho.name}: RA={ra}, Dec={dec} cai fora do recorte "
                f"(pixel {i}, {j}; grade {nx} x {ny}). "
                "A posição não é recortada para a borda."
            )
        tb = np.array(cubo[:, j, i], dtype=float)
        eixo = np.asarray(wcs.pixel_to_world_values(
            np.full(nv, float(i)), np.full(nv, float(j)),
            np.arange(nv, dtype=float),
        )[2], dtype=float)
        ra_pix, dec_pix = cel.pixel_to_world_values(i, j)
    invalido = ~np.isfinite(tb) | (np.abs(tb) > 1e10)
    tb = np.where(invalido, np.nan, tb)
    return {
        "origem": caminho.name,
        "tile": caminho.name,
        "pixel_x": i, "pixel_y": j,
        "ra": float(ra_pix), "dec": float(dec_pix),
        "ctype": str(hdr.get("CTYPE3", "")).strip(),
        "cunit": str(hdr.get("CUNIT3", "")).strip(),
        "specsys": str(hdr.get("SPECSYS", "")).strip(),
        "bunit": str(hdr.get("BUNIT", "")).strip(),
        "eixo": eixo, "tb": tb,
    }


def escrever_espectro(caminho, linha, esp):
    """Grava o espectro com o eixo como o cubo o distribui (CUNIT3)."""
    l, b = para_galacticas(esp["ra"], esp["dec"])
    n_bad = int(np.count_nonzero(~np.isfinite(esp["tb"])))
    cab = [
        "# Espectro de 21 cm de uma linha de visada do HI4PI.",
        "# Fonte: HI4PI Collaboration (2016), A&A 594, A116.",
        f"# Dados: CDS J/A+A/594/A116, CUBES/EQ2000, {DOI_DADOS}",
        "# O eixo espectral está na unidade do cubo (cunit3), não em km/s.",
        "# Canais sem dado aparecem como nan.",
        f"# linha = {linha}",
        f"# tile = {esp['tile']}",
        f"# pixel_x = {esp['pixel_x']}",
        f"# pixel_y = {esp['pixel_y']}",
        f"# ra_deg = {esp['ra']:.6f}",
        f"# dec_deg = {esp['dec']:.6f}",
        f"# glon_deg = {l:.4f}",
        f"# glat_deg = {b:.4f}",
        f"# ctype3 = {esp['ctype']}",
        f"# cunit3 = {esp['cunit']}",
        f"# specsys = {esp['specsys']}",
        f"# bunit = {esp['bunit']}",
        f"# canais = {esp['tb'].size}",
        f"# canais_invalidos = {n_bad}",
        "eixo,tb",
    ]
    linhas = [f"{e:.4f},{t:.9g}" for e, t in zip(esp["eixo"], esp["tb"])]
    Path(caminho).write_text("\n".join(cab + linhas) + "\n")


def ler_espectro(caminho):
    caminho = Path(caminho)
    meta = {}
    eixo, tb = [], []
    for texto in caminho.read_text().splitlines():
        texto = texto.strip()
        if not texto:
            continue
        if texto.startswith("#"):
            if "=" in texto:
                chave, valor = texto[1:].split("=", 1)
                meta[chave.strip()] = valor.strip()
            continue
        if texto.startswith("eixo"):
            continue
        a, b = texto.split(",")
        eixo.append(float(a))
        tb.append(float(b))
    if len(eixo) != int(meta.get("canais", len(eixo))):
        raise SystemExit(f"{caminho.name}: número de canais difere do cabeçalho")
    return {
        "origem": caminho.name,
        "tile": meta.get("tile", ""),
        "pixel_x": int(meta.get("pixel_x", -1)),
        "pixel_y": int(meta.get("pixel_y", -1)),
        "ra": float(meta["ra_deg"]), "dec": float(meta["dec_deg"]),
        "ctype": meta.get("ctype3", ""),
        "cunit": meta["cunit3"],
        "specsys": meta.get("specsys", ""),
        "bunit": meta.get("bunit", ""),
        "eixo": np.asarray(eixo, dtype=float),
        "tb": np.asarray(tb, dtype=float),
    }


def obter_espectro(linha, data_dir=None, fonte="auto"):
    """Espectro de uma das duas linhas do artigo.

    fonte = "cubos" lê o recorte CAR; "espectros" lê o arquivo versionado
    em data/; "auto" usa o cubo se ele estiver em data_dir.
    """
    info = LINHAS[linha]
    data_dir = Path(data_dir) if data_dir else DATA_DIR
    cubo = data_dir / info["tile"]
    if fonte == "cubos" or (fonte == "auto" and cubo.exists()):
        if not cubo.exists():
            raise SystemExit(
                f"Recorte ausente: {cubo}\n"
                f"Os cubos CAR (CUBES/EQ2000) estão em {DOI_DADOS}\n"
                "Sem eles, rode sem --fonte cubos: os dois espectros "
                "extraídos acompanham o repositório em data/."
            )
        return extrair_do_cubo(cubo, info["ra"], info["dec"])
    arquivo = DATA_DIR / info["arquivo"]
    if not arquivo.exists():
        raise SystemExit(f"Espectro versionado ausente: {arquivo}")
    return ler_espectro(arquivo)


# ----------------------------------------------------------------------
# Integral, ruído e linha de base
# ----------------------------------------------------------------------
def integrar(v, tb, vmin=JANELA[0], vmax=JANELA[1], linha_de_base="nenhuma"):
    """Integral de T_B na janela e o que os canais fora dela dizem.

    linha_de_base = "nenhuma" usa a linha de base do levantamento.
    "constante" subtrai a média dos canais válidos fora da janela.
    """
    v = np.asarray(v, dtype=float)
    tb = np.asarray(tb, dtype=float)
    valido = np.isfinite(v) & np.isfinite(tb) & (np.abs(tb) < 1e10)
    dentro = valido & (v >= vmin) & (v <= vmax)
    fora = valido & ~dentro
    n = int(np.count_nonzero(dentro))
    if n < 2:
        raise SystemExit(f"janela [{vmin}, {vmax}] km/s sem canais válidos")
    n_fora = int(np.count_nonzero(fora))
    media_fora = float(np.mean(tb[fora])) if n_fora > 10 else float("nan")
    rms_fora = float(np.std(tb[fora])) if n_fora > 10 else float("nan")
    if linha_de_base == "constante":
        if not np.isfinite(media_fora):
            raise SystemExit("sem canais fora da janela para a linha de base")
        tb = tb - media_fora
    ordem = np.argsort(v[dentro])
    vv, tt = v[dentro][ordem], tb[dentro][ordem]
    integral = float(_trapz(tt, vv))
    dv = float(np.median(np.abs(np.diff(vv))))
    return {
        "integral": integral,
        "n_hi": C_COL * integral,
        "v": vv, "tb": tt,
        "n_canais": n,
        "n_validos": int(np.count_nonzero(valido)),
        "n_invalidos": int(v.size - np.count_nonzero(valido)),
        "v_valido": (float(v[valido].min()), float(v[valido].max())),
        "dv": dv,
        "tb_max": float(np.max(tt)),
        "n_fora": n_fora,
        "media_fora": media_fora,
        "rms_fora": rms_fora,
        # ruído propagado com canais independentes; a resolução de
        # 1.49 km/s contra 1.29 km/s de separação eleva este valor
        "sigma_int": rms_fora * dv * math.sqrt(n),
        # efeito de um resíduo constante de linha de base sobre a integral
        "vies_base": media_fora * dv * n,
        "linha_de_base": linha_de_base,
    }


# ----------------------------------------------------------------------
# Etapa 3: mapa de N_HI do próprio levantamento
# ----------------------------------------------------------------------
def ang2pix_ring(nside, lon_deg, lat_deg):
    """Índice HEALPix (RING) de uma direção. Górski et al. (2005)."""
    z = math.sin(math.radians(lat_deg))
    tt = math.radians(lon_deg % 360.0) / (0.5 * math.pi)
    za = abs(z)
    if za <= 2.0 / 3.0:
        t1 = nside * (0.5 + tt)
        t2 = nside * z * 0.75
        jp = int(math.floor(t1 - t2))
        jm = int(math.floor(t1 + t2))
        ir = nside + 1 + jp - jm
        kshift = 1 - (ir & 1)
        ip = ((jp + jm - nside + kshift + 1) // 2) % (4 * nside)
        return 2 * nside * (nside - 1) + (ir - 1) * 4 * nside + ip
    tp = tt - math.floor(tt)
    tmp = nside * math.sqrt(3.0 * (1.0 - za))
    jp = int(math.floor(tp * tmp))
    jm = int(math.floor((1.0 - tp) * tmp))
    ir = jp + jm + 1
    ip = int(math.floor(tt * ir)) % (4 * ir)
    if z > 0:
        return 2 * ir * (ir - 1) + ip
    return 12 * nside * nside - 2 * ir * (ir + 1) + ip


def nhi_do_mapa(caminho, glon, glat, raio_arcmin=5.0):
    """N_HI do mapa HEALPix do HI4PI (NHI_HPX.fits) numa direção.

    Devolve o pixel mais próximo e a média dos pixels a menos de
    raio_arcmin, que é o tamanho do pixel dos recortes CAR.
    """
    from astropy.io import fits

    with fits.open(caminho, memmap=True) as hdul:
        hdu = hdul[1]
        hdr = hdu.header
        if str(hdr.get("ORDERING", "")).strip().upper() != "RING":
            raise SystemExit("mapa de N_HI: esperado HEALPix em ordenação RING")
        if not str(hdr.get("COORDSYS", "")).strip().upper().startswith("G"):
            raise SystemExit("mapa de N_HI: esperado em coordenadas galácticas")
        nside = int(hdr["NSIDE"])
        tab = hdu.data
        k = ang2pix_ring(nside, glon, glat)
        if int(tab[k]["HPXINDEX"]) != k:
            raise SystemExit("mapa de N_HI: HPXINDEX não coincide com a linha")
        margem = raio_arcmin / 60.0 + 0.1
        k_a = ang2pix_ring(nside, 0.0, min(glat + margem, 90.0))
        k_b = ang2pix_ring(nside, 0.0, max(glat - margem, -90.0))
        ini = max(min(k_a, k_b) - 4 * nside, 0)
        fim = min(max(k_a, k_b) + 4 * nside, tab.shape[0])
        faixa = tab[ini:fim]
        lon = np.asarray(faixa["GLON"], dtype=float)
        lat = np.asarray(faixa["GLAT"], dtype=float)
        nhi = np.asarray(faixa["NHI"], dtype=float)
        dlon = (lon - glon + 180.0) % 360.0 - 180.0
        sep = np.hypot(dlon * math.cos(math.radians(glat)), lat - glat) * 60.0
        perto = sep <= raio_arcmin
        i0 = k - ini
        return {
            "nhi_pixel": float(nhi[i0]),
            "dist_arcmin": float(sep[i0]),
            "nhi_media": float(np.mean(nhi[perto])),
            "n_pixels": int(np.count_nonzero(perto)),
            "raio_arcmin": float(raio_arcmin),
        }


def escrever_gabarito_mapa(caminho, registros):
    cab = [
        "# N_HI do mapa do próprio HI4PI (NHI_HPX.fits) nas duas linhas de visada.",
        f"# Fonte: CDS J/A+A/594/A116, {DOI_DADOS}",
        "# nhi_pixel: pixel HEALPix mais próximo. nhi_media: média dos pixels",
        "# a menos de raio_arcmin da direção. Unidade: cm^-2.",
        "linha,glon_deg,glat_deg,nhi_pixel,dist_arcmin,nhi_media,n_pixels,raio_arcmin",
    ]
    linhas = [
        f"{r['linha']},{r['glon']:.4f},{r['glat']:.4f},{r['nhi_pixel']:.6e},"
        f"{r['dist_arcmin']:.2f},{r['nhi_media']:.6e},{r['n_pixels']},"
        f"{r['raio_arcmin']:.1f}"
        for r in registros
    ]
    Path(caminho).write_text("\n".join(cab + linhas) + "\n")


def ler_gabarito_mapa(caminho=None):
    caminho = Path(caminho) if caminho else DATA_DIR / GABARITO_MAPA
    if not caminho.exists():
        return {}
    saida = {}
    campos = None
    for texto in caminho.read_text().splitlines():
        if not texto.strip() or texto.startswith("#"):
            continue
        if campos is None:
            campos = texto.split(",")
            continue
        r = dict(zip(campos, texto.split(",")))
        saida[r["linha"]] = {
            "nhi_pixel": float(r["nhi_pixel"]),
            "dist_arcmin": float(r["dist_arcmin"]),
            "nhi_media": float(r["nhi_media"]),
            "n_pixels": int(r["n_pixels"]),
            "raio_arcmin": float(r["raio_arcmin"]),
        }
    return saida


def relatar_etapa3(n_hi, mapa, prefixo="  "):
    """Etapa 3: o que a comparação mostra e o que ela não testa."""
    r_pix = n_hi / mapa["nhi_pixel"]
    r_med = n_hi / mapa["nhi_media"]
    print(f"{prefixo}mapa do HI4PI, pixel mais próximo "
          f"({mapa['dist_arcmin']:.1f}'): {mapa['nhi_pixel']:.4e} cm^-2"
          f"   nosso/mapa = {r_pix:.4f}")
    print(f"{prefixo}mapa do HI4PI, média em {mapa['raio_arcmin']:.0f}' "
          f"({mapa['n_pixels']} pixels): {mapa['nhi_media']:.4e} cm^-2"
          f"   nosso/mapa = {r_med:.4f}")
    print(f"{prefixo}O mapa vem do mesmo cubo, com a mesma constante e no "
          "limite opticamente fino.")
    print(f"{prefixo}O acordo verifica a extração, a janela e as unidades. "
          "Não testa a opacidade.")
    return r_pix, r_med
