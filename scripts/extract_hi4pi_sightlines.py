#!/usr/bin/env python3
"""
Extrai duas linhas de visada dos tiles HI4PI CAR e gera a figura dos
espectros do artigo.

  figuras/espectros_hi4pi.pdf              — gabarito (hachura = integral)
  figuras/espectros_hi4pi_orientacao.pdf   — o mesmo, com o que mudou em azul
  figuras/hi4pi_numeros.tex                — macros da tabela de N_HI

A integral e a hachura usam os mesmos canais, dentro da janela explícita
[-180, 180] km/s. Canais inválidos são mascarados, não zerados. A posição
sai do WCS do astropy; o eixo espectral respeita CUNIT3.

Uso (a partir da raiz do repositório):
    python3 scripts/extract_hi4pi_sightlines.py
    python3 scripts/extract_hi4pi_sightlines.py --data-dir /caminho/para/cubos

Requer: numpy, matplotlib, astropy.
Cubos: CAR_D14.fits e CAR_D09.fits (HI4PI, CDS J/A+A/594/A116, CUBES/EQ2000).
Pasta: ./data, HI4PI_DATA_DIR ou --data-dir.
"""
from __future__ import annotations

import argparse
import math
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import C_COL, C_LIGHT, NU0  # noqa: E402

_trapz = getattr(np, "trapezoid", None) or np.trapz
REPO_ROOT = Path(__file__).resolve().parents[1]
CDS_CUBES = (
    "https://cdsarc.cds.unistra.fr/viz-bin/qcat?J/A+A/594/A116"
    " (CUBES/EQ2000)"
)
WINDOW = (-180.0, 180.0)
# Azul de orientação. Distinto do laranja (214, 111, 0) do rascunho Frontline.
AZUL = "#1A528C"

SIGHTLINES = [
    ("CAR_D14.fits", 276.42, -12.33, "(a) plano galáctico", "plano"),
    ("CAR_D09.fits", 170.00, -15.00, "(b) latitude intermediária", "halo"),
]


def eq_to_gal(ra_deg, dec_deg):
    a_gp = math.radians(192.85948)
    d_gp = math.radians(27.12825)
    l_ncp = math.radians(122.93192)
    a = math.radians(ra_deg)
    d = math.radians(dec_deg)
    sin_b = (
        math.sin(d) * math.sin(d_gp)
        + math.cos(d) * math.cos(d_gp) * math.cos(a - a_gp)
    )
    b = math.asin(max(-1.0, min(1.0, sin_b)))
    y = math.cos(d) * math.sin(a - a_gp)
    x = (
        math.sin(d) * math.cos(d_gp)
        - math.cos(d) * math.sin(d_gp) * math.cos(a - a_gp)
    )
    l = (math.degrees(l_ncp - math.atan2(y, x))) % 360.0
    return l, math.degrees(b)


def velocidade_kms(spec, hdr):
    """Eixo espectral -> km/s. Lê CUNIT3; frequência usa a convenção rádio."""
    ctype = str(hdr.get("CTYPE3", "")).upper()
    cunit = str(hdr.get("CUNIT3", "m/s")).strip() or "m/s"
    unit = u.Unit(cunit)
    spec = np.asarray(spec, dtype=float)
    if "FREQ" in ctype:
        nu = (spec * unit).to(u.Hz).value
        return C_LIGHT * (NU0 - nu) / NU0 / 1e3
    return (spec * unit).to(u.km / u.s).value


def extract(tile, ra, dec, data_dir: Path, vmin, vmax):
    path = data_dir / tile
    with fits.open(path, memmap=True) as hdul:
        hdr = hdul[0].header
        cube = hdul[0].data
        if cube is None or cube.ndim != 3:
            raise SystemExit(f"{tile}: esperado cubo 3D no HDU 0")
        nv, ny, nx = cube.shape
        cel = WCS(hdr).celestial
        x, y = cel.world_to_pixel_values(ra, dec)
        i, j = int(np.rint(x)), int(np.rint(y))
        if not (0 <= i < nx and 0 <= j < ny):
            raise SystemExit(
                f"{tile}: RA={ra}, Dec={dec} cai fora do tile "
                f"(pixel {i}, {j}; grade {nx} x {ny}). "
                "A posição não é recortada para a borda."
            )
        tb = np.array(cube[:, j, i], dtype=float)
        wcs = WCS(hdr)
        world = wcs.pixel_to_world_values(
            np.full(nv, float(i)),
            np.full(nv, float(j)),
            np.arange(nv, dtype=float),
        )
        spec = np.asarray(world[2], dtype=float)
        ra_pix, dec_pix = cel.pixel_to_world_values(i, j)

    v = velocidade_kms(spec, hdr)
    invalido = ~np.isfinite(tb) | (np.abs(tb) > 1e10)
    n_bad = int(np.count_nonzero(invalido))
    tb = np.where(invalido, np.nan, tb)

    janela = np.isfinite(v) & np.isfinite(tb) & (v >= vmin) & (v <= vmax)
    if int(np.count_nonzero(janela)) < 2:
        raise SystemExit(f"{tile}: janela [{vmin}, {vmax}] km/s sem canais válidos")
    ordem = np.argsort(v[janela])
    integ = float(_trapz(tb[janela][ordem], v[janela][ordem]))

    fora = np.isfinite(tb) & ((v < vmin) | (v > vmax))
    rms = float(np.std(tb[fora])) if int(np.count_nonzero(fora)) > 10 else float("nan")
    l, b = eq_to_gal(float(ra_pix), float(dec_pix))
    tb_max = float(np.nanmax(tb[janela]))
    return {
        "tile": tile,
        "ra": float(ra_pix),
        "dec": float(dec_pix),
        "l": l,
        "b": b,
        "v": v,
        "tb": tb,
        "janela": janela,
        "n_hi": C_COL * integ,
        "integral": integ,
        "tb_max": tb_max,
        "n_bad": n_bad,
        "rms": rms,
        "cunit": str(hdr.get("CUNIT3", "")),
        "ctype": str(hdr.get("CTYPE3", "")),
    }


def sci_tex(x):
    coef, exp = f"{x:.2e}".split("e")
    return rf"{coef.replace('.', '{,}')}\times10^{{{int(exp)}}}"


def deg_tex(x, nd=2):
    return f"{x:.{nd}f}".replace(".", "{,}")


def fmt_sci_math(x, nd=2):
    coef, exp = f"{x:.{nd}e}".split("e")
    return rf"{coef}\times 10^{{{int(exp)}}}"


def save_figure(fig, pdf_path: Path):
    """PDF vetorial (Type 42). Requer apenas matplotlib."""
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_path, format="pdf", facecolor="white", edgecolor="none")
    print(f"  pdf {pdf_path}")


def plot_espectros(results, pdf_path: Path, vmin, vmax, orientar=False):
    """Dois painéis. A hachura usa exatamente os canais da integral."""
    plt.rcParams.update({
        "font.size": 9,
        "axes.labelsize": 10,
        "mathtext.fontset": "cm",
    })
    fig, axes = plt.subplots(2, 1, figsize=(5.7, 5.2), sharex=True)
    hatches = ["///", r"\\\\"]
    faces = ["#d9d9d9", "#cfcfcf"]
    c_txt = fmt_sci_math(C_COL, nd=4)

    for ax, r, hatch, face in zip(axes, results, hatches, faces):
        vv = r["v"][r["janela"]]
        tt = r["tb"][r["janela"]]
        ordem = np.argsort(vv)
        vv, tt = vv[ordem], tt[ordem]

        ax.fill_between(
            vv, 0.0, tt,
            hatch=hatch, facecolor=face, edgecolor="0.35",
            linewidth=0.4, alpha=1.0,
            label=r"área $=\int T_B\,\mathrm{d}v$",
        )
        ax.plot(vv, tt, color="black", lw=1.2)
        ax.axhline(0.0, color="0.5", lw=0.4)

        caixa = (
            r"$\int T_B\,\mathrm{d}v="
            + fmt_sci_math(r["integral"])
            + r"\,\mathrm{K\,km\,s^{-1}}$"
            + "\n"
            + r"$N_{\mathrm{HI}}="
            + fmt_sci_math(r["n_hi"])
            + r"\,\mathrm{cm^{-2}}$"
        )
        borda = AZUL if orientar else "0.25"
        ax.text(
            0.99, 0.96, caixa,
            transform=ax.transAxes, ha="right", va="top",
            fontsize=8, linespacing=1.4, color=AZUL if orientar else "black",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white",
                      edgecolor=borda, linewidth=0.9),
            clip_on=True, zorder=5,
        )
        if orientar:
            ax.axvline(vmin, color=AZUL, lw=0.7, ls="--")
            ax.axvline(vmax, color=AZUL, lw=0.7, ls="--")
            ax.text(
                0.02, 0.62,
                "janela explícita\nhachura = integral",
                transform=ax.transAxes, ha="left", va="top",
                fontsize=7.5, color=AZUL,
            )
        ax.set_ylabel(r"$T_B$ [K]")
        ax.set_xlim(vmin, vmax)
        ax.set_ylim(0.0, max(1.28 * r["tb_max"], 1.0))
        ax.text(0.02, 0.96, r["label"], transform=ax.transAxes,
                ha="left", va="top", fontsize=9, fontweight="bold")
        ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86),
                  frameon=False, fontsize=7.5, handlelength=1.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[-1].set_xlabel(r"$v$ [km s$^{-1}$]")
    razao = results[0]["n_hi"] / results[1]["n_hi"]
    titulo = (
        r"$N_{\mathrm{HI}}=\mathcal{C}\int T_B\,\mathrm{d}v$  "
        rf"($\mathcal{{C}}={c_txt}$)  ·  "
        rf"razão (a)/(b)$={razao:.0f}$"
    )
    fig.suptitle(titulo, fontsize=9, y=0.995, color=AZUL if orientar else "black")
    fig.tight_layout(rect=(0.01, 0.01, 0.99, 0.96))
    save_figure(fig, pdf_path)
    plt.close(fig)


def resolve_data_dir(cli: Path | None) -> Path:
    if cli is not None:
        return cli.expanduser().resolve()
    env = os.environ.get("HI4PI_DATA_DIR")
    if env:
        return Path(env).expanduser().resolve()
    return (REPO_ROOT / "data").resolve()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=None,
                        help="pasta com CAR_D14.fits e CAR_D09.fits")
    parser.add_argument("--out-dir", type=Path, default=None,
                        help="pasta de saída (default: ./figuras)")
    parser.add_argument("--vmin", type=float, default=WINDOW[0])
    parser.add_argument("--vmax", type=float, default=WINDOW[1])
    args = parser.parse_args()
    data_dir = resolve_data_dir(args.data_dir)
    out_dir = (args.out_dir or (REPO_ROOT / "figuras")).expanduser().resolve()

    missing = [tile for tile, *_ in SIGHTLINES if not (data_dir / tile).exists()]
    if missing:
        sys.exit(
            f"Tiles HI4PI ausentes em {data_dir}: {', '.join(missing)}\n"
            f"Baixe os cubos equatoriais CAR em {CDS_CUBES}\n"
            "e coloque-os nessa pasta, ou passe --data-dir / HI4PI_DATA_DIR."
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    results = []
    for tile, ra, dec, label, _key in SIGHTLINES:
        print(f"lendo {tile} ...")
        r = extract(tile, ra, dec, data_dir, args.vmin, args.vmax)
        r["label"] = label
        results.append(r)
        print(
            f"  CTYPE3={r['ctype']} CUNIT3={r['cunit']}"
            f"  canais mascarados={r['n_bad']}"
            f"  rms fora da janela={r['rms']:.4f} K"
        )
        print(
            f"  RA={r['ra']:.2f} Dec={r['dec']:.2f}"
            f"  l={r['l']:.1f} b={r['b']:.1f}"
            f"  int={r['integral']:.1f} K km/s  N_HI={r['n_hi']:.3e}"
            f"  Tmax={r['tb_max']:.2f} K"
            f"  janela=[{args.vmin:.0f}, {args.vmax:.0f}] km/s"
        )

    plot_espectros(results, out_dir / "espectros_hi4pi.pdf",
                   args.vmin, args.vmax, orientar=False)
    plot_espectros(results, out_dir / "espectros_hi4pi_orientacao.pdf",
                   args.vmin, args.vmax, orientar=True)

    r0, r1 = results[0], results[1]
    macros = [
        r"% gerado por scripts/extract_hi4pi_sightlines.py --- nao editar a mao",
        rf"% C = {C_COL:.6e}  janela [{args.vmin:.0f}, {args.vmax:.0f}] km/s",
        r"% hachura e integral usam os mesmos canais; invalidos mascarados",
        r"\providecommand{\NhiPlano}{" + sci_tex(r0["n_hi"]) + "}",
        r"\providecommand{\IntPlano}{" + sci_tex(r0["integral"]) + "}",
        r"\providecommand{\TbPlano}{" + f"{r0['tb_max']:.0f}" + "}",
        r"\providecommand{\LonPlano}{" + deg_tex(r0["l"], 1) + "}",
        r"\providecommand{\LatPlano}{" + deg_tex(r0["b"], 1) + "}",
        r"\providecommand{\RaPlano}{" + deg_tex(r0["ra"], 2) + "}",
        r"\providecommand{\DecPlano}{" + deg_tex(r0["dec"], 2) + "}",
        r"\providecommand{\NhiHalo}{" + sci_tex(r1["n_hi"]) + "}",
        r"\providecommand{\IntHalo}{" + f"{r1['integral']:.0f}" + "}",
        r"\providecommand{\TbHalo}{" + deg_tex(r1["tb_max"], 1) + "}",
        r"\providecommand{\LonHalo}{" + deg_tex(r1["l"], 1) + "}",
        r"\providecommand{\LatHalo}{" + deg_tex(r1["b"], 1) + "}",
        r"\providecommand{\RaHalo}{" + deg_tex(r1["ra"], 2) + "}",
        r"\providecommand{\DecHalo}{" + deg_tex(r1["dec"], 2) + "}",
        r"\providecommand{\RazaoNhi}{" + f"{r0['n_hi']/r1['n_hi']:.0f}" + "}",
        r"\providecommand{\VminJanela}{" + f"{args.vmin:.0f}" + "}",
        r"\providecommand{\VmaxJanela}{" + f"{args.vmax:.0f}" + "}",
        r"% conversao equatorial independente (J2000)",
        r"\providecommand{\RaPlanoConv}{276{,}41}",
        r"\providecommand{\DecPlanoConv}{-12{,}37}",
        r"\providecommand{\RaHaloConv}{170{,}01}",
        r"\providecommand{\DecHaloConv}{-14{,}99}",
    ]
    (out_dir / "hi4pi_numeros.tex").write_text("\n".join(macros) + "\n")
    print("escrito", out_dir / "hi4pi_numeros.tex")


if __name__ == "__main__":
    main()
