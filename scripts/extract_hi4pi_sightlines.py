#!/usr/bin/env python3
"""
Gera a figura dos espectros e a tabela de N_HI do artigo, a partir das duas
linhas de visada do HI4PI.

  figuras/espectros_hi4pi.pdf              — gabarito (hachura = integral)
  figuras/espectros_hi4pi_orientacao.pdf   — o mesmo, com o que mudou em azul
  figuras/hi4pi_numeros.tex                — macros da tabela de N_HI

Os dois espectros acompanham o repositório em data/, de modo que a figura e
a tabela se reproduzem sem baixar nada. Com os recortes CAR_D14.fits e
CAR_D09.fits em data/ (ou --data-dir, ou HI4PI_DATA_DIR), a extração parte
dos cubos e --salvar-espectros regrava os arquivos de data/.

A integral e a hachura usam os mesmos canais, na janela [-180, 180] km/s.
Canais inválidos são mascarados. A posição vem do WCS e a unidade do eixo
vem de CUNIT3.

Uso (a partir da raiz do repositório):
    python3 scripts/extract_hi4pi_sightlines.py
    python3 scripts/extract_hi4pi_sightlines.py --data-dir /caminho/dos/cubos
    python3 scripts/extract_hi4pi_sightlines.py --mapa-nhi /caminho/NHI_HPX.fits

Requer: numpy, matplotlib, astropy.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from constantes import C_COL  # noqa: E402
import hi4pi  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
# Azul de orientação. Distinto do laranja (214, 111, 0) do manuscrito.
AZUL = "#1A528C"


def sci_tex(x):
    coef, exp = f"{x:.2e}".split("e")
    return rf"{coef.replace('.', '{,}')}\times10^{{{int(exp)}}}"


def deg_tex(x, nd=2):
    return f"{x:.{nd}f}".replace(".", "{,}")


def fmt_sci_math(x, nd=2):
    """Notação científica para o mathtext, com vírgula decimal."""
    coef, exp = f"{x:.{nd}e}".split("e")
    coef = coef.replace(".", "{,}")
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
    c_txt = fmt_sci_math(C_COL, nd=3)

    for ax, r, hatch, face in zip(axes, results, hatches, faces):
        vv, tt = r["v"], r["tb"]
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
        ax.text(
            0.94 if orientar else 0.985, 0.95, caixa,
            transform=ax.transAxes, ha="right", va="top",
            fontsize=8, linespacing=1.4, color=AZUL if orientar else "black",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white",
                      edgecolor=AZUL if orientar else "0.25", linewidth=0.9),
            zorder=5,
        )
        if orientar:
            ax.axvline(vmin, color=AZUL, lw=0.9, ls="--")
            ax.axvline(vmax, color=AZUL, lw=0.9, ls="--")
            ax.text(
                0.06, 0.62,
                "janela explícita\nhachura = integral",
                transform=ax.transAxes, ha="left", va="top",
                fontsize=7.5, color=AZUL,
            )
        ax.set_ylabel(r"$T_B$ [K]")
        folga = 0.04 * (vmax - vmin) if orientar else 0.0
        ax.set_xlim(vmin - folga, vmax + folga)
        ax.set_ylim(0.0, max(1.28 * r["tb_max"], 1.0))
        x0 = 0.06 if orientar else 0.02
        ax.text(x0, 0.96, r["rotulo"], transform=ax.transAxes,
                ha="left", va="top", fontsize=9, fontweight="bold")
        ax.legend(loc="upper left", bbox_to_anchor=(x0 - 0.02, 0.86),
                  frameon=False, fontsize=7.5, handlelength=1.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[-1].set_xlabel(r"$v_{\mathrm{LSR}}$ [km s$^{-1}$]")
    razao = results[0]["n_hi"] / results[1]["n_hi"]
    titulo = (
        r"$N_{\mathrm{HI}}=\mathcal{C}\int T_B\,\mathrm{d}v$,  "
        rf"$\mathcal{{C}}={c_txt}"
        r"\ \mathrm{cm^{-2}\,(K\,km\,s^{-1})^{-1}}$  ·  "
        rf"razão (a)/(b)$={razao:.0f}$"
    )
    fig.suptitle(titulo, fontsize=9, y=0.975,
                 color=AZUL if orientar else "black")
    fig.tight_layout(rect=(0.01, 0.01, 0.99, 0.96))
    fig.subplots_adjust(top=0.915)
    save_figure(fig, pdf_path)
    plt.close(fig)


def resolve_data_dir(cli: Path | None) -> Path:
    if cli is not None:
        return cli.expanduser().resolve()
    env = os.environ.get("HI4PI_DATA_DIR")
    if env:
        return Path(env).expanduser().resolve()
    return hi4pi.DATA_DIR


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, default=None,
                        help="pasta com CAR_D14.fits e CAR_D09.fits")
    parser.add_argument("--out-dir", type=Path, default=None,
                        help="pasta de saída (default: ./figuras)")
    parser.add_argument("--fonte", choices=("auto", "cubos", "espectros"),
                        default="auto",
                        help="auto usa os cubos se estiverem em --data-dir; "
                             "senão, os espectros versionados em data/")
    parser.add_argument("--salvar-espectros", action="store_true",
                        help="regrava data/espectro_*.csv a partir dos cubos")
    parser.add_argument("--vmin", type=float, default=hi4pi.JANELA[0])
    parser.add_argument("--vmax", type=float, default=hi4pi.JANELA[1])
    parser.add_argument("--linha-de-base", choices=("nenhuma", "constante"),
                        default="nenhuma",
                        help="nenhuma mantém a linha de base do levantamento; "
                             "constante subtrai a média fora da janela")
    parser.add_argument("--mapa-nhi", type=Path, default=None,
                        help="NHI_HPX.fits do HI4PI, para a Etapa 3")
    args = parser.parse_args()
    data_dir = resolve_data_dir(args.data_dir)
    out_dir = (args.out_dir or (REPO_ROOT / "figuras")).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    results = []
    for linha, info in hi4pi.LINHAS.items():
        esp = hi4pi.obter_espectro(linha, data_dir, args.fonte)
        do_cubo = esp["origem"].lower().endswith(".fits")
        if args.salvar_espectros:
            if not do_cubo:
                sys.exit("--salvar-espectros exige os cubos (--data-dir).")
            destino = hi4pi.DATA_DIR / info["arquivo"]
            hi4pi.escrever_espectro(destino, linha, esp)
            print(f"  espectro gravado em {destino}")
        v = hi4pi.velocidade_kms(esp["eixo"], esp["ctype"], esp["cunit"])
        r = hi4pi.integrar(v, esp["tb"], args.vmin, args.vmax,
                           args.linha_de_base)
        r["linha"] = linha
        r["rotulo"] = info["rotulo"]
        r["ra"], r["dec"] = esp["ra"], esp["dec"]
        r["glon"], r["glat"] = hi4pi.para_galacticas(esp["ra"], esp["dec"])
        results.append(r)
        print(f"{info['rotulo']}  [{esp['origem']}]")
        print(f"  CTYPE3={esp['ctype']} CUNIT3={esp['cunit']}"
              f"  pixel=({esp['pixel_x']}, {esp['pixel_y']})"
              f"  RA={r['ra']:.2f} Dec={r['dec']:.2f}"
              f"  l={r['glon']:.1f} b={r['glat']:.1f}")
        print(f"  canais válidos {r['n_validos']} de "
              f"{r['n_validos'] + r['n_invalidos']}"
              f" ({r['v_valido'][0]:.0f} a {r['v_valido'][1]:.0f} km/s);"
              f" mascarados {r['n_invalidos']}")
        print(f"  janela [{args.vmin:.0f}, {args.vmax:.0f}] km/s:"
              f" {r['n_canais']} canais de {r['dv']:.2f} km/s;"
              f" linha de base: {r['linha_de_base']}")
        print(f"  int={r['integral']:.1f} K km/s  N_HI={r['n_hi']:.3e} cm^-2"
              f"  Tmax={r['tb_max']:.2f} K")
        print(f"  fora da janela ({r['n_fora']} canais):"
              f" média={r['media_fora'] * 1e3:+.1f} mK"
              f" rms={r['rms_fora'] * 1e3:.0f} mK")
        print(f"  ruído propagado={r['sigma_int']:.2f} K km/s"
              f" ({r['sigma_int'] / r['integral'] * 100:.3f} %);"
              f" resíduo de linha de base={r['vies_base']:+.2f} K km/s"
              f" ({r['vies_base'] / r['integral'] * 100:+.3f} %)")

    # Etapa 3: mapa de N_HI do próprio levantamento
    gabarito = hi4pi.DATA_DIR / hi4pi.GABARITO_MAPA
    if args.mapa_nhi is not None:
        registros = []
        for r in results:
            m = hi4pi.nhi_do_mapa(args.mapa_nhi, r["glon"], r["glat"])
            registros.append({"linha": r["linha"], "glon": r["glon"],
                              "glat": r["glat"], **m})
        hi4pi.escrever_gabarito_mapa(gabarito, registros)
        print(f"  valores do mapa gravados em {gabarito}")
    mapas = hi4pi.ler_gabarito_mapa(gabarito)
    if mapas:
        print("Etapa 3, verificação de implementação:")
        for r in results:
            if r["linha"] in mapas:
                print(f" {r['rotulo']}")
                r["razao_pixel"], r["razao_media"] = hi4pi.relatar_etapa3(
                    r["n_hi"], mapas[r["linha"]], prefixo="   ")

    plot_espectros(results, out_dir / "espectros_hi4pi.pdf",
                   args.vmin, args.vmax, orientar=False)
    plot_espectros(results, out_dir / "espectros_hi4pi_orientacao.pdf",
                   args.vmin, args.vmax, orientar=True)

    r0, r1 = results[0], results[1]

    def pct(x, nd):
        return f"{x:.{nd}f}".replace(".", "{,}")

    macros = [
        r"% gerado por scripts/extract_hi4pi_sightlines.py --- nao editar a mao",
        rf"% C = {C_COL:.4e}  janela [{args.vmin:.0f}, {args.vmax:.0f}] km/s"
        rf"  linha de base: {args.linha_de_base}",
        r"% hachura e integral usam os mesmos canais; invalidos mascarados",
        r"\providecommand{\NhiPlano}{" + sci_tex(r0["n_hi"]) + "}",
        r"\providecommand{\IntPlano}{" + sci_tex(r0["integral"]) + "}",
        r"\providecommand{\TbPlano}{" + f"{r0['tb_max']:.0f}" + "}",
        r"\providecommand{\LonPlano}{" + deg_tex(r0["glon"], 1) + "}",
        r"\providecommand{\LatPlano}{" + deg_tex(r0["glat"], 1) + "}",
        r"\providecommand{\RaPlano}{" + deg_tex(r0["ra"], 2) + "}",
        r"\providecommand{\DecPlano}{" + deg_tex(r0["dec"], 2) + "}",
        r"\providecommand{\NhiHalo}{" + sci_tex(r1["n_hi"]) + "}",
        r"\providecommand{\IntHalo}{" + f"{r1['integral']:.0f}" + "}",
        r"\providecommand{\TbHalo}{" + deg_tex(r1["tb_max"], 1) + "}",
        r"\providecommand{\LonHalo}{" + deg_tex(r1["glon"], 1) + "}",
        r"\providecommand{\LatHalo}{" + deg_tex(r1["glat"], 1) + "}",
        r"\providecommand{\RaHalo}{" + deg_tex(r1["ra"], 2) + "}",
        r"\providecommand{\DecHalo}{" + deg_tex(r1["dec"], 2) + "}",
        r"\providecommand{\RazaoNhi}{" + f"{r0['n_hi'] / r1['n_hi']:.0f}" + "}",
        r"% janela, canais e ruido",
        r"\providecommand{\VminJanela}{" + f"{args.vmin:.0f}" + "}",
        r"\providecommand{\VmaxJanela}{" + f"{args.vmax:.0f}" + "}",
        r"\providecommand{\NCanaisJanela}{" + f"{r0['n_canais']}" + "}",
        r"\providecommand{\NCanaisValidos}{" + f"{r0['n_validos']}" + "}",
        r"\providecommand{\RmsPlano}{" + f"{r0['rms_fora'] * 1e3:.0f}" + "}",
        r"\providecommand{\RmsHalo}{" + f"{r1['rms_fora'] * 1e3:.0f}" + "}",
        r"\providecommand{\RuidoPlano}{"
        + pct(r0["sigma_int"] / r0["integral"] * 100, 3) + "}",
        r"\providecommand{\RuidoHalo}{"
        + pct(r1["sigma_int"] / r1["integral"] * 100, 1) + "}",
    ]
    if "razao_media" in r0 and "razao_media" in r1:
        macros += [
            r"% Etapa 3: nosso N_HI / mapa do HI4PI",
            r"\providecommand{\RazaoMapaPlano}{" + pct(r0["razao_media"], 3) + "}",
            r"\providecommand{\RazaoMapaHalo}{" + pct(r1["razao_media"], 3) + "}",
        ]
    (out_dir / "hi4pi_numeros.tex").write_text("\n".join(macros) + "\n")
    print("escrito", out_dir / "hi4pi_numeros.tex")


if __name__ == "__main__":
    main()
