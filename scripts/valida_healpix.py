#!/usr/bin/env python3
"""Compara ang2pix_ring com healpy para as direções do artigo e amostras fixas.

Uso: python3 scripts/valida_healpix.py
Requer healpy somente para esta conferência; não lê o mapa FITS.
"""
import sys

import numpy as np

import hi4pi


NSIDES = (64, 128, 256, 512, 1024, 2048)
N_ESFERA = 200_000
N_FRONTEIRA = 80_000
SEMENTE = 20260429
FRONTEIRA = np.degrees(np.arcsin(2.0 / 3.0))


def amostras():
    """Direções galácticas, em graus, na ordem (longitude, latitude)."""
    direcoes = []
    for linha in hi4pi.LINHAS:
        espectro = hi4pi.obter_espectro(linha, fonte="espectros")
        direcoes.append(hi4pi.para_galacticas(espectro["ra"], espectro["dec"]))
    lon_artigo, lat_artigo = np.asarray(direcoes).T

    rng = np.random.default_rng(SEMENTE)
    lon_esfera = rng.uniform(0.0, 360.0, N_ESFERA)
    # Uniformidade em sen(b) dá uma amostra uniforme em ângulo sólido.
    lat_esfera = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, N_ESFERA)))
    lon_fronteira = rng.uniform(0.0, 360.0, N_FRONTEIRA)
    sinais = np.repeat([1.0, -1.0], N_FRONTEIRA // 2)
    lat_fronteira = sinais * (FRONTEIRA + rng.uniform(-0.5, 0.5, N_FRONTEIRA))
    return (
        ("linhas do artigo", lon_artigo, lat_artigo),
        ("amostra uniforme na esfera", lon_esfera, lat_esfera),
        ("vizinhança da fronteira entre ramos", lon_fronteira, lat_fronteira),
    )


def main():
    try:
        import healpy
    except ModuleNotFoundError as exc:
        if exc.name != "healpy":
            raise
        print("Conferência não executada: dependência opcional healpy ausente.",
              file=sys.stderr)
        print("Para executar: python3 -m pip install healpy", file=sys.stderr)
        return 0

    grupos = amostras()
    total = divergencias = 0
    print(f"healpy {healpy.__version__}; RING, coordenadas galácticas em graus.")
    for nside in NSIDES:
        n_erros = 0
        for nome, lon, lat in grupos:
            esperado = healpy.ang2pix(nside, lon, lat, nest=False, lonlat=True)
            obtido = np.fromiter(
                (hi4pi.ang2pix_ring(nside, float(l), float(b)) for l, b in zip(lon, lat)),
                dtype=np.int64, count=lon.size,
            )
            erros = np.flatnonzero(obtido != esperado)
            total += lon.size
            n_erros += erros.size
            if erros.size:
                i = int(erros[0])
                print(f"NSIDE={nside}, {nome}: primeira divergência em "
                      f"(l, b)=({lon[i]:.12f}, {lat[i]:.12f}); "
                      f"repositório={obtido[i]}, healpy={esperado[i]}.", file=sys.stderr)
        divergencias += n_erros
        print(f"NSIDE={nside:4d}: {sum(lon.size for _, lon, _ in grupos)} direções, "
              f"{n_erros} divergências.")
    print(f"Total: {total} comparações, {divergencias} divergências.")
    return int(divergencias != 0)


if __name__ == "__main__":
    sys.exit(main())
