# Changelog

## 1.2.1

Versão que acompanha a Tabela 1, a Tabela 2 e a Figura 6 do manuscrito
ressubmetido. Os resultados numéricos permanecem os da `v1.2.0`.

- `verifica_hfs.py` imprime as seis linhas da Tabela 1 em um único bloco,
  na ordem do manuscrito: as cinco linhas de modelos e a experimental.
  As energias, frequências e os desvios arredondados não mudam.
- A explicação abaixo da tabela mostra por que os termos de Breit
  (+79,9 ppm) e radiativo (−96,2 ppm) podem superar individualmente o
  resíduo de +56 ppm e ainda assim se cancelar em parte.
- `scripts/valida_healpix.py` compara `ang2pix_ring` com `healpy.ang2pix`
  em seis valores de `NSIDE` de 64 a 2048. Para cada resolução, confere
  duas direções do artigo, 200 mil direções uniformes na esfera e 80 mil
  próximas da fronteira entre os ramos. A execução de referência não
  teve divergências. O teste é opcional e `requirements.txt` não muda.
- O README documenta a conferência HEALPix e o fluxo de depósito no
  Zenodo; `CITATION.cff` e `.zenodo.json` identificam a versão `1.2.1`.

## 1.2.0

Versão que gera a Tabela 1, a Tabela 2 e a Figura 6 do artigo revisto.

- Os dois espectros do artigo entram em `data/` (23 kB cada), com o eixo em m s^{-1} como no cubo. A Figura 6 e a Tabela 2 reproduzem-se sem baixar os recortes de 264 MB. Extraídos dos cubos ou lidos de `data/`, os espectros produzem as mesmas macros.
- Os dados passam a ser referidos pelo DOI do catálogo no CDS, `10.26093/cds/vizier.35940116`. O endereço `viz-bin/qcat` da versão anterior devolvia "Page unavailable" em 16 de dezembro de 2026.
- `C` adotado: 1.823 × 10^18, o da literatura e do mapa do HI4PI, em todos os roteiros. O valor calculado com g_e = 2, 1.8225 × 10^18, é impresso ao lado. Na versão 1.1 os roteiros usavam o calculado.
- Etapa 3 implementada: `--mapa-nhi` lê `NHI_HPX.fits`, e `data/nhi_mapa_hi4pi.csv` guarda os valores do mapa nas duas linhas de visada. Razão nosso/mapa: 0.999 e 0.985 no pixel mais próximo, 1.008 e 1.002 na média em 5'.
- `--linha-de-base {nenhuma, constante}`. O roteiro informa a média e o rms dos canais fora da janela, o ruído propagado e o resíduo de linha de base.
- `atividade_nhi.py --linha {plano, intermediaria}` reproduz as duas linhas da Tabela 2.
- `verifica_hfs.py` avalia os dois termos omitidos em forma fechada (Breit, +79.9 ppm; radiativo, -96.2 ppm), as duas linhas que eles acrescentam à Tabela 1 (+136 e +40 ppm) e o deslocamento de 16.8 km s^{-1} que o nu_0 derivado causaria.
- Com a janela [-180, 180] km s^{-1}, a linha (b) dá 261 K km s^{-1} e 4.75 × 10^20 cm^-2. Os valores 260 e 4.74 × 10^20 eram os da integral sobre o eixo inteiro.
- O título da Figura 6 traz as unidades de `C`, e os números da figura usam vírgula decimal, como o texto.
- `scripts/hi4pi.py` reúne o que os dois roteiros de dados tinham em duplicado.

## 1.1.1

Ricardo G. Oliveira e Caio Fábio Teixeira Correia saem de `CITATION.cff` e de `.zenodo.json`. A etiqueta a depositar é `v1.1.1`. A etiqueta `v1.1.0` conserva a lista anterior e não deve ser a versão publicada no Zenodo.

## 1.1.0

Correções da análise de HI pedidas na revisão.

- Leitura dos cubos com `astropy.io.fits` e WCS. Posição fora do tile interrompe o roteiro, sem recorte silencioso para a borda.
- `CUNIT3` decide a unidade do eixo. Frequência, se aparecer, entra pela convenção rádio.
- Canais inválidos (não finitos ou |T_B| > 10^10) são mascarados, não substituídos por zero.
- A integral e a hachura usam os mesmos canais, na janela explícita [-180, 180] km s^{-1}.
- `A_10` é calculado com g_e = 2. Os três roteiros usam o mesmo `C`. O valor 1.823 × 10^18 fica só como comparação.
- Cubo em `atividade_nhi.py` exige `--ra` e `--dec`. O acordo com o mapa de N_HI do levantamento é descrito como teste da implementação.
- Figura de orientação em azul `#1A528C`, distinta do laranja do rascunho Frontline.
