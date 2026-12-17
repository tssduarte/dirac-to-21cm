# dirac-to-21cm

Da equação de Dirac à densidade em coluna de HI: derivação da linha de 21 cm e
aplicação a espectros públicos do HI4PI.

Roteiros que reproduzem os resultados numéricos e a figura observacional de

> Costa Neto *et al.*, *Da equação de Dirac à linha de 21 cm: um percurso
> didático da teoria relativística à radioastronomia*. Submetido à Revista
> Brasileira de Ensino de Física.

A versão `v1.2.1` é a que acompanha o artigo ressubmetido. Ela imprime a
Tabela 1 na ordem do manuscrito e reproduz a Tabela 2 e a Figura 6,
com os mesmos resultados numéricos da `v1.2.0`.

## Como citar

Cite o artigo. Para referir-se ao código em si, use também este repositório.
A lista de autores do código está em `CITATION.cff` (a mesma de `.zenodo.json`).

```bibtex
@software{dirac21cm,
  title   = {dirac-to-21cm: da equação de Dirac à densidade em coluna de HI},
  year    = {2026},
  version = {1.2.1},
  url     = {https://github.com/tssduarte/dirac-to-21cm/tree/v1.2.1}
}
```

## Roteiros

| Arquivo | O que reproduz |
|---|---|
| `scripts/verifica_hfs.py` | $\Delta E_{\mathrm{hfs}}$ (Tabela 1), os dois termos omitidos em forma fechada, $A_{10}$ e $\mathcal{C}$, a partir de constantes CODATA |
| `scripts/atividade_nhi.py` | as etapas da atividade (Seção 7), para o perfil sintético, para as duas linhas de visada do artigo ou para outro ponto de um cubo |
| `scripts/extract_hi4pi_sightlines.py` | Figura 6 e Tabela 2 |
| `scripts/hi4pi.py` | leitura, janela, máscara, ruído e comparação com o mapa, comuns aos dois roteiros de dados |
| `scripts/constantes.py` | $A_{10}$ calculado ($g_e=2$) e o valor único de $\mathcal{C}$ |
| `scripts/valida_healpix.py` | conferência opcional do índice HEALPix contra `healpy` |

## Uso

```bash
git clone https://github.com/tssduarte/dirac-to-21cm.git
cd dirac-to-21cm
git switch --detach v1.2.1
python3 -m pip install -r requirements.txt

python3 scripts/verifica_hfs.py                      # Tabela 1, A_10 e C
python3 scripts/atividade_nhi.py --demo              # perfil sintético
python3 scripts/atividade_nhi.py --linha plano       # linha (a) da Tabela 2
python3 scripts/atividade_nhi.py --linha intermediaria   # linha (b)
python3 scripts/extract_hi4pi_sightlines.py          # Figura 6 e Tabela 2
```

Nenhum desses comandos exige baixar dados. `verifica_hfs.py` não depende de
dados externos e roda em segundos. O modo `--demo` usa um perfil sintético e
serve para auditar o encadeamento de unidades.

## Dados do HI4PI

Os dois espectros usados no artigo acompanham o repositório:

| Arquivo | Linha de visada | Origem |
|---|---|---|
| `data/espectro_plano.csv` | (a) $(l,b)=(19{,}0^\circ, 0{,}0^\circ)$ | recorte `CAR_D14.fits`, pixel (56, 224) |
| `data/espectro_latitude_intermediaria.csv` | (b) $(272{,}4^\circ, 42{,}4^\circ)$ | recorte `CAR_D09.fits`, pixel (133, 192) |

Cada arquivo tem 23 kB e traz os 933 canais do cubo, com o cabeçalho de
proveniência. Os índices de pixel contam a partir de zero. O eixo espectral está como o cubo o distribui, em m s⁻¹
(`CTYPE3 = VRAD`), e não em km s⁻¹: a conversão continua a ser tarefa de
quem usa o dado. Os 143 canais sem dado aparecem como `nan`.

Os cubos não entram no repositório. Cada recorte tem 264 MB, acima do limite
de 100 MB por arquivo do GitHub. São produtos públicos do levantamento HI4PI,
distribuídos pelo CDS no catálogo J/A+A/594/A116, pasta `CUBES/EQ2000`:

<https://doi.org/10.26093/cds/vizier.35940116>

Para refazer a extração a partir deles, coloque `CAR_D14.fits` e
`CAR_D09.fits` em `data/` (ou use `--data-dir`, ou `HI4PI_DATA_DIR`):

```bash
python3 scripts/extract_hi4pi_sightlines.py --fonte cubos
python3 scripts/extract_hi4pi_sightlines.py --fonte cubos --salvar-espectros
```

A segunda forma regrava os dois arquivos de `data/`. Os espectros versionados
coincidem com os cubos em $5\times10^{-7}$ K, e as duas origens produzem as
mesmas macros em `figuras/hi4pi_numeros.tex`.

Ao usar esses dados, cite HI4PI Collaboration (2016), A&A 594, A116.

## Janela, linha de base e ruído

A integral e a hachura da figura usam os mesmos canais, na janela
$[-180, 180]$ km s⁻¹ (`--vmin`, `--vmax`), que contém 279 canais. Dos 933
canais de cada recorte, 790 são válidos, entre $-518$ e $+499$ km s⁻¹.

A linha de base é a do levantamento (`--linha-de-base nenhuma`). O roteiro
mede, nos 511 canais válidos fora da janela, a média e o rms:

| Linha | média fora da janela | rms | ruído propagado | resíduo de linha de base |
|---|---|---|---|---|
| (a) plano | $+2{,}8$ mK | 83 mK | 1,80 K km s⁻¹ (0,015 %) | $+1{,}0$ K km s⁻¹ (0,008 %) |
| (b) latitude intermediária | $-0{,}9$ mK | 45 mK | 0,96 K km s⁻¹ (0,37 %) | $-0{,}3$ K km s⁻¹ (0,12 %) |

O ruído propagado é $\sigma_{\mathrm{rms}}\,\Delta v\,\sqrt{N}$ e supõe canais
independentes. A resolução de 1,49 km s⁻¹, maior que a separação de
1,29 km s⁻¹, eleva esse valor. `--linha-de-base constante` subtrai a média
fora da janela e desloca a integral pelo resíduo da última coluna.

## Etapa 3: comparação com o mapa do HI4PI

O mapa de $N_{\mathrm{HI}}$ do levantamento (`NHI_HPX.fits`, 604 MB, no mesmo
catálogo do CDS) é lido com `--mapa-nhi`. Os valores do mapa nas duas linhas
de visada estão em `data/nhi_mapa_hi4pi.csv`, de modo que a comparação roda
sem o mapa:

| Linha | nosso / mapa, pixel mais próximo | nosso / mapa, média em 5′ |
|---|---|---|
| (a) plano | 0,999 | 1,008 |
| (b) latitude intermediária | 0,985 | 1,002 |

O mapa é construído do mesmo cubo, com a mesma constante e no limite
opticamente fino. O acordo verifica a extração, a janela e as unidades. Não
testa a opacidade, que exige absorção contra uma fonte de contínuo.

### Conferência opcional do índice HEALPix

O mapa usa o ordenamento RING. O repositório calcula o índice do pixel
que contém a direção em `ang2pix_ring`, para que a atividade não dependa de
`healpy`. Ao ler o mapa FITS, `nhi_do_mapa` verifica também se o índice
calculado coincide com a coluna `HPXINDEX` da linha consultada.

```bash
python3 -m pip install healpy
python3 scripts/valida_healpix.py
```

O script compara com `healpy.ang2pix` em cada `NSIDE` de 64 a 2048
(potências de dois): as duas direções do artigo, 200 mil direções uniformes
na esfera e 80 mil a até 0,5° dos limites entre os ramos, em
$|b|\simeq 41{,}810^\circ$. Com a semente fixa do roteiro e `healpy` 1.20.1,
foram 1.680.012 comparações sem divergências. O teste não requer o mapa
FITS e `healpy` não faz parte das dependências da atividade.

## Convenção de velocidade e constante

O eixo espectral segue a **convenção rádio**,

$$v = c\,(\nu_0-\nu)/\nu_0,$$

a mesma adotada pelo HI4PI e distinta da convenção óptica
$v = c\,(\nu_0-\nu)/\nu$. Os recortes CAR já trazem a velocidade radial, em
m s⁻¹. Os roteiros leem `CUNIT3` e convertem para km s⁻¹ antes de integrar.
O $\nu_0$ usado em qualquer operação cinemática é o medido: o derivado no
artigo difere em $+56$ ppm, o que deslocaria o zero da escala em 16,8 km s⁻¹,
ou 13 canais.

$A_{10}$ é calculado pela Eq. (54) do artigo com $g_e=2$ e vale
$2{,}8689\times10^{-15}$ s⁻¹. A avaliação direta de $\mathcal{C}$ dá
$1{,}8225\times10^{18}$. O valor adotado no artigo e em todos os roteiros é
$1{,}823\times10^{18}$ cm⁻² (K km s⁻¹)⁻¹, o convencional da literatura e o que
o HI4PI usa no seu mapa. A diferença é 0,03 %.

Um $N_{\mathrm{HI}}$ fora de $10^{19}$ a $5\times10^{22}$ cm⁻² costuma indicar
erro na conversão de m s⁻¹ para km s⁻¹: lido sem converter, o eixo leva a
linha (b) a $4{,}8\times10^{23}$ cm⁻².

## Figuras

`figuras/espectros_hi4pi.pdf` é o gabarito da Figura 6.
`figuras/espectros_hi4pi_orientacao.pdf` repete a figura com a janela, a caixa
e o valor de $\mathcal{C}$ em azul `#1A528C`, para orientar a revisão.
`figuras/hi4pi_numeros.tex` é o gabarito numérico da Tabela 2.

## Depósito no Zenodo

A etiqueta a depositar é `v1.2.1`. Escolha um dos dois caminhos:

- **Integração GitHub–Zenodo:** conecte a conta GitHub, habilite o
  repositório na [integração do Zenodo](https://zenodo.org/account/settings/github/)
  e depois publique uma *Release* do GitHub usando a etiqueta já existente
  `v1.2.1`. Só enviar a etiqueta ao GitHub não inicia o depósito. O
  Zenodo lê os metadados de `.zenodo.json` e disponibiliza o DOI após o
  processamento. Veja o [guia oficial de arquivamento](https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/).
- **Depósito manual:** baixe o [arquivo da etiqueta `v1.2.1`](https://github.com/tssduarte/dirac-to-21cm/archive/refs/tags/v1.2.1.zip)
  e envie-o como *Software*, usando os metadados de `.zenodo.json`. Se já
  existir um registro desse software, use *New version* nele. Confira a
  versão e os seis autores antes de publicar. Veja o
  [guia oficial de depósito](https://help.zenodo.org/docs/deposit/create-new-upload/).

No manuscrito, cite o DOI específico da versão `1.2.1`, não o DOI que
agrupa todas as versões. O DOI do CDS identifica os dados do HI4PI e
não substitui o DOI do software.

## Licença

Código sob licença MIT (ver `LICENSE`). Figuras e material didático sob
CC BY 4.0. Os espectros em `data/` são dados do HI4PI.
