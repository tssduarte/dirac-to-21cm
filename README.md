# dirac-to-21cm

Da equação de Dirac à densidade em coluna de HI: derivação da linha de 21 cm e
aplicação a espectros públicos do HI4PI.

Roteiros que reproduzem os resultados numéricos e a figura observacional de

> Costa Neto *et al.*, *Da equação de Dirac à linha de 21 cm: um percurso
> didático da teoria relativística à radioastronomia*. Submetido à Revista
> Brasileira de Ensino de Física.

## Como citar

Cite o artigo. Para referir-se ao código em si, use também este repositório:

A lista de autores do código está em `CITATION.cff` (a mesma de `.zenodo.json`).
Dois nomes dessa lista ainda dependem de decisão do grupo antes do depósito.

```bibtex
@software{dirac21cm,
  title   = {dirac-to-21cm: da equação de Dirac à densidade em coluna de HI},
  year    = {2026},
  version = {1.1.0},
  url     = {https://github.com/tssduarte/dirac-to-21cm}
}
```

## Roteiros

| Arquivo | O que reproduz |
|---|---|
| `scripts/verifica_hfs.py` | $\Delta E_{\mathrm{hfs}}$, $A_{10}$ e a constante $\mathcal{C}$, a partir de constantes CODATA (Tabela 1 do artigo) |
| `scripts/atividade_nhi.py` | atividade computacional: convenção rádio, $\int T_B\,dv$ e $N_{\mathrm{HI}}=\mathcal{C}\int T_B\,dv$ (Seção 7) |
| `scripts/constantes.py` | $\mathcal{C}$ único, com $A_{10}$ calculado ($g_e=2$) |
| `scripts/extract_hi4pi_sightlines.py` | espectros das duas linhas de visada, Figura 6 e Tabela 2 |

## Uso

```bash
git clone https://github.com/tssduarte/dirac-to-21cm.git
cd dirac-to-21cm
python3 -m pip install -r requirements.txt

python3 scripts/verifica_hfs.py
python3 scripts/atividade_nhi.py --demo
```

`verifica_hfs.py` não depende de dados externos e reproduz a Tabela 1 em
segundos — é a verificação mais rápida de que a instalação funciona.

O modo `--demo` usa um perfil sintético e serve para auditar o encadeamento de
unidades. Com um espectro real:

```bash
python3 scripts/atividade_nhi.py --fits caminho/espectro.fits
python3 scripts/atividade_nhi.py --fits caminho/cubo.fits --ra 276.42 --dec -12.33
```

Num cubo, `--ra` e `--dec` são obrigatórios: o pixel central do tile não é a
linha de visada da tabela.

## Dados do HI4PI

Os cubos não entram no repositório (~250 MB cada). São produtos públicos do
levantamento HI4PI ([CDS J/A+A/594/A116](https://cdsarc.cds.unistra.fr/viz-bin/qcat?J/A+A/594/A116),
pasta `CUBES/EQ2000`):

- `CAR_D14.fits` — linha de visada do plano galáctico
- `CAR_D09.fits` — linha de visada a latitude intermediária

Coloque-os em `data/` (ou defina `HI4PI_DATA_DIR` / `--data-dir`) e rode:

```bash
python3 scripts/extract_hi4pi_sightlines.py
```

Saídas: `figuras/espectros_hi4pi.pdf`, `figuras/espectros_hi4pi_orientacao.pdf`
e `figuras/hi4pi_numeros.tex`.

O PDF `espectros_hi4pi.pdf` é o gabarito da Figura 6. A hachura e o número da
caixa usam os mesmos canais, na janela $[-180, 180]$ km s$^{-1}$.
`espectros_hi4pi_orientacao.pdf` repete a figura com essa janela, a caixa e o
valor de $\mathcal{C}$ em azul `#1A528C` (orientação da revisão; não é a cor
do rascunho Frontline). As macros em `hi4pi_numeros.tex` são o gabarito
numérico da Tabela 2, já com `\VminJanela` e `\VmaxJanela`.

## Convenção de velocidade

O eixo espectral é convertido pela **convenção rádio**,

$$v = c\,(\nu_0-\nu)/\nu_0,$$

a mesma adotada pelo HI4PI e distinta da convenção óptica
$v = c\,(\nu_0-\nu)/\nu$. Os cubos CAR entregam `CTYPE3 = VRAD` em
m s⁻¹; os roteiros leem `CUNIT3` e convertem para km s⁻¹ antes de integrar.
A integral cobre só a janela $[-180, 180]$ km s$^{-1}$. $\mathcal{C}$ é o
valor calculado em `constantes.py` ($g_e = 2$); $1{,}823\times 10^{18}$ aparece
só na comparação impressa por `verifica_hfs.py`. Uma ordem de grandeza de
$N_{\mathrm{HI}}$ fora de $10^{19}$ a alguns $10^{22}$ cm⁻² costuma indicar
erro nessa conversão. O acordo com o mapa de $N_{\mathrm{HI}}$ do próprio
HI4PI testa a extração, a janela e as unidades.

## Depósito no Zenodo

Esta árvore, na etiqueta `v1.1.0`, é a versão a depositar. O DOI ainda não
existe: ele é atribuído pelo Zenodo no momento da publicação, e não deve ser
inventado.

1. Confirme a lista de autores em `CITATION.cff` e `.zenodo.json`.
2. No Zenodo, habilite o repositório GitHub (ou envie um *New upload* apontando
   para a etiqueta `v1.1.0`). A licença já está em `LICENSE` e em `.zenodo.json`.
3. Publique. Substitua o placeholder `10.5281/zenodo.XXXXXXX` do artigo pelo
   DOI que o Zenodo devolver.

## Licença

Código sob licença MIT (ver `LICENSE`). Figuras e material didático sob
CC BY 4.0.
