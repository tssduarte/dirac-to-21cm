# Changelog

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
