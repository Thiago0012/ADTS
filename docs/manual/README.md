# ADTS — Manual científico, Volume I (R20)

Edição em português, 14/12/2026. Abra `main.tex` no Overleaf (importe este ZIP como novo projeto, selecione pdfLaTeX e `main.tex` como documento principal) ou compile localmente:

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Os capítulos são independentes, com figuras TikZ editáveis. As etapas 4 e 5 têm posições reservadas por comentários no `main.tex`: adicione os arquivos `chapters/10-molecular-math.tex` e `chapters/11-energy-models.tex` e habilite os respectivos `\input` somente quando as implementações estiverem documentadas. Atualize o título, revisão, data, tabelas de qualificação e referências. O sumário e as referências cruzadas são gerados automaticamente. O PDF é compilado a partir destas fontes.

R20/v0.32 interna é uma revisão de desenvolvimento, não uma release pública v0.27 nem uma certificação de TS. Dados e medições vêm das evidências arquivadas; não são novos benchmarks. Não inclui coordenadas privadas da pesquisa nem PDF de terceiros.
