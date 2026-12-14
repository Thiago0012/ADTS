# ADTS — Manual científico, Volume I (R22)

Edição em português, 14/12/2026. Abra `main.tex` no Overleaf (importe este ZIP como novo projeto, selecione pdfLaTeX e `main.tex` como documento principal) ou compile localmente:

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Os capítulos são independentes, com figuras TikZ editáveis. O capítulo 10 já documenta a etapa 4. Para a etapa 5, adicione `chapters/11-energy-models.tex` e habilite o respectivo `\input` quando a implementação estiver documentada. Atualize o título, revisão, data, tabelas de qualificação e referências. O sumário e as referências cruzadas são gerados automaticamente. O PDF é compilado a partir destas fontes.

R22/v0.34 interna é uma revisão de desenvolvimento, não uma release pública v0.27 nem uma certificação de TS. Dados e medições vêm das evidências arquivadas; não são novos benchmarks. Não inclui coordenadas privadas da pesquisa nem PDF de terceiros.

O capítulo 10 documenta R21–R22. Acrescente o capítulo 11 após a etapa 5.
