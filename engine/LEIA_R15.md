# ADTS 0.27 — R15-SOLV

Esta é uma revisão de desenvolvimento exclusivamente do módulo ADTS-SOLV GC1. Não é a versão final integrada do ADTS-BFE. Leia `ADTS_SOLV_R15.md` para o contrato, equações, input, testes e limitações. R14 permanece como referência; nenhum dos 186 arquivos Python anteriores foi modificado. Use uma pasta nova para cada cálculo e não retome checkpoints R14.

Para o runtime Standalone original, utilize o pacote separado `ADTS_R15_SOLV_atualizacao_standalone.zip`. Esta árvore de código-fonte usa o ambiente Python compatível com requirements.txt. Exemplo:

```
./adts --version
./adts examples/R15_SOLV/H2O.inp --plan
./adts examples/R15_SOLV/H2O.inp
./adts solvtest
```

A amostra de Rota C requer as geometrias autorizadas. O input `R12/examples/Rota_C/Rota_C_SOLV.inp` é o exemplo original com a nova palavra-chave de água. A base, tolerâncias e parâmetros de busca continuam iguais aos de R14. Os scripts HPC históricos não foram migrados e não devem ser usados sem ajuste de versão e caminho. A distribuição Standalone R15 ainda não foi testada no NPAD.
