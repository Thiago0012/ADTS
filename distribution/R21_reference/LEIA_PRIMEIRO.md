# ADTS R21-MATH — atualização cumulativa Standalone
Linux x86_64; requer distribuição R14 original íntegra. Não altera a instalação anterior.

```bash
bash aplicar.sh /caminho/ADTS-0.26-R14-linux-x86_64 /caminho/ADTS-0.33-R21-MATH-linux-x86_64
/caminho/ADTS-0.33-R21-MATH-linux-x86_64/adts --version
/caminho/ADTS-0.33-R21-MATH-linux-x86_64/adts mathtest
/caminho/ADTS-0.33-R21-MATH-linux-x86_64/adts networktest
```
Execute os cálculos em diretórios externos à instalação, em uma alocação de computação no NPAD. Consulte `docs/ADTS_MATH_R21.md` e `examples/R21_MATH`. `OPTTS-CONNECT` recebe uma geometria candidata; não equivale a BFE nem a IRC certificado. Revisão experimental, não lançamento público 0.27. Solvatação e validação de sistemas extensos permanecem parciais.
