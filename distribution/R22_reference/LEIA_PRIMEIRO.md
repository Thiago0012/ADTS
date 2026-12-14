# ADTS R22-MATH — atualização cumulativa Standalone
Linux x86_64; requer distribuição R14 original íntegra. Não altera a instalação anterior.

```bash
bash aplicar.sh /caminho/ADTS-0.26-R14-linux-x86_64 /caminho/ADTS-0.34-R22-MATH-linux-x86_64
/caminho/ADTS-0.34-R22-MATH-linux-x86_64/adts --version
/caminho/ADTS-0.34-R22-MATH-linux-x86_64/adts mathtest
/caminho/ADTS-0.34-R22-MATH-linux-x86_64/adts networktest
```
Execute os cálculos em diretórios externos à instalação, em uma alocação de computação no NPAD. Consulte `docs/ADTS_MATH_R22.md` e `examples/R22_MATH`. `OPTTS-CONNECT` recebe uma geometria candidata; não equivale a BFE nem a IRC certificado. Revisão experimental, não lançamento público 0.27. Solvatação e validação de sistemas extensos permanecem parciais.

Teste integrado NH3 OPTTS-CONNECT passou no runtime privado. O teste geométrico de silicatos depende de arquivos privados não incluídos no overlay.
