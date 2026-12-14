# ADTS 0.32 — R20-ERI
Candidato de desenvolvimento. Atualização cumulativa offline a partir da distribuição original R14, sem alterar a instalação anterior.

```
bash aplicar.sh /caminho/ADTS-0.26-R14-linux-x86_64 /caminho/ADTS-0.32-R20-ERI-linux-x86_64
/caminho/ADTS-0.32-R20-ERI-linux-x86_64/adts --version
```
Use uma pasta nova por cálculo. Checkpoints de outras revisões incompatíveis. `adts eritest` executa os testes locais R20 (Numba real; faça em alocação computacional). `adts selftest --gradient` valida instalação e H2. `--plan` inspeciona memória.

Padrão: seleção adaptativa de pivôs, adjunto reverso, zero screening numérico adicional. A simetrização exata e a divisão do trabalho são automáticas. `%eri` aceita `adjoint reverse|inner|auto`, `derivative_budget` (Eh/bohr, experimental, somente ENGRAD), `pivots_file` (âncora explícita, deve pertencer à mesma base e ordem atômica; falha se resíduo exceder a tolerância). O último SCF convergido exporta `<stem>.last_pivots.json`. Não reaproveite valores de integrais de outra geometria.

Consulte `docs/ADTS_ERI_R20.md` e `release_tests/R20_ERI/`. Perfis Water e DFT preservados. `inner` e `auto` estão sujeitos ao mesmo guard e retornam ao adjunto reverso se necessário. Não é certificação de TS ou garantia de precisão global. A distribuição não inclui as geometrias privadas adicionais; para reproduzir benchmark da Rota C, forneça RC.xyz original.
