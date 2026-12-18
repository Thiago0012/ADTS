# IM01-W · Uso experimental do ADTS-SOLV Water

Base IM01 `bbc27daa7838cc07b00cbc286ae93af320f676a2`. O lançador aceita o Oracle SC01 já incluído na R31.4 e grava `water.json` e a identidade do protocolo em `policy.json`. O perfil em gás de [IM01.md](IM01.md) continua disponível. No SC01, a ativação de Water-GC2 exige validação do domínio da cavidade e da geometria de cada semente. Uma recusa ou falha não permite substituir água por gás. O motor incluído nesta árvore preserva os fontes eletrônicos da base.

## Uso

Com dependências e interpretador de [IM01.md](IM01.md), ambiente virtual fora de engine e saídas novas, execute na raiz.

```bash
p=qc/im01w/inputs
./adts-im01 "$p/integrated.inp" --out agua_plano --plan
./adts-im01 "$p/integrated.inp" --out agua
```

O exemplo NH₃ declara `! HF STO-3G OptTS NumFreq IRC GridLebedev ADTS-SOLV(Water-GC2)` e usa um processo. O caminho é testado em ambas as direções e em duas resoluções por sentido. A palavra OptTS mantém o procedimento local IM01. `Calc_Hess true` e `Recalc_Hess 2` selecionam a estratégia AB com reconstrução. NumFreq calcula a Hessiana por diferenças de gradientes analíticos. Cada caso tem seu próprio orçamento de geometrias únicas. Uma avaliação E/g inclui energia e gradiente.

Para verificar as mesmas etapas com o histórico completo da execução acima e proibir novos cálculos eletrônicos

```bash
./adts-im01 "$p/saddle.inp" --out busca --resume-from agua --replay-only
./adts-im01 "$p/freq.inp" --out espectro --from-ts busca/ts.json --resume-from agua --replay-only
./adts-im01 "$p/irc.inp" --out caminho --from-ts busca/ts.json --resume-from agua --replay-only
./adts-im01 "$p/duplicate.inp" --out rede --resume-from agua --replay-only
```

Retire `--resume-from agua --replay-only` em cada linha para cálculos independentes. O ensaio por etapas documentado nesta campanha usa reexecução exata. A entrada duplicada verifica que o mesmo mecanismo não é contado duas vezes. A descoberta de duas rotas diferentes em água continua fora do escopo comprovado.

## Interpretação e controle

- O meio é água contínua eletrostática em equilíbrio, ε = 78,4, largura de exposição 0,25 bohr, com os raios piloto e regularização do SC01. Não há água explícita, termo não polar, energia livre, calibração de barreiras ou validação externa. Consulte [SC01_METHOD.md](SC01_METHOD.md). Os resultados usam HF/STO-3G cartesiano. Uma diferença entre barreiras eletrônicas não mede diretamente uma velocidade em solução.
- Water-GC2 usa 590 pontos por átomo. Water-GC2-Tight usa 974. O controle de ponte usou 350 declarados em %solvent. A sigla TightSCF impõe resíduo abaixo de 10⁻¹¹ com a mesma tolerância de energia de 10⁻¹⁰ Eh. Não confundir com o refinamento da quadratura. Identidades diferentes invalidam a retomada. Um arquivo XYZ pode fornecer uma geometria inicial de outro meio, sem transportar a classificação.
- A classificação de primeira ordem exige estacionariedade, um único autovalor negativo resolvido e os demais positivos. O componente IRC confirma extremos por Hessiana e verifica as duas malhas. Uma interrupção no IRC pode deixar `local=false` no envelope de falha técnica. A auditoria identifica separadamente os certificados válidos anteriores à falha. O modo de segunda ordem não dispõe de direção instável única.
- O referencial SC01 só opera com classes de 2, 3 ou 4 átomos de um mesmo elemento, com contrastes independentes e menor valor singular ≥0,35 bohr. Esse teste explica recusas antes da primeira avaliação. O monitor transversal é completo nos pontos amostrados para até seis modos e parcial em dimensões maiores. A aceitação de uma entrada no planejamento não garante convergência.
- O ensaio EVD é isolado. `qc/im01w/evd.sh` copia a árvore para uma pasta nova e muda exclusivamente o driver LAPACK da decomposição da sobreposição S nessa cópia. Usa as mesmas entradas e tolerâncias e gera novos identificadores eletrônicos. Não transfira os checkpoints para a árvore original. A correção é candidata a testes de regressão mais amplos. A documentação de EVD não representa uma nova palavra-chave do input.

## Evidências e repetição

O arquivo de evidências contém as pastas raw e inputs. Use `sha256sum -c IM01W_SHA256SUMS.txt` no diretório de extração. As cópias de entradas em `qc/im01w/inputs` mantêm caminhos relativos para os XYZ. A execução original usa Python 3.12, variáveis OMP_NUM_THREADS, OPENBLAS_NUM_THREADS e MKL_NUM_THREADS iguais a 1, NUMBA_NUM_THREADS igual a 2 e um trabalhador por entrada sob concorrência de duas CPUs. Os tempos e picos de RSS são por processo, sem inferência de aceleração. Para executar a auditoria no ambiente de dependências da campanha

```bash
export ROOT="$PWD" LAB=/caminho/para/a/extracao
mkdir -p "$LAB/tables"
python qc/im01w/gates.py
```

O programa confere os registros eletrônicos e a identidade do solvente, resíduos, amostras das Hessianas, autovalores e modos, conexão e perfis quando aceitos. O controle de gás utiliza o histórico preservado da IM01. O conjunto contém o primeiro ensaio de leitura de erros em first_test, os logs do piloto CG interrompido em pilot_974_cg e as falhas SCF brutas. A execução de diagnóstico com sufixo overlap usa de propósito o modo replay-only até a primeira avaliação ausente para recuperar as coordenadas exatas. A exceção registrada nessa pasta não é uma nova tentativa de IRC. Os resultados de controle são registrados em control.json, sem importação dos valores como checkpoints.

A reprodução de cálculos novos pede outra pasta LAB com raw e tables vazias. Na raiz, use os inputs e a interface acima. Os scripts de envio são privados do ambiente. Para uso fora da Cloud, os scripts de coleta que chamam `$LAB/send` precisam de um adaptador local. As rotinas de auditoria e os cálculos por `./adts-im01` não dependem do Relay.
