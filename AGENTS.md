# ADTS — instruções científicas permanentes

## Objetivo
ADTS é um motor próprio de estrutura eletrônica e busca de selas. O alvo é localizar mecanismos relevantes, caracterizar candidatos na própria PES e testar transferibilidade para outras descrições; não é replicar ORCA/Gaussian nem alegar superioridade sem evidência. OPTTS é o único procedimento local padrão; OPTTS-CONNECT verifica conectividade, não constitui outro otimizador. BFE e APR permanecem reservados às etapas 6 e 9.

## Controle de alterações
- Trabalhar uma frente por vez. R31.1 infraestrutura QC; R31.2 custo eletrônico; R31.3 solvatação; R31.4 caracterização; R31.5 reações; R31.6 distribuição. Manter a etapa 5 aberta até a qualificação.
- Preservar referência R30, histórico, dados brutos e casos reprovados. Não copiar/recriar módulos por rotina; alterações localizadas, com testes e diff rastreável. Não introduzir novas palavras-chave sem necessidade científica demonstrada.
- Nunca mudar equações de energia sem derivadas consistentes. Manter protocolo fixo na trajetória; alterar grade/pivôs/método exige verificação de continuidade e invalidação de cache quando incompatível. Não remover artificialmente torque para certificar TS.
- Nunca classificar TS sem gradiente convergido e índice vibracional comprovado; distinguir frequência não estacionária, sela, conectividade e IRC formal. Não confundir erro entre implementações com erro físico-químico.
- Usar `qc/README.md`, `qc/catalog.json` e `qc/run.py` como contrato de qualificação. Preservar tolerâncias e registrar justificativas para qualquer revisão. Não promover `PASS_SELECTED` a aprovação geral. Não anunciar ganho de tempo sem benchmark controlado.
- Codex: executar protocolos congelados, coletar inputs, outputs, logs, versões, RSS, tempos e contagem E/g; não modificar motor científico sem tarefa explícita. ChatGPT: formular, implementar, auditar e analisar; validação independente com PySCF/ORCA/Gaussian quando aplicável. Não usar referência externa como backend silencioso.
- Não publicar release estável antes de aprovar perfil anunciado; documentar recursos experimentais e não suportados. D3 requer dependência explícita; jamais fallback silencioso. Não compartilhar geometrias inéditas fora do repositório autorizado.

## Prioridade científica após R31.5.3
- Priorizar a qualificação molecular em água, especialmente com SC02. Manter a fase gasosa como controle de regressão matemática e eletrônica.
- Para Si–O–Al e demais sistemas incompatíveis com SC01, avaliar primeiro SC02 dentro do domínio e do orçamento. Ver qc/r3153/PRIORIDADES.md. O ensaio aquoso de Si(OH)₄ com dez avaliações é inconclusivo quanto à recuperação do OPTTS Advanced.
- Aguardar nova especificação científica antes de iniciar R31.5.4.
