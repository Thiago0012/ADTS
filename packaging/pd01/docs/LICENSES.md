# Dependências e redistribuição • Linux x86_64

A aplicação vem de Thiago0012/ADTS no commit registrado em share/release.json. O empacotamento não outorga licença adicional sobre o ADTS. O repositório de origem não declara licença geral de código aberto na raiz. Confirme os direitos de redistribuição com o titular. O código do projeto permanece separado das dependências. A edição não inclui nem chama ORCA, Gaussian ou xTB.

| Componente | Versão | Função | Licença principal |
|---|---|---|---|
| CPython | 3.12.x | interpretador do sistema, não distribuído | PSF |
| NumPy | 2.3.5 | matrizes e BLAS | BSD-3-Clause |
| SciPy | 1.17.0 | álgebra e métodos numéricos | BSD-3-Clause |
| Numba | 0.65.1 | compilação JIT | BSD-2-Clause |
| llvmlite | 0.47.0 | LLVM para Numba | BSD-2-Clause |
| threadpoolctl | 3.6.0 | limites de threads | BSD-3-Clause |
| pip | 25.3 | instalação isolada, sem uso em cálculos | MIT |

WHEELS.sha256 identifica os binários exatos. A distribuição offline preserva as wheels completas do PyPI, incluindo arquivos LICENSE, notices e licenças de bibliotecas embarcadas. Consulte os diretórios *.dist-info e *.dist-info/licenses, inclusive LICENSE.thirdparty e LICENSES.third-party. Os avisos de NumPy e SciPy incluem os termos das bibliotecas numéricas, OpenBLAS, runtimes GCC com exceções e bibliotecas auxiliares. O LLVM embarcado tem seus termos próprios. O arquivo de pip mantém também os avisos dos módulos vendorizados. Prevalecem os textos originais. Consulte os projetos e fontes nas páginas https://pypi.org/project/numpy/2.3.5/ , https://pypi.org/project/scipy/1.17.0/ , https://pypi.org/project/numba/0.65.1/ , https://pypi.org/project/llvmlite/0.47.0/ , https://pypi.org/project/threadpoolctl/3.6.0/ e https://pypi.org/project/pip/25.3/ .

A auditoria identificou dftd3 como dependência opcional do caminho de dispersão D3. Não faz parte do perfil instalado ou qualificado. A ausência deve causar recusa explícita. Não há substituição de modelo. Os requisitos do sistema (glibc, Bash, coreutils, libstdc++, libgcc, OpenMP) e o Slurm não são redistribuídos. Instale em armazenamento privado. O índice de módulos, importações condicionais e exclusões está em share/inventory.json.
