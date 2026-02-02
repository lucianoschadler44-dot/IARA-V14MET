# PROJETO IARA - V14MET (Automated Drug Discovery)

**Autor:** Luciano Schadler (L.A. Schadler Engenharia)  
**Versão Atual:** Lucian V5 (Audited)  
**Status:** Em Desenvolvimento Ativo

## 🎯 Descrição
O Projeto IARA é um pipeline de descoberta de fármacos "Zero Placebo" focado no desenvolvimento de antagonistas do receptor **CXCR4** para inibição de metástase em cânceres agressivos.

## 🛠️ Requisitos do Sistema
* **SO:** Linux (Ubuntu 20.04+ via WSL2 recomendado)
* **Python:** 3.8 ou superior
* **Dependências:** OpenBabel, AutoDock Vina 1.2.5

## 📦 Instalação

1.  Clone o repositório:
    ```bash
    git clone https://github.com/LucianoSchadler/IARA-V14MET.git
    cd IARA-V14MET
    ```

2.  Execute o script de configuração:
    ```bash
    chmod +x scripts/setup.sh
    ./scripts/setup.sh
    ```

## 🚀 Como Usar
* **Iniciar Lucian:** `python3 src/lucian_orchestrator.py`
* **Rodar Testes:** `python3 src/lucian_test_suite.py`

## 📄 Licença
Distribuído sob a licença MIT. Veja `LICENSE`.
