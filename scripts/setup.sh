#!/bin/bash
echo "🔧 SETUP IARA..."

# System Deps
if ! command -v obabel &> /dev/null; then
    echo "📦 Instalando OpenBabel..."
    sudo apt-get update && sudo apt-get install openbabel -y
fi

# Python Deps
echo "🐍 Instalando Deps Python..."
if command -v conda &> /dev/null; then
    conda install -c conda-forge rdkit -y
else
    pip3 install rdkit-pypi
fi
pip3 install -r requirements.txt

# Vina Binary
if [ ! -f "vina_1.2.5_linux_x86_64" ]; then
    echo "📥 Baixando Vina..."
    wget -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64
    chmod +x vina_1.2.5_linux_x86_64
fi
echo "✅ Setup Concluído."
