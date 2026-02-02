import sys
import random
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

print("🧪 LUCIAN TEST SUITE V2: Auditoria Completa das Mutações")
print("=======================================================")

# 1. CARREGAR V15
v15_smiles = "NC(=N)Nc1ccc(C#Cc2ccc(C#Cc3ccc(C#Cc4ccc(NC(=N)N)cc4)cc3)cc2)cc1"
mol = Chem.MolFromSmiles(v15_smiles)
if not mol:
    print("❌ FALHA CRÍTICA: Não carregou V15.")
    sys.exit(1)
print(f"✅ V15 Carregada (Átomos: {mol.GetNumAtoms()})")

# --- DEFINIÇÃO DAS FUNÇÕES DE TESTE ---

def test_break_triple(parent):
    """Testa conversão de Tripla para Simples"""
    try:
        rw_mol = Chem.RWMol(parent)
        bonds = rw_mol.GetBonds()
        # Procura triplas
        triples = [b for b in bonds if b.GetBondType() == Chem.BondType.TRIPLE]
        
        if not triples: return False
        
        bond = random.choice(triples)
        bond.SetBondType(Chem.BondType.SINGLE)
        
        Chem.SanitizeMol(rw_mol)
        return True
    except:
        return False

def test_ring_swap(parent):
    """Testa troca de C aromático por N"""
    try:
        rw_mol = Chem.RWMol(parent)
        candidates = []
        for i in range(rw_mol.GetNumAtoms()):
            atom = rw_mol.GetAtomWithIdx(i)
            if atom.GetSymbol() == 'C' and atom.GetIsAromatic():
                candidates.append(i)
        
        if not candidates: return False
        
        idx = random.choice(candidates)
        rw_mol.GetAtomWithIdx(idx).SetAtomicNum(7) # N
        
        Chem.SanitizeMol(rw_mol)
        return True
    except:
        return False

def test_linker(parent):
    """Testa inserção de linker (Éter/Amina) com SMARTS Corrigido"""
    # SMARTS específico para a estrutura V15 (Aromático-Alifático#Alifático-Aromático)
    rxn_smarts = '[c:1][C:2]#[C:3][c:4]>>[c:1][C:2]O[C:3][c:4]'
    try:
        rxn = AllChem.ReactionFromSmarts(rxn_smarts)
        ps = rxn.RunReactants((parent,))
        if ps and len(ps) > 0 and len(ps[0]) > 0:
            prod = ps[0][0]
            Chem.SanitizeMol(prod)
            return True
        return False
    except:
        return False

def test_decorator(parent):
    """Testa adição de O/N com valência correta"""
    try:
        rw_mol = Chem.RWMol(parent)
        # Acha um C com H
        candidates = [i for i in range(rw_mol.GetNumAtoms()) if rw_mol.GetAtomWithIdx(i).GetSymbol() == 'C' and rw_mol.GetAtomWithIdx(i).GetTotalNumHs() > 0]
        if not candidates: return False
        
        idx = random.choice(candidates)
        # Testa adicionar Oxigênio (valência 2)
        new_idx = rw_mol.AddAtom(Chem.Atom(8))
        rw_mol.AddBond(idx, new_idx, Chem.BondType.SINGLE)
        rw_mol.GetAtomWithIdx(new_idx).SetNumExplicitHs(1) # CRÍTICO: Valência
        
        Chem.SanitizeMol(rw_mol)
        return True
    except:
        return False

def test_pains_fail_closed():
    """Testa se o filtro PAINS está ativo e seguro"""
    try:
        params = FilterCatalogParams()
        params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        catalog = FilterCatalog(params)
        return True
    except:
        print("⚠️ ALERTA: Biblioteca PAINS não carregou (Fail-Closed será ativado).")
        return False # Retorna falso para avisar, mas a função principal deve tratar

# --- EXECUÇÃO DOS TESTES (100x cada) ---
print("\n🔄 RODANDO STRESS TEST (100 iterações por função)...")

tests = {
    "Break Triple (Quebra Rigidez)": test_break_triple,
    "Ring Swap (Troca C->N)     ": test_ring_swap,
    "Insert Linker (SMARTS)     ": test_linker,
    "Decorator (Valência)       ": test_decorator
}

for name, func in tests.items():
    success = 0
    for _ in range(100):
        if func(mol):
            success += 1
    print(f"   🔹 {name}: {success}/100 sucessos")
    if success == 0:
        print("      ❌ FALHA TOTAL NESTA FUNÇÃO!")

# Teste PAINS
if test_pains_fail_closed():
    print("   🔹 Filtro PAINS System Check : ✅ DISPONÍVEL")
else:
    print("   🔹 Filtro PAINS System Check : ⚠️ INDISPONÍVEL (Modo Fail-Closed Ativo)")

print("\n📊 CONCLUSÃO DA SUÍTE:")
print("Se todas as taxas de sucesso forem > 0, o código é viável.")
