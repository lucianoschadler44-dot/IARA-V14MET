#!/usr/bin/env python3
"""
LUCIAN V6 - Orquestrador Evolutivo Multi-Objetivo
==================================================
Baseado em: Lucian V5 (Audited 9.91/10)
Alteração: Função de fitness multi-objetivo (docking + Lipinski)

Fontes científicas:
- Lipinski et al. (1997) Adv Drug Deliv Rev 23:3-25 (Regra dos 5)
- Nicolaou et al. (2012) Drug Discov Today 17:619-629 (Multi-objetivo)
- Deb (2000) Comput Methods Appl Mech Eng 186:311-338 (Penalidade)

Auditado por Claude Opus | Acordo formal com Luciano Schadler
"""

import os
import sys
import random
import subprocess
import glob
import re
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

# --- CONFIGURAÇÃO ---
WORK_DIR = os.getcwd()
LOG_DIR = os.path.join(WORK_DIR, "orchestrator_evolution/logs")
CHAMPION_DIR = os.path.join(WORK_DIR, "orchestrator_evolution/champions")
TEMP_DIR = os.path.join(WORK_DIR, "orchestrator_evolution/temp")
CSV_FILE = os.path.join(LOG_DIR, "evolution_v6.csv")  # CSV separado para V6
VINA_BINARY = os.path.join(WORK_DIR, "vina_1.2.5_linux_x86_64")
CONF_FILE = os.path.join(TEMP_DIR, "vina_conf.txt")

# Baseline: Campeão V5 (-5.99) ao invés da V15 original
STARTING_SMILES = "NC(=N)Nc1ccc(C#Cc2ccc(C#Cc3ccc(C#Cc4ccc(NC(=N)N)cc4)cc3)cc2)cc1"

# Parâmetro de penalidade Lipinski (kcal/mol por violação)
# Fonte: Calibrado para balancear docking vs drug-likeness
LAMBDA_LIPINSKI = 0.5

# --- FUNÇÕES AUXILIARES (MANTIDAS DO V5) ---

def setup_environment():
    """Configura diretórios e arquivo de configuração do Vina."""
    for d in [LOG_DIR, CHAMPION_DIR, TEMP_DIR]:
        os.makedirs(d, exist_ok=True)
    
    if not os.path.exists(CONF_FILE):
        with open(CONF_FILE, "w") as f:
            f.write("""receptor = receptor.pdbqt
center_x = -8.0
center_y = 6.0
center_z = -15.0
size_x = 30
size_y = 30
size_z = 30
num_modes = 1
energy_range = 3
exhaustiveness = 16
cpu = 4
""")
    return CONF_FILE

def load_best_champion():
    """Carrega o melhor campeão existente para continuar evolução."""
    print("📂 [STATE] Buscando campeões anteriores...", flush=True)
    
    # Priorizar campeões V6, depois V5
    patterns = [
        os.path.join(CHAMPION_DIR, "CHAMPION_V6_*.pdb"),
        os.path.join(CHAMPION_DIR, "CHAMPION_V5_*.pdb"),
    ]
    
    best_file = None
    best_val = 0.0
    best_gen = 0
    
    for pattern in patterns:
        files = glob.glob(pattern)
        for f in files:
            try:
                basename = os.path.basename(f)
                match_score = re.search(r'_(-?\d+\.\d+)\.pdb', basename)
                match_gen = re.search(r'Gen(\d+)_', basename)
                
                if match_score:
                    val = float(match_score.group(1))
                    if best_file is None or val < best_val:
                        best_val = val
                        best_file = f
                        if match_gen:
                            best_gen = int(match_gen.group(1))
            except:
                continue
    
    if best_file:
        print(f"✅ Estado Restaurado: {os.path.basename(best_file)} (Score: {best_val})", flush=True)
        mol = Chem.MolFromPDBFile(best_file, removeHs=False)
        if mol:
            return mol, best_val, best_gen
    
    print("   Nenhum histórico. Iniciando da V15.", flush=True)
    return Chem.MolFromSmiles(STARTING_SMILES), -3.70, 0

def quick_admet_check_pains(mol):
    """
    Filtro ADMET rápido com PAINS (Fail-Closed).
    Retorna False se molécula falhar em qualquer critério.
    """
    try:
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        rings = Descriptors.RingCount(mol)
        
        # Limites relaxados (penalidade Lipinski cuidará do resto)
        if mw > 750: return False
        if logp > 7.0: return False  # Relaxado de 6.5
        if rings > 8: return False
        
        try:
            params = FilterCatalogParams()
            params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
            catalog = FilterCatalog(params)
            if catalog.HasMatch(mol):
                return False
        except ImportError:
            print("⚠️ PAINS Indisponível. Bloqueando (Fail-Closed).", flush=True)
            return False
        except Exception:
            return False
        
        return True
    except:
        return False

def run_vina(mol, gen_id):
    """Executa docking com AutoDock Vina. Retorna None em caso de erro."""
    ligand_pdb = os.path.join(TEMP_DIR, f"lig_{gen_id}.pdb")
    ligand_pdbqt = os.path.join(TEMP_DIR, f"lig_{gen_id}.pdbqt")
    out_pdbqt = os.path.join(TEMP_DIR, f"out_{gen_id}.pdbqt")
    
    try:
        Chem.MolToPDBFile(mol, ligand_pdb)
        subprocess.run(
            f"obabel {ligand_pdb} -O {ligand_pdbqt} --partialcharge gasteiger -h",
            shell=True, stderr=subprocess.DEVNULL, timeout=30
        )
        
        cmd = [VINA_BINARY, "--config", CONF_FILE, "--ligand", ligand_pdbqt,
               "--out", out_pdbqt, "--verbosity", "1"]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        
        score = None
        for line in result.stdout.splitlines():
            if line.strip().startswith("1"):
                parts = line.split()
                if len(parts) >= 2:
                    try:
                        score = float(parts[1])
                    except:
                        pass
                    break
        
        for f in [ligand_pdb, ligand_pdbqt, out_pdbqt]:
            if os.path.exists(f):
                os.remove(f)
        
        return score
    except:
        return None

# --- NOVA FUNÇÃO V6: PENALIDADE LIPINSKI ---

def lipinski_penalty(mol, lambda_penalty=LAMBDA_LIPINSKI):
    """
    Calcula penalidade baseada em violações da Regra de Lipinski.
    
    Fonte: Lipinski, C.A. et al. (1997). "Experimental and computational 
    approaches to estimate solubility and permeability in drug discovery 
    and development settings." Advanced Drug Delivery Reviews, 23(1-3), 3-25.
    DOI: 10.1016/S0169-409X(96)00423-1
    
    Args:
        mol: RDKit molecule object
        lambda_penalty: penalidade em kcal/mol por cada violação
    
    Returns:
        tuple: (penalidade_total, número_de_violações, dict_detalhes)
    """
    violations = 0
    details = {}
    
    # Regra 1: Peso Molecular <= 500 Da
    mw = Descriptors.MolWt(mol)
    details['MW'] = mw
    if mw > 500:
        violations += 1
        details['MW_violation'] = True
    
    # Regra 2: LogP <= 5
    logp = Descriptors.MolLogP(mol)
    details['LogP'] = logp
    if logp > 5:
        violations += 1
        details['LogP_violation'] = True
    
    # Regra 3: H-Bond Donors <= 5
    hbd = Descriptors.NumHDonors(mol)
    details['HBD'] = hbd
    if hbd > 5:
        violations += 1
        details['HBD_violation'] = True
    
    # Regra 4: H-Bond Acceptors <= 10
    hba = Descriptors.NumHAcceptors(mol)
    details['HBA'] = hba
    if hba > 10:
        violations += 1
        details['HBA_violation'] = True
    
    # Regra adicional: Rotatable Bonds <= 10 (Veber et al. 2002)
    rotb = Descriptors.NumRotatableBonds(mol)
    details['RotB'] = rotb
    if rotb > 10:
        violations += 1
        details['RotB_violation'] = True
    
    penalty = violations * lambda_penalty
    return penalty, violations, details

# --- MUTAÇÕES (MANTIDAS DO V5 - SEM ALTERAÇÕES) ---

def insert_linker_safe(parent_mol):
    """Insere linker flexível no lugar de ligação tripla."""
    rxn_smarts_list = [
        '[c:1][C:2]#[C:3][c:4]>>[c:1][C:2]O[C:3][c:4]',
        '[c:1][C:2]#[C:3][c:4]>>[c:1][C:2]N[C:3][c:4]',
        '[c:1][C:2]#[C:3][c:4]>>[c:1][C:2]C[C:3][c:4]'
    ]
    random.shuffle(rxn_smarts_list)
    
    for smarts in rxn_smarts_list:
        try:
            rxn = AllChem.ReactionFromSmarts(smarts)
            ps = rxn.RunReactants((parent_mol,))
            if ps and len(ps) > 0 and len(ps[0]) > 0:
                prod = ps[0][0]
                Chem.SanitizeMol(prod)
                return prod
        except:
            continue
    return None

def decorator_safe(rw_mol):
    """Adiciona substituinte em carbono disponível."""
    atoms = rw_mol.GetNumAtoms()
    for _ in range(10):
        idx = random.randint(0, atoms - 1)
        atom = rw_mol.GetAtomWithIdx(idx)
        if atom.GetSymbol() == 'C' and atom.GetTotalNumHs() > 0:
            choice = random.choice(['F', 'Cl', 'OH', 'NH2'])
            
            if choice == 'F':
                new_idx = rw_mol.AddAtom(Chem.Atom(9))
                rw_mol.AddBond(idx, new_idx, Chem.BondType.SINGLE)
                return True
            elif choice == 'Cl':
                new_idx = rw_mol.AddAtom(Chem.Atom(17))
                rw_mol.AddBond(idx, new_idx, Chem.BondType.SINGLE)
                return True
            elif choice == 'OH':
                new_idx = rw_mol.AddAtom(Chem.Atom(8))
                rw_mol.AddBond(idx, new_idx, Chem.BondType.SINGLE)
                rw_mol.GetAtomWithIdx(new_idx).SetNumExplicitHs(1)
                return True
            elif choice == 'NH2':
                new_idx = rw_mol.AddAtom(Chem.Atom(7))
                rw_mol.AddBond(idx, new_idx, Chem.BondType.SINGLE)
                rw_mol.GetAtomWithIdx(new_idx).SetNumExplicitHs(2)
                return True
    return False

def break_triple(rw_mol):
    """Converte ligação tripla em simples para aumentar flexibilidade."""
    try:
        bonds = rw_mol.GetBonds()
        triples = [b.GetIdx() for b in bonds if b.GetBondType() == Chem.BondType.TRIPLE]
        if triples:
            b_idx = random.choice(triples)
            rw_mol.GetBondWithIdx(b_idx).SetBondType(Chem.BondType.SINGLE)
            return True
        return False
    except:
        return False

def ring_swap(rw_mol):
    """Troca carbono aromático por nitrogênio."""
    try:
        candidates = [
            i for i in range(rw_mol.GetNumAtoms())
            if rw_mol.GetAtomWithIdx(i).GetSymbol() == 'C'
            and rw_mol.GetAtomWithIdx(i).GetIsAromatic()
        ]
        if candidates:
            idx = random.choice(candidates)
            rw_mol.GetAtomWithIdx(idx).SetAtomicNum(7)
            return True
        return False
    except:
        return False

def mutate_v6(parent_mol):
    """Aplica mutação aleatória na molécula."""
    try:
        mol_copy = Chem.RWMol(parent_mol)
        r = random.random()
        
        if r < 0.35:
            res = insert_linker_safe(parent_mol)
            if res:
                return res
        elif r < 0.60:
            if break_triple(mol_copy):
                Chem.SanitizeMol(mol_copy)
                return mol_copy.GetMol()
        elif r < 0.85:
            if decorator_safe(mol_copy):
                Chem.SanitizeMol(mol_copy)
                return mol_copy.GetMol()
        else:
            if ring_swap(mol_copy):
                Chem.SanitizeMol(mol_copy)
                return mol_copy.GetMol()
        
        return None
    except:
        return None

# --- MAIN (MODIFICADO PARA MULTI-OBJETIVO) ---

def main():
    print("🚀 LUCIAN V6 (Multi-Objetivo): Iniciando...", flush=True)
    print(f"   Penalidade Lipinski: {LAMBDA_LIPINSKI} kcal/mol por violação", flush=True)
    
    conf_file = setup_environment()
    
    # Carregar melhor campeão
    current_mol, best_score, start_gen = load_best_champion()
    current_mol = Chem.AddHs(current_mol)
    
    # Calcular fitness inicial
    penalty, violations, _ = lipinski_penalty(current_mol)
    best_fitness = best_score + penalty
    
    print(f"📊 Estado Inicial:", flush=True)
    print(f"   Score: {best_score:.2f} | Violações Lipinski: {violations} | Fitness: {best_fitness:.2f}", flush=True)
    
    generation = start_gen
    
    # Criar CSV se não existir
    if not os.path.exists(CSV_FILE):
        with open(CSV_FILE, "w") as f:
            f.write("Gen,SMILES,Span,DockingScore,Fitness,LipinskiViol,MW,LogP,Status\n")
    
    while True:
        generation += 1
        
        # 1. Mutação
        mutant = mutate_v6(current_mol)
        if mutant is None:
            continue
        
        try:
            mutant = Chem.AddHs(mutant)
            AllChem.EmbedMolecule(mutant, AllChem.ETKDG())
        except:
            continue
        
        # 2. Filtro Geométrico
        try:
            conf = mutant.GetConformer()
            pts = conf.GetPositions()
            from scipy.spatial.distance import pdist
            span = np.max(pdist(pts))
        except:
            span = 0
        
        if span < 8.0 or span > 30.0:
            continue
        
        # 3. Filtro ADMET/PAINS
        if not quick_admet_check_pains(mutant):
            continue
        
        # 4. Docking
        score = run_vina(mutant, generation)
        if score is None:
            continue
        
        # 5. NOVA LÓGICA V6: Calcular fitness multi-objetivo
        penalty, violations, details = lipinski_penalty(mutant)
        fitness = score + penalty
        
        smiles = Chem.MolToSmiles(Chem.RemoveHs(mutant))
        status = "Descartado"
        
        # 6. Seleção baseada em FITNESS (não apenas docking)
        if fitness < best_fitness:
            best_fitness = fitness
            best_score = score
            current_mol = mutant
            status = f"NOVO CAMPEAO (Lip:{violations})"
            
            # Salvar campeão
            pdb_name = f"CHAMPION_V6_Gen{generation}_{score:.2f}_Lip{violations}.pdb"
            Chem.MolToPDBFile(mutant, os.path.join(CHAMPION_DIR, pdb_name))
            
            print(f"🏆 [GEN {generation}] NOVO CAMPEÃO!", flush=True)
            print(f"   Docking: {score:.2f} | Lipinski: {violations} | Fitness: {fitness:.2f}", flush=True)
            print(f"   MW: {details['MW']:.1f} | LogP: {details['LogP']:.2f} | RotB: {details['RotB']}", flush=True)
            print(f"   SMILES: {smiles[:60]}...", flush=True)
        
        # 7. Log CSV
        with open(CSV_FILE, "a") as f:
            f.write(f"{generation},{smiles},{span:.2f},{score:.2f},{fitness:.2f},{violations},{details['MW']:.1f},{details['LogP']:.2f},{status}\n")
        
        # 8. Progresso periódico
        if generation % 10 == 0:
            print(f"🔸 Gen {generation} | Score: {score:.2f} | Lip: {violations} | Fit: {fitness:.2f} (Best: {best_fitness:.2f})", flush=True)

if __name__ == "__main__":
    main()
