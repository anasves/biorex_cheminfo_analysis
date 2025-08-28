from collections import defaultdict
import networkx as nx

from rdkit import Chem
from rdkit.Chem import rdFMCS

import pandas as pd
from tqdm import tqdm

import logging

logger = logging.getLogger(__name__)

tqdm.pandas()

def mol_to_nx(mol):
    G = nx.Graph()
    for atom in mol.GetAtoms():
        G.add_node(atom.GetIdx(),
                   atomic_num=atom.GetAtomicNum())
    for bond in mol.GetBonds():
        G.add_edge(bond.GetBeginAtomIdx(),
                   bond.GetEndAtomIdx(),
                   bond_type=Chem.rdchem.BondType.SINGLE)
    return G

def nx_to_mol(G):
    mol = Chem.RWMol()
    atomic_nums = nx.get_node_attributes(G, 'atomic_num')
    node_to_idx = {}
    for node in G.nodes():
        a=Chem.Atom(atomic_nums[node])
        idx = mol.AddAtom(a)
        node_to_idx[node] = idx

    bond_types = nx.get_edge_attributes(G, 'bond_type')
    for edge in G.edges():
        first, second = edge
        ifirst = node_to_idx[first]
        isecond = node_to_idx[second]
        bond_type = bond_types[first, second]
        mol.AddBond(ifirst, isecond, bond_type)

    return mol

def getSimpleMol(mol):
    return nx_to_mol(mol_to_nx(mol))

def getFMCS(row):
    return rdFMCS.FindMCS([row['mol1'], row['mol2']], timeout=1,
                          bondCompare=Chem.rdFMCS.BondCompare.CompareAny,
                          ringCompare=Chem.rdFMCS.RingCompare.PermissiveRingFusion)

def getComposition(mol):
    atomic_count = defaultdict(lambda : 0)
    for atom in mol.GetAtoms():
        atomic_count[atom.GetAtomicNum()] += 1
    return atomic_count

def getNumC(mol):
    atomic_count = getComposition(mol)
    return atomic_count.get(6)

def getInChIKey(mol):
    try:
        inchikey = Chem.MolToInchiKey(mol)
        if '-' in inchikey: return True
        else: return False
    except:
        return False
    
def main():
    logging.basicConfig(filename='biorex_MCS.log', level=logging.INFO)
    
    df = pd.read_csv('data/pairs_all.tsv', sep='\t')
    
    df = df[df['smiles1'].notna()]
    df = df[df['smiles2'].notna()]
    df = df[df['smiles1']!='None']
    df = df[df['smiles2']!='None']
    logger.info(f'with smiles: {len(df)}' )
    
    df = df[df['smiles1']!='[F,Cl,Br,I-]']
    df = df[df['smiles2']!='[F,Cl,Br,I-]']
    df = df[df['smiles1']!='[F,Cl,Br,I]']
    df = df[df['smiles2']!='[F,Cl,Br,I]']
    logger.info(f'without [F,Cl,Br,I-] error: {len(df)}')
    
    df['simplemol1']=df['smiles1'].apply(lambda x: Chem.MolFromSmiles(x, sanitize=False))
    df['simplemol2']=df['smiles2'].apply(lambda x: Chem.MolFromSmiles(x, sanitize=False))
    
    df = df[df['simplemol1'].notna()]
    df = df[df['simplemol2'].notna()]

    df['inchikey1'] = df['simplemol1'].apply(lambda x: getInChIKey(x))
    df['inchikey2'] = df['simplemol2'].apply(lambda x: getInChIKey(x))
    
    df['has_both_inchikey'] = df.apply(lambda row: row['inchikey1'] and row['inchikey2'], axis=1)
    df['consistent_with_inchikey'] = df.apply(
        lambda row: (row['inchikey1'] and row['inchikey2']) or (not row['inchikey1'] and not row['inchikey2']), axis=1)

    print(df['consistent_with_inchikey'].value_counts())

    df['mol1']=df['simplemol1'].apply(getSimpleMol)
    df['mol2']=df['simplemol2'].apply(getSimpleMol)
    
    df = df[df['mol1'].notna()]
    df = df[df['mol2'].notna()]
    
    logger.info(f'Filtered DF: {len(df)}')
    
    df['MCS']=df.progress_apply(getFMCS, axis=1)
    
    df['smartsMCS']=df['MCS'].apply(lambda x: x.smartsString)
    
    df['comma_mcs'] = df['smartsMCS'].apply(lambda x: ',' in x)
    df = df[df['comma_mcs']==False]
    logger.info(f'removed comma: {len(df)}')
    
    df['molMCS']=df['smartsMCS'].apply(lambda x: Chem.MolFromSmiles(x, sanitize=False))
    
    df  = df[df['molMCS'].notna()]
    logger.info(f'notna MCS: {len(df)}')

    df['numAtomsMCS']=df['MCS'].apply(lambda x: x.numAtoms)
    df['numAtoms1']=df['mol1'].apply(lambda x: x.GetNumAtoms())
    df['numAtoms2']=df['mol2'].apply(lambda x: x.GetNumAtoms())
    
    df['percentConservation1']=df.apply(lambda row: row['numAtomsMCS']/row['numAtoms1']*100, axis=1)
    df['percentConservation2']=df.apply(lambda row: row['numAtomsMCS']/row['numAtoms2']*100, axis=1)
    
    df['numC1'] = df['mol1'].apply(getNumC)
    df['numC2'] = df['mol2'].apply(getNumC)
    df['numCMCS'] = df['molMCS'].apply(getNumC)
    
    df['percentConservationC1']=df.apply(lambda row: row['numCMCS']/row['numC1']*100, axis=1)
    df['percentConservationC2']=df.apply(lambda row: row['numCMCS']/row['numC2']*100, axis=1)
    
    df.to_csv('data/all_percent_conservation_calculated_simple_mol.tsv', sep='\t', index=False)

main()
