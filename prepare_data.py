import pandas as pd
import sys
import logging
sys.path.append('/scratch/pyrheadb/src/')
from pyrheadb.RheaDB import RheaDB
from pyrheadb.ReactionNetwork import ReactionNetwork
logger = logging.getLogger(__name__)

def create_pairs_file(rdb, rhea_network):
 
    df_smiles = rdb.rhea_reaction_long_format_smiles_chebi
    dict_chebi_smiles = dict(zip(df_smiles['chebiid'], df_smiles['smiles']))

    with open('data/rhea_pairs_no_hub.tsv', 'w') as w:
        for edge in rhea_network.edges():
            w.write(f'{edge[0]}\t{edge[1]}\t{dict_chebi_smiles.get(edge[0])}\t{dict_chebi_smiles.get(edge[1])}\t{";".join([str(i) for i in rhea_network[edge[0]][edge[1]]["MASTER_ID"]])}\n')

def preprocess_biorex():
    """
    Process initial biorex data (obtained after getting only pairs with SMILES)
    :return:
    """
    df_biorex = pd.read_csv('data/biorex_pair_smiles.tsv', sep='\t') #, names=['chebi1', 'chebi2', 'smiles1', 'smiles2'])
    df_biorex.rename(columns={"CHEBI ID 1":'chebiid1', "CHEBI ID 2":'chebiid2', "SMILES 1":'smiles1', "SMILES 2":'smiles2'}, inplace=True)
    
    logger.info(f'PubMed pairs total len: {len(df_biorex)}')
    df_biorex['chebipair'] = df_biorex.apply(lambda row: '.'.join(sorted([row['chebiid1'], row['chebiid2']])), axis=1)
    df_biorex.drop_duplicates(subset=['chebipair'], inplace=True)
    return df_biorex

def preprocess_rhea():
    # Preprocess Rhea
    rdb = RheaDB()
    rdb.set_rhea_data_location('/scratch/rheadata/')
    rdb.set_rhea_version(rheaversion=130)
    rdb.downloadRheaVersionFull()
    rdb.loadRhea()
    rdb.loadLongTableReactionParticipats()
    rxnnet = ReactionNetwork()
    rxnnet.buildNetworkFromLongFormatTable(rdb.rhea_reaction_long_format_smiles_chebi)
    create_pairs_file(rdb, rxnnet.participants_graph)
    
    df_rhea = pd.read_csv('data/rhea_pairs_no_hub.tsv', sep='\t', names=['chebiid1', 'chebiid2', 'smiles1', 'smiles2', 'MASTER_IDS'])
    df_rhea = df_rhea.dropna()
    df_rhea['chebipair'] = df_rhea.apply(lambda row: '.'.join(sorted([row['chebiid1'], row['chebiid2']])), axis=1)
    df_rhea.drop_duplicates(subset=['chebipair'], inplace=True)
    logger.info(f'Number of Rhea pairs: {len(df_rhea)}')
    df_rhea.to_csv('data/rhea_pairs_no_hub_yes_structure.tsv', sep='\t', index=False)
    return df_rhea

def main():
    logging.basicConfig(filename='prepare_data.log', level=logging.INFO)
    df_rhea = preprocess_rhea()
    df_biorex=preprocess_biorex()
    
    common_pairs = set(df_rhea['chebipair'].to_list()).intersection(set(df_biorex['chebipair']))
    
    df_rhea_only = df_rhea[~df_rhea['chebipair'].isin(common_pairs)].copy()
    df_rhea_only['source']='Rhea'
    logger.info(f'Rhea only pairs: {len(df_rhea_only)}')
    
    # Identify common pairs and unique pubmed pairs in biorex
    df_biorex['source']=df_biorex['chebipair'].apply(lambda x: 'Rhea+PubMed' if x in common_pairs else 'PubMed')
    # Concatenate with Rhea-only pairs
    df = pd.concat([df_rhea_only, df_biorex])
    logger.info(f'Total pairs: PubMed, Rhea, PubMed+Rhea: {len(df)}')
    # clean df from artefacts
    df.dropna(subset=['source'],
              inplace=True)  # remove pairs where source is not annotated ('PubMed', 'Rhea', 'Rhea+PubMed')
    df['transport'] = df['chebipair'].apply(lambda x: x.split('.')[0] == x.split('.')[1])  # calculate transport pairs
    df = df[df['transport'] == False]  # remove transport pairs
    df['smiles'] = df.apply(lambda row: row['smiles1'] + '.' + row['smiles2'], axis=1)
    df.drop_duplicates(subset=['smiles', 'source'], inplace=True)  # remove smiles and source duplicates
    df = df[df['source'].isin(['PubMed', 'Rhea', 'Rhea+PubMed'])]  # keep only pairs from the 3 sources
    logger.info(f'Len of pairs df after cleaning artefacts: {len(df)}')
    logger.info(f"PubMed: {len(df[df['source'] == 'PubMed'])}")
    logger.info(f"Rhea: {len(df[df['source'] == 'Rhea'])}")
    logger.info(f"Rhea+PubMed: {len(df[df['source'] == 'Rhea+PubMed'])}")
    
    df.to_csv('data/pairs_all.tsv', sep='\t', index=False)
    
main()