import itertools

import pandas as pd
import numpy as np
import tmap as tm
from faerun import Faerun
from drfp import DrfpEncoder
from matplotlib.colors import ListedColormap
import os
import logging

logger = logging.getLogger(__name__)

rhea_data_location = '/scratch/rheadata/'
rheaversion = 130

def main(drfp_radius=1, drfp_vector_length=2048, conservation_threshold_type='mean', R_or_RB='R', inchimode='with_inchi', drfpvectorpos=True):
    """
    :param drfp_radius: radius of the drfp fp (see more in Probst et al)
    :param drfp_vector_length: length of the drfp fp (see more in Probst et al)
    :param conservation_threshold_type: mean, zero, 90percent
    :param R_or_RB: R (Rhea only), RB (Rhea+Biorex)
    :param inchimode: with_inchi,consistent_inchi, all_inchi
    :param drfpvectorpos: True (only vectors with positive sum), False (including zero sum vectors)
    :return: npair (number of pairs fitting parameters), mean_AC (mean atom conservation)
    """
    
    logging.basicConfig(filename='tmap_drfp.log', level=logging.INFO)
    
    drfp_file = f'data/drfp_all_pairs_{drfp_vector_length}_rad{drfp_radius}.pkl'
    if not os.path.exists(drfp_file):
        df = pd.read_csv('data/all_percent_conservation_calculated_simple_mol.tsv', sep='\t')
        df = df.sample(frac=1).reset_index(drop=True)
        df['rxn_smiles'] = df.apply(lambda row: row['smiles1'] + '>>' + row['smiles2'], axis=1)
        df['fps'] = DrfpEncoder.encode(df['rxn_smiles'],
                                       root_central_atom=False,
                                       radius=drfp_radius,
                                       include_hydrogens=True,
                                       n_folded_length=drfp_vector_length,
                                       show_progress_bar=True)
        df.to_pickle(drfp_file)
    else:
        df = pd.read_pickle(drfp_file)
    
    df.drop(columns=['MASTER_IDS'], inplace=True) # remove unnecessary column
    df['sumdrfp']=df['fps'].apply(lambda x: np.sum(x))
    df = filter_df_to_option(df, R_or_RB=R_or_RB, inchimode=inchimode, drfpvectorpos=drfpvectorpos)
    df_pairs_rhea = annotate_rhea_pairs_with_UniProt_GO_EC(rhea_data_location, rheaversion)
    df = df.merge(df_pairs_rhea, on='chebipair', how='outer') # merge with info for Uniprot, GO, EC for Rhea pairs

    df['has_UniProt']=df.apply(get_UniProt, axis=1) # Identify group by having or not UniProt AC
    df['has_GO']=df.apply(get_GO, axis=1) # Identify group by having or not GO
    df['EC'] = df['rhea_EC'].apply(lambda row: row if type(row)==str else 'PubMed pair') #identify EC group

    df['PercentAllAtomConservation']=\
        df.apply(lambda row: (row['percentConservation1']+row['percentConservation2'])/2, axis=1) # mean atom conservation

    logger.info('Unfiltered counts:')
    logger.info(f"PubMed: {len(df[df['source'] == 'PubMed'])}")
    logger.info(f"Rhea: {len(df[df['source'] == 'Rhea'])}")
    logger.info(f"Rhea+PubMed: {len(df[df['source'] == 'Rhea+PubMed'])}")

    if conservation_threshold_type=='mean':
        conservation_threshold = df[df['source'] != 'PubMed']['PercentAllAtomConservation'].mean()
    elif conservation_threshold_type=='zero':
        conservation_threshold = 0
    elif conservation_threshold_type=='90percent':
        conservation_threshold = 90
        
    plotname = f"molecules_pairs_drfp_{drfp_radius}_{conservation_threshold:.2f}_{R_or_RB}_{inchimode}_{drfpvectorpos}"

    df = df[df['PercentAllAtomConservation']>=conservation_threshold]
    
    logger.info('Filtered counts:')
    logger.info(f"PubMed: {len(df[df['source'] == 'PubMed'])}")
    logger.info(f"Rhea: {len(df[df['source'] == 'Rhea'])}")
    logger.info(f"Rhea+PubMed: {len(df[df['source'] == 'Rhea+PubMed'])}")
    
    df.dropna(subset=['chebipair'], inplace=True)
    logger.info(f"after df.dropna(subset=['chebipair'], inplace=True): {len(df)}")
    build_tmap(df, plotname)
    
    return len(df), df['PercentAllAtomConservation'].mean()

def filter_df_to_option(df, R_or_RB='Rhea', inchimode='with_inchi', drfpvectorpos=True):
    """
    :param df: df to filter
    :param R_or_RB: R (Rhea only), RB (Rhea+Biorex)
    :param inchimode: with_inchi,consistent_inchi, all_inchi
    :param drfpvectorpos: True (only vectors with positive sum), False (including zero sum vectors)
    :return: filtered df
    """
    if R_or_RB == 'R':
        df = df[df['source']!='PubMed']
    if inchimode == 'with_inchi':
        df = df[df['has_both_inchikey'] == True]
    if inchimode == 'consistent_inchi':
        df = df[df['consistent_with_inchikey'] == True]
    if drfpvectorpos == True:
        df = df[df['sumdrfp']>0]
    return df
    
def build_tmap(df, plotname):
    
    # Main function that identifies the position of nodes based on the distance
    lf = tm.LSHForest(2048, 128)

    fps = []
    labels = []
    source_groups = []
    atom_conservation = []
    uniprot_groups = []
    go_groups = []
    EC_groups = []

    for i, row in df.iterrows():
        smiles = row["smiles"]

        fps.append(tm.VectorUint(row['fps']))
        labels.append(
            f'{smiles}'.replace("'", "")+'__'+row['chebipair']
            +'__<a href="https://www.ebi.ac.uk/chebi/searchId.do?chebiId='+row['chebiid1']+ '">'+row['chebiid1']+'</a>'
            +'__<a href="https://www.ebi.ac.uk/chebi/searchId.do?chebiId='+row['chebiid2']+ '">'+row['chebiid2']+'</a>'
            +'__PMIDs: '+ str(row['PMID list'])
            +'__RheaIDs: '+str(row['MASTER_IDS'])
        )
        source_groups.append(row['source'])
        atom_conservation.append(row['PercentAllAtomConservation'])
        uniprot_groups.append(row['has_UniProt'])
        go_groups.append(row['has_GO'])
        EC_groups.append(row['EC'])

    # Create the labels and the integer encoded array for the groups, as they're categorical
    label_groups = dict()
    groups = dict()
    labels_source_groups, source_groups = Faerun.create_categories(source_groups)
    labels_uniprot_groups, uniprot_groups = Faerun.create_categories(uniprot_groups)
    labels_go_groups, go_groups = Faerun.create_categories(go_groups)
    labels_EC_groups, EC_groups = Faerun.create_categories(EC_groups)
    groups['source_groups']=source_groups
    groups['uniprot_groups']=uniprot_groups
    groups['go_groups']=go_groups
    groups['EC_groups']=EC_groups
    groups['atom_conservation']=atom_conservation
    label_groups['labels_source_groups']=labels_source_groups
    label_groups['labels_uniprot_groups']=labels_uniprot_groups
    label_groups['labels_go_groups']=labels_go_groups
    label_groups['labels_EC_groups']=labels_EC_groups
    label_groups['label_atom_conservation']=None

    lf.batch_add(fps)
    lf.index()
    cfg = tm.LayoutConfiguration()
    cfg.k = 100
    cfg.sl_repeats = 2
    cfg.mmm_repeats = 2
    cfg.node_size = 2
    x, y, s, t, _ = tm.layout_from_lsh_forest(lf, config=cfg)

    # Define a colormap highlighting approved vs non-approved
    cmapECblack = ListedColormap(
        ["tomato", "chartreuse", "skyblue", "royalblue", "magenta", "gold", "darkorange", "#737373", '#2d2d2d', "black"])
    #cmp_source = ListedColormap(["royalblue",  "#d9381e", '#dfff00'], name="custom")
    cmp_source = ListedColormap(["#78E0C2", "#E30613", '#F6D0D0'], name="custom")
    cmapUniProt = ListedColormap(["royalblue",  '#2d2d2d', "#d9381e", '#dfff00'])
    cmap_go = ListedColormap(["#737373", "#d9381e", '#ffd1dc'], name='go')
    colormaps=dict()
    colormaps['cmp_source']=cmp_source
    colormaps['cmapUniProt']=cmapUniProt
    colormaps['cmap_go']=cmap_go
    colormaps['cmapECblack']=cmapECblack
    colormaps['atom_conservation'] ='viridis'

    plot_faerun(plotname, coords=[x, y, s, t], labels=labels, groups=groups, label_groups=label_groups, colormaps=colormaps)

def annotate_rhea_pairs_with_UniProt_GO_EC(rhea_data_location, rheaversion):
    df_pairs_rhea = pd.read_csv('data/rhea_pairs_no_hub_yes_structure.tsv', sep='\t')
    logger.info(f'Total pairs rhea: {len(df_pairs_rhea)}')
    
    df_rhea_swissprot = pd.read_csv(f'{rhea_data_location}/rhea-versions/{rheaversion}/tsv/rhea2uniprot_sprot.tsv', sep='\t')
    rheas_uniprot = set(df_rhea_swissprot['MASTER_ID'].to_list())
    df_pairs_rhea['has_rhea_UniProt'] = df_pairs_rhea['MASTER_IDS'].apply(
        lambda x: len(set([int(i) for i in x.split(';')]).intersection(rheas_uniprot)) > 0)
    df_pairs_rhea = df_pairs_rhea[['chebipair', 'has_rhea_UniProt', 'MASTER_IDS']]

    df_rhea_GO = pd.read_csv(f'{rhea_data_location}/rhea-versions/{rheaversion}/tsv/rhea2go.tsv', sep='\t')
    rheas_go = set(df_rhea_GO['MASTER_ID'].to_list())
    df_pairs_rhea['has_rhea_GO'] = df_pairs_rhea['MASTER_IDS'].apply(
        lambda x: len(set([int(i) for i in x.split(';')]).intersection(rheas_go)) > 0)

    df_rhea_EC = pd.read_csv(f'{rhea_data_location}/rhea-versions/{rheaversion}/tsv/rhea2ec.tsv', sep='\t')
    df_rhea_EC['EC1'] = df_rhea_EC['ID'].apply(lambda x: x.split('.')[0])
    df_pairs_rhea['rhea_EC'] = df_pairs_rhea['MASTER_IDS'].apply(get_ECs, args=[df_rhea_EC, ])
    return df_pairs_rhea

def plot_faerun(plotname, coords=[], labels=[], groups=dict(), label_groups=dict(), colormaps=dict()):
    """
    Faerun - package from Daniel Probst that plots the dots with the pictures on top
    :return: produces .js and .html to view TMAPs
    """
    x, y, s, t = coords[0], coords[1], coords[2], coords[3]
    
    f = Faerun(
        clear_color="#222222",
        coords=False,
        view="front",
        impress='made with <a href="http://tmap.gdb.tools" target="_blank">tmap</a><br />and <a href="https://github.com/reymond-group/faerun-python" target="_blank">faerun</a><br /><a href="https://gist.github.com/daenuprobst/5cddd0159c0cf4758fb16b4b4acbef89">source</a>',
    )

    f.add_scatter(
        "Biorexrhea",
        {
            "x": x,
            "y": y,
            "c": [
                groups['source_groups'],
                groups['uniprot_groups'],
                groups['go_groups'],
                groups['EC_groups'],
                groups['atom_conservation']
            ],
            "labels": labels,
        },
        shader="smoothCircle",
        colormap=[
            colormaps['cmp_source'],
            colormaps['cmapUniProt'],
            colormaps['cmap_go'],
            colormaps['cmapECblack'],
            colormaps['atom_conservation']

        ],
        point_scale=2.5,
        categorical=[True,
                     True,
                     False],
        has_legend=True,
        legend_labels=[
            label_groups['labels_source_groups'],
            label_groups['labels_uniprot_groups'],
            label_groups['labels_go_groups'],
            label_groups['labels_EC_groups'],
            label_groups['label_atom_conservation']
        ],
        series_title=[
            "Source",
            "UniProt coverage",
            "GO coverage",
            "EC classes per pair",
            "Percent atom conservation"
        ],
        selected_labels=["SMILES",  "Name", "ChEBI ID 1", "ChEBI ID 2"],
        title_index=1,
        legend_title="",
    )

    f.add_tree("biorexrheatree", {"from": s, "to": t}, point_helper="Biorexrhea")

    f.plot(plotname, template="smiles")

def get_UniProt(row):
    if row['has_rhea_UniProt'] == True and  type(row['UniProt list']) == str:
        return 'Rhea and PubMed +UniProt'
    if row['has_rhea_UniProt'] == True:
        return 'Rhea +UniProt'
    if type(row['UniProt list']) == str:
        return 'PubMed +UniProt'
    return 'PubMed or Rhea with no UniProt'
    
def get_ECs(master_ids, df_ecs):
    ldict = \
         {'1':'EC 1: Oxidoreductases',
         '2':'EC 2: Transferases',
         '3':'EC 3: Hydrolases',
         '4':'EC 4: Lyases',
         '5':'EC 5: Isomerases',
         '6':'EC 6: Ligases',
         '7':'EC 7: Translocases'}
    master_ids = [int(i) for i in master_ids.split(';')]
    df_set = df_ecs[df_ecs['MASTER_ID'].isin(master_ids)]
    ECs = list(set(df_set['EC1'].to_list()))
    ECs.sort()
    if ECs:
        if len(ECs)==1: return ldict[ECs[0]]
        else: return 'Multiple ECs'
    return 'No EC'

def get_GO(row):
    if row['has_rhea_GO']==True:
        return 'Rhea +GO'
    if row['source']=='PubMed':
        return 'PubMed only pair'
    return 'Rhea -'

inchi_types=['all']
drfpvectorpos=[False]
sourcescopes=['RB']
radii=[2]
conservation_thresholds=['mean']

# inchi_types=['with_inchi', 'consistent_inchi', 'all']
# drfpvectorpos=[True, False]
# sourcescopes=['R','RB']
# radii=[1,2,3]
# conservation_thresholds=['mean', 'zero', '90percent']

options = list(itertools.product(radii, conservation_thresholds, sourcescopes, inchi_types, drfpvectorpos))

if __name__ == "__main__":
    w = open('summary_options.tsv', 'w')
    w.write('radius\tconservation_threshold\tsourcescopes\tinchi_types\tdrfpvectorpos\tnpairs\tmean_atom_conservation\n')
    for option in options:
        print(option)
        npairs, mean_AC = main(drfp_radius=option[0], conservation_threshold_type=option[1], R_or_RB=option[2], inchimode=option[3], drfpvectorpos=option[4])
        w.write(f'{option[0]}\t{option[1]}\t{option[2]}\t{option[3]}\t{option[4]}\t{npairs}\t{mean_AC}\n')
    w.close()