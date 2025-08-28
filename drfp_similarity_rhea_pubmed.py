import os
from pathlib import Path
from annoy import AnnoyIndex
from tqdm import tqdm
import gzip
from shutil import copyfileobj
import pandas as pd
import matplotlib.pyplot as plt

tqdm.pandas()

drfp_radius=1
drfp_vector_length=2048

def train_annoy_model(df) -> AnnoyIndex:
    # 2048 is the dimensionality of the fingerprint
    t = AnnoyIndex(len(df.fps.iloc[1]), "angular")
    for i, row in tqdm(df.iterrows(), total=len(df)):
        t.add_item(row.MASTER_ID, row.fps)
    t.build(10)
    return t

def train_model(df):

    t = None
    if not os.path.exists('./clustering'):
        os.mkdir('./clustering')
    model_path = Path(Path(__file__).resolve().parent, "./clustering")
    model_file = Path(model_path, f"rhea_rad{drfp_radius}.ann")
    model_file_compressed = Path(model_path, f"rhea_rad{drfp_radius}.ann.gz")
    # Zip the model as it tends to be a huge memmap

    if not model_file_compressed.exists():
        t = train_annoy_model(df)
        t.save(str(model_file))

    if not model_file.exists():
        with gzip.open(model_file_compressed, "rb") as f_in:
            with open(model_file, "wb") as f_out:
                copyfileobj(f_in, f_out)

        #model_file.unlink() - remove the big model file - normally was after the annoy index was loaded for similarity calculation

    return t

def createMatrix( df_rhea_reactions, df_rhea):
    # print(len(df_rhea_reactions))
    # print(len(df_rhea))
    # exit()
    matrix_sim_file = Path(f'./clustering/matrix-rxn-sim_rad{drfp_radius}.pkl')
    if not matrix_sim_file.exists():

        annoy_index = load_annoy_index()

        df_rhea_reactions[['most_similar_reaction', 'most_similar_reaction_distance']] = df_rhea_reactions.progress_apply(calculateAnnoySimilarityRow, args=[annoy_index, df_rhea, ], axis=1)
        df_rhea_reactions.to_pickle(f"./clustering/calculated_rxn_similarity_rad{drfp_radius}.pkl")

def load_annoy_index():
    model_file = Path(f"./clustering/rhea_rad{drfp_radius}.ann")
    annoy_index = AnnoyIndex(drfp_vector_length, metric="angular")
    annoy_index.load(str(model_file))
    return annoy_index

def calculateAnnoySimilarityRow(row, annoy_index, df_rhea, k = 100000):
    nn_ids, nn_scores = annoy_index.get_nns_by_vector(row.fps, k, include_distances=True)
    #return pd.Series(np.array(nn_scores), index=nn_ids, name=row.MASTER_ID)
    print(nn_ids, nn_scores)
    print('index:', nn_ids[nn_scores.index(min(nn_scores))])
    print(df_rhea[df_rhea.MASTER_ID == nn_ids[nn_scores.index(min(nn_scores))]])
    return pd.Series([min(nn_scores), ';'.join(df_rhea[df_rhea.MASTER_ID == nn_ids[nn_scores.index(min(nn_scores))]]['chebipair'])])

    
def load_dfs():
    df = pd.read_pickle(f'data/drfp_all_pairs_{drfp_vector_length}_rad{drfp_radius}.pkl')
    df.to_csv(f'data/pairs_all_index_rad{drfp_radius}.tsv', sep='\t')
    
    df['rxn']=df.apply(lambda row: row['smiles1']+'>>'+row['smiles2'], axis=1)
    df_biorex = df[df['source']!='Rhea'].copy()
    df_rhea = df[df['source']!='PubMed'].copy()
    return df_biorex, df_rhea

def main():
    df_biorex, df_rhea = load_dfs()
    print(len(df_biorex), len(df_rhea))
    
    df_rhea['MASTER_ID'] = df_rhea.index
    df_biorex['MASTER_ID'] = df_biorex.index
    train_model(df_rhea)
    
    createMatrix(df_biorex, df_rhea)

#main()



df = pd.read_pickle(f'data/drfp_all_pairs_{drfp_vector_length}_rad{drfp_radius}.pkl')
print(len(df))

df = pd.read_pickle(f'./clustering/calculated_rxn_similarity_rad{drfp_radius}.pkl')
df.drop_duplicates(subset=['smiles', 'source'], inplace=True)
print(len(df))
df['transport'] = df['chebipair'].apply(lambda x: x.split('.')[0] == x.split('.')[1])
df = df[df['transport'] == False]
print(len(df))
print(df['source'].unique())
print(len(df))
df = df[df['source']=='PubMed']
# print(df.columns)
# print(df['most_similar_reaction'].describe())
# exit()
#print(df.iloc[0])
plt.hist(df['most_similar_reaction'], bins=200)
print(df['most_similar_reaction'].value_counts())
#plt.ylabel('number of pairs')
plt.xlabel('fps distance', fontsize=16)
plt.text(0.2, 500, f'Total number of pairs:\n{len(df)}', fontsize=16)
plt.tick_params(left = False, labelleft = False, labelsize = 16)
plt.show()