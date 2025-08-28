import pandas as pd
from drfp import DrfpEncoder
from pathlib import Path
from annoy import AnnoyIndex

drfp_radius=1
drfp_vector_length=2048

def drfp_df():
	df = pd.read_csv('data/all_percent_conservation_calculated_simple_mol.tsv', sep='\t')
	df = df.sample(frac=1).reset_index(drop=True)
	df = df[df['chebiid1']=='CHEBI:1156']
	df = df[df['chebiid2']=='CHEBI:17263']
	df['rxn_smiles'] = df.apply(lambda row: row['smiles1'] + '>>' + row['smiles2'], axis=1)
	print(df['rxn_smiles'].iloc[0])
	df['fps'] = DrfpEncoder.encode(df['rxn_smiles'],
								   root_central_atom=True,
								   radius=drfp_radius,
								   include_hydrogens=True,
								   n_folded_length=drfp_vector_length,
								   show_progress_bar=True)
	return df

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


def annoy_similarity():
	df = drfp_df()
	df['MASTER_ID']=df.index
	# df1 = df[df['chebiid1']=='CHEBI:1156']
	# df1 = df1[df1['chebiid2']=='CHEBI:17263']
	print(sum(df.iloc[0].fps.tolist()))
	# with open('fps1.csv', 'w') as w:
	#     w.write(sum(df1.iloc[0].fps.tolist()))
	# df2 = df[df['chebiid1']=='CHEBI:1156']
	# df2 = df2[df2['chebiid2']=='CHEBI:1189']
	# with open('fps2.csv', 'w') as w:
	#     w.write(sum(df2.iloc[0].fps.tolist()))
	# print(sum(df2.iloc[0].fps.tolist()))
	exit()
	annoy_index = load_annoy_index()
	print(df.columns)
	res = calculateAnnoySimilarityRow(df.iloc[0], annoy_index, df)
	print(res)

annoy_similarity()

exit()