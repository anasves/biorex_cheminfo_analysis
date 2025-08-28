""" anastasia,
> can you use this file to redo the atom conservation and drfp calculations?
> is it possible for you to generate files named/formatted like this:
>
> 1. atom_conservation.tsv
> CHEBI ID 1
> CHEBI ID 2
> Atom conservation
>
> 2. drfp.tsv
> CHEBI ID 1
> CHEBI ID 2
> Min DRFP distance
>
> this will make it easier to merge them with the other files i create."""

import pandas as pd
import os

drfp_radius=2
drfp_vector_length=2048

if not os.path.exists(f'output_rad{drfp_radius}'):
	os.mkdir(f'output_rad{drfp_radius}')

df = pd.read_pickle(f'./clustering/calculated_rxn_similarity_rad{drfp_radius}.pkl')
print(df.columns)
print(len(df))
print(df['source'].unique())
print(len(df[df['source']=='Rhea']))
print(len(df[df['source']=='PubMed']))
print(len(df[df['source']=='Rhea+PubMed']))

df['PercentAllAtomConservation'] = df.apply(lambda row: (row['percentConservation1'] + row['percentConservation2']) / 2,
											axis=1)
df['chebi1']=df['chebiid1'].apply(lambda x: x.replace('CHEBI:', ''))
df['chebi2']=df['chebiid2'].apply(lambda x: x.replace('CHEBI:', ''))
atom_conservation = df[['chebi1', 'chebi2', 'PercentAllAtomConservation']]
print(atom_conservation.shape)
atom_conservation.to_csv(f'output_rad{drfp_radius}/atom_conservation.tsv', sep='\t', index=False, header=None)

# drfp.tsv
drfp = df[['chebi1', 'chebi2', 'most_similar_reaction']]
print(drfp.shape)
drfp.to_csv(f'output_rad{drfp_radius}/drfp.tsv', sep='\t', index=False, header=None)


