import pandas as pd
import networkx as nx

df_chebi_relation = pd.read_csv('data/relation.tsv', sep='\t')
# 'ID', 'TYPE', 'INIT_ID', 'FINAL_ID', 'STATUS'
df_chebi_relation = df_chebi_relation[df_chebi_relation['TYPE'].isin(['is_a'])]

desired_targets = [25676, 18059, 16646]#, 33853, 26401, 39447]

G = nx.DiGraph()
fromnodes=df_chebi_relation['FINAL_ID'].to_list()
tonodes=df_chebi_relation['INIT_ID'].to_list()
for x,y in zip(fromnodes,tonodes):
    G.add_edge(x,y)

def return_defined_class(chebi_id):
    if chebi_id == 25676:
        return 'oligopeptide'
    if chebi_id == 18059:
        return 'lipid'
    if chebi_id == 16646:
        return 'carbohydrate'
    # if chebi_id == 33853:
    #     return 'phenol'
    # if chebi_id == 26401:
    #     return 'purine'
    # if chebi_id == 39447:
    #     return 'pyrimidines'
    return 'other_class'

def assign_class_to_chebi_id(chebi_id):
    classes_identified = []
    if not chebi_id in G.nodes():
        return 'other_class'
    for class_chebiid in desired_targets:
        if nx.has_path(G, chebi_id, class_chebiid):
            classes_identified.append(class_chebiid)
        else:
            classes_identified.append('other_class')
    names = set([return_defined_class(c_id) for c_id in classes_identified])-{None}
    if names == {'other_class'}:
        return 'other_class'
    names = names-{'other_class'} # there is always other class, like ion. We focus on lipids, carbs and oligopeptides
    return ', '.join(names)

compound_class = assign_class_to_chebi_id(194023)
print(compound_class)