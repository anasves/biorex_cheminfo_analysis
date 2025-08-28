import matplotlib.pyplot as plt
import pandas as pd

df = pd.read_csv('summary_options.tsv', sep = '\t')
df['title'] = df.apply(lambda row: str(row['radius'])+'_'+row['conservation_threshold']
									+'_'+row['sourcescopes']
								   +'_'+row['inchi_types']+'_'+str(row['drfpvectorpos']), axis=1)
df_rhea = df[df['sourcescopes']=='R']
df_rhea_biorex = df[df['sourcescopes']=='RB']

df_rhea_zero = df_rhea[df_rhea['conservation_threshold']=='zero']
df_rhea_mean = df_rhea[df_rhea['conservation_threshold']=='mean']
df_rhea_biorex_zero = df_rhea_biorex[df_rhea_biorex['conservation_threshold']=='zero']
df_rhea_biorex_mean = df_rhea_biorex[df_rhea_biorex['conservation_threshold']=='mean']

# ax=df.plot.bar(x='title', y='npairs')
# plt.title('df_rhea_zero')
# plt.ylabel('number of pairs')
# plt.xlabel('setting')
# plt.show()

# ax=df_rhea_zero.plot.bar(x='title', y='npairs')
# plt.title('df_rhea_zero')
# plt.ylabel('number of pairs')
# plt.xlabel('setting')
# plt.show()

# ax=df_rhea_biorex_zero.plot.bar(x='title', y='npairs')
# plt.title('df_rhea_biorex_zero')
# plt.ylabel('number of pairs')
# plt.xlabel('setting')
# plt.show()

# ax=df_rhea_biorex_mean.plot.bar(x='title', y='npairs')
# plt.title('df_rhea_mean')
# plt.ylabel('number of pairs')
# plt.xlabel('setting')
# plt.show()

# ax=df_rhea_zero.plot.bar(x='title', y='npairs')
# plt.title('df_rhea_biorex_mean')
# plt.ylabel('number of pairs')
# plt.xlabel('setting')
# plt.show()
