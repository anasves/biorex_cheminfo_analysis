import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

df = pd.read_csv('data/all_percent_conservation_calculated_simple_mol.tsv', sep='\t', usecols = ['source', 'percentConservation1', 'percentConservation2'])

df['PercentAllAtomConservation']=\
        df.apply(lambda row: (row['percentConservation1']+row['percentConservation2'])/2, axis=1) # mean atom conservation

source_colors = {
    'PubMed': 'royalblue',
    'Rhea+PubMed': '#dfff00' ,
    'Rhea': '#d9381e'
}

def adjacent_values(vals, q1, q3):
    upper_adjacent_value = q3 + (q3 - q1) * 1.5
    upper_adjacent_value = np.clip(upper_adjacent_value, q3, vals[-1])

    lower_adjacent_value = q1 - (q3 - q1) * 1.5
    lower_adjacent_value = np.clip(lower_adjacent_value, vals[0], q1)
    return lower_adjacent_value, upper_adjacent_value


def set_axis_style(ax, labels):
    ax.set_xticks(np.arange(1, len(labels) + 1), labels=labels)
    ax.set_xlim(0.25, len(labels) + 0.75)


desired_order = ['PubMed', 'Rhea', 'Rhea+PubMed']
sources = [source for source in desired_order if source in df['source'].unique()]
data = [sorted(df[df['source']==source]['PercentAllAtomConservation']) for source in sources]


#fig, (ax1, ax2) = plt.subplots(nrows=1, ncols=2, figsize=(9, 4), sharey=True)
fig, (ax1, ax2) = plt.subplots(nrows=1, ncols=2, figsize=(9, 4), dpi=300)
# Box plot with patch_artist=True to allow coloring
box = ax1.boxplot(data, notch=True, patch_artist=True, 
                 medianprops=dict(color='black', linewidth=2),       # Median line
                 whiskerprops=dict(color='black'),                   # Whiskers
                 capprops=dict(color='black'),                       # Caps,
                 whis=[5, 95],
                 flierprops=dict(marker='o', color='black', alpha=0.5)) # Outliers

# Assign colors to each box based on the source
for patch, source in zip(box['boxes'], sources):
    patch.set_facecolor(source_colors[source])  # Set the box color based on the source

# Customize plot
ax1.set_title('Box plot of Percent Atom Conservation')
ax1.set_ylabel('Percent atom conservation')
ax1.set_xticks(np.arange(1, len(sources) + 1))
ax1.set_xticklabels(sources, rotation=45, ha='right')  # Rotate labels for clarity
ax1.set_xlabel('Pair source')

ax2.set_title('Violin plot of Percent Atom Conservation')
parts = ax2.violinplot(
        data, showmeans=False, showmedians=False,
        showextrema=False)

for pc, source in zip(parts['bodies'], sources):
    pc.set_facecolor(source_colors[source])  # Set face color
    pc.set_edgecolor('black')                # Set edge color
    pc.set_alpha(1)                          # Set transparency

# Calculate quartiles and medians individually
quartile1 = []
medians = []
quartile3 = []

for d in data:
    quartile1.append(np.percentile(d, 25))
    medians.append(np.percentile(d, 50))
    quartile3.append(np.percentile(d, 75))
    print('Mean:', np.mean(d))
    print('Median:', np.median(d))

quartile1 = np.array(quartile1)
medians = np.array(medians)
quartile3 = np.array(quartile3)

whiskers = np.array([
    adjacent_values(sorted_array, q1, q3)
    for sorted_array, q1, q3 in zip(data, quartile1, quartile3)])
whiskers_min, whiskers_max = whiskers[:, 0], whiskers[:, 1]

inds = np.arange(1, len(medians) + 1)
ax2.scatter(inds, medians, marker='o', color='white', s=30, zorder=3)
ax2.set_ylabel('Percent atom conservation')
ax2.set_xlabel('Pair source')
ax2.vlines(inds, quartile1, quartile3, color='k', linestyle='-', lw=5)
ax2.vlines(inds, whiskers_min, whiskers_max, color='k', linestyle='-', lw=1)

# set style for the axes
labels = sources
for ax in [ax1, ax2]:
    set_axis_style(ax, labels)

plt.subplots_adjust( wspace=0.05)
fig.tight_layout()
output_filename = 'percent_atom_conservation.png'
plt.savefig(output_filename, dpi=600, bbox_inches='tight')

output_filename = 'percent_atom_conservation.svg'
plt.savefig(output_filename, bbox_inches='tight')
