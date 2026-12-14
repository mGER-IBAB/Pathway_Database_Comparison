
import matplotlib.pyplot as plt
import numpy as np

from matplotlib import cm
from matplotlib.ticker import AutoMinorLocator


# plot size
fig = plt.figure(figsize=(20, 20))
ax = fig.add_subplot(111, projection='3d')


# Data for graph
# X-axis
Dbs = ['Cancer Cell Map', 'ConsensusPathDB', 'GenomeNet', 'Human Metabolome\nDatabase', 'KEGG', 'NCBI Biosystems', 'PANTHER', 'PathBank', 'pathDIP', 'Pathway Commons', 'PharmGKB', 'Reactome', 'The Small Molecule\nPathway Database', 'WikiPathways']

# Y-axis
Pathways = ['p53', 'EGFR', 'Ubiquiti0tion', 'TGFB', 'IL (Interleukin)', 'Protein ki0se', 'MAPK', 'Hedgehog', 'Insulin transduction', 'Toll-Like Receptor(TLR)', 'TCA Cycle', 'Wnt', 'ROCK', 'Leptin', 'Steroidogenesis', 'Oxidative Phosphorylation', 'Urea Cycle', 'Purine Degradation', 'RAS', 'Akt', 'mTOR', 'NF kappaB', 'met', 'JNK', 'Notch', 'Lipolysis', 'Phenylalanine Metabolism', 'cAMP', 'JAK/STAT', 'Ghrelin', 'Hippo', 'nrf2', 'igf', 'PPAR', 'Interferon', 'Electron Transport Chain', 'TWEAK', 'PD-1', 'TNF', 'SAM Cycle', 'emt', 'p16', 'Rb', 'GABA', 'Eph', 'Amyloidogenic', 'Base-excision Repair', 'Double-Strand Break Repair', 'Kisspeptin', 'Melanocortin']
# z-axis
data = np.array([[1.0, 43, 1.0, 0.0, 1, 0.5, 0.0, 0.5, 14.0, 1.0, 0, 32.5, 0, 0.0],
                 [0.0, 1, 1.0, 1.0, 1, 0.0, 0.0, 1.0, 5.0, 0.0, 0, 1.0, 0, 1.0],
                 [0.0, 1, 0.0, 1.0, 1, 1.0, 0.0, 0.0, 4.0, 1.0, 1, 0.0, 0, 1.0],
[0.0, 0, 0.0, 0.0, 1, 0.5, 0.0, 0.5, 1.0, 1.0, 1, 1.0, 0, 1.0],
[0.0, 0, 1.0, 1.0, 1, 1.0, 0.0, 0.5, 0.0, 1.0, 0, 1.0, 0, 1.0],
[0.0, 6, 0.0, 1.0, 1, 0.5, 0.0, 0.5, 0.0, 0.5, 1, 650.0, 0, 0.0],
[4.0, 34, 1.0, 0.0, 0, 1.0, 0.0, 1.0, 27.0, 1.0, 0, 49.5, 0, 0.0],
[0.0, 1, 1.0, 0.0, 1, 1.0, 0.0, 0.0, 2.5, 1.0, 0, 0.0, 0, 1.0],
[0.0, 0, 0.0, 1.0, 1, 1.0, 0.0, 0.6666666666666666, 0.0, 1.0, 0, 1.0, 0, 1.0],
[0.0, 1, 1.0, 0.0, 1, 0.0, 1.0, 2.0, 1.0, 1.0, 0, 1.0, 1, 2.0],
[1.0, 1, 1.0, 1.0, 0, 0.0, 0.0, 1.0, 0.0, 0.0, 0, 1.0, 0, 1.0],
[0.0, 1, 1.0, 0.0, 1, 0.0, 0.0, 0.0, 4.0, 0.0, 0, 1.0, 0, 1.0],
[0.0, 2, 0.0, 1.0, 1, 0.5, 0.0, 0.0, 0.0, 0.5, 0, 5.0, 0, 0.0],
[0.0, 1, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 4.0, 1.0, 0, 1.0, 0, 4.0],
[0.5, 1, 0.5, 1.0, 0, 0.0, 0.0, 1.0, 0.0, 0.0, 0, 0.0, 0, 1.0],
[0.0, 1, 0.0, 0.5, 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0, 0.5, 0, 1.0],
[1.0, 1, 0.5, 1.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 1.0, 0, 1.0],
[0.0, 1, 1.0, 0.0, 1, 1.0, 0.0, 1.0, 0.0, 0.0, 0, 0.0, 0, 1.0],
[0.0, 1, 1.0, 1.0, 0, 0.0, 0.0, 0.0, 2.5, 0.0, 0, 0.0, 0, 1.0],
[0.0, 1, 1.0, 1.0, 0, 0.0, 0.0, 0.0, 3.5, 0.0, 0, 0.0, 0, 1.0],
[0.0, 1, 1.0, 1.0, 1, 0.0, 0.0, 0.0, 1.0, 0.0, 0, 1.0, 0, 1.0],
[0.0, 5, 1.0, 0.0, 0, 0.0, 0.0, 1.0, 0.0, 1.0, 0, 43.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 1.0, 2.0, 0.0, 0, 1.0, 1, 1.0],
[1.0, 8, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 5.0, 0.0, 0, 17.0, 0, 0.0],
[0.0, 49, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 10.5, 0.0, 0, 24.5, 0, 3.0],
[0.5, 1, 0.5, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 1.0],
[0.0, 1, 1.0, 0.0, 0, 0.0, 0.0, 1.0, 0.0, 0.0, 0, 0.0, 0, 1.0],
[0.0, 0, 1.0, 0.0, 0, 0.5, 0.0, 1.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 9, 0.0, 0.0, 0, 0.0, 0.0, 1.0, 0.0, 0.0, 0, 1.0, 0, 0.0],
[0.0, 3, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0, 2.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 2.0, 0.0, 0, 1.0, 0, 2.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0, 1.0, 0, 1.5],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 3.0, 0.0, 0, 1.0, 0, 1.0],
[0.0, 0, 1.0, 0.0, 0, 0.0, 0.0, 0.0, 1.0, 0.0, 0, 0.0, 0, 2.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 0.0, 1.0, 0, 0.0, 0, 3.0],
[0.0, 1, 0.0, 1.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 1.0],
[0.0, 0, 0.0, 0.0, 0, 0.5, 0.0, 0.5, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 1, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 43.0, 0, 0.0],
[0.0, 1, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.5, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 1, 0.0, 0.0, 0.5, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 1.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.5, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 1, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 1.0, 0, 0.0],
[0.0, 1, 0.0, 0.0, 1, 0.0, 0.0, 0.0, 2.0, 1.0, 0, 1.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0],
[0.0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0, 0.0]])
# from Z-axis data
column = 14  # equal to X-axis entries
rows = 50  # equal to Y-axis entries

x1 = np.arange(0, column) + 0.1  # x-Axis ticks co-ordiates
y1 = np.arange(0, rows +1, 2)    # Y-axis ticks co-ordinates
 # Z-axis ticks co-ordinates


x = np.arange(0, column)
y = np.arange(0, rows)
x, y = np.meshgrid(x + 0.2, y + 0.2)

x = x.flatten()
y = y.flatten()
z = np.zeros(column * rows)

# Bar dimensions
dx = np.ones(column * rows) * 0.5
dy = np.ones(column * rows) * 0.5
dz = data.flatten()

#Graph Color
values = np.linspace(0.2, 1, x.shape[0])
viridis = cm.get_cmap('viridis', x.shape[0])
colors = plt.cm.viridis(values)

#Plot the Graph
ax.bar3d(x, y, z, dx, dy, dz, alpha=0.7, color=colors)

#Graph Title


# Graph axis labels & Position
ax.xaxis.set_ticks_position('bottom')
ax.set_xticks(x1, Dbs, fontsize='xx-small', rotation=90,horizontalalignment='right', verticalalignment='bottom', color="red",  wrap='True')
ax.tick_params(axis='x', which='major', pad=-5)


ax.yaxis.set_ticks_position('top')
ax.set_yticks(y1, fontsize='x-small', rotation=-15, horizontalalignment='left', verticalalignment='top', color="blue", wrap='True')
ax.tick_params(axis='y', which='major', labelsize=5.5, pad=0)

# Y-axis minor ticks (ticks bet two labels)
ax.yaxis.set_minor_locator(AutoMinorLocator(1))

# z-axis minor ticks
ax.zaxis.set_minor_locator(AutoMinorLocator(2))

# Graph axis labels
ax.set_xlabel("Database", labelpad=+20, weight='bold', color='blue')
ax.set_ylabel(" Pathways", weight='bold')
ax.set_zlabel("No. of Hits", weight='bold')

# Show plot #Results
plt.show()
