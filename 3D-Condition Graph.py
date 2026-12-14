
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
Condition = ["Alzheimer's", 'Breast cancer', 'Colorectal Cancer', 'Cystic Fibrosis', 'Diabetes Mellitus', 'Esophageal Cancer', 'Gastric Cancer', 'Gout', 'Hepatitis', 'Homocystinuria', 'Hyperammonemia', 'hypothalamus-pituitary-axis', 'Liver Cancer', 'Lung cancer', 'Meiosis', 'MELAS', 'Myocardial infarction', 'Nephritis', 'Obesity', 'Oral/Oropharyngeal Cancer', 'Ovarian cancer', 'Phenylketonuria', 'Prostate Cancer', 'Psoriasis', 'Pyruvate dehydrogenase\ncomplex (PDC) deficiency', 'Rheumatoid Arthritis', 'Sexual Differentiation', 'Skin cancer', 'Spermatogenesis', 'Xenobiotic metabolism']
# z-axis
data = np.array([[0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 1.0],
[0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0, 0.0, 1.0, 0.0, 3.0, 0.0, 0.0, 2.0],
[0.0, 0.0, 0.0, 6.5, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 3.0],
[0.0, 2.0, 1.0, 0.0, 1.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
[0.0, 3.0, 7.0, 4.0, 7.0, 0.0, 0, 1.0, 1.5, 0.0, 0.0, 0.0, 0.0, 4.0],
[0.0, 0.0, 1.0, 10.0, 1.0, 0.0, 0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0],
[0.0, 2.0, 1.0, 11.0, 2.0, 0.0, 0, 0.0, 0.6666666666666666, 0.0, 2.0, 0.0, 0.0, 2.0],
[0.0, 1.0, 1.0, 1.0, 1.5, 0.0, 0, 1.0, 0.3333333333333333, 0.0, 0.0, 0.0, 0.0, 0.0],
[0.0, 3.0, 2.0, 2.5, 3.0, 0.0, 0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0],
[3.3333333333333335, 1.5, 2.6666666666666665, 0.0, 3.5, 0.0, 0, 2.5, 0.0, 1.0, 0.0, 5.0, 2.0, 2.0],
[1.3333333333333333, 1.0, 1.0, 0.0, 2.5, 0.0, 0, 2.0, 0.0, 2.0, 0.0, 0.0, 1.0, 5.0],
[0.3333333333333333, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 2.5, 0.0, 0.5, 0.0, 3.0, 1.0, 5.0],
[4.5, 0.0, 2.0, 0.0, 1.0, 0.0, 0, 5.0, 0.0, 0.5, 0.0, 4.0, 3.0, 5.0],
[4.5, 0.0, 2.0, 0.0, 3.0, 1.0, 0, 8.0, 0.0, 0.5, 0.0, 6.0, 7.0, 1.0],
[18.5, 0.0, 0.5, 0.0, 1.0, 4.5, 0, 4.0, 0.0, 1.0, 0.0, 0.0, 9.0, 2.5],
[1.0, 0.0, 0.6666666666666666, 0.0, 0.0, 2.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
[0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 5.0, 0.0, 0.0, 0.0, 1.0, 3.5, 1.0],
[0.6666666666666666, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 8.5, 0.0, 0.0, 0.0, 0.0, 2.0],
[0.6666666666666666, 0.0, 0.0, 0.0, 5.0, 0.0, 0, 0.0, 8.5, 4.0, 0.0, 1.5, 0.0, 2.5],
[1.3333333333333333, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 8.5, 0.0, 0.0, 0.0, 0.0, 3.5],
[1.3333333333333333, 0.0, 0.0, 5.0, 2.0, 0.0, 0, 0.0, 8.5, 2.0, 0.0, 0.5, 0.0, 0.5],
[0.6666666666666666, 0.0, 0.0, 1.0, 0.5, 2.0, 0, 0.0, 11.0, 3.0, 0.0, 1.5, 0.0, 1.0],
[1.3333333333333333, 0.0, 0.0, 0.0, 3.0, 1.0, 0, 0.0, 10.5, 2.5, 1.0, 0.0, 0.0, 0.5],
[0.6666666666666666, 0.0, 0.0, 0.0, 0.0, 1.0, 0, 0.0, 10.5, 1.5, 0.0, 0.5, 0.0, 0.5],
[3.3333333333333335, 0.0, 0.0, 5.5, 1.0, 2.0, 0, 0.0, 0.0, 6.0, 0.0, 1.0, 0.0, 0.0],
[2.0, 0.0, 0.0, 0.0, 2.0, 2.0, 0, 0.0, 17.0, 1.5, 0.0, 2.5, 0.0, 0.5],
[1.3333333333333333, 0.0, 0.0, 1.0, 0.5, 3.0, 0, 0.0, 2.0, 1.5, 0.0, 0.3333333333333333, 0.0, 0.5],
[6.0, 0.0, 0.0, 0.0, 5.0, 1.0, 0, 0.0, 4.0, 1.0, 0.0, 0.0, 0.0, 1.0],
[1.0, 0.0, 0.0, 0.0, 2.0, 2.0, 0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
[1.0, 0.0, 0.0, 0.0, 2.0, 2.0, 0, 0.0, 0.0, 3.0, 0.3333333333333333, 0.0, 0.0, 0.0]])

# from Z-axis data
column = 14  # equal to X-axis entries
rows = 30 # equal to Y-axis entries

x1 = np.arange(0, column) + 0.1 # x-Axis ticks co-ordiates
y1 = np.arange(0, rows) + 0.8 # Y-axis ticks co-ordinates
z1 = np.arange(0, 24, 4)  # Z-axis ticks co-ordinates


x = np.arange(0, column)
y = np.arange(0, rows)
x, y = np.meshgrid(x + 0.2, y + 0.2)

x = x.flatten()
y = y.flatten()
z = np.zeros(column * rows)

# Bar dimensions
dx = np.ones(column * rows) * 0.4
dy = np.ones(column * rows) * 0.6
dz = data.flatten()

# Graph Color
values = np.linspace(0.2, 1, x.shape[0])
viridis = cm.get_cmap('viridis', x.shape[0])
colors = plt.cm.viridis(values)

# Plot the Graph
ax.bar3d(x, y, z, dx, dy, dz, alpha=0.7, color=colors)

# Graph Title


# Graph axis labels & Position
ax.xaxis.set_ticks_position('bottom')
ax.set_xticks(x1, Dbs, fontsize='xx-small', rotation=90,horizontalalignment='right', verticalalignment='center', color="red",  wrap='True')
ax.tick_params(axis='x', which='major', pad=-5)


ax.yaxis.set_ticks_position('top')
ax.set_yticks(y1,Condition,  rotation=-90, horizontalalignment='left', verticalalignment='center', color="blue", wrap='True')
ax.tick_params(axis='y', which='major', labelsize=4.5, pad=-4)

ax.set_zticks(z1, ([0,4,8,12,16,20]) ,  rotation=0, horizontalalignment='left', verticalalignment='center', wrap='True')
ax.tick_params(axis='z', which='major', pad=-3)

# Y-axis minor ticks (ticks bet two labels)


# z-axis minor ticks
ax.zaxis.set_minor_locator(AutoMinorLocator(2))


# Graph axis labels
ax.set_xlabel("Database", labelpad=+20, weight='bold', color='blue')
ax.set_ylabel("Conditions", labelpad=+20, weight='bold')
ax.set_zlabel("Hits", weight='bold')

# Show plot #Results
plt.show()
