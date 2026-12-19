import numpy as np
import pandas as pd
import scanpy as sc
import anndata
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.sparse import csr_matrix, save_npz
import seaborn as sns
from matplotlib import rcParams
import os
import anndata as ad

# In[] Fig 1

# Data IH
adata_concat = sc.read_h5ad('D:/data/FTO/IH/IH.h5ad')
IH_celltype = pd.read_csv('D:/data/FTO/IH/cell_type_2026.csv',sep = "\t")
adata_concat.obs['cell_type'] = list(IH_celltype['cell_type'])
adata_concat.obs['batch'] = adata_concat.obs['sample']
adata_concat.obs['batch'] = adata_concat.obs['batch'].astype(str)
adata_concat.obs['batch'] = adata_concat.obs['batch'].replace('sample1', 'proliferative')
adata_concat.obs['batch'] = adata_concat.obs['batch'].replace('sample2', 'proliferative')
adata_concat.obs['batch'] = adata_concat.obs['batch'].replace('sample3', 'proliferative')
adata_concat.obs['batch'] = adata_concat.obs['batch'].replace('sample4', 'involuting')
adata_concat

set(adata_concat.obs['cell_type'])
set(adata_concat.obs['batch'])
adata_concat_1 = adata_concat[(adata_concat.obs['batch'] == 'proliferative') ,:]
adata_concat_2 = adata_concat[(adata_concat.obs['batch'] == 'involuting') ,:]

sc.pp.normalize_total(adata_concat)
sc.pp.log1p(adata_concat)


umap = pd.read_csv("D:/data/FTO/IH/IH_umap_2026.csv")
umap_values = umap[['UMAP1', 'UMAP2']].values
adata_concat.obsm['X_umap'] = umap_values
plt.rcParams['figure.figsize'] = (6, 4)
plt.rcParams['axes.spines.top'] = False #True
plt.rcParams['axes.spines.right'] = False #True
plt.rcParams['font.family'] = 'Arial' #sans-serif
plt.rcParams['font.size'] = 18
sc.pl.umap(adata_concat, color='sample', legend_loc=None, save = True)
categories = adata_concat.obs['sample'].astype('category').cat.categories
colors = adata_concat.uns['sample_colors']
fig, ax = plt.subplots()
for cat, color in zip(categories, colors):
    ax.scatter([], [], label=cat, color=color)
ax.legend(frameon=False, loc='center')
ax.axis('off')
# plt.savefig("D:/data/FTO/Plot/1-b-leg.pdf")
plt.show()

sc.pl.umap(adata_concat, color='batch', legend_loc=None ,save = True)
categories = adata_concat.obs['batch'].astype('category').cat.categories
colors = adata_concat.uns['batch_colors']
fig, ax = plt.subplots()
for cat, color in zip(categories, colors):
    ax.scatter([], [], label=cat, color=color)
ax.legend(frameon=False, loc='center')
ax.axis('off')
# plt.savefig("D:/data/FTO/Plot/1-c-leg.pdf")
plt.show()

sc.pl.umap(adata_concat, color=['cell_type'], legend_loc=None, palette={ #adata_CD133
        "Hem-MC": (0.7765,0.1922,0.2078),#'#C63135'
        "Fibroblast": (0.0863, 0.3882, 0.662),#'#1663A9'
        "Endothelial cell": (0.9882, 0.5019, 0.0078),#'#FC8002'
        "Epithelial cell": (0.597, 0.726, 0.871),#'#92C2DD'
        "B cell": (0.9804, 0.7804, 0.7019),#'#369F2D'
        "Mast cell": (0.675, 0.644, 0.107),#'#FAC7B3'
        "Macrophage": (0.3804, 0.2509, 0.6000),#'#614099'
        "NK cell": (0.6784, 0.8588, 0.5333),#'#ADDB88'
        "mDC": (0.2118, 0.6235, 0.1765),#'#B4B4D5'
        'Neuron': (0.5059, 0.5059, 0.5353)}, save = True)
categories = adata_concat.obs['cell_type'].astype('category').cat.categories
colors = adata_concat.uns['cell_type_colors']
fig, ax = plt.subplots()
for cat, color in zip(categories, colors):
    ax.scatter([], [], label=cat, color=color)
ax.legend(frameon=False, loc='center')
ax.axis('off')
# plt.savefig("D:/data/FTO/Plot/1-d-leg.pdf")
plt.show()

set(adata_concat.obs['cell_type'])
my_colors = [(0.2118, 0.6235, 0.1765), (0.9882, 0.5019, 0.0078), (0.5725, 0.7608, 0.8667), (0.0863, 0.3882, 0.6627), (0.7765,0.1922,0.2078),(0.3804, 0.2509, 0.6000)
              ,(0.9804, 0.7804, 0.7019),(0.6784, 0.8588, 0.5333),(0.5059, 0.5059, 0.5353),(0.7059, 0.7059, 0.8353)]
palette = sns.color_palette(my_colors)
adata_1 = adata_concat[adata_concat.obs['sample'] == 'sample1',:]
adata_2 = adata_concat[adata_concat.obs['sample'] == 'sample2',:]
adata_3 = adata_concat[adata_concat.obs['sample'] == 'sample3',:]
adata_4 = adata_concat[adata_concat.obs['sample'] == 'sample4',:]
cell_types_1 = adata_1.obs['cell_type']
cell_types_2 = adata_2.obs['cell_type']
cell_types_3 = adata_3.obs['cell_type']
cell_types_4 = adata_4.obs['cell_type']
celltype_props_1 = adata_1.obs['cell_type'].value_counts(normalize=True)
celltype_props_2 = adata_2.obs['cell_type'].value_counts(normalize=True)
celltype_props_3 = adata_3.obs['cell_type'].value_counts(normalize=True)
celltype_props_4 = adata_4.obs['cell_type'].value_counts(normalize=True)
fig, ax = plt.subplots(figsize=(9, 7))
colors = {}
celltypes = celltype_props_1.index.tolist() #
values = celltype_props_1.values.tolist()#
# values = values*100 #palette
celltype_oriid = adata_concat.obs['cell_type'].astype('category').cat.categories
indices = [celltypes.index(item) for item in celltype_oriid]
color = palette.copy()
for i in range(0,len(celltype_oriid)):
    color_id = [index for index, value in enumerate(indices) if value == i]
    color[i] = palette[color_id[0]]
    
labels = {}
for i, celltype in enumerate(celltype_props_1.index):
    colors[celltype] = color[i]#'C{}'.format(i)
    labels[celltype] = celltype
x = 'sample1' #Infantile,Cavernous
for i, (celltype, prop) in enumerate(celltype_props_1.items()):
    ax.bar(x, [prop], bottom=sum(celltype_props_1.values[:i]), color=colors[celltype])
y = 'sample2'
for i, (celltype, prop) in enumerate(celltype_props_2.items()):
    ax.bar(y, [prop], bottom=sum(celltype_props_2.values[:i]), color=colors.get(celltype, 'grey'))
z = 'sample3'
for i, (celltype, prop) in enumerate(celltype_props_3.items()):
    ax.bar(z, [prop], bottom=sum(celltype_props_3.values[:i]), color=colors.get(celltype, 'grey'))
h = 'sample4'
for i, (celltype, prop) in enumerate(celltype_props_4.items()):
    ax.bar(h, [prop], bottom=sum(celltype_props_4.values[:i]), color=colors.get(celltype, 'grey'))
legend_handles = [plt.Rectangle((0,0),1,1, color=colors[celltype]) for celltype in labels.keys()]
# ax.legend(legend_handles, labels.values(), bbox_to_anchor=(1.05, 0.5), loc='center left',fontsize=24)
ax.set_ylim([0, 1])
# ax.set_xlabel('Cell Type')
ax.set_ylabel('Proportion',fontsize=25)
# ax.set_title('Cell Type Proportions')
# plt.axis('off')
ax.spines['right'].set_color('none')
ax.spines['top'].set_color('none')
plt.xticks(fontsize=24)
plt.yticks(fontsize=25)
# plt.savefig('D:/data/FTO/Plot/1-f.pdf',bbox_inches='tight')
plt.show()


fig, ax = plt.subplots(figsize=(4, 5))
# fig, ax = plt.subplots()
sample_types = ['Immune cells', 'Non immune cells']
sample_counts = [12.1, 87.9]
colors = [(0.93, 0.89, 0.49),'#f05326']
plt.bar(sample_types, sample_counts,color=colors,width = 0.5,label = ['use','unuse'])
# plt.title('Immune cells')
# plt.xlabel('Batch')
plt.ylabel('Proportions %', fontsize=16)
ax.spines['right'].set_color('none')
ax.spines['top'].set_color('none')
# 添加值的文本标签，并为其添加%符号
for i in range(len(sample_counts)):
    plt.text(sample_types[i], sample_counts[i], str(sample_counts[i]) + '%', ha='center', va='bottom',fontsize=16)
plt.xticks(fontsize=16)
plt.yticks(fontsize=16)
# plt.savefig('D:/data/FTO/Plot/1-g.pdf',bbox_inches='tight')
plt.show()

# In[] Fig 2

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
cmap_custom = LinearSegmentedColormap.from_list("custom_cmap",["#ffffff", "#ff7f50", "#8b0000"])
file_path = r"D:/data/FTO/IH/2d.xlsx"
df = pd.read_excel(file_path)
df.columns = ["term", "Pro EC", "Inv EC", "Pro Hem-MC", "Inv Hem-MC", "FTO+ EC", "FTO- EC", "FTO+ Hem-MC", "FTO-  Hem-MC"]
term_order = df["term"].tolist()
stage_order = [
    "Pro EC", "Inv EC",
    "Pro Hem-MC", "Inv Hem-MC",
    "FTO+ EC", "FTO- EC",
    "FTO+ Hem-MC", "FTO-  Hem-MC"
]
df_long = df.melt(
    id_vars="term",
    var_name="stage",
    value_name="pvalue"
)
df_long["pvalue"] = df_long["pvalue"].replace(0, 1e-300)
df_long["logP"] = -np.log10(df_long["pvalue"])
df_long["stage"] = pd.Categorical(
    df_long["stage"],
    categories=stage_order,
    ordered=True
)
df_mat = df_long.pivot(
    index="term",
    columns="stage",
    values="logP"
)
df_mat = df_mat.reindex(index=term_order, columns=stage_order)
df_mat = df_mat.fillna(0)
df_mat = df_mat.iloc[:30]
plt.figure(figsize=(12, 6))
sns.set(style="white", font_scale=1.2)
ax = sns.heatmap(
    df_mat,
    cmap=cmap_custom,#"YlOrRd",
    annot=True,
    fmt=".1f",
    linewidths=0.5,
    vmin=0,
    vmax=5,
    cbar_kws={"label": "-log10(p-value)"},
    annot_kws={"size": 14}
)
plt.title("Pathway Enrichment Across EC and Hem-MC States", fontsize=19)
ax.set_xlabel('')
ax.set_ylabel('')
plt.xticks(rotation=45, ha='right', fontsize=14)
plt.yticks(fontsize=14)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/2-d.pdf',bbox_inches='tight')
plt.show()


set(adata_concat.obs['cell_type'])
my_colors = [(0.2118, 0.6235, 0.1765), (0.9882, 0.5019, 0.0078), (0.5725, 0.7608, 0.8667), (0.0863, 0.3882, 0.6627), (0.7765,0.1922,0.2078),(0.3804, 0.2509, 0.6000)
             ,(0.9804, 0.7804, 0.7019),(0.6784, 0.8588, 0.5333),(0.5059, 0.5059, 0.5353),(0.7059, 0.7059, 0.8353)]
palette = sns.color_palette(my_colors)
adata_1 = adata_concat[adata_concat.obs['batch'] == 'proliferative',:]
adata_2 = adata_concat[adata_concat.obs['batch'] == 'involuting',:]
cell_types_1 = adata_1.obs['cell_type']
cell_types_2 = adata_2.obs['cell_type']
celltype_props_1 = adata_1.obs['cell_type'].value_counts(normalize=True)
celltype_props_2 = adata_2.obs['cell_type'].value_counts(normalize=True)
fig, ax = plt.subplots(figsize=(3, 6))
colors = {}
celltypes = celltype_props_1.index.tolist() #
values = celltype_props_1.values.tolist()#
# values = values*100 #palette
celltype_oriid = adata_concat.obs['cell_type'].astype('category').cat.categories
indices = [celltypes.index(item) for item in celltype_oriid]
color = palette.copy()
for i in range(0,len(celltype_oriid)):
    color_id = [index for index, value in enumerate(indices) if value == i]
    color[i] = palette[color_id[0]]
labels = {}
for i, celltype in enumerate(celltype_props_1.index):
    colors[celltype] = color[i]#'C{}'.format(i)
    labels[celltype] = celltype
x = 'Pro' #Infantile,Cavernous
for i, (celltype, prop) in enumerate(celltype_props_1.items()):
    ax.bar(x, [prop], bottom=sum(celltype_props_1.values[:i]), color=colors[celltype])
y = 'Inv'
for i, (celltype, prop) in enumerate(celltype_props_2.items()):
    ax.bar(y, [prop], bottom=sum(celltype_props_2.values[:i]), color=colors.get(celltype, 'grey'))
legend_handles = [plt.Rectangle((0,0),1,1, color=colors[celltype]) for celltype in labels.keys()]
ax.legend(legend_handles, labels.values(), bbox_to_anchor=(1.05, 0.5), loc='center left', fontsize=15)
ax.set_ylim([0, 1])
# ax.set_xlabel('Cell Type')
ax.set_ylabel('Proportion', fontsize=17)
# ax.set_title('Cell Type Proportions')
# plt.axis('off')
plt.xticks(fontsize=17)
plt.yticks(fontsize=17)
ax.spines['right'].set_color('none')
ax.spines['top'].set_color('none')
# plt.savefig('D:/data/FTO/Plot/2-b1.pdf',bbox_inches='tight')
plt.show()


set(adata_concat.obs['cell_type'])
my_colors = [(0.2118, 0.6235, 0.1765), (0.9882, 0.5019, 0.0078), (0.5725, 0.7608, 0.8667), (0.0863, 0.3882, 0.6627), (0.7765,0.1922,0.2078),(0.3804, 0.2509, 0.6000)
             ,(0.9804, 0.7804, 0.7019),(0.6784, 0.8588, 0.5333),(0.5059, 0.5059, 0.5353),(0.7059, 0.7059, 0.8353)]
palette = sns.color_palette(my_colors)
plt.rcParams['font.size'] = 14
celltype_series = adata_concat_2.obs['cell_type'] #adata_CD133
celltype_counts = celltype_series.value_counts()
celltypes = celltype_counts.index.tolist()[::-1] #list(result.index)[::-1] #
values = celltype_counts.values.tolist()[::-1] #result.values[::-1] #
# values = values*100 #palette
celltype_oriid = adata_concat_2.obs['cell_type'].astype('category').cat.categories
indices = [celltypes.index(item) for item in celltype_oriid]
colors = palette.copy()
for i in range(0,len(celltype_oriid)):
    color_id = [index for index, value in enumerate(indices) if value == i]
    colors[i] = palette[color_id[0]]
fig, ax = plt.subplots()
fig.set_size_inches(4, 5)
y_pos = np.arange(len(celltypes))
bar_width = 0.5
bars = ax.barh(y_pos, values, height=bar_width, color=colors, align='center') #
for bar, value in zip(bars, values):
    ax.text(
        value,  # Adjust the value display position
        bar.get_y() + bar.get_height() / 2,
        f' {value:.0f}',  # Display value with one decimal place
        ha='left', va='center',
        fontsize=15
    )
ax.set_yticks(y_pos)
ax.set_yticklabels(celltypes)
ax.spines['right'].set_visible(False)
ax.spines['top'].set_visible(False)
ax.set_xlabel('Values')
ax.grid(axis='x', linestyle='--', alpha=0.7)
ax.grid(axis='y', linestyle='--', alpha=0.35)
plt.title('Involuting',fontsize=18) #Proliferative #Involuting
# plt.savefig('D:/data/FTO/Plot/2-b2.pdf',bbox_inches='tight')
plt.show()


count1 = adata_concat_1.obs['cell_type'].value_counts()
count2 = adata_concat_2.obs['cell_type'].value_counts()
df = pd.DataFrame({
    'proliferative': count1,
    'regressive': count2
}).fillna(0)
df['proliferative_freq'] = df['proliferative'] / df['proliferative'].sum()
df['regressive_freq'] = df['regressive'] / df['regressive'].sum()
df['fold_change'] = (df['proliferative_freq'] + 1e-9) / (df['regressive_freq'] + 1e-9)
df['log2FC'] = np.log2(df['fold_change'])
df = df.sort_values('log2FC', ascending=False)
plt.figure(figsize=(5,3))
plt.barh(df.index, df['log2FC'], color=(df['log2FC']>0).map({True:'tomato', False:'steelblue'}))
plt.axvline(0, color='gray', linestyle='--')
# plt.xlabel('log2(Fold Change) (Proliferative / Regressive)')
# plt.ylabel('Cell Type')
plt.title('log2(Fold Change) (Proliferative / Involuting)',fontsize=12)
plt.tight_layout()
plt.xticks(fontsize=8)
plt.yticks(fontsize=8)
# plt.savefig('D:/data/FTO/Plot/4-c.pdf',bbox_inches='tight')
plt.show()


from scipy.stats import zscore
from matplotlib.colors import LinearSegmentedColormap
cmap_custom = LinearSegmentedColormap.from_list("custom_cmap",["#ffffff", "#ff7f50", "#8b0000"])
df_fig2 = pd.read_excel('D:/data/FTO/Fish/Fig2.xlsx')
df_fig2.set_index('Gene Symbol', inplace=True)
df_zscore = df_fig2.apply(
    lambda row: pd.Series(zscore(row), index=df_fig2.columns), axis=1
).T
plt.figure(figsize=(9, 6))
sns.set(font_scale=1.0)
ax = sns.heatmap(df_zscore,
                 cmap='Blues', #Blues, YlOrBr, cmap_custom, #
                 annot=True,
                 fmt=".2f",
                 cbar_kws={"label": "Z-score"},
                 annot_kws={"size": 18})
plt.title("Gene Expression",size=26)
cbar = ax.collections[0].colorbar
cbar.ax.tick_params(labelsize=18)  # 增大颜色条的字体
cbar.set_label('Z-score', fontsize=18)
# plt.xlabel("Samples",size=18)
# plt.ylabel("Genes",size=18)
ax.set_ylabel('')
ax.set_xlabel('')
plt.xticks(fontsize=18) #,fontweight='bold'
plt.yticks(fontsize=18) #,fontweight='bold'
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/4-d.pdf',bbox_inches='tight')
plt.show()

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram

file_path = r"D:/data/FTO/IH/2d.xlsx"
df = pd.read_excel(file_path)
df.columns = ["term", "Pro EC", "Inv EC", "Pro Hem-MC", "Inv Hem-MC",
              "FTO+ EC", "FTO- EC", "FTO+ Hem-MC", "FTO-  Hem-MC"]
df_mat = df.set_index("term")
df_mat = df_mat.replace(0, 1e-300)
df_mat = -np.log10(df_mat)
Z = linkage(df_mat.T, method='weighted', metric='correlation')
# corr = df_mat.corr(method='pearson')
n_clusters = 2
heights = Z[:, 2]
heights_sorted = np.sort(heights)
color_threshold = heights_sorted[-n_clusters] + 1e-5
fig, ax = plt.subplots(figsize=(6, 3))
dendrogram(Z,
           labels=df_mat.columns,
           leaf_rotation=45,
           leaf_font_size=9,
           color_threshold=color_threshold,  # 自动染色
           above_threshold_color='black',    # 超过阈值黑色
           ax=ax)
fig.patch.set_alpha(0)
ax.set_facecolor('none')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.set_xlabel("")
ax.set_ylabel("Distance", fontsize=12)
ax.tick_params(axis='x', length=0)
ax.tick_params(axis='y', width=1)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/2-e.pdf',bbox_inches='tight')
plt.show()

# file_path = r"D:/data/FTO/IH/2d.xlsx"
# df = pd.read_excel(file_path)
# df.columns = ["term", "Pro EC", "Reg EC", "Pro Hem-MC", "Reg Hem-MC", "FTO+ EC", "FTO- EC", "FTO+ Hem-MC", "FTO-  Hem-MC"]
# df_mat = df.set_index("term")
# df_mat = df_mat.replace(0, 1e-300)
# df_mat = -np.log10(df_mat)
# Z = linkage(df_mat.T, method='weighted', metric='correlation')
# plt.figure(figsize=(8, 5))
# dendrogram(Z,
#            labels=df_mat.columns, 
#            leaf_rotation=45,
#            leaf_font_size=10)

# plt.title("Hierarchical Clustering of Conditions", fontsize=16)
# plt.xlabel("")
# plt.ylabel("Distance")
# plt.tight_layout()
# plt.show()



# # m6A
# from gseapy import barplot, dotplot
# import matplotlib.pyplot as plt
# import gseapy as gp
# writer_genes = [
#     "CBLL1","METTL3","METTL5","METTL14","METTL16",
#     "RBM15","RBM15B","TRMT1","TRMT1L","VIRMA",
#     "WTAP","ZC3H13","ZCCHC4"
# ]
# reader_genes = [
#     "ELAVL1","FMR1","FXR1","HNRNPA1","HNRNPA2B1","HNRNPC",
#     "IGF2BP1","IGF2BP2","IGF2BP3","KHSRP","LRPPRC",
#     "PRRC2A","PRRC2B","RBM45","RBMX","SND1",
#     "YTHDC1","YTHDC2","YTHDF1","YTHDF2","YTHDF3"
# ]
# eraser_genes = ["FTO", "ALKBH5"]
# def filter_genes(gene_list, adata):
#     return [g for g in gene_list if g in adata.var_names]
# writer_f = filter_genes(writer_genes, adata_concat)
# reader_f = filter_genes(reader_genes, adata_concat)
# eraser_f = filter_genes(eraser_genes, adata_concat)
# gene_list = list(set(writer_f + reader_f + eraser_f))
# enr = gp.enrichr(
#     gene_list=gene_list,
#     gene_sets=[
#         # 'MSigDB_Hallmark_2020',
#         # 'KEGG_2021_Human',
#         'GO_Biological_Process_2023',
#         'GO_Molecular_Function_2023'
#     ],
#     organism='human',
#     outdir=None
# )

# ax = dotplot(enr.results,
#               column="Adjusted P-value",
#               x='Gene_set', # set x axis, so you could do a multi-sample/library comparsion
#               size=4,
#               top_term=5,
#               figsize=(4,8),
#               # title = "KEGG",
#               xticklabels_rot=45, # rotate xtick labels
#               show_ring=True, # set to False to revmove outer ring
#               marker='o',
#              ) 
# ax = barplot(enr.results,
#               column="Adjusted P-value",
#               # group='Gene_set', # set group, so you could do a multi-sample/library comparsion
#               size=5,
#               top_term=10,
#               figsize=(2,8),#4,10 #6,6
#               # color=['red', 'blue','pink','darkgreen'] # set colors for group
#              )
# fig = plt.gcf()
# fig.set_size_inches(2, 8)
# # ax.figure.savefig('dotplot.pdf', format='pdf')
# # plt.savefig('D:/data/FTO/Plot/dotplot.pdf', format='pdf', bbox_inches='tight')
# plt.show()


import numpy as np
import pandas as pd
import scanpy as sc
import anndata
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.sparse import csr_matrix, save_npz
import seaborn as sns
from matplotlib import rcParams
import os

adata_use = adata_concat[adata_concat.obs['cell_type'] == 'Endothelial cell',:]
adata_use
adata = adata_use.copy()

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata, n_top_genes=1000, flavor="cell_ranger")
# genes_keep = adata.var.highly_variable.copy()
sc.tl.rank_genes_groups(adata, groupby="batch", method="wilcoxon", n_genes=adata.n_vars)
deg_genes = []
for group in adata.obs["batch"].cat.categories:
    deg_genes.extend(adata.uns["rank_genes_groups"]["names"][group][:1000])
deg_genes = np.unique(deg_genes)
genes_keep = adata.var_names.isin(deg_genes)
if "FTO" in adata.var_names:
    genes_keep[adata.var_names == "FTO"] = True
adata = adata[:, genes_keep].copy()
sc.pp.scale(adata, max_value=3)

sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=30, n_pcs=10)
sc.tl.draw_graph(adata) #root = np.flatnonzero(merged_paga.obs['subclusteredMPP_ordered']  == 'HSC-MPPs,0')[0], 
sc.pl.draw_graph(adata, color=["batch","FTO", "sample"])

sc.tl.paga(adata, groups="sample")
sc.tl.umap(adata)
sc.pl.umap(adata, color=["batch","FTO", "sample"])

# adata.write('D:/data/FTO/IH/FTO_paga.h5ad')
# adata = sc.read('D:/data/FTO/IH/FTO_paga.h5ad')

adata.uns["iroot"] = np.flatnonzero(adata.obs["sample"] == "sample1")[0]
sc.tl.dpt(adata)
sc.pl.draw_graph(adata, color=["batch", "FTO", 'sample', "dpt_pseudotime"])

import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns

fig, ax = plt.subplots(1, 1, figsize=(5.5, 4))
sc.pl.draw_graph(
    adata, 
    color=["batch"],
    ax=ax, 
    show=False,
    frameon=False,
    #legend_loc='none',
    title= " "
)
sns.despine(ax=ax, top=True, right=True, left=True, bottom=True)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/paga_1.pdf', format='pdf', bbox_inches='tight', dpi=300)
plt.show()

import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib import cm
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
cmap_custom = LinearSegmentedColormap.from_list("custom_cmap",["#FAE9BD", "#B3581E", "#E31A1C"])

fig, ax = plt.subplots(1, 1, figsize=(4.8, 4))
sc.pl.draw_graph(
    adata, 
    color=["FTO"],
    ax=ax,
    show=False,
    frameon=False,
    legend_loc='none',
    cmap=cm.Reds,
    title= " "
)
sns.despine(ax=ax, top=True, right=True, left=True, bottom=True)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/paga_2.pdf', format='pdf', bbox_inches='tight', dpi=300)
plt.show()

import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns

fig, ax = plt.subplots(1, 1, figsize=(4.6, 4))
sc.pl.draw_graph(
    adata, 
    color=["dpt_pseudotime"],
    ax=ax,
    show=False,
    frameon=False,
    legend_loc='none',
    title= " "
)
sns.despine(ax=ax, top=True, right=True, left=True, bottom=True)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/paga_3.pdf', format='pdf', bbox_inches='tight', dpi=300)
plt.show()


# In[] Fig 3

import pandas as pd
import anndata as ad
import numpy as np
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import zscore
from matplotlib.patches import Patch
from scanpy.plotting.palettes import default_20
from matplotlib import rc_context

# Data Zebrafish_FTO_MO

df = pd.read_excel('D:/data/FTO/Fish/Zebrafish_FTO_MO.xlsx')
df.set_index('Gene_ID', inplace=True)
samples = ['ctrl_1', 'ctrl_2', 'ctrl_3','f_MO_1', 'f_MO_2', 'f_MO_3']
fpkm_data = df[[f'{s}:fpkm' for s in samples]].copy()
fpkm_data.columns = samples
read_data = df[[f'{s}:read count' for s in samples]].copy()
read_data.columns = samples
adata_fish = ad.AnnData(X=fpkm_data.values.T,
                        var=pd.DataFrame(index=fpkm_data.index),
                        obs=pd.DataFrame(index=samples))
adata_fish.raw = ad.AnnData(X=read_data.values.T,
                            var=pd.DataFrame(index=read_data.index),
                            obs=pd.DataFrame(index=samples))
adata_fish.obs['batch'] = adata_fish.obs.index.to_series().apply(
    lambda x: 'ctrl' if x.startswith('ctrl') else 'f_MO'
)
# NFATC2
gene_map = {
    "ENSDARG00000044216": "FTO",
    "ENSDARG00000061549": "FOXO1",
    "ENSDARG00000098481": "ANXA1",
    "ENSDARG00000058734": "PRDX1",
    "ENSDARG00000022456": "ENO1",
    "ENSDARG00000060109": "AGGF1",
    "ENSDARG00000090997": "VEGFB",
    "ENSDARG00000101251": "LDHA"
}
genes_id = list(gene_map.keys())
df = adata_fish.to_df()[genes_id].copy()
df["cluster"] = adata_fish.obs["batch"].values
df["sample"] = adata_fish.obs_names
df["pair"] = df["sample"].str.extract(r'(\d+)')
df_long = df.melt(
    id_vars=["cluster", "sample", "pair"],
    var_name="gene_id",
    value_name="expression"
)
df_long["gene"] = df_long["gene_id"].map(gene_map)
# plt.figure(figsize=(2.5, 4))
# sns.barplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="cluster",
#     errorbar="se",
#     capsize=0.2,
#     errwidth=1.5,
#     palette={
#         "ctrl": "#4D4D4D",
#         "f_MO": "#00A087"
#     }
# )
# sns.stripplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="cluster",
#     dodge=True,
#     color="black",
#     size=5,
#     alpha=0.7
# )
# handles, labels = plt.gca().get_legend_handles_labels()
# plt.legend(handles[:2], labels[:2], frameon=False)
# sns.despine()
# plt.xlabel("")
# plt.ylabel("FPKM")
# plt.title("FTO MO in zebrafish", loc="left")
# plt.xticks(rotation=45)
# plt.tight_layout()
# plt.show()
import matplotlib.pyplot as plt
import seaborn as sns
fig, (ax1, ax2, ax3) = plt.subplots(
    3, 1, sharex=True,
    figsize=(5, 5),
    gridspec_kw={'height_ratios': [1, 2, 1]}
)
axes = [ax1, ax2, ax3]
ylims = [(20, 280), (3, 20), (0, 3)]
palette = {
    "ctrl": "#4D4D4D",
    "f_MO": "#00A087"
}
for ax, ylim in zip(axes, ylims):
    sns.barplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="cluster",
        errorbar="se",
        capsize=0.2,
        errwidth=1.2,
        palette=palette,
        ax=ax
    )
    sns.stripplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="cluster",
        dodge=True,
        color="black",
        size=3.5,
        alpha=0.7,
        ax=ax
    )
    ax.set_ylim(ylim)
    if ax.get_legend() is not None:
        ax.get_legend().remove()
handles, labels = ax1.get_legend_handles_labels()
ax1.legend(handles[:2], labels[:2], frameon=False)
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
ax2.set_ylabel("Expression")  # 中间保留
ax1.tick_params(labelbottom=False)
ax2.tick_params(labelbottom=False)
ax3.tick_params(axis='x', rotation=45)
ax1.spines['bottom'].set_visible(False)
ax2.spines['top'].set_visible(False)
ax2.spines['bottom'].set_visible(False)
ax3.spines['top'].set_visible(False)
d = .5
kwargs = dict(marker=[(-1, -d), (1, d)],
              markersize=6,
              linestyle="none",
              color='k',
              mec='k',
              mew=1,
              clip_on=False)
ax1.plot([0, 1], [0, 0], transform=ax1.transAxes, **kwargs)
ax2.plot([0, 1], [1, 1], transform=ax2.transAxes, **kwargs)
ax2.plot([0, 1], [0, 0], transform=ax2.transAxes, **kwargs)
ax3.plot([0, 1], [1, 1], transform=ax3.transAxes, **kwargs)
plt.suptitle("FTO MO in zebrafish")
sns.despine()
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/3-c.pdf', bbox_inches='tight')
plt.show()


#  HUVEC_FTO_virus_overexpression (DZOE2025062511)

import pandas as pd
import anndata as ad
import numpy as np
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import zscore
from matplotlib.patches import Patch
from scanpy.plotting.palettes import default_20
from matplotlib import rc_context

df = pd.read_excel('D:/data/FTO/HUVEC/HUVEC_FTO_virus_overexpression.xlsx')
sample_cols = [
    'HUVEC-FTO-313-1', 'HUVEC-FTO-313-2', 'HUVEC-FTO-313-3',
    'HUVEC-FTO-840-1', 'HUVEC-FTO-840-2', 'HUVEC-FTO-840-3',
    'HUVEC-FTO-NC-OE-1', 'HUVEC-FTO-NC-OE-2', 'HUVEC-FTO-NC-OE-3',
    'HUVEC-FTO-OE-1', 'HUVEC-FTO-OE-2', 'HUVEC-FTO-OE-3'
]
expr = df[sample_cols]
var = df[['id', 'gene_Dbxref', 'description']].copy()
var.set_index('id', inplace=True)
obs = pd.DataFrame(index=sample_cols)
expr_T = expr.T
expr_T.columns = var.index
adata_HUVEC = ad.AnnData(
    X = expr_T.values,  
    obs = obs,           
    var = var
)
cluster_map = {
    'HUVEC-FTO-313-1': 'CON MO',
    'HUVEC-FTO-313-2': 'CON MO',
    'HUVEC-FTO-313-3': 'CON MO',
    'HUVEC-FTO-840-1': 'MO',
    'HUVEC-FTO-840-2': 'MO',
    'HUVEC-FTO-840-3': 'MO',
    'HUVEC-FTO-NC-OE-1': 'CON UP',
    'HUVEC-FTO-NC-OE-2': 'CON UP',
    'HUVEC-FTO-NC-OE-3': 'CON UP',
    'HUVEC-FTO-OE-1': 'UP',
    'HUVEC-FTO-OE-2': 'UP',
    'HUVEC-FTO-OE-3': 'UP'
}
adata_HUVEC.obs['cluster'] = adata_HUVEC.obs.index.map(cluster_map)

new_names = []
for name in adata_HUVEC.obs_names:
    if name.startswith('HUVEC-FTO-313'):
        new_names.append(name.replace('HUVEC-FTO-313', 'Control'))
    elif name.startswith('HUVEC-FTO-840'):
        new_names.append(name.replace('HUVEC-FTO-840', 'FTO shRNA'))
    else:
        new_names.append(name)
adata_HUVEC.obs_names = new_names

# genes = [
#     "VEGFA", "KDR", "FLT1", "AGGF1", "PTN", "HSP90AA1", "HSPA5", "CAV1", "CAV2",
#     "RHOA", "RAC1", "ANXA1", "CD63", "CD9", "CCNI", "ENO1", "LGALS3", "LDHA",
#     "MCAM", "MYL9", "PRDX1", "PRDX2", "PRDX4", "IFITM1", "IFITM3", "CCL3", "CCL4",
#     "COL4A2", "VEGFB", "FGF7", "ANGPTL4", "CXCL8", "VAMP2", "ADM", "PGF", "ANGPTL2",
#     "ADIRF", "CCDC85B", "CEBPB", "FRZB", "ZFP36", "FABP4", "FABP5", "PPARG", "APOE",
#     "SREBF1", "CEBPA", "LPL", "ADIPOQ"
# ]
# genes = [
#     "ALKBH5", "FTO",
#     "ELAVL1", "FMR1", "FXR1",
#     "HNRNPA1", "HNRNPA2B1", "HNRNPC",
#     "IGF2BP1", "IGF2BP2", "IGF2BP3",
#     "KHSRP", "LRPPRC",
#     "PRRC2A", "PRRC2B",
#     "RBM45", "RBMX",
#     "SND1",
#     "YTHDC1", "YTHDC2",
#     "YTHDF1", "YTHDF2", "YTHDF3",
#     "CBLL1",
#     "METTL14", "METTL16", "METTL3", "METTL5",
#     "RBM15", "RBM15B",
#     "TRMT1A", "TRMT1B",
#     "VIRMA", "WTAP", "ZC3H13", "ZCCHC4"
# ]
# genes = genes_unique #['FTO', 'FOXO1', 'LDLR', 'FLT1','PRKD1', 'NFATC2','RAPGEF3','PRKAA1','PDK2','AKT2','GSK3B','PPP1R3B','AHCYL1']
# expr_df = pd.DataFrame(
#     adata_HUVEC.X.T,
#     index=adata_HUVEC.var.index,
#     columns=adata_HUVEC.obs.index
# )
# genes_exist = [g for g in genes if g in expr_df.index]
# obs = adata_HUVEC.obs
# con_mo_samples = obs[obs['cluster'] == 'CON MO'].index
# mo_samples = obs[obs['cluster'] == 'MO'].index
# mean_con_mo = expr_df.loc[genes_exist, con_mo_samples].mean(axis=1)
# mean_mo = expr_df.loc[genes_exist, mo_samples].mean(axis=1)
# genes_Viral = mean_con_mo[mean_con_mo > mean_mo].index.tolist()
# print(genes_Viral)


genes = ['FTO', 'FOXO1','ANXA1', 'PRDX1', 'ENO1', 'AGGF1', 'VEGFB', 'LDHA']
# genes = ['FTO', 'FOXO1', 'AGGF1', 'VEGFB']
# genes = ['ANXA1', 'PRDX1', 'LDHA', 'ENO1']
# CON MO vs MO
adata_sub = adata_HUVEC[
    adata_HUVEC.obs['cluster'].isin(["CON MO", "MO"])
]

df = adata_sub.to_df()[genes]
df["cluster"] = adata_sub.obs["cluster"].values
df["sample"] = adata_sub.obs_names
df["pair"] = df["sample"].str.extract(r'(\d+)')
df_long = df.melt(id_vars=["cluster","sample","pair"],
                  var_name="gene",
                  value_name="expression")
# import matplotlib.pyplot as plt
# import seaborn as sns
# plt.figure(figsize=(4,4))
# sns.barplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="cluster",
#     errorbar="se",      # ⭐ 推荐：标准误（比sd更适合小样本）
#     capsize=0.2,
#     errwidth=1.5,
#     palette=["#4D4D4D", "#E64B35"]
# )
# sns.stripplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="cluster",
#     dodge=True,
#     color="black",
#     size=5,
#     alpha=0.7
# )
# handles, labels = plt.gca().get_legend_handles_labels()
# plt.legend(handles[:2], labels[:2], frameon=False)
# sns.despine()
# plt.xlabel("")
# plt.ylabel("Expression")
# plt.title("Viral transduction of FTO in HUVEC", loc="left")
# plt.tight_layout()
# plt.show()

import matplotlib.pyplot as plt
import seaborn as sns
fig, (ax1, ax2, ax3) = plt.subplots(
    3, 1, sharex=True,
    figsize=(5, 5),
    gridspec_kw={'height_ratios': [1, 2, 1]}
)
axes = [ax1, ax2, ax3]
ylims = [(250, 900), (8, 250), (0, 8)]
for ax, ylim in zip(axes, ylims):
    sns.barplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="cluster",
        errorbar="se",
        capsize=0.2,
        errwidth=1.5,
        palette=["#4D4D4D", "#E64B35"],
        ax=ax
    )
    sns.stripplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="cluster",
        dodge=True,
        color="black",
        size=4,
        alpha=0.7,
        ax=ax
    )
    ax.set_ylim(ylim)
    if ax.get_legend() is not None:
        ax.get_legend().remove()
handles, labels = ax1.get_legend_handles_labels()
ax1.legend(handles[:2], labels[:2], frameon=False)
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
ax2.set_ylabel("Expression")  # 只保留中间y轴标题
ax1.tick_params(labelbottom=False)
ax2.tick_params(labelbottom=False)
ax1.spines['bottom'].set_visible(False)
ax2.spines['top'].set_visible(False)
ax2.spines['bottom'].set_visible(False)
ax3.spines['top'].set_visible(False)
d = .5
kwargs = dict(marker=[(-1, -d), (1, d)],
              markersize=8,
              linestyle="none",
              color='k',
              mec='k',
              mew=1,
              clip_on=False)
ax1.plot([0, 1], [0, 0], transform=ax1.transAxes, **kwargs)
ax2.plot([0, 1], [1, 1], transform=ax2.transAxes, **kwargs)
ax2.plot([0, 1], [0, 0], transform=ax2.transAxes, **kwargs)
ax3.plot([0, 1], [1, 1], transform=ax3.transAxes, **kwargs)
plt.suptitle("Viral transduction of FTO in HUVEC") #, x=0.01, ha="left"
sns.despine()
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/3-c.pdf', format='pdf', bbox_inches='tight')
plt.show()

from matplotlib.colors import LinearSegmentedColormap
genes_of_interest = ['FTO', 'FOXO1', 'ANXA1', 'PRDX1', 'ENO1', 'AGGF1',
                     'VEGFB', 'LDHA', 'FLT1', 'NFATC2', 'PRKAA1', 'PPP1R3B']
genes_of_interest = [g for g in genes_of_interest if g in adata_HUVEC.var_names]
selected_samples = adata_HUVEC.obs.query("cluster in ['CON MO', 'MO']").index
sub = adata_HUVEC[selected_samples, genes_of_interest]
expr_df = sub.to_df().T.reindex(genes_of_interest)
df_zscore = expr_df.sub(expr_df.mean(axis=1), axis=0).div(expr_df.std(axis=1, ddof=0), axis=0)

plt.figure(figsize=(8, 5))
sns.set(font_scale=1.0)
cmap_custom = LinearSegmentedColormap.from_list("custom_cmap",["#ffffff", "#ff7f50", "#8b0000"])
ax = sns.heatmap(
    df_zscore,
    cmap='Blues',#cmap_custom, #
    annot=True,
    fmt=".2f",
    cbar_kws={"label": "Z-score"},
    annot_kws={"size": 12}
)
plt.title("Control shRNA vs FTO shRNA", size=16)
ax.set_xlabel('')
ax.set_ylabel('')
plt.xticks(rotation=45, ha='right', fontsize=12)
plt.yticks(fontsize=12)
cbar = ax.collections[0].colorbar
cbar.ax.tick_params(labelsize=12)
cbar.set_label('Z-score', fontsize=13)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/3-e.pdf', format='pdf', bbox_inches='tight')
plt.show()



# HUVEC_FTO23 (DZOE2025121950)

df = pd.read_excel('D:/data/FTO/HUVEC/HUVEC_FTO23.xlsx')
df.set_index('id', inplace=True)
samples = ['control_1', 'control_2', 'control_3','FB23-2_1', 'FB23-2_2', 'FB23-2_3']
fpkm_data = df[[f'{s}' for s in samples]].copy()
fpkm_data.columns = samples
adata_FB23 = ad.AnnData(X=fpkm_data.values.T,
                        var=pd.DataFrame(index=fpkm_data.index),
                        obs=pd.DataFrame(index=samples))
adata_FB23.obs['batch'] = adata_FB23.obs.index.to_series().apply(
    lambda x: 'ctrl' if x.startswith('control') else 'FB23'
)
# genes = [
#     "VEGFA", "KDR", "FLT1", "AGGF1", "PTN", "HSP90AA1", "HSPA5", "CAV1", "CAV2",
#     "RHOA", "RAC1", "ANXA1", "CD63", "CD9", "CCNI", "ENO1", "LGALS3", "LDHA",
#     "MCAM", "MYL9", "PRDX1", "PRDX2", "PRDX4", "IFITM1", "IFITM3", "CCL3", "CCL4",
#     "COL4A2", "VEGFB", "FGF7", "ANGPTL4", "CXCL8", "VAMP2", "ADM", "PGF", "ANGPTL2",
#     "ADIRF", "CCDC85B", "CEBPB", "FRZB", "ZFP36", "FABP4", "FABP5", "PPARG", "APOE",
#     "SREBF1", "CEBPA", "LPL", "ADIPOQ"
# ]
# genes = [
#     "ALKBH5", "FTO",
#     "ELAVL1", "FMR1", "FXR1",
#     "HNRNPA1", "HNRNPA2B1", "HNRNPC",
#     "IGF2BP1", "IGF2BP2", "IGF2BP3",
#     "KHSRP", "LRPPRC",
#     "PRRC2A", "PRRC2B",
#     "RBM45", "RBMX",
#     "SND1",
#     "YTHDC1", "YTHDC2",
#     "YTHDF1", "YTHDF2", "YTHDF3",
#     "CBLL1",
#     "METTL14", "METTL16", "METTL3", "METTL5",
#     "RBM15", "RBM15B",
#     "TRMT1A", "TRMT1B",
#     "VIRMA", "WTAP", "ZC3H13", "ZCCHC4"
# ]
# genes = genes_unique #['FTO', 'FOXO1', 'LDLR', 'FLT1','PRKD1', 'NFATC2','RAPGEF3','PRKAA1','PDK2','AKT2','GSK3B','PPP1R3B','AHCYL1']
# fpkm_df = pd.DataFrame(
#     adata_FB23.X.T,
#     index=adata_FB23.var.index,
#     columns=adata_FB23.obs.index
# )
# genes_exist = [g for g in genes if g in fpkm_df.index]
# group_means = fpkm_df.loc[genes_exist].T.groupby(adata_FB23.obs['batch']).mean().T
# genes_FB23 = group_means.index[
#     group_means['ctrl'] > group_means['FB23']
# ].tolist()
# print(genes_FB23)

genes = ['FTO', 'FOXO1','ANXA1', 'PRDX1', 'ENO1', 'AGGF1', 'VEGFB', 'LDHA']
# genes = ['FTO', 'FOXO1', 'AGGF1', 'VEGFB']
# genes = ['ANXA1', 'PRDX1', 'LDHA', 'ENO1']
adata_sub = adata_FB23.copy()
df = adata_sub.to_df()[genes]
df["batch"] = adata_sub.obs["batch"].values
df["sample"] = adata_sub.obs_names
df["pair"] = df["sample"].str.extract(r'(\d+)')
df_long = df.melt(
    id_vars=["batch", "sample", "pair"],
    var_name="gene",
    value_name="expression"
)

# ===== 3. 作图 =====
# plt.figure(figsize=(2.5,4))
# sns.barplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="batch",
#     errorbar="se",   # ⭐ 小样本推荐
#     capsize=0.2,
#     errwidth=1.5,
#     palette=["#4D4D4D", "#4DBBD5"]   # ctrl灰 + FB23蓝（更区分）
# )
# sns.stripplot(
#     data=df_long,
#     x="gene",
#     y="expression",
#     hue="batch",
#     dodge=True,
#     color="black",
#     size=5,
#     alpha=0.7
# )
# handles, labels = plt.gca().get_legend_handles_labels()
# plt.legend(handles[:2], labels[:2], frameon=False)
# sns.despine()
# plt.xlabel("")
# plt.ylabel("Expression")
# plt.xticks(rotation=45)
# plt.title("Effect of FB23-2 on HUVEC", loc="left")
# plt.tight_layout()
# plt.show()
import matplotlib.pyplot as plt
import seaborn as sns
fig, (ax1, ax2, ax3) = plt.subplots(
    3, 1, sharex=True,
    figsize=(5, 5),
    gridspec_kw={'height_ratios': [1, 2, 1]}
)
axes = [ax1, ax2, ax3]
ylims = [(30, 1300), (3, 30), (0, 3)]
palette = ["#4D4D4D", "#4DBBD5"]  # ctrl灰 + FB23蓝
for ax, ylim in zip(axes, ylims):
    sns.barplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="batch",
        errorbar="se",
        capsize=0.2,
        errwidth=1.2,
        palette=palette,
        ax=ax
    )
    sns.stripplot(
        data=df_long,
        x="gene",
        y="expression",
        hue="batch",
        dodge=True,
        color="black",
        size=3.5,
        alpha=0.7,
        ax=ax
    )
    ax.set_ylim(ylim)
    if ax.get_legend() is not None:
        ax.get_legend().remove()
handles, labels = ax1.get_legend_handles_labels()
ax1.legend(handles[:2], labels[:2], frameon=False)
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
ax2.set_ylabel("Expression")  # 只保留中间y轴
ax1.tick_params(labelbottom=False)
ax2.tick_params(labelbottom=False)
ax3.tick_params(axis='x', rotation=45)
ax1.spines['bottom'].set_visible(False)
ax2.spines['top'].set_visible(False)
ax2.spines['bottom'].set_visible(False)
ax3.spines['top'].set_visible(False)
d = .5
kwargs = dict(marker=[(-1, -d), (1, d)],
              markersize=6,
              linestyle="none",
              color='k',
              mec='k',
              mew=1,
              clip_on=False)
ax1.plot([0, 1], [0, 0], transform=ax1.transAxes, **kwargs)
ax2.plot([0, 1], [1, 1], transform=ax2.transAxes, **kwargs)
ax2.plot([0, 1], [0, 0], transform=ax2.transAxes, **kwargs)
ax3.plot([0, 1], [1, 1], transform=ax3.transAxes, **kwargs)
plt.suptitle("Effect of FB23-2 on HUVEC")
sns.despine()
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/3-i.pdf', format='pdf', bbox_inches='tight')
plt.show()

# In[] Fig 4

import os, glob, re, pickle
from functools import partial
from collections import OrderedDict
import operator as op
from cytoolz import compose

import pandas as pd
import seaborn as sns
import numpy as np
import scanpy as sc
import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt

from pyscenic.export import export2loom, add_scenic_metadata
from pyscenic.utils import load_motifs
from pyscenic.transform import df2regulons
from pyscenic.aucell import aucell
from pyscenic.binarization import binarize
from pyscenic.rss import regulon_specificity_scores
from pyscenic.plotting import plot_binarization, plot_rss

hf_rna = sc.read('/home/chenzhitong/czt/project_9/FTO/data/IH.h5ad')
hf_rna.obs_names_make_unique()
IH_celltype = pd.read_csv('/home/chenzhitong/czt/project_9/FTO/data/IH_celltype.csv')
hf_rna.obs['cell_type'] = list(IH_celltype['type']) #type #sub
hf_rna.obs['batch'] = hf_rna.obs['sample']
hf_rna.obs['batch'] = hf_rna.obs['batch'].replace('sample1', 'proliferative')
hf_rna.obs['batch'] = hf_rna.obs['batch'].replace('sample2', 'proliferative')
hf_rna.obs['batch'] = hf_rna.obs['batch'].replace('sample3', 'proliferative')
hf_rna.obs['batch'] = hf_rna.obs['batch'].replace('sample4', 'regressive')
selected_indices = []
for cell_type, group in hf_rna.obs.groupby('cell_type'):
    selected = group.index[:300]  # 最多取500个
    selected_indices.extend(selected)
hf_rna = hf_rna[selected_indices, :].copy()
hf = hf_rna

DATASET_ID = 'FTO'
RESULTS_FOLDERNAME = "/home/chenzhitong/czt/project_9/FTO/scenic/"
AUXILLIARIES_FOLDERNAME = "/home/chenzhitong/czt/pySCENIC/hg/"
MOTIF_ANNOTATIONS_FNAME = os.path.join(AUXILLIARIES_FOLDERNAME, 'motifs-v9-nr.hgnc-m0.001-o0.0.tbl')
MM_TFS_FNAME = os.path.join(AUXILLIARIES_FOLDERNAME, 'allTFs_hg38.txt')
# Output file
COUNTS_QC_MTX_FNAME = os.path.join(RESULTS_FOLDERNAME, 'FTO_counts.csv')
ADJACENCIES_FNAME = os.path.join(RESULTS_FOLDERNAME, '{}.adjacencies.tsv'.format(DATASET_ID))
MOTIFS_FNAME = os.path.join(RESULTS_FOLDERNAME, '{}.motifs.csv'.format(DATASET_ID))

df_counts_qc = hf.to_df()
df_counts_qc
df_counts_qc.to_csv(COUNTS_QC_MTX_FNAME)
pd_motifs = pd.read_csv(MOTIF_ANNOTATIONS_FNAME, sep='\t')
mm_tfs = pd_motifs.gene_name.unique()
len(mm_tfs)
with open(MM_TFS_FNAME, 'wt') as f:
    f.write('\n'.join(mm_tfs) + '\n')
    
import os
current_path = os.environ["PATH"]
current_path
pyscenic_path = "/home/chenzhitong/anaconda3/envs/pySCENIC/bin/"
os.environ["PATH"] = f"{pyscenic_path}:{current_path}"
# !pyscenic grn {COUNTS_QC_MTX_FNAME} {MM_TFS_FNAME} -o {ADJACENCIES_FNAME} --num_workers 32

RANKING_DBS_FNAMES = list(map(lambda fn: os.path.join(AUXILLIARIES_FOLDERNAME, fn),
                       ['hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather',
                       'hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather',
                       'hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather ']))

DBS_PARAM = ' '.join(RANKING_DBS_FNAMES)
# !pyscenic ctx {ADJACENCIES_FNAME} {DBS_PARAM} --annotations_fname {MOTIF_ANNOTATIONS_FNAME} --expression_mtx_fname {COUNTS_QC_MTX_FNAME}  --output {MOTIFS_FNAME}  --num_workers 3

df = pd.read_csv('/home/chenzhitong/czt/project_9/FTO/scenic/FTO.motifs.csv', skiprows=1)
df.drop(0, axis=0, inplace=True)
columns = list(df.columns)
columns[0] = 'TF'
columns[1] = 'MotifID'
df.columns = columns
df

import ast
def extract_and_remove_brackets(target_genes):
    target_genes_list = ast.literal_eval(target_genes)
    gene_names = [gene_tuple[0] for gene_tuple in target_genes_list]
    gene_names_str = str(gene_names)[1:-1]
    return gene_names_str
df['TargetGenes'] = df['TargetGenes'].apply(extract_and_remove_brackets)
df
GRN = df[['TF', 'TargetGenes']]
GRN
grouped_df = GRN.groupby('TF')['TargetGenes'].apply(lambda x: ', '.join(x))
grouped_df = grouped_df.reset_index()
grouped_df


def remove_duplicates(target_genes):
    genes_list = [gene.strip().strip("'") for gene in target_genes.split(",")]
    unique_genes_set = set(genes_list)
    unique_genes_str = ", ".join(unique_genes_set)
    return unique_genes_str
grouped_df['TargetGenes'] = grouped_df['TargetGenes'].apply(remove_duplicates)
grouped_df
def convert_to_list(target_genes_str):
    target_genes_str = target_genes_str.strip("'")
    genes_list = [gene.strip() for gene in target_genes_str.split(',')]
    return genes_list
grouped_df['TargetGenes'] = grouped_df['TargetGenes'].apply(convert_to_list)
grouped_df
grouped_df['Number'] = grouped_df['TargetGenes'].apply(len)
grouped_df
# grouped_df.to_excel('/home/chenzhitong/czt/project_9/FTO/scenic/FTO_grn.xlsx', index=False)


# AUCell
PYSCENIC_OUTPUT = os.path.join(RESULTS_FOLDERNAME, '{}.output.csv'.format(DATASET_ID))
# !pyscenic aucell {COUNTS_QC_MTX_FNAME} {MOTIFS_FNAME} --output {PYSCENIC_OUTPUT} --num_workers 8
output = pd.read_csv(PYSCENIC_OUTPUT, sep=',')
output.head()
from pyscenic import binarization
import pandas as pd
auc_mtx = output.iloc[:, 1:]
auc_binary = binarization.binarize(auc_mtx, num_workers=20)
auc_binary[0],auc_binary[1]

hf.obs["cell_type"] = hf.obs["cell_type"].astype("category")
auc_mtx.index = output['Cell']
auc_mtx.index
cell_id2cell_type_lut = hf.obs['cell_type'].to_dict()
COLORS = sns.color_palette("Set1", n_colors=len(hf.obs.cell_type.dtype.categories))
num_cell_types = len(hf.obs.cell_type.dtype.categories)
COLORS = COLORS = [
    (0.9804, 0.7804, 0.7019),(0.9882, 0.5019, 0.0078),(0.597, 0.726, 0.871),(0.0863, 0.3882, 0.662),(0.7765,0.1922,0.2078),(0.3804, 0.2509, 0.6000),(0.675, 0.644, 0.107),
    (0.6784, 0.8588, 0.5333),(0.5059, 0.5059, 0.5353),(0.2118, 0.6235, 0.1765)
]
cell_type_color_lut = dict(zip(hf.obs.cell_type.dtype.categories, COLORS))
bw_palette = sns.xkcd_palette(["white", "black"])

auc_binary[0].index = output['Cell']
sorted_cell_types = auc_binary[0].index.map(cell_id2cell_type_lut)
sorted_cells = np.argsort(sorted_cell_types)
sorted_auc_binary = auc_binary[0].iloc[sorted_cells]
sorted_cell_types_mtx = auc_mtx.index.map(cell_id2cell_type_lut)
sorted_cells_mtx = np.argsort(sorted_cell_types_mtx)
sorted_auc_mtx = auc_mtx.iloc[sorted_cells_mtx]
target_tfs = ['ATF4', 'CEBPA', 'FOXO1', 'KLF4', 'SOX10', 'SOX7','STAT3']
target_columns = [tf + '(+)' for tf in target_tfs]
filtered_auc_mtx = sorted_auc_mtx[target_columns]
existing_columns = [col for col in target_columns if col in sorted_auc_binary.columns]
filtered_auc_binary = sorted_auc_binary[existing_columns]
from matplotlib.patches import Patch
sns.set(font_scale=1.5)
sns.set_style("ticks", {"xtick.minor.size": 1, "ytick.minor.size": 0.1})
g = sns.clustermap(
    filtered_auc_binary.T,
    col_colors=filtered_auc_mtx.index.map(cell_id2cell_type_lut).map(cell_type_color_lut),  # 列颜色
    cmap=bw_palette,
    figsize=(11, 9),
    row_cluster=False,
    col_cluster=False,
    dendrogram_ratio=(0.05, 0.05),
    # annot_kws={"fontsize":30}
)
g.ax_heatmap.set_xticklabels([])
g.ax_heatmap.set_xticks([])
g.ax_heatmap.set_xlabel('Cells', fontsize = 25)
# g.ax_heatmap.set_ylabel('Regulons', fontsize = 25)
g.ax_col_colors.set_yticks([0.5])
# g.ax_col_colors.set_yticklabels(['Cell Type'], fontsize = 25)
g.cax.set_visible(False)
# g.fig.savefig('/home/chenzhitong/czt/project_9/FTO/scenic/3-scenic.pdf', bbox_inches='tight')



import pandas as pd
import anndata as ad
import numpy as np
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import zscore
from matplotlib.patches import Patch
from scanpy.plotting.palettes import default_20
from matplotlib import rc_context

df = pd.read_excel('D:/data/FTO/Fish/Zebrafish_FTO_MO.xlsx')
df.set_index('Gene_ID', inplace=True)
samples = ['ctrl_1', 'ctrl_2', 'ctrl_3','f_MO_1', 'f_MO_2', 'f_MO_3']
fpkm_data = df[[f'{s}:fpkm' for s in samples]].copy()
fpkm_data.columns = samples
read_data = df[[f'{s}:read count' for s in samples]].copy()
read_data.columns = samples
adata_fish = ad.AnnData(X=fpkm_data.values.T,
                        var=pd.DataFrame(index=fpkm_data.index),
                        obs=pd.DataFrame(index=samples))
adata_fish.X = np.array(adata_fish.X, dtype=np.float32, copy=True)
# adata_fish.raw = ad.AnnData(X=read_data.values.T,
#                             var=pd.DataFrame(index=read_data.index),
#                             obs=pd.DataFrame(index=samples))
adata_fish.obs['batch'] = adata_fish.obs.index.to_series().apply(lambda x: 'ctrl' if x.startswith('ctrl') else 'f_MO')
sc.pp.normalize_total(adata_fish)
sc.pp.log1p(adata_fish)

id_to_name = {
    "ENSDARG00000061549": "FOXO1", #糖异生调控
    "ENSDARG00000029476": "LDLR", #脂质与动脉粥样硬化
    "ENSDARG00000019371": "FLT1",
    'ENSDARG00000075949': 'PRKD1',
    "ENSDARG00000100927": "NFATC2",
    'ENSDARG00000079291': 'RAPGEF3',
    "ENSDARG00000060596": "PRKAA1", #调控内皮剪切应力响应
    "ENSDARG00000020876": "PDK2", #促进葡萄糖生成
    "ENSDARG00000103612": "AKT2", #控制葡萄糖摄取和代谢
    'ENSDARG00000052468': "GSK3B",
    'ENSDARG00000044691': 'PPP1R3B',
    "ENSDARG00000056331": "AHCYL1", #凋亡


}
adata_fish.var['gene_name'] = adata_fish.var_names.to_series().replace(id_to_name)
sc.tl.rank_genes_groups(
    adata_fish,
    groupby="batch",
    reference="ctrl",
    method="t-test"
)
adata_fish.var['original_var_names'] = adata_fish.var_names.copy()
adata_fish.var_names = adata_fish.var['gene_name']
with rc_context({"figure.figsize": (12, 2)}):
    sc.pl.rank_genes_groups_violin(
        adata_fish,
        groups=["f_MO"],
        gene_names=list(id_to_name.values()),
        strip=False,
        save = True
    )
# adata_fish.var_names = adata_fish.var['original_var_names']

groups = ['f_MO', 'ctrl']
colors = default_20[:len(groups)] 
handles = [Patch(facecolor=colors[i], label=groups[i]) for i in range(len(groups))]
fig, ax = plt.subplots()
ax.axis("off")
legend = ax.legend(handles=handles, title="Batch", loc="center")
# plt.savefig("D:/data/FTO/Plot/3-e-leg.pdf", format='pdf')
plt.show()


data = {
    "VEGFA":115, "KDR":22, "FLT1":38, "AGGF1":110, "PTN":28,
    "HSP90AA1":139, "HSPA5":86, "CAV1":41, "CAV2":45,
    "RHOA":56, "RAC1":65, "ANXA1":38, "CD63":24, "CD9":25,
    "CCNI":60, "ENO1":47, "LGALS3":14, "LDHA":47,
    "MYL9":49, "PRDX1":25, "PRDX2":22, "PRDX4":19,
    "IFITM1":16, "IFITM3":30,
    "COL4A2":186, "VEGFB":24, "FGF7":26, "ANGPTL4":35,
    "CXCL8":31, "VAMP2":42, "ADM":24, "PGF":24, "ANGPTL2":48
}
df = pd.DataFrame(list(data.items()), columns=["gene","value"])
df = df.dropna()
df = df.sort_values("value", ascending=True)
df_plot = df.sort_values("value", ascending=False).reset_index(drop=True)
plt.figure(figsize=(8,4))
plt.plot(df_plot["value"], marker='o')
plt.xticks(range(len(df_plot)), df_plot["gene"], rotation=90)
sns.despine()
plt.ylabel("value")
plt.xlabel("")
plt.title("m⁶A motif counts", fontsize=24)
plt.tight_layout()
plt.savefig("D:/data/FTO/Plot/5-f.pdf", format='pdf')
plt.show()



from matplotlib.colors import LinearSegmentedColormap
cmap_custom = LinearSegmentedColormap.from_list("custom_cmap",["#ffffff", "#ff7f50", "#8b0000"])
target_genes = ['FTO', 'ATF4', 'CEBPA', 'FOXO1', 'KLF4', 'SOX10', 'SOX7','STAT3']
genes_in_data = [gene for gene in target_genes if gene in adata_concat_1.var_names]
adata_subset = adata_concat_1[:, genes_in_data]
df_expr = pd.DataFrame(adata_subset.X.toarray(), columns=genes_in_data)
df_expr['cell_type'] = adata_subset.obs['cell_type'].values
mean_expr = df_expr.groupby('cell_type').mean()
plt.figure(figsize=(10, 6))
ax = sns.heatmap(
    mean_expr,
    cmap=cmap_custom,
    annot=True,
    fmt=".2f",
    annot_kws={"size": 16},  # 注释字体
    cbar_kws={"label": "Expression"}
)
plt.title("Proliferative", fontsize=26)
# plt.ylabel("Cell Type", fontsize=14)
plt.ylabel("")
plt.xticks(rotation=45)
# plt.xlabel("Gene", fontsize=12)
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_size(16)  # 设置 "Expression" 标签字体大小
cbar.ax.tick_params(labelsize=16)  # 可选：修改刻度字体大小
plt.tight_layout()
# plt.savefig("D:/data/FTO/Plot/5-b1.pdf", format='pdf')
plt.show()


genes_in_data = [gene for gene in target_genes if gene in adata_concat_2.var_names]
adata_subset = adata_concat_2[:, genes_in_data]
df_expr = pd.DataFrame(adata_subset.X.toarray(), columns=genes_in_data)
df_expr['cell_type'] = adata_subset.obs['cell_type'].values
mean_expr = df_expr.groupby('cell_type').mean()
plt.figure(figsize=(10, 6))
ax = sns.heatmap(
    mean_expr,
    cmap=cmap_custom,
    annot=True,
    fmt=".2f",
    annot_kws={"size": 16},  # 注释字体
    cbar_kws={"label": "Avg. Expression"}
)
plt.title("Involuting", fontsize=26)
# plt.ylabel("Cell Type", fontsize=14)
plt.ylabel("")
plt.xticks(rotation=45)
# plt.xlabel("Gene", fontsize=12)
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_size(16)  # 设置 "Expression" 标签字体大小
cbar.ax.tick_params(labelsize=16)  # 可选：修改刻度字体大小
plt.tight_layout()
# plt.savefig("D:/data/FTO/Plot/5-b2.pdf", format='pdf')
plt.show()
# In[] Fig 5

import pandas as pd
import numpy as np
import anndata as ad
import scanpy as sc
import matplotlib.pyplot as plt
from scipy.sparse import issparse

file_path = "D:/data/FTO/Fish/Zebrafish_MeRIP.xlsx"
df = pd.read_excel(file_path)
df_coding = df[df["Class"] == "protein_coding"].copy()
pairs = {
    "CON1": ("con1-IP", "con1-Input"),
    "CON2": ("con2-IP", "con2-Input"),
    "FTOMO1": ("FTOMO1-IP", "FTOMO1-Input"),
    "FTOMO2": ("FTOMO2-IP", "FTOMO2-Input"),
}
ratio_data = []
pseudo = 1e-6
for sample, (ip_col, input_col) in pairs.items():
    ip = df_coding[ip_col].astype(float).values
    inp = df_coding[input_col].astype(float).values
    ratio = (ip + pseudo) / (inp + pseudo)
    ratio_data.append(ratio)
X = np.vstack(ratio_data)
adata_MeRIP = ad.AnnData(
    X=X,
    obs=pd.DataFrame(index=list(pairs.keys())),
    var=pd.DataFrame(index=df_coding["GeneName"].astype(str))
)
adata_MeRIP.write("D:/data/FTO/Plot/adata_fish_MeRIP.h5ad")
adata_MeRIP[:, "foxo1b"].X
adata_MeRIP[:, "hbbe3"].X

from scipy import stats
group1 = [1.4294223, 1.3803058]
group2 = [1.6139922, 1.4885781]
t_stat, p_value = stats.ttest_ind(group1, group2)
# print(f"t统计量: {t_stat:.4f}, p值: {p_value:.4f}")


gene = "foxo1b"
idx = adata_MeRIP.var_names.get_loc(gene)
if issparse(adata_MeRIP.X):
    expr = adata_MeRIP.X[:, idx].toarray().flatten()
else:
    expr = adata_MeRIP.X[:, idx]
df = pd.DataFrame({
    "sample": adata_MeRIP.obs_names,
    "expression": expr
})
df = df[df["sample"].isin(["CON1","CON2","FTOMO1","FTOMO2"])]
df["group"] = df["sample"].apply(lambda x: 'CON' if x.startswith('CON') else 'FTOMO')
stats = df.groupby("group")["expression"].agg(["mean","std"])
groups = ["CON","FTOMO"]
means = stats.loc[groups, "mean"]
stds  = stats.loc[groups, "std"]
plt.rcParams.update({
    "font.size": 12,
    "font.family": "Arial",
    "axes.linewidth": 1.2,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2
})
fig, ax = plt.subplots(figsize=(3.2,4))
colors = ["#4DBBD5", "#E64B35"]
bars = ax.bar(
    groups,
    means,
    yerr=stds,
    capsize=4,
    width=0.65,
    color=colors,
    edgecolor="black",
    linewidth=1.2
)
rng = np.random.default_rng(42)
for i, g in enumerate(groups):
    vals = df[df["group"] == g]["expression"].values
    jitter = rng.normal(0, 0.05, len(vals))
    ax.scatter(
        np.repeat(i, len(vals)) + jitter,
        vals,
        s=40,
        color="white",
        edgecolor="black",
        zorder=10
    )
ax.set_ylabel(f"{gene} m6A Methylation Level", fontsize=13)
ax.set_xlabel("")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(length=4)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/6-i.pdf', bbox_inches='tight', dpi=300)
plt.show()


import scipy.sparse as sp
adata = adata_MeRIP.copy()
if sp.issparse(adata.X):
    expr = pd.DataFrame(
        adata.X.toarray(),
        index=adata.obs_names,
        columns=adata.var_names
    )
else:
    expr = pd.DataFrame(
        adata.X,
        index=adata.obs_names,
        columns=adata.var_names
    )
expr = expr.T.groupby(level=0).mean().T
adata_dedup = ad.AnnData(
    X=expr.values,
    obs=adata.obs.copy(),
    var=pd.DataFrame(index=expr.columns)
)
adata_dedup.obs['group'] = ['CON', 'CON', 'FTOMO', 'FTOMO']
adata_dedup.obs['group'] = adata_dedup.obs['group'].astype('category')
sc.tl.rank_genes_groups(
    adata_dedup,
    groupby="group",
    method="wilcoxon",
    pts=True
)

res = sc.get.rank_genes_groups_df(adata_dedup, group="FTOMO")
# res.to_excel("D:/data/FTO/Plot/斑马鱼差异基因.xlsx", index=False)
res = res.replace([np.inf, -np.inf], np.nan)
res = res.dropna(subset=["logfoldchanges"])
res_up = (
    res[res["logfoldchanges"] > 0]
    .sort_values("logfoldchanges", ascending=False)
)
ec_top100 = res_up["names"].head(200).tolist()
# res["names"].head(200).to_csv("FTOMO_upregulated_top200.csv", index=False)
import gseapy as gp
gene_list = list(set(ec_top100))
enr = gp.enrichr(
    gene_list=gene_list,
    gene_sets=[
        'GO_Biological_Process_2018',
        'GO_Molecular_Function_2018'
    ],
    organism="fish",
    outdir=None
)
# enr.results.to_excel('D:/data/FTO/Plot/斑马鱼富集.xlsx', index=False)
file_path = r"D:/data/FTO/Fish/GO_Annotation.xlsx"
df = pd.read_excel(file_path)
df["Term"] = df["Description"] + " (" + df["ID"] + ")"
df = df.rename(columns={"pvalue": "P-value"})
target_desc = ["blood vessel development", "blood vessel morphogenesis", "angiogenesis",
               "epithelial tube morphogenesis", "epithelial tube formation", "embryonic organ morphogenesis",
               "regeneration", "camera-type eye development"]
df_sub = df[df["Description"].isin(target_desc)].copy()
from gseapy.plot import dotplot, barplot
import matplotlib.pyplot as plt
ax = barplot(
    df_sub,
    color=['#01b1ee'],
    column="P-value",
    top_term=8,
    figsize=(10,5),
    # save = True
)
plt.tight_layout()
# plt.savefig("D:/data/FTO/Plot/6-k.pdf", format="pdf", bbox_inches="tight")
plt.show()


# Venn
file_path = "D:/data/FTO/Fish/Zebrafish_MeRIP.xlsx"
df = pd.read_excel(file_path)
df_coding = df[df["Class"] == "protein_coding"].copy()
pairs = {
    "CON1": ("con1-IP", "con1-Input"),
    "CON2": ("con2-IP", "con2-Input"),
    "FTOMO1": ("FTOMO1-IP", "FTOMO1-Input"),
    "FTOMO2": ("FTOMO2-IP", "FTOMO2-Input"),
}
ratio_data = []
pseudo = 1e-6
for sample, (ip_col, input_col) in pairs.items():
    ip = df_coding[ip_col].astype(float).values
    inp = df_coding[input_col].astype(float).values
    ratio = (ip + pseudo) / (inp + pseudo)
    ratio_data.append(ratio)
X = np.vstack(ratio_data)
adata_fish = ad.AnnData(
    X=X,
    obs=pd.DataFrame(index=list(pairs.keys())),
    var=pd.DataFrame(index=df_coding["GeneID"].astype(str))
)
adata_fish.obs["group"] = [
    "CON" if x.startswith("CON") else "FTOMO"
    for x in adata.obs_names
]
import scipy.sparse as sp
if sp.issparse(adata_fish.X):
    expr = pd.DataFrame(
        adata_fish.X.toarray(),
        index=adata_fish.obs_names,
        columns=adata_fish.var_names
    )
else:
    expr = pd.DataFrame(
        adata_fish.X,
        index=adata_fish.obs_names,
        columns=adata_fish.var_names
    )
con_mean = expr.loc[adata_fish.obs["group"] == "CON"].mean(axis=0)
ftomo_mean = expr.loc[adata_fish.obs["group"] == "FTOMO"].mean(axis=0)
result = pd.DataFrame({
    "CON_mean": con_mean,
    "FTOMO_mean": ftomo_mean,
    "Difference": ftomo_mean - con_mean,
    "FoldChange": (ftomo_mean + 1e-9) / (con_mean + 1e-9)
})
result_up = result[result["FTOMO_mean"] > result["CON_mean"]]
result_up = result_up.sort_values("Difference", ascending=False)
output_file = "D:/data/FTO/Plot/Zebrafish_DE.xlsx"
result_up.to_excel(output_file)

import scanpy as sc
import pandas as pd
import numpy as np
from anndata import AnnData
from matplotlib.colors import LinearSegmentedColormap
import re
gtf = "D:/data/FTO/Fish/gencode.v48.annotation.gtf"
genes = []
with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        if fields[2] != "gene":
            continue
        attr = fields[8]
        gene_name = re.search(
            'gene_name "([^"]+)"',
            attr
        ).group(1)
        gene_type = re.search(
            'gene_type "([^"]+)"',
            attr
        ).group(1)
        genes.append([gene_name, gene_type])
anno = pd.DataFrame(
    genes,
    columns=["gene_name", "gene_type"]
)
protein_coding = set(
    anno.loc[
        anno["gene_type"] == "protein_coding",
        "gene_name"
    ]
)
file_path = "D:/data/FTO/HUVEC/HUVEC_MeRIP.xlsx"
df = pd.read_excel(file_path)
pairs = {
    "EC1": ("EC1-IP", "EC1-Input"),
    "EC2": ("EC2-IP", "EC2-Input"),
    "EF1": ("EF1-IP", "EF1-Input"),
    "EF2": ("EF2-IP", "EF2-Input"),
    "FB1": ("FB1-IP", "FB1-Input"),
    "FB2": ("FB2-IP", "FB2-Input"),
}
ratio_data = []
pseudo = 1e-6
for sample, (ip_col, input_col) in pairs.items():
    ip = df[ip_col].astype(float).values
    inp = df[input_col].astype(float).values
    # 避免0：加pseudo-count
    ratio = (ip + pseudo) / (inp + pseudo)
    ratio_data.append(ratio)
X = np.vstack(ratio_data)
adata_HUVEC = ad.AnnData(
    X=X,
    obs=pd.DataFrame(index=list(pairs.keys())),
    var=pd.DataFrame(index=df["GeneName"].astype(str))
)
# adata_HUVEC.write("D:/data/FTO/HUVEC/HUVEC_MeRIP.h5ad")
adata_HUVEC.var_names_make_unique()
adata_HUVEC = adata_HUVEC[:, adata_HUVEC.var_names.isin(protein_coding)].copy()
adata_HUVEC = adata_HUVEC[adata_HUVEC.obs_names.isin(["EC1","EC2","EF1","EF2"])].copy()
adata_HUVEC.obs["group"] = [
    "EC" if x.startswith("EC") else "EF"
    for x in adata_HUVEC.obs_names
]
import scipy.sparse as sp
if sp.issparse(adata_HUVEC.X):
    expr = pd.DataFrame(
        adata_HUVEC.X.toarray(),
        index=adata_HUVEC.obs_names,
        columns=adata_HUVEC.var_names
    )
else:
    expr = pd.DataFrame(
        adata_HUVEC.X,
        index=adata_HUVEC.obs_names,
        columns=adata_HUVEC.var_names
    )
con_mean = expr.loc[adata_HUVEC.obs["group"] == "EC"].mean(axis=0)
ftomo_mean = expr.loc[adata_HUVEC.obs["group"] == "EF"].mean(axis=0)
result = pd.DataFrame({
    "EC_mean": con_mean,
    "EF_mean": ftomo_mean,
    "Difference": ftomo_mean - con_mean,
    "FoldChange": (ftomo_mean + 1e-9) / (con_mean + 1e-9)
})
result_up = result[result["EF_mean"] > result["EC_mean"]]
result_up = result_up.sort_values("Difference", ascending=False)
output_file = "D:/data/FTO/Plot/HUVEC_DE.xlsx"
result_up.to_excel(output_file)

file_path = "D:/data/FTO/Plot/Zebrafish_DE.xlsx"
df_fish = pd.read_excel(file_path)
file_path = "D:/data/FTO/Plot/HUVEC_DE.xlsx"
df_HUVEC = pd.read_excel(file_path)

huvec_genes = set(df_HUVEC["GeneName"].dropna().astype(str).str.strip())
fish_gene_set = set()
for genes in df_fish["GeneID"].dropna().astype(str):
    for gene in genes.split(";"):
        gene = gene.strip()
        if gene != "" and gene != "0":   # 如果不想统计"0"，可以保留这一句
            fish_gene_set.add(gene)
common_genes = huvec_genes & fish_gene_set
common_genes = sorted(common_genes)
HUVEC = len(huvec_genes)
fish = len(df_fish)
common = len(common_genes)

import matplotlib.pyplot as plt 
from matplotlib import rcParams
from matplotlib.patches import Circle
rcParams["font.family"] = "Arial"
rcParams["font.size"] = 12
rcParams["pdf.fonttype"] = 42
rcParams["ps.fonttype"] = 42
HUVEC = 8683
fish = 13116
common = 4181
huvec_only = HUVEC - common
fish_only = fish - common
fig, ax = plt.subplots(figsize=(6, 4.5))
circle1 = Circle((0.42, 0.5), 0.25, color="#fbd6be", alpha=0.5, ec="black", lw=1.2, transform=ax.transAxes)
circle2 = Circle((0.60, 0.5), 0.25, color="#abdaec", alpha=0.5, ec="black", lw=1.2, transform=ax.transAxes)
ax.add_patch(circle1)
ax.add_patch(circle2)
ax.text(0.25, 0.5, str(huvec_only), ha="center", va="center", fontsize=15, transform=ax.transAxes)
ax.text(0.50, 0.5, str(common), ha="center", va="center", fontsize=15, fontweight="bold", transform=ax.transAxes)
ax.text(0.75, 0.5, str(fish_only), ha="center", va="center", fontsize=15, transform=ax.transAxes)
# ax.text(0.18, 0.85, "HUVEC FTO-knockout", ha="center", fontsize=15, fontweight="bold", transform=ax.transAxes)
# ax.text(0.82, 0.85, "Zebrafish FTO-knockout", ha="center", fontsize=15, fontweight="bold", transform=ax.transAxes)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/6-j.pdf', bbox_inches='tight', dpi=300)
plt.show()


adata_MeRIP =sc.read("D:/data/FTO/HUVEC/HUVEC_MeRIP.h5ad")
# from scipy import stats
# group1 = [1.4148264, 1.4033084]
# group2 = [1.6635671, 1.7042305]
# t_stat, p_value = stats.ttest_ind(group1, group2)
# print(f"t统计量: {t_stat:.4f}, p值: {p_value:.4f}")
gene = "FOXO1"
idx = adata_MeRIP.var_names.get_loc(gene)
if issparse(adata_MeRIP.X):
    expr = adata_MeRIP.X[:, idx].toarray().flatten()
else:
    expr = adata_MeRIP.X[:, idx]
df = pd.DataFrame({
    "sample": adata_MeRIP.obs_names,
    "expression": expr
})
df = df[df["sample"].isin(["EC1","EC2","EF1","EF2"])]
df["group"] = df["sample"].str[:2]
stats = df.groupby("group")["expression"].agg(["mean","std"])
groups = ["EC","EF"]
means = stats.loc[groups, "mean"]
stds  = stats.loc[groups, "std"]
plt.rcParams.update({
    "font.size": 12,
    "font.family": "Arial",
    "axes.linewidth": 1.2,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2
})
fig, ax = plt.subplots(figsize=(3.2,4))
colors = ["#4DBBD5", "#E64B35"]
bars = ax.bar(
    groups,
    means,
    yerr=stds,
    capsize=4,
    width=0.65,
    color=colors,
    edgecolor="black",
    linewidth=1.2
)
rng = np.random.default_rng(42)
for i, g in enumerate(groups):
    vals = df[df["group"] == g]["expression"].values
    jitter = rng.normal(0, 0.05, len(vals))
    ax.scatter(
        np.repeat(i, len(vals)) + jitter,
        vals,
        s=40,
        color="white",
        edgecolor="black",
        zorder=10
    )
ax.set_ylabel("FOXO1 m6A Methylation Level", fontsize=13)
ax.set_xlabel("")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(length=4)
plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/6-c.pdf', bbox_inches='tight', dpi=300)
plt.show()


import scanpy as sc
import pandas as pd
import numpy as np
from anndata import AnnData
from matplotlib.colors import LinearSegmentedColormap
import re

gtf = "D:/data\FTO/Fish/gencode.v48.annotation.gtf"
genes = []
with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        if fields[2] != "gene":
            continue
        attr = fields[8]
        gene_name = re.search(
            'gene_name "([^"]+)"',
            attr
        ).group(1)
        gene_type = re.search(
            'gene_type "([^"]+)"',
            attr
        ).group(1)
        genes.append([gene_name, gene_type])
anno = pd.DataFrame(
    genes,
    columns=["gene_name", "gene_type"]
)
protein_coding = set(
    anno.loc[
        anno["gene_type"] == "protein_coding",
        "gene_name"
    ]
)
adata = adata_MeRIP.copy()
adata.var_names_make_unique()
adata = adata[:, adata.var_names.isin(protein_coding)].copy()
adata = adata[adata.obs_names.isin(["EC1","EC2","EF1","EF2"])].copy()
adata.obs["group"] = [
    "EC" if x.startswith("EC") else "EF"
    for x in adata.obs_names
]
sc.tl.rank_genes_groups(
    adata,
    groupby="group",
    method="wilcoxon",
    pts=True
)
rank_results = sc.get.rank_genes_groups_df(adata, group=None)
# rank_results.to_excel('D:/data/FTO\Plot/甲基化差异mRNA基因.xlsx', index=False)


ec_genes = ['CIITA', 'MMP3', 'DGKB', 'ITGB7', 'MUSTN1']
ef_genes = ['VEGFA', 'VEGFB', 'HIF1A', 'ANGPT2', 'PDGFB']
genes = ec_genes + ef_genes
EC_mean = np.asarray(
    adata[adata.obs["group"]=="EC", genes].X.mean(axis=0)
).ravel()
EF_mean = np.asarray(
    adata[adata.obs["group"]=="EF", genes].X.mean(axis=0)
).ravel()
# 2组
# X_mean = np.vstack([EC_mean, EF_mean])
# adata_mean = AnnData(
#     X=X_mean,
#     obs=pd.DataFrame(index=["EC", "EF"]),
#     var=pd.DataFrame(index=genes)
# )
# adata_mean.obs["group"] = ["EC", "EF"]
# cmap_custom = LinearSegmentedColormap.from_list(
#     "custom_cmap",
#     ["#ffffff", "#ff7f50", "#8b0000"]
# )
# sc.pl.matrixplot(
#     adata_mean,
#     var_names=genes,
#     groupby="group",
#     standard_scale="var",
#     cmap=cmap_custom,
#     dendrogram=False,
#     swap_axes=False,
#     figsize=(10, 2)
# )
# 4组
adata.obs["sample"] = pd.Categorical(
    adata.obs_names,
    categories=["EC1","EC2","EF1","EF2"],
    ordered=True
)
cmap_custom = LinearSegmentedColormap.from_list(
    "custom_cmap",
    ["#ffffff", "#ff7f50", "#8b0000"]
)
sc.pl.matrixplot(
    adata,
    var_names=genes,
    groupby="sample",
    standard_scale="var",   # 每个基因Z-score
    cmap=cmap_custom,
    dendrogram=False,
    swap_axes=False,
    figsize=(10,4),
    save = False #True
)


# GO
res = sc.get.rank_genes_groups_df(adata, group="EF")
res = res.sort_values("logfoldchanges", ascending=False)
ec_top100 = res["names"].head(200).tolist()
import gseapy as gp
gene_list = list(set(ec_top100))
enr = gp.enrichr(
    gene_list=gene_list,
    gene_sets=[
        "GO_Biological_Process_2023",
        "GO_Molecular_Function_2023"
    ],
    organism="human",
    outdir=None
)
from gseapy.plot import dotplot, barplot
import matplotlib.pyplot as plt
ax = barplot(
    enr.results,
    column="P-value",
    top_term=8,
    figsize=(6,6),
    save = False #True
)
plt.tight_layout()
# plt.savefig("D:/data/FTO/Plot/GO.pdf", format="pdf", bbox_inches="tight")
plt.show()


# Four-quadrant diagram

adata_MeRIP =sc.read("D:/data/FTO/Plot/adata_MeRIP.h5ad")
import scanpy as sc
import pandas as pd
import numpy as np
from anndata import AnnData
from matplotlib.colors import LinearSegmentedColormap
import re
gtf = "D:/data/FTO/Fish/gencode.v48.annotation.gtf"
genes = []
with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        if fields[2] != "gene":
            continue
        attr = fields[8]
        gene_name = re.search(
            'gene_name "([^"]+)"',
            attr
        ).group(1)
        gene_type = re.search(
            'gene_type "([^"]+)"',
            attr
        ).group(1)
        genes.append([gene_name, gene_type])
anno = pd.DataFrame(
    genes,
    columns=["gene_name", "gene_type"]
)
protein_coding = set(
    anno.loc[
        anno["gene_type"] == "protein_coding",
        "gene_name"
    ]
)
adata = adata_MeRIP.copy()
adata.var_names_make_unique()
adata = adata[:, adata.var_names.isin(protein_coding)].copy()
adata = adata[adata.obs_names.isin(["EC1","EC2","EF1","EF2"])].copy()

import pandas as pd
import anndata as ad
import numpy as np
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import zscore
from matplotlib.patches import Patch
from scanpy.plotting.palettes import default_20
from matplotlib import rc_context

df = pd.read_excel('D:/data/FTO/HUVEC/HUVEC_FTO_virus_overexpression.xlsx')
sample_cols = [
    'HUVEC-FTO-313-1', 'HUVEC-FTO-313-2', 'HUVEC-FTO-313-3',
    'HUVEC-FTO-840-1', 'HUVEC-FTO-840-2', 'HUVEC-FTO-840-3',
    'HUVEC-FTO-NC-OE-1', 'HUVEC-FTO-NC-OE-2', 'HUVEC-FTO-NC-OE-3',
    'HUVEC-FTO-OE-1', 'HUVEC-FTO-OE-2', 'HUVEC-FTO-OE-3'
]
expr = df[sample_cols]
var = df[['id', 'gene_Dbxref', 'description']].copy()
var.set_index('id', inplace=True)
obs = pd.DataFrame(index=sample_cols)
expr_T = expr.T
expr_T.columns = var.index
adata_HUVEC = ad.AnnData(
    X = expr_T.values,  
    obs = obs,           
    var = var
)
cluster_map = {
    'HUVEC-FTO-313-1': 'CON MO',
    'HUVEC-FTO-313-2': 'CON MO',
    'HUVEC-FTO-313-3': 'CON MO',
    'HUVEC-FTO-840-1': 'MO',
    'HUVEC-FTO-840-2': 'MO',
    'HUVEC-FTO-840-3': 'MO',
    'HUVEC-FTO-NC-OE-1': 'CON UP',
    'HUVEC-FTO-NC-OE-2': 'CON UP',
    'HUVEC-FTO-NC-OE-3': 'CON UP',
    'HUVEC-FTO-OE-1': 'UP',
    'HUVEC-FTO-OE-2': 'UP',
    'HUVEC-FTO-OE-3': 'UP'
}
adata_HUVEC.obs['cluster'] = adata_HUVEC.obs.index.map(cluster_map)
common_genes = np.intersect1d(adata.var_names, adata_HUVEC.var_names)

adata_sub = adata[:, common_genes]
huvec_sub = adata_HUVEC[:, common_genes]
EC = adata_sub[adata_sub.obs_names.isin(["EC1", "EC2"])]

EF = adata_sub[adata_sub.obs_names.isin(["EF1", "EF2"])]
EC_mean = np.asarray(EC.X.mean(axis=0)).ravel()
EF_mean = np.asarray(EF.X.mean(axis=0)).ravel()
logFC_adata = (np.log2(EF_mean + 1) - np.log2(EC_mean + 1))
ctrl_mask = (huvec_sub.obs_names.str.startswith("HUVEC-FTO-313"))
kd_mask = (huvec_sub.obs_names.str.startswith("HUVEC-FTO-840"))
ctrl_mean = np.asarray(huvec_sub[ctrl_mask].X.mean(axis=0)).ravel()
kd_mean = np.asarray(huvec_sub[kd_mask].X.mean(axis=0)).ravel()
logFC_huvec = (np.log2(ctrl_mean + 1) - np.log2(kd_mean + 1))


df = pd.DataFrame({
    "gene": common_genes,
    "adata_logFC": logFC_adata,
    "huvec_logFC": logFC_huvec
})
q1 = (
    (df["adata_logFC"] > 0) &
    (df["huvec_logFC"] > 0)
)

q2 = (
    (df["adata_logFC"] < 0) &
    (df["huvec_logFC"] > 0)
)

q3 = (
    (df["adata_logFC"] < 0) &
    (df["huvec_logFC"] < 0)
)

q4 = (
    (df["adata_logFC"] > 0) &
    (df["huvec_logFC"] < 0)
)

plt.figure(figsize=(6,6))
plt.scatter(
    df.loc[q1, "adata_logFC"],
    df.loc[q1, "huvec_logFC"],
    s=10,
    alpha=0.5,
    label=f"Q1 (+,+) n={q1.sum()}"
)
plt.scatter(
    df.loc[q2, "adata_logFC"],
    df.loc[q2, "huvec_logFC"],
    s=10,
    alpha=0.5,
    label=f"Q2 (-,+) n={q2.sum()}"
)
plt.scatter(
    df.loc[q3, "adata_logFC"],
    df.loc[q3, "huvec_logFC"],
    s=10,
    alpha=0.5,
    label=f"Q3 (-,-) n={q3.sum()}"
)
plt.scatter(
    df.loc[q4, "adata_logFC"],
    df.loc[q4, "huvec_logFC"],
    s=10,
    alpha=0.5,
    label=f"Q4 (+,-) n={q4.sum()}"
)
plt.axhline(0, color="black", linestyle="--", linewidth=1)
plt.axvline(0, color="black", linestyle="--", linewidth=1)
highlight_genes = []
for gene in highlight_genes:
    idx = df["gene"] == gene
    if idx.sum() == 0:
        print(f"{gene} not found")
        continue
    x = df.loc[idx, "adata_logFC"].iloc[0]
    y = df.loc[idx, "huvec_logFC"].iloc[0]
    # 判断象限
    if x > 0 and y > 0:
        quadrant = "Q1"
    elif x < 0 and y > 0:
        quadrant = "Q2"
    elif x < 0 and y < 0:
        quadrant = "Q3"
    elif x > 0 and y < 0:
        quadrant = "Q4"
    else:
        quadrant = "Axis"
    plt.scatter(x,y,s=120,marker="*",zorder=100)
    plt.annotate(f"{gene} ({quadrant})",(x, y),xytext=(8, 8),textcoords="offset points",fontsize=12,zorder=101)
    print(
        f"{gene}: "
        f"adata_logFC={x:.3f}, "
        f"huvec_logFC={y:.3f}, "
        f"{quadrant}"
    )
    
plt.xlabel("MeRIP:log2(EF/EC)", fontsize=16)
plt.ylabel("HUVEC: log2(CON/shRNA)", fontsize=16)
plt.title("Consistency of Gene Changes", fontsize=18)
plt.legend(frameon=False, fontsize=14)
plt.tight_layout()
# plt.savefig("D:/data/FTO/Plot/四象限1.pdf", format="pdf", bbox_inches="tight")
plt.show()


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
plt.figure(figsize=(6,6))
plt.axhline(0, color="black", linestyle="--", linewidth=1)
plt.axvline(0, color="black", linestyle="--", linewidth=1)
plt.margins(0.15)
highlight_genes = [
    "FOXO1",
    "ENO1",
    "VEGFA",
    "VEGFB",
    "FLT1",
    "AGGF1",
    "ANXA1",
    "PRDX1",
    "LDHA",
    "PRKD1",
    "NFATC2",
    "RAPGEF3",
    "PRKAA1",
    "PDK2",
    "AKT2",
    "GSK3B",
    "PPP1R3B",
    "AHCYL1"
]
plot_df = df[df["gene"].isin(highlight_genes)].copy()
plot_df = plot_df.drop_duplicates("gene")
x_min, x_max = df["adata_logFC"].min(), df["adata_logFC"].max()
y_min, y_max = df["huvec_logFC"].min(), df["huvec_logFC"].max()
x_mid = (x_min + x_max) / 2
y_mid = (y_min + y_max) / 2
for _, row in plot_df.iterrows():
    gene = row["gene"]
    x = row["adata_logFC"]
    y = row["huvec_logFC"]
    if x > 0 and y > 0:
        quadrant = "Q1"
        color = "red"
    elif x < 0 and y > 0:
        quadrant = "Q2"
        color = "orange"
    elif x < 0 and y < 0:
        quadrant = "Q3"
        color = "blue"
    elif x > 0 and y < 0:
        quadrant = "Q4"
        color = "green"
    else:
        quadrant = "Axis"
        color = "gray"
    plt.scatter(
        x, y,
        s=180,
        color=color,
        edgecolor="black",
        linewidth=0.6,
        zorder=10
    )
    dx = 8
    dy = 8
    if x > x_mid:
        dx = -45
    if y > y_mid:
        dy = -15
    plt.annotate(
        f"{gene}\n({quadrant})",
        (x, y),
        xytext=(dx, dy),
        textcoords="offset points",
        fontsize=11,
        bbox=dict(
            boxstyle="round,pad=0.2",
            fc="white",
            ec="none",
            alpha=0.7
        )
    )
    print(
        f"{gene}: "
        f"adata_logFC={x:.3f}, "
        f"huvec_logFC={y:.3f}, "
        f"{quadrant}"
    )

plt.xlabel("MeRIP:log2(EF/EC)", fontsize=16)
plt.ylabel("HUVEC: log2(CON/shRNA)", fontsize=16)
plt.title("Selected Genes in Four Quadrants", fontsize=18)
plt.legend(frameon=False, fontsize=14)
# plt.savefig("D:/data/FTO/Plot/四象限2.pdf", format="pdf", bbox_inches="tight")
plt.tight_layout()
plt.show()


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
file_path = "D:/data/FTO/HUVEC/GO_Annotation.xlsx"
df = pd.read_excel(file_path)
MAX_TERMS = 5
MAX_LEN = 20
df["pvalue"] = pd.to_numeric(df["pvalue"], errors="coerce")
ontology_order = [
    "biological process",
    "cellular component",
    "molecular function",
]
df["Ontology"] = pd.Categorical(
    df["Ontology"], categories=ontology_order, ordered=True
)
parts = []
for ont in ontology_order:
    sub = df[df["Ontology"] == ont].sort_values("pvalue")
    selected = []
    for _, row in sub.iterrows():
        if len(selected) >= MAX_TERMS:
            break
        if len(str(row["Description"])) <= MAX_LEN:
            selected.append(row)
    if selected:
        parts.append(pd.DataFrame(selected))

top_df = pd.concat(parts, ignore_index=True)
top_df["neglogp"] = -np.log10(top_df["pvalue"].astype(float))

color_map = {
    "biological process": "#E64B35",
    "cellular component": "#4DBBD5",
    "molecular function": "#00A087",
}

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 14,
    "axes.linewidth": 1.2,
    "pdf.fonttype": 42,
})

fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharex=True)
for ax, ont in zip(axes, ontology_order):
    sub = top_df[top_df["Ontology"] == ont].copy().sort_values("neglogp")
    if sub.empty:
        ax.set_visible(False)
        continue
    ax.barh(
        sub["Description"],
        sub["neglogp"],
        color=color_map[ont],
        edgecolor="black",
        linewidth=0.6,
    )
    ax.set_title(ont.title(), fontsize=14, fontweight="bold")
    ax.set_xlabel("-log10(P-value)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=4, width=1)
    ax.grid(axis="x", linestyle="--", alpha=0.25)

plt.tight_layout()
# plt.savefig('D:/data/FTO/Plot/6-b.pdf', bbox_inches='tight', dpi=300)
plt.show()