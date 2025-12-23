from matplotlib import pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
from matplotlib import colorbar

import re

import pandas as pd

from ST_analysis_v2.config import Configs

markers_GB_ie = pd.read_csv(Configs.work_path/'R_output/markers_GB_ie.csv', index_col=0)
markers_GB_oe = pd.read_csv(Configs.work_path/'R_output/markers_GB_oe.csv', index_col=0)
markers_GM_ie = pd.read_csv(Configs.work_path/'R_output/markers_GM_ie.csv', index_col=0)
markers_GM_oe = pd.read_csv(Configs.work_path/'R_output/markers_GM_oe.csv', index_col=0)

markers_GB_ie = markers_GB_ie[markers_GB_ie['pct.1'] > 0.5]
markers_GB_oe = markers_GB_oe[markers_GB_oe['pct.1'] > 0.5]
markers_GM_ie = markers_GM_ie[markers_GM_ie['pct.1'] > 0.5]
markers_GM_oe = markers_GM_oe[markers_GM_oe['pct.1'] > 0.5]

markers_GB_ie = markers_GB_ie[markers_GB_ie['p_val_adj'] < 0.05]
markers_GB_oe = markers_GB_oe[markers_GB_oe['p_val_adj'] < 0.05]
markers_GM_ie = markers_GM_ie[markers_GM_ie['p_val_adj'] < 0.05]
markers_GM_oe = markers_GM_oe[markers_GM_oe['p_val_adj'] < 0.05]

GB_ie_cnt = len(markers_GB_ie)
GB_oe_cnt = len(markers_GB_oe)
GM_ie_cnt = len(markers_GM_ie)
GM_oe_cnt = len(markers_GM_oe)

print('GB_ie: ' + str(GB_ie_cnt))
print('GB_oe: ' + str(GB_oe_cnt))
print('GM_ie: ' + str(GM_ie_cnt))
print('GM_oe: ' + str(GM_oe_cnt))

MCL_result = pd.read_csv(Configs.work_path/'Files/Orthogroups_protein12plan.tsv', sep='\t', index_col=0)

MCL_result = MCL_result[['Ginkgo_biloba.HiC.protein', 'Gnetum_montanum']]
MCL_result.columns = ['GB', 'GM']

MCL_result = MCL_result.dropna(how='any')

# def coexsitence_count(gene_list_1: pd.Index, gene_list_2: pd.Index, mcl_df: pd.DataFrame) -> int:
#     counter = 0
#     for gene_1 in gene_list_1:
#         gene_1 = gene_1.replace('-', '_')
#         for gene_2 in gene_list_2:
#             gene_2 = gene_2.replace('g', 't')
#             for _, row in mcl_df.iterrows():
#                 if re.search(gene_1, row['GB']) and re.search(gene_2, row['GM']):
#                     counter += 1
#                     # continue

#     return counter

# def coexsitence_count_cross_species(gene_list_1: pd.Index, gene_list_2: pd.Index, mcl_df: pd.DataFrame) -> int:
#     counter = 0
#     gene_set_1 = set(gene_list_1)
#     gene_set_2 = set(gene_list_2)

#     for _, row in mcl_df.iterrows():
#         GB_genes = set(map(lambda x: x.replace('_', '-'), row['GB'].split(', ')))
#         GM_genes = set(map(lambda x: x.replace('t', 'g'), row['GM'].split(', ')))
#         if GB_genes & gene_set_1 and GM_genes & gene_set_2:
#             counter += 1

#     return counter



# def coexsitence_count_GB(gene_list_1: pd.Index, gene_list_2: pd.Index, mcl_df: pd.DataFrame) -> int:
#     counter = 0
#     gene_set_1 = set(gene_list_1)
#     gene_set_2 = set(gene_list_2)

#     for _, row in mcl_df.iterrows():
#         GB_genes = set(map(lambda x: x.replace('_', '-'), row['GB'].split(', ')))
#         if GB_genes & gene_set_1 and GB_genes & gene_set_2:
#             counter += 1

#     return counter

# def coexsitence_count_GM(gene_list_1: pd.Index, gene_list_2: pd.Index, mcl_df: pd.DataFrame) -> int:
#     counter = 0
#     gene_set_1 = set(gene_list_1)
#     gene_set_2 = set(gene_list_2)

#     for _, row in mcl_df.iterrows():
#         GM_genes = set(map(lambda x: x.replace('t', 'g'), row['GM'].split(', ')))
#         if GM_genes & gene_set_1 and GM_genes & gene_set_2:
#             counter += 1

#     return counter


GB_ie_set = set(markers_GB_ie.index)
GB_oe_set = set(markers_GB_oe.index)
GM_ie_set = set(markers_GM_ie.index)
GM_oe_set = set(markers_GM_oe.index)

GB_ie_x_GM_ie = 0
GB_ie_x_GM_oe = 0
GB_oe_x_GM_ie = 0
GB_oe_x_GM_oe = 0

for _, row in MCL_result.iterrows():
    GB_genes = set(map(lambda x: x.replace('_', '-'), row['GB'].split(', ')))
    GM_genes = set(map(lambda x: x.replace('t', 'g'), row['GM'].split(', ')))
    if GB_genes & GB_ie_set and GM_genes & GM_ie_set:
        GB_ie_x_GM_ie += len(GB_genes & GB_ie_set) * len(GM_genes & GM_ie_set) / (GB_ie_cnt * GM_ie_cnt)
    if GB_genes & GB_ie_set and GM_genes & GM_oe_set:
        GB_ie_x_GM_oe += len(GB_genes & GB_ie_set) * len(GM_genes & GM_oe_set) / (GB_ie_cnt * GM_oe_cnt)
    if GB_genes & GB_oe_set and GM_genes & GM_ie_set:
        GB_oe_x_GM_ie += len(GB_genes & GB_oe_set) * len(GM_genes & GM_ie_set) / (GB_oe_cnt * GM_ie_cnt)
    if GB_genes & GB_oe_set and GM_genes & GM_oe_set:
        GB_oe_x_GM_oe += len(GB_genes & GB_oe_set) * len(GM_genes & GM_oe_set) / (GB_oe_cnt * GM_oe_cnt)

# GB_ie_x_GM_ie = coexsitence_count_cross_species(markers_GB_ie.index, markers_GM_ie.index, MCL_result) \
#     / (markers_GB_ie_cnt + markers_GM_ie_cnt)
# GB_ie_x_GM_oe = coexsitence_count_cross_species(markers_GB_ie.index, markers_GM_oe.index, MCL_result) \
#     / (markers_GB_ie_cnt + markers_GM_oe_cnt)
# GB_oe_x_GM_ie = coexsitence_count_cross_species(markers_GB_oe.index, markers_GM_ie.index, MCL_result) \
#     / (markers_GB_oe_cnt + markers_GM_ie_cnt)
# GB_oe_x_GM_oe = coexsitence_count_cross_species(markers_GB_oe.index, markers_GM_oe.index, MCL_result) \
#     / (markers_GB_oe_cnt + markers_GM_oe_cnt)
# GB_ie_x_GB_oe = coexsitence_count_GB(markers_GB_ie.index, markers_GM_oe.index, MCL_result) \
#     / (markers_GB_ie_cnt + markers_GB_oe_cnt)
# GM_ie_x_GM_oe = coexsitence_count_GM(markers_GM_ie.index, markers_GM_oe.index, MCL_result) \
#     / (markers_GM_ie_cnt + markers_GM_oe_cnt)

# df = pd.DataFrame(
#     [
#         [0, GB_ie_x_GB_oe, GB_ie_x_GM_ie, GB_ie_x_GM_oe], 
#         [GB_ie_x_GB_oe, 0, GB_oe_x_GM_ie, GB_oe_x_GM_oe], 
#         [GB_ie_x_GM_ie, GB_oe_x_GM_ie, 0, GM_ie_x_GM_oe], 
#         [GB_ie_x_GM_oe, GB_oe_x_GM_oe, GM_ie_x_GM_oe, 0],
#     ]
# )

# df.columns = ['GB_ie', 'GB_oe', 'GM_ie', 'GM_oe']
# df.index = pd.Index(['GB_ie', 'GB_oe', 'GM_ie', 'GM_oe'])

df = pd.DataFrame(
    [

        [GB_ie_x_GM_ie, GB_ie_x_GM_oe], 
        [GB_oe_x_GM_ie, GB_oe_x_GM_oe],
    ]
)

df.columns = ['GM_ie', 'GM_oe']
df.index = pd.Index(['GB_ie', 'GB_oe'])

print(df)

#绘制热度图：
tick_ = np.arange(-20, 20, 5).astype(float)
dict_ = {
    'orientation': 'vertical', 
    "label": "count", 
    "drawedges": True, 
    "ticklocation": "right", 
    "extend": "min", 
    "filled": True, 
    "alpha": 0.8, 
    "cmap": "cmap", 
    "ticks": tick_, 
    "spaci,linewidths=0.5ng": 'proportional'}
#绘制添加数值和线条的热度图：
cmap = sns.heatmap(df, linewidths=0.8)

plt.show()
