### This is the main script for spatial transcriptome analysis based on scanpy ###
### One can modify parameters such as file pathes in config.py ###

from collections import defaultdict

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
# import seaborn as sns

# import SpatialDE

from pathlib import Path
from config import Configs
from harmony_merge import harmony_merge
from read_BMK import read_BMK
from spatial_merge import spatial_anndata_merge
# from STEEL_downstream import steel_result_applying
# from STEEL_preprocessing import steel_preprocessing


# sc.logging.print_versions()
sc.set_figure_params(facecolor='#DDDDDD')
sc.set_figure_params(facecolor='white')
plt.rcParams['axes.facecolor'] = 'black'
plt.rcParams['axes.facecolor'] = 'white'
# sc.set_figure_params(facecolor='#FFFFFF')
plt.rcParams["figure.figsize"] = (8, 8)

# single-gene-heatmap-alpha: dot_alpha=0.7, bg_alpha=0.7
# total-gene-heatmap-alpha: dot_alpha=1, bg_alpha=0.5


# generate AnnData object from h5ad file or 10X files
sample = sc.read_h5ad(Path(Configs.h5ad_path)/'GMD26_L7_mf_clustered_merged.h5ad')
sample_id = list(sample.uns["spatial"].keys())[0]

pzh_path = Path('/Users/hl/Documents/Bioinformatics/Data/BMK_S1000/gymnosperms_ST/Cycas_panzhihuaensis/s1')
sample = read_BMK(
    report_path=Configs.report_path/'Ginkgo_biloba'/'GBB15', 
    level=7, 
    subdata_suffix='heAuto', 
    subdata_path=pzh_path/'subdata', 
    library_id='', 
    load_images=True
    )
sample_id = list(sample.uns["spatial"].keys())[0]


# read and merge multiple subdatas
target_roi = [1, 2]
adata_list = [
    read_BMK(
    report_path=Path(Configs.report_path)/'Gnetum_montanum'/'1st_stage_GMB3', 
    level=7, 
    subdata_suffix='heAuto', 
    subdata_path=Path(Configs.report_path)\
        /'Gnetum_montanum'/'1st_stage_GMB3'/'filtered'/f'roi_S{i}'/'subdata', 
    library_id='GMB3_L7', 
    load_images=True
    ) for i in target_roi
]
sample = spatial_anndata_merge(adata_list)
sample_id = list(sample.uns["spatial"].keys())[0]

# write h5ad file
sample.write_h5ad(Path(Configs.h5ad_path)/'PZH_L7_clustered.h5ad')

sc.pp.calculate_qc_metrics(sample, percent_top=None, log1p=False, inplace=True)

plt.rcParams["figure.figsize"] = (8, 8)
sc.pl.spatial(sample,
              img_key="hires",
              color=["total_counts", "n_genes_by_counts"],
              crop_coord=(0, 1000, 0, 1000),
              title=[
                  f'{sample_id}_total_counts',
                  f'{sample_id}_n_genes_by_counts'],
              bw=True,
              alpha_img=0.5)

# fig, axs = plt.subplots(1, 2, figsize=(8, 4))
# sns.distplot(sample.obs["total_counts"], kde=False, bins=40, ax=axs[0])
# sns.distplot(sample.obs["n_genes_by_counts"], kde=False, bins=60, ax=axs[1])
pd.array().sort_values()
# filter the data (not necessary)
sc.pp.filter_cells(sample, min_genes=None, max_genes=None)
sc.pp.filter_genes(sample, min_cells=None)

# Normolization
sc.pp.normalize_total(sample, target_sum=1e4)
sc.pp.log1p(sample)
sc.pp.highly_variable_genes(sample, flavor='seurat', n_top_genes=3000)
sc.pp.regress_out(sample, "total_counts")
sc.pp.scale(sample, max_value=10)

target_genes = [
    "Pt1G26130", 
    "Pt3G38480", 
    "PtQG23900", 
    "Pt8G26690", 
    "Pt3G38740", 
    "Pt1G26200", 
    "Pt7G35330", 
    "Pt6G46100", 
    "Pt9G41520", 
    "PtJG51330", 
    "Pt1G31580", 
]
sample.var['highly_variable'] = sample.var['gene_ids'].apply(lambda x: True if x in target_genes else False)

########## PCA + leiden part ##########
# Run PCA.
sc.pp.pca(sample)
sc.pl.pca_variance_ratio(sample, log=True, n_pcs=50)
sc.pp.neighbors(sample, n_neighbors=15, n_pcs=20)
# sc.tl.umap(sample, n_components=40)
sc.tl.leiden(sample, key_added="clusters", resolution=0.6)
print(len(sample.obs['clusters'].cat.categories))

# plt.rcParams["figure.figsize"] = (4, 4)
# sc.pl.umap(sample, color=["total_counts", "n_genes_by_counts", "clusters"], wspace=0.4)

plt.rcParams["figure.figsize"] = (8, 8)
sc.pl.spatial(sample, img_key="hires", color=["clusters", None], 
              title=[f'{sample_id}_clustered', 'HE'], alpha_img=0.5, bw=True)
sc.pl.spatial(sample, img_key="hires", color="clusters", groups="10", alpha_img=0.8)

fig, axs = plt.subplots(2, 3, figsize=(24, 16))
sc.pl.spatial(
    sample, img_key="hires", color="clusters", crop_coord=(0, 1000, 0, 1000), 
    alpha_img=0.8, bw=True, ax=axs[0, 0], show=False)
for i in sample.obs['clusters'].cat.categories:
    sc.pl.spatial(
        sample, img_key="hires", color="clusters", groups=i, 
        crop_coord=(0, 1000, 0, 1000), alpha_img=0.8, bw=True, 
        ax=axs[(int(i) + 1) // 3, (int(i) + 1) % 3], show=False)
plt.show()
plt.close()


sc.pl.spatial(sample, img_key="hires", color="clusters", 
              groups=["8", "9", "11", "12"], crop_coord=(0, 1000, 0, 1000), alpha_img=0.5)

comparison_table = {
    '0': '0', 
    '1': '2', 
    '2': '0', 
    '3': '1', 
    '4': '1', 
    '5': '0', 
}

sample.obs['merged_clusters'] = sample.obs['clusters'].apply(lambda x: comparison_table[x])

plt.rcParams["figure.figsize"] = (8, 8)
sc.pl.spatial(sample, img_key="hires", color=["merged_clusters", None], 
              title=f'{sample_id}_clustered_merged', alpha_img=0.8)

sc.tl.dendrogram(sample, groupby='clusters')
sc.tl.rank_genes_groups(sample, groupby="clusters", method="wilcoxon")
sc.pl.rank_genes_groups_heatmap(sample, n_genes=10, groupby="clusters")

genes = pd.DataFrame(sample.uns['rank_genes_groups']['names'])
z_scores = pd.DataFrame(sample.uns['rank_genes_groups']['scores'])
pvals_adj = pd.DataFrame(sample.uns['rank_genes_groups']['pvals_adj'])
filtered_genes = genes.where(z_scores > 8).dropna(how='all')
filtered_genes_melted = list(set(filtered_genes.melt().dropna()['value']))
print(f'marker counts: {len(filtered_genes_melted)}')
target_genes = filtered_genes_melted
sample.var['highly_variable'] = sample.var['gene_ids'].apply(lambda x: True if x in target_genes else False)


sample.obs['clusters'].to_csv(Configs.output_path/'GBE40_annotation_reclustered.csv')
filtered_genes.to_csv(Configs.output_path/'GME37_final_markers.csv')
filtered_genes_melted = pd.array(list(set(filtered_genes.melt().dropna()['value'])))

plt.rcParams["figure.figsize"] = (8, 8)
#for cluster in range(len(sample.obs['clusters'].cat.categories)):
for cluster in range(len(sample.obs['clusters'].cat.categories)):
    print(f'cluster{cluster}')
    sc.pl.spatial(sample, img_key="hires", 
                  color=sample.uns['rank_genes_groups']['names'][:10][str(cluster)], 
                  alpha_img=0.8, ncols=4, bw=True)
    # sc.pl.spatial(sample, img_key="hires", color=filtered_genes[:6][str(cluster)], 
    #           alpha_img=0.8, ncols=3)
    # sc.pl.spatial(sample, img_key="hires", color=top_20[10:][str(cluster)], 
    #         crop_coord=[0, 1000, 0, 1000], alpha_img=0.8, ncols=4)

sc.pl.spatial(sample, img_key="hires", color=["clusters", "CR2"])

palette = list(sample.uns['clusters_colors'])
cluster_count = len(sample.obs['clusters'].cat.categories)
for cluster in range(cluster_count):
    print(f'cluster{cluster}')
    tmp_pal = ['#000000'] * cluster_count
    tmp_pal[cluster] = palette[cluster]
    sc.pl.spatial(sample, img_key="hires", color="clusters", palette=tmp_pal, 
              alpha_img=0.1, ncols=4)
sample.uns['clusters_colors'] = palette


# write h5ad file
sample.write_h5ad(Path(Configs.h5ad_path)/'YSC28_L7_s3_clustered.h5ad')
########## PCA + leiden part ##########


########## STEEL part ##########
# If necessary, generate 10X standard files for STEEL
# adata_to_10X(sample, save_path=Configs.steel_path + f'{sample.uns["id"]}/')
steel_preprocessing(
    input_path=Configs.original_file_path + \
        f'{sample.uns["id"][:-3]}/{sample.uns["id"][-2:]}_heAuto/',
    #input_path=Configs.steel_path + f'{sample.uns["id"]}/', 
    output_path=Configs.steel_path + f'{sample.uns["id"]}/', 
    delete=False
    )

# apply steel clustering result to adata
steel_result_applying(
    sample, 
    input_path=Configs.steel_path + 'GME37_L7/pca=30_gini=0.5/', 
    cluster_cnt=20
    )

sc.pl.spatial(sample, img_key="hires", color=["steel"])
#plot(sample, fig_size=(7.5, 7), clustering_method='steel', type='single_cluster', cluster=6)

# Note that one should normalize the data (preprocessing()) before generate marker gene list



# abstract some certain cluster(s) from steel result
index = sample[
    (sample.obs.steel == '0') | (sample.obs.steel == '10')
    ].obs.index
########## STEEL part ##########


# generate adata list
sample_list = generate_adata_list(
    adata_name_list=['GMB3', 'GMD26', 'GME37'], level=7, source='h5ad')

# get specific gene list from certain directory
gene_list = pd.read_csv(
    Configs.output_path/'clustered/GME37_L7/GME37_L7_leiden_marker_genes.csv', 
    header=0
    )



########## Marker gene visualization ##########
adata_names = [
    'GBB15', 
    'GBE40', 
    'GBG6', 
    'GMB3', 
    'GMD26', 
    'GME37', 
    'YSC2', 
    'YSC28', 
    'YSG26',
    'YSH4',
    'PZH'
]
for adata_name in adata_names:
    exec(f'{adata_name} = sc.read_h5ad(Configs.h5ad_path/"plotting/{adata_name}.h5ad")')
    #exec(f'sc.pp.calculate_qc_metrics({adata_name}, percent_top=None, log1p=False, inplace=True)')


genes = list(pd.read_csv(Configs.work_path/'plotting/gene id.txt', header=None)[0])
genes = pd.read_csv(Configs.work_path/'R_output/markers/GBG6_markers_raw.csv', header=0, index_col=0)

GB_adatas = [GBB15, GBE40, GBG6]
GM_adatas = [GMB3, GMD26, GME37]
PT_adatas = [YSC2, YSC28, YSG26]
species = ''
for gene in genes:
    if gene.startswith('Gb'):
        adatas = GB_adatas
        species = 'GB'
    elif gene.startswith('TnS'):
        adatas = GM_adatas
        species = 'GM'
    elif gene.startswith('Pt'):
        adatas = PT_adatas
        species = 'PT'
    else:
        print(f'Gene id: {gene} is illegal.')
        continue
    if gene not in adatas[0].var.index:
        continue
    for i, adata in enumerate(adatas):
        vmax = np.sort(adata[:,gene].X.T.toarray())[0][-5]
        fig, ax = plt.subplots(figsize=(8, 8))
        if vmax == 0:
            vmax = 1
        sc.pl.spatial(adata, color=gene, bw=True, alpha_img=0.5, vmax=vmax, ax=ax, show=False)
        plt.show()
        #plt.savefig(Configs.output_path/f'markers/20240828/{species}_s{i + 1}_high_res_{gene}')
        plt.clf()
        plt.close(fig)

adata_list = [YSC2, YSC28, YSH4, YSC2_log1p, YSC28_log1p, YSH4_log1p]
for x, gene in enumerate(list(markers)[830:]):
    fig, axs = plt.subplots(2, 3, figsize=(24, 16))
    for i, adata in enumerate(adata_list[:3]):
        try:
            vmax = np.sort(adata[:,gene].X.T.toarray())[0][-5]
            if vmax == 0:
                vmax = 1
            sc.pl.spatial(adata, color=gene, bw=True, alpha_img=0.5, vmax=vmax, ax=axs[0][i], show=False, title=f's{i + 1}_{gene}_orig_expression')
        except:
            print(f'gene{gene} not found.')
    for i, adata in enumerate(adata_list[3:]):
        try:
            sc.pl.spatial(adata, color=gene, bw=True, alpha_img=0.5, ax=axs[1][i], show=False, title=f's{i + 1}_{gene}_log1p_expression')
        except:
            print(f'gene{gene} not found.')
    plt.tight_layout()
    plt.savefig(Configs.output_path/f'markers/20241017/{gene}')
    plt.clf()
    plt.close(fig)
    print(f"\rOutputing... {x + 1}/{len(list(markers)[:500])}", end='', flush=True)


df = pd.read_excel(Path(Configs.work_path)/'Files'/'GM_hormone_list.xlsx')
gf_list = {}
for gf in df.columns:
    gf_list[gf] = df[df[gf].notna()][gf].apply(lambda x: x[:12] + 'g' + x[13:]).to_list()

# read multiple subdatas
target_samples = ['Gnetum_montanum', 'Gnetum_montanum', 'Gnetum_montanum']
target_sample_ids = ["GMB3", "GMD26", "GME37"]
target_levels = [7, 7, 4]
target_sample_suffix = ['mf', 'mf', 's11']
adata_list = {}

target_samples = ['Ginkgo_biloba', 'Ginkgo_biloba', 'Ginkgo_biloba']
target_sample_ids = ["GBB15", "GBE40", "GBG6"]
target_levels = [7, 7, 7]
target_sample_suffix = ['mf', 'mf', 'mf']
adata_list = {}


for sample, id, level, suffix in zip(target_samples, target_sample_ids, target_levels, target_sample_suffix):
    adata = read_BMK(
        report_path=Path(Configs.report_path)/sample/id, 
        level=level, 
        subdata_suffix=suffix, 
        subdata_path=Path(Configs.report_path)\
            /sample/id/'manually_filtered'/'subdata', 
        library_id=f'{id}_L{level}', 
        load_images=True
        )
    #sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
    #sc.pp.normalize_total(adata, target_sum=1e4)
    #sc.pp.log1p(adata)
    adata_id = list(adata.uns["spatial"].keys())[0]
    adata_list[adata_id] = adata

colors = sc.pl.palettes.vega_20
adata_list['GMB3_L7'].uns['merged_clusters_colors'] = np.array(
    [colors[3], colors[0], colors[2]], dtype=object)
adata_list['GMD26_L7'].uns['merged_clusters_colors'] = np.array(
    [colors[0], colors[6], colors[5], colors[2], colors[4], colors[9], colors[10], colors[3]], dtype=object)
adata_list['GME37_L7'].uns['merged_clusters_colors'] = np.array(
    [colors[1], colors[7], colors[6], colors[5], colors[3], colors[11], colors[2], colors[0], colors[8]], dtype=object)

for id, suffix in zip(target_sample_ids, target_sample_suffix):
    adata = sc.read_h5ad(Path(Configs.h5ad_path)/f'{id}_L7_{suffix}_clustered.h5ad')
    adata_id = list(adata.uns["spatial"].keys())[0]
    adata_list[adata_id] = adata

from matplotlib.backends.backend_pdf import PdfPages
pdf_object = PdfPages(Path(Configs.output_path)/"GB"/'batched_GB_he_20240111.pdf')

for i, gf in enumerate(list(gf_list.keys())):
    for j, gene in enumerate(gf_list[gf]):
        print(f'Outputing figures...(gene {gf}_{gene})')
        if gene in adata_list[list(adata_list.keys())[0]].var_names:
            fig, axes = plt.subplots(1, 3, figsize=(8 * 3, 8))
            for k, id in enumerate(adata_list.keys()):
                sc.pl.spatial(adata_list[id], img_key='hires', show=False, 
                              title=f'{gf}_{gene}_{id}_{adata_list[id].var.total_counts[gene]}', 
                              color=gene, alpha_img=0.8, ax=axes[k])
            plt.tight_layout()
            # pdf_object.savefig()
            plt.savefig(Path(Configs.output_path)/"GM"/"240131"/f'{gf}_{gene}.png')
            plt.close()
        else:
            print(f'Gene {gf}_{gene} not found.')

pdf_object.close()

rank_genes_groups = pd.DataFrame(sample.uns['rank_genes_groups']['names'])

pdf_object = PdfPages(Path(Configs.output_path)/"GB"/'GB_markers_with_HE_20240411.pdf')

tmp = list(pd.read_csv(Configs.output_path/'GM_total_markers.csv', index_col=0).iloc[:,0])
for i, gene in enumerate(tmp):
    print(f'\rOutputing figures...(gene {gene})({i + 1}/{len(tmp)})', end='', flush=True)
    if gene in adata_list[list(adata_list.keys())[0]].var_names:
        plt.rcParams['axes.facecolor'] = 'white'
        fig, axes = plt.subplots(1, 3, figsize=(8 * 3, 8))
        for k, id in enumerate(adata_list.keys()):
            sc.pl.spatial(adata_list[id], img_key='lowres', show=False, 
                            title=f'{gene}_{id}_with_HE', bw=True, 
                            color=gene, alpha_img=0.5, ax=axes[k])
        plt.tight_layout()
        #pdf_object.savefig()
        plt.savefig(Configs.output_path/f'GM/L4_with_HE/{gene}.png')
        plt.clf()
        plt.close(fig)
    else:
        print(f'Gene {gene} not found.')

pdf_object.close()

pdf_object = PdfPages(Path(Configs.output_path)/"GB"/'GB_markers_without_HE_20240411.pdf')

tmp = list(pd.read_csv(Configs.output_path/'GM_total_markers.csv', index_col=0).iloc[:,0])
spot_sizes = [8, 8, 5]
for i, gene in enumerate(tmp[920:]):
    print(f'\rOutputing figures...(gene {gene})({i + 1}/{len(tmp)})', end='', flush=True)
    if gene in adata_list[list(adata_list.keys())[0]].var_names:
        plt.rcParams['axes.facecolor'] = 'black'
        fig, axes = plt.subplots(1, 3, figsize=(8 * 3, 8))
        for k, id in enumerate(adata_list.keys()):
            sc.pl.spatial(adata_list[id], show=False, 
                            title=f'{gene}_{id}_without_HE' , spot_size=spot_sizes[k], 
                            color=gene, alpha_img=0, ax=axes[k])
        plt.tight_layout()
        #pdf_object.savefig()
        plt.savefig(Configs.output_path/f'GM/without_HE/{gene}.png')
        plt.clf()
        plt.close(fig)
    else:
        print(f'Gene {gene} not found.')

pdf_object.close()


from matplotlib.backends.backend_pdf import PdfPages
pdf_object = PdfPages(Path(Configs.output_path)/"GM"/'batched_GME37_cluster_4_markers.pdf')

for j, gene in enumerate(rank_genes_groups['4'][:100]):
    print(f'Outputing figures...(gene {gene})')
    if gene in adata_list[list(adata_list.keys())[0]].var_names:
        fig, axes = plt.subplots(1, 3, figsize=(8 * 3, 8))
        for k, id in enumerate(adata_list.keys()):
            sc.pl.spatial(adata_list[id], img_key='hires', show=False, title=f'{gene}_{id}', 
                        color=gene, alpha_img=0.8, crop_coord=(0, 1000, 0, 1000), ax=axes[k])
        plt.tight_layout()
        pdf_object.savefig()
        # plt.savefig(Path(Configs.output_path)/"GM"/f'{gf}_{gene}_{id}.png')
        plt.close()
    else:
        print(f'Gene {gene} not found.')

pdf_object.close()
########## Marker gene visualization ##########




########## harmony part ##########
# read multiple subdatas
target_sample_ids = ["YSC2", "YSC2", "YSC2", "YSC2", "YSC2", "YSC2"]
target_sample_suffix = ['s1', 's2', 's3', 's4', 's5', 's6']
adata_list = []
for id, suffix in zip(target_sample_ids, target_sample_suffix):
    adata = read_BMK(
        report_path=Path(Configs.report_path)/'Pinus_tabuliformis'/f'{id}', 
        level=7, 
        subdata_suffix=f'{suffix}', 
        subdata_path=Path(Configs.report_path)\
            /'Pinus_tabuliformis'/f'{id}'/'manually_filtered'/'subdata', 
        library_id=f'{id}_{suffix}_L7', 
        load_images=True
        )
    
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    # sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=2000)
    sc.pp.pca(adata)

    # cell_clusters = pd.read_csv(Path(Configs.output_path)/f'{id}_annotation.csv', index_col=0)
    # adata.obs['merged_clusters'] = cell_clusters.astype(int).astype(str).astype('category')
    adata_list.append(adata)

# colors = sc.pl.palettes.vega_20
# adata_list[0].uns['merged_clusters_colors'] = np.array(
#     [colors[3], colors[0], colors[2]], dtype=object)
# adata_list[1].uns['merged_clusters_colors'] = np.array(
#     [colors[0], colors[6], colors[5], colors[2], colors[4], colors[9], colors[10], colors[3]], dtype=object)
# adata_list[2].uns['merged_clusters_colors'] = np.array(
#     [colors[1], colors[7], colors[6], colors[5], colors[3], colors[11], colors[2], colors[0], colors[8]], dtype=object)

# comparison_table = [
#     {'1': 'unknown', 
#      '2': 'nucellus_apex', 
#      '0': 'middle-envelop'}, 
#     {'0': 'unknown', 
#      '3': 'nucellus_apex', 
#      '4': 'inner_envelop', 
#      '7': 'middle_envelop', 
#      '2': 'outer_dermal_layer', 
#      '1': 'inner_dermal_layer', 
#      '5': 'bract', 
#      '6': 'other'}, 
#     {'7': 'unknown', 
#      '0': 'female_gametophyte', 
#      '6': 'nucellus_apex', 
#      '4': 'mid-integument', 
#      '3': 'outer_dermal_layer', 
#      '2': 'inner_dermal_layer', 
#      '1': 'subdermal_layer', 
#      '8': 'provascular_strands', 
#      '5': 'chalazal_region'}
# ]
# for i in range(3):
#     adata_list[i].obs['annotation'] = adata_list[i].obs['merged_clusters'].apply(lambda x: comparison_table[i][x])

sample = harmony_merge(adata_list)
sc.external.pp.harmony_integrate(sample, key='orig_ident')
#sample.write_h5ad(Path(Configs.h5ad_path)/'YSC2_harmonied.h5ad')
sc.pp.neighbors(sample, use_rep='X_pca_harmony')
sc.tl.umap(sample)
sc.pl.umap(sample, color='orig_ident')
sc.tl.leiden(sample, key_added="clusters", resolution=0.3)
sc.pl.spatial(sample, color='clusters', library_id='YSC2_s1_L7')
# sc.pl.umap(sample, color=['orig_ident', 'clusters'])
# sc.pl.umap(sample, color='orig_ident', groups='GMB3_L7')
# sc.pl.umap(sample, color='annotation')
for i, id in enumerate(sample.uns['spatial'].keys()):
    sc.pl.spatial(sample[sample.obs['orig_ident'] == id], 
        color='clusters', library_id=id)

########## harmony part ##########




########## scanorama part ##########
# read multiple subdatas
target_sample_ids = ["GMB3", "GMD26", "GME37"]
target_sample_suffix = ['mf', 'mf', 's1']
adata_list = []

for id, suffix in zip(target_sample_ids, target_sample_suffix):
    adata = sc.read_h5ad(Path(Configs.h5ad_path)/f'{id}_L7_{suffix}_clustered.h5ad')
    adata_list.append(adata)

adatas_cor = scanorama.correct_scanpy(adata_list, return_dimred=True)
adata_spatial = sc.concat(
    adatas_cor,
    label="library_id",
    uns_merge="unique",
    keys=[k for d in [
            adatas_cor[0].uns["spatial"], 
            adatas_cor[1].uns["spatial"],] 
        for k, v in d.items()],
    index_unique="-",
)
########## scanorama part ##########


########## Trajectory & pseudotime analysis ##########
plt.rcParams["figure.figsize"] = (8, 8)

cell_clusters = pd.read_csv(Path(Configs.output_path)/'GMD26_annotation.csv', index_col=0)
orig_sample = read_BMK(
    report_path=Path(Configs.report_path)/'Gnetum_montanum'/'GMD26', 
    level=7, 
    subdata_suffix='mf', 
    subdata_path=Path(Configs.report_path)\
        /'Gnetum_montanum'/'GMD26'/'manually_filtered'/'subdata', 
    library_id='GMD26_L7', 
    load_images=True
    )
sample_id = list(orig_sample.uns["spatial"].keys())[0]
orig_sample.obs['merged_clusters'] = cell_clusters.astype(int).astype(str).astype('category')

sample = orig_sample.copy()
sample = orig_sample[orig_sample.obs['merged_clusters'].isin(['0', '1', '2', '3', '4', '7'])]

sc.pp.calculate_qc_metrics(sample, percent_top=None, log1p=False, inplace=True)
sc.pp.normalize_total(sample, target_sum=1e4)
sc.pp.log1p(sample)
sc.pp.highly_variable_genes(sample, flavor='seurat', n_top_genes=2000)
sc.pp.pca(sample)
sc.pl.pca_variance_ratio(sample, log=True, n_pcs=50)
sc.pp.neighbors(sample, n_neighbors=20, n_pcs=33)

sc.tl.umap(sample, min_dist=0.1)
sc.pl.umap(sample, color='merged_clusters', legend_loc='on data')

sc.tl.paga(sample, groups='merged_clusters')
sc.pl.paga(sample, threshold=0.1, node_size_scale=3, edge_width_scale=0.5, frameon=True)
sc.pl.paga_compare(sample, threshold=0.1, node_size_scale=3, edge_width_scale=0.5, frameon=True)

# sc.tl.draw_graph(sample, init_pos='paga', layout='fr')
# sc.pl.draw_graph(sample, color='merged_clusters', legend_loc='on data')
# sc.pl.paga_compare(sample, threshold=0.1, node_size_scale=3, basis='X_draw_graph_fr', 
#                    edge_width_scale=0.5, layout='fr', frameon=True)

sample.uns['iroot'] = np.flatnonzero(sample.obs['merged_clusters']  == '0')[0]
sc.tl.dpt(sample)

pos = sample.uns['paga']['pos']

fig = plt.figure(figsize=(8 * 2, 8))
ax1 = fig.add_subplot(1, 2, 1)
sc.pl.umap(sample, color='merged_clusters', legend_loc='on data', ax=ax1, show=False)
# sc.pl.paga(sample, pos=pos, threshold=0.1, 
#            node_size_scale=3, edge_width_scale=0.5, frameon=True, ax=ax1, show=False)
ax2 = fig.add_subplot(1, 2, 2)
sc.pl.umap(sample, color='dpt_pseudotime', ax=ax2, show=False)
# sc.pl.paga(sample, pos=pos, threshold=0.1, 
#            node_size_scale=3, edge_width_scale=0.5, frameon=True, ax=ax2, show=False)
fig.tight_layout()
fig.show()
########## Trajectory & pseudotime analysis ##########




########## GO analysis ##########
import gseapy as gp
from gseapy.plot import barplot, dotplot


whole_gene_sets = pd.read_csv(Path(Configs.work_path)/'go_files'/'mapman'/'gmo3.6_mercator.results.txt', header=0, sep='\t')
whole_gene_sets = whole_gene_sets[whole_gene_sets['IDENTIFIER'] != "''"].reset_index()

gene_sets = pd.DataFrame(index=whole_gene_sets.index)
#gene_sets['id'] = whole_gene_sets['IDENTIFIER'].apply(lambda x: 'TnS' + x[4:13] + 'g' + x[14:-1])
gene_sets['id'] = whole_gene_sets['IDENTIFIER'].apply(lambda x: 'TnS' + x[4:-4] + 'g' + x[-3:-1])
# gene_sets['id'] = whole_gene_sets['IDENTIFIER'].apply(lambda x: 'Pt' + x[3] + 'G' + x[5:-3])
gene_sets['name'] = whole_gene_sets['NAME'].apply(lambda x: x[1:-1])
# gene_sets['mercator4v5.0'] = whole_gene_sets['DESCRIPTION'].apply(lambda x: x[1:-1].split('&')[0][15:-1])
# gene_sets['prot-scriber'] = whole_gene_sets['DESCRIPTION'].apply(lambda x: x[1:-1].split('&')[1][15:-1])
# gene_sets['swiss-prot'] = whole_gene_sets['DESCRIPTION'].apply(lambda x: x[1:-1].split('&')[2][12:-1])
# gene_sets['original_description'] = whole_gene_sets['DESCRIPTION'].apply(lambda x: x[1:-1].split('&')[3][23:])

gene_sets.index = gene_sets['id'].to_xarray()

gene_sets.to_csv(Path(Configs.output_path)/'GM_mapman.tsv', index=None, sep='\t')

mercator_library = defaultdict(list)
prot_scriber_library = defaultdict(list)
swiss_prot_library = defaultdict(list)

for idx, row in gene_sets.iterrows():
    mercator_library[row['mercator4v5.0']].append(row['id'])
    prot_scriber_library[row['prot-scriber']].append(row['id'])
    swiss_prot_library[row['swiss-prot']].append(row['id'])


whole_marker_list = pd.read_csv(Path(Configs.output_path)/'GME37_markers.csv', index_col=0, sep='\t')
marker_list = whole_marker_list[:500].melt(var_name='cluster', value_name='id')[['id', 'cluster']]

# 富集
enr = gp.enrichr(gene_list=marker_list[['id', 'cluster']],#所需查询gene_list，可以是一个列表，也可为文件（一列，每行一个基因）
                 gene_sets=mercator_library,#gene set library，多个相关的gene set 。如所有GO term组成一个gene set library.
                 top_term=20,
                 cutoff=0.5#pvalue阈值
                 )

#dot
# to save your figure, make sure that ``ofname`` is not None
dotplot(enr.results, title='KEGG Top20 Pathway', cmap='viridis_r',
        top_term=20, legend='r',
        )

#bar
barplot(enr.res2d, title='KEGG_2013',top_term=20,ofname=base_path+bar_png,)
gp.enrichr()
gp.enrich()
########## GO analysis ##########

### cluster visulization
sample = sc.read_h5ad(Path(Configs.h5ad_path)/'GBB15_L7_mf_clustered.h5ad')
sample_id = list(sample.uns["spatial"].keys())[0]

sample = read_BMK(
    report_path=Path(Configs.report_path)/'Gnetum_montanum'/'GME37', 
    level=7, 
    subdata_suffix='s11', 
    subdata_path=Path(Configs.report_path)\
        /'Gnetum_montanum'/'GME37'/'manually_filtered'/'subdata', 
    library_id='GME37_L7', 
    load_images=True
    )
sample_id = list(sample.uns["spatial"].keys())[0]

sample = sample[sample.obs['clusters'] == '2']

labels = pd.read_csv(
    Configs.work_path/'R_output/GME37_annotation_L7_from_L4.csv',
    index_col=0,
    header=0,
    )
labels['clusters'] = pd.array(labels['clusters'], dtype='category')
labels = labels[labels['orig.sample'] == 'GBB15']['State']
labels.index = sample.obs.index
sample.obs['monocle_state'] = labels
sc.pl.spatial(sample, color='monocle_state')

### dotplot part ###
sc.pl.dotplot(
    GBG6[GBG6.obs['clusters'].isin((0, 3))], 
    [
        'Gb_28012', 
        'Gb_28009', 
        'Gb_07474', 
        'Gb_10186', 
        'Gb_22686', 
        'Gb_13295', 
        'Gb_10866', 
        'Gb_18245', 
        'Gb_30265', 
        'Gb_27198', 
        'Gb_18813', 
        'Gb_37689', 
    ], 
    groupby='clusters', 
    figsize=(3, 5), 
    vmax=2.0, 
    swap_axes=True)

sc.pl.dotplot(
    GBG6[GBG6.obs['clusters'].isin((0, 3))], 
    [
        'Gb_03898', 
        'Gb_10015', 
        'Gb_35060', 
        'Gb_04318', 
        'Gb_34837', 
        'Gb_24639', 
        'Gb_30650', 
        'Gb_18245', 
        'Gb_22513', 
        'Gb_40268', 
        'Gb_30123', 
        'Gb_23724', 
    ], 
    groupby='clusters', 
    figsize=(3, 5), 
    vmax=2.0, 
    swap_axes=True)

sc.pl.dotplot(
    GBG6[GBG6.obs['clusters'].isin((0, 3))], 
    [
        'Gb_28009', 
        'Gb_07474', 
        'Gb_10186', 
        'Gb_22686', 
        'Gb_03898', 
        'Gb_10015', 
        'Gb_10866', 
        'Gb_30265', 
        'Gb_18245', 
        'Gb_27198', 
        'Gb_04318', 
        'Gb_30650', 
    ], 
    groupby='clusters', 
    figsize=(3, 5), 
    vmax=2.0, 
    swap_axes=True)


# heatmap
sc.pl.heatmap(GBB15, var_names=['Gb_25968'], groupby='clusters', swap_axes=True, standard_scale='var')

# violin_plot
sc.pl.violin(GBG6, keys=['Gb_25968'], groupby='clusters')

# calculate gene expression, grouped by clusters
GBB15_cluster_merged_normalized = pd.DataFrame(
    {
        'GBB15_c0': np.sum(GBB15.X[GBB15.obs['clusters'] == 0].toarray(), axis=0) / sum(GBB15.obs['clusters'] == 0), 
        'GBB15_c1': np.sum(GBB15.X[GBB15.obs['clusters'] == 1].toarray(), axis=0) / sum(GBB15.obs['clusters'] == 1), 
        'GBB15_c2': np.sum(GBB15.X[GBB15.obs['clusters'] == 2].toarray(), axis=0) / sum(GBB15.obs['clusters'] == 2), 
    }, 
    index=GBB15.var_names)

GBE40_cluster_merged_normalized = pd.DataFrame(
    {
        'GBE40_c0': np.sum(GBE40.X[GBE40.obs['clusters'] == 0].toarray(), axis=0) / sum(GBE40.obs['clusters'] == 0), 
        'GBE40_c1': np.sum(GBE40.X[GBE40.obs['clusters'] == 1].toarray(), axis=0) / sum(GBE40.obs['clusters'] == 1), 
        'GBE40_c2': np.sum(GBE40.X[GBE40.obs['clusters'] == 2].toarray(), axis=0) / sum(GBE40.obs['clusters'] == 2), 
        'GBE40_c3': np.sum(GBE40.X[GBE40.obs['clusters'] == 3].toarray(), axis=0) / sum(GBE40.obs['clusters'] == 3), 
        'GBE40_c4': np.sum(GBE40.X[GBE40.obs['clusters'] == 4].toarray(), axis=0) / sum(GBE40.obs['clusters'] == 4), 
    }, 
    index=GBE40.var_names)

GBG6_cluster_merged_normalized = pd.DataFrame(
    {
        'GBG6_c0': np.sum(GBG6.X[GBG6.obs['clusters'] == 0].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 0), 
        'GBG6_c1': np.sum(GBG6.X[GBG6.obs['clusters'] == 1].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 1), 
        'GBG6_c2': np.sum(GBG6.X[GBG6.obs['clusters'] == 2].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 2), 
        'GBG6_c3': np.sum(GBG6.X[GBG6.obs['clusters'] == 3].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 3), 
        'GBG6_c4': np.sum(GBG6.X[GBG6.obs['clusters'] == 4].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 4), 
        'GBG6_c5': np.sum(GBG6.X[GBG6.obs['clusters'] == 5].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 5), 
        'GBG6_c6': np.sum(GBG6.X[GBG6.obs['clusters'] == 6].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 6), 
        'GBG6_c7': np.sum(GBG6.X[GBG6.obs['clusters'] == 7].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 7), 
        'GBG6_c8': np.sum(GBG6.X[GBG6.obs['clusters'] == 8].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 8), 
        'GBG6_c9': np.sum(GBG6.X[GBG6.obs['clusters'] == 9].toarray(), axis=0) / sum(GBG6.obs['clusters'] == 9), 
    }, 
    index=GBG6.var_names)

GB_cluster_merged_normalized = pd.concat(
    [
        GBB15_cluster_merged_normalized, 
        GBE40_cluster_merged_normalized, 
        GBG6_cluster_merged_normalized, 
    ], axis=1)


GMB3_cluster_merged_normalized = pd.DataFrame(
    {
        'GMB3_c0': np.sum(GMB3.X[GMB3.obs['clusters'] == '0'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '0'), 
        'GMB3_c1': np.sum(GMB3.X[GMB3.obs['clusters'] == '1'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '1'), 
        'GMB3_c2': np.sum(GMB3.X[GMB3.obs['clusters'] == '2'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '2'), 
        'GMB3_c3': np.sum(GMB3.X[GMB3.obs['clusters'] == '3'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '3'), 
        'GMB3_c4': np.sum(GMB3.X[GMB3.obs['clusters'] == '4'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '4'), 
        'GMB3_c5': np.sum(GMB3.X[GMB3.obs['clusters'] == '5'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '5'), 
        'GMB3_c6': np.sum(GMB3.X[GMB3.obs['clusters'] == '6'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '6'), 
        'GMB3_c7': np.sum(GMB3.X[GMB3.obs['clusters'] == '7'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '7'), 
        'GMB3_c8': np.sum(GMB3.X[GMB3.obs['clusters'] == '8'].toarray(), axis=0) / sum(GMB3.obs['clusters'] == '8'), 
    }, 
    index=GMB3.var_names)

GMD26_cluster_merged_normalized = pd.DataFrame(
    {
        'GMD26_c0': np.sum(GMD26.X[GMD26.obs['clusters'] == 0].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 0), 
        'GMD26_c1': np.sum(GMD26.X[GMD26.obs['clusters'] == 1].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 1), 
        'GMD26_c2': np.sum(GMD26.X[GMD26.obs['clusters'] == 2].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 2), 
        'GMD26_c3': np.sum(GMD26.X[GMD26.obs['clusters'] == 3].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 3), 
        'GMD26_c4': np.sum(GMD26.X[GMD26.obs['clusters'] == 4].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 4), 
        'GMD26_c5': np.sum(GMD26.X[GMD26.obs['clusters'] == 5].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 5), 
        'GMD26_c6': np.sum(GMD26.X[GMD26.obs['clusters'] == 6].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 6), 
        'GMD26_c7': np.sum(GMD26.X[GMD26.obs['clusters'] == 7].toarray(), axis=0) / sum(GMD26.obs['clusters'] == 7), 
    }, 
    index=GMD26.var_names)

GME37_cluster_merged_normalized = pd.DataFrame(
    {
        'GME37_c0': np.sum(GME37.X[GME37.obs['clusters'] == 0].toarray(), axis=0) / sum(GME37.obs['clusters'] == 0), 
        'GME37_c1': np.sum(GME37.X[GME37.obs['clusters'] == 1].toarray(), axis=0) / sum(GME37.obs['clusters'] == 1), 
        'GME37_c2': np.sum(GME37.X[GME37.obs['clusters'] == 2].toarray(), axis=0) / sum(GME37.obs['clusters'] == 2), 
        'GME37_c3': np.sum(GME37.X[GME37.obs['clusters'] == 3].toarray(), axis=0) / sum(GME37.obs['clusters'] == 3), 
        'GME37_c4': np.sum(GME37.X[GME37.obs['clusters'] == 4].toarray(), axis=0) / sum(GME37.obs['clusters'] == 4), 
        'GME37_c5': np.sum(GME37.X[GME37.obs['clusters'] == 5].toarray(), axis=0) / sum(GME37.obs['clusters'] == 5), 
        'GME37_c6': np.sum(GME37.X[GME37.obs['clusters'] == 6].toarray(), axis=0) / sum(GME37.obs['clusters'] == 6), 
        'GME37_c7': np.sum(GME37.X[GME37.obs['clusters'] == 7].toarray(), axis=0) / sum(GME37.obs['clusters'] == 7), 
        'GME37_c8': np.sum(GME37.X[GME37.obs['clusters'] == 8].toarray(), axis=0) / sum(GME37.obs['clusters'] == 8), 
        'GME37_c9': np.sum(GME37.X[GME37.obs['clusters'] == 9].toarray(), axis=0) / sum(GME37.obs['clusters'] == 9), 
        'GME37_c10': np.sum(GME37.X[GME37.obs['clusters'] == 10].toarray(), axis=0) / sum(GME37.obs['clusters'] == 10), 
        'GME37_c11': np.sum(GME37.X[GME37.obs['clusters'] == 11].toarray(), axis=0) / sum(GME37.obs['clusters'] == 11), 
    }, 
    index=GME37.var_names)

GM_cluster_merged_normalized = pd.concat(
    [
        GMB3_cluster_merged_normalized, 
        GMD26_cluster_merged_normalized, 
        GME37_cluster_merged_normalized, 
    ], axis=1)


GB_cluster_merged_normalized.to_csv(Configs.output_path/'GB_cluster_merged_normalized.tsv', sep='\t')
GM_cluster_merged_normalized.to_csv(Configs.output_path/'GM_cluster_merged_normalized.tsv', sep='\t')

gene_list = [
    'Gb_39935', 
    'Gb_17170', 
    'Gb_37220', 
    'Gb_19410', 
    'Gb_07317',  
]
adata = GBB15[GBB15.obs['clusters'].isin([2])]
adata = GBE40[GBE40.obs['clusters'].isin([0, 1, 2])]
adata = GBG6[GBG6.obs['clusters'].isin([0, 1, 3, 5, 6, 7, 8])]
fig = plt.figure(figsize=(1 + len(adata.obs['clusters'].cat.categories), 8))
gene_cnt = len(gene_list)
for i in range(gene_cnt - 1):
    ax = fig.add_subplot(gene_cnt, 1, i + 1)
    sc.pl.violin(
        adata, 
        keys=gene_list[i], 
        groupby='clusters', 
        stripplot=False, 
        ax=ax, 
        show=False, 
        xlabel=None, 
        order=[5, 1, 7, 8, 0, 3, 6]
        )
ax = fig.add_subplot(gene_cnt, 1, gene_cnt)
sc.pl.violin(
    adata, 
    keys=gene_list[-1], 
    groupby='clusters', 
    stripplot=False, 
    ax=ax, 
    show=False, 
    order=[5, 1, 7, 8, 0, 3, 6]
    )
fig.tight_layout()
fig.show()

gene_list = [
    'TnS000841521g02',
    'TnS000401561g01',
    'TnS000975457g01',
    'TnS000033849g02',
    'TnS000859431g01',
]
adata = GMB3[GMB3.obs['clusters'].isin(['0', '4', '6'])]
adata = GMD26[GMD26.obs['clusters'].isin([0, 3, 4, 7])]
adata = GME37[GME37.obs['clusters'].isin([1, 7, 8, 9, 10, 11])]
fig = plt.figure(figsize=(1 + len(adata.obs['clusters'].cat.categories), 8))
gene_cnt = len(gene_list)
for i in range(gene_cnt - 1):
    ax = fig.add_subplot(gene_cnt, 1, i + 1)
    sc.pl.violin(
        adata, 
        keys=gene_list[i], 
        groupby='clusters', 
        stripplot=False, 
        ax=ax, 
        show=False, 
        xlabel=None)
ax = fig.add_subplot(gene_cnt, 1, gene_cnt)
sc.pl.violin(
    adata, 
    keys=gene_list[-1], 
    groupby='clusters', 
    stripplot=False, 
    ax=ax, 
    show=False)
fig.tight_layout()
fig.show()

gene_list = [
    'Pt5G31670', 
    'Pt2G30460', 
    'Pt3G43800', 
    'Pt6G16270', 
    'Pt4G61260', 
]
adata = YSC2[YSC2.obs['clusters'].isin([2])]
adata = YSC28[YSC28.obs['clusters'].isin([1, 2])]
adata = YSG26
fig = plt.figure(figsize=(1 + len(adata.obs['clusters'].cat.categories), 8))
gene_cnt = len(gene_list)
for i in range(gene_cnt - 1):
    ax = fig.add_subplot(gene_cnt, 1, i + 1)
    sc.pl.violin(
        adata, 
        keys=gene_list[i], 
        groupby='clusters', 
        stripplot=False, 
        ax=ax, 
        show=False, 
        xlabel=None)
ax = fig.add_subplot(gene_cnt, 1, gene_cnt)
sc.pl.violin(
    adata, 
    keys=gene_list[-1], 
    groupby='clusters', 
    stripplot=False, 
    ax=ax, 
    show=False)
fig.tight_layout()
fig.show()


# spring plot
GBG6 = sc.read_h5ad(Configs.h5ad_path/"plotting/GBG6.h5ad")
sc.pp.calculate_qc_metrics(GBG6, percent_top=None, log1p=False, inplace=True)
sc.pp.normalize_total(GBG6, target_sum=1e4)
sc.pp.log1p(GBG6)
sc.pp.highly_variable_genes(GBG6, flavor='seurat', n_top_genes=2000)
sc.pp.regress_out(GBG6, "total_counts")
sc.pp.scale(GBG6, max_value=10)

pos_markers_for_OE = [
    'Gb_07049', 
    'Gb_06451', 
    'Gb_30778', 
    'Gb_30265', 
    'Gb_16994', 
    'Gb_25968', 
    'Gb_11181', 
]
pos_markers_for_IE = [
    'Gb_16301', 
    'Gb_28337', 
    'Gb_05948', 
    'Gb_35975', 
    'Gb_28337', 
    'Gb_26508', 
    'Gb_18245', 
]

pos_markers_for_CM = [
    'Gb_00363', 
    'Gb_05790', 
    'Gb_18813', 
    'Gb_21450', 
    'Gb_39935',
]
neg_markers_for_CM = [
    'Gb_30265', 
    'Gb_16994', 
    'Gb_25968', 
    'Gb_11181', 
    'Gb_18245', 
]

OE_pos = np.sum(GBG6[:, pos_markers_for_OE].X.toarray(), axis=1) / len(pos_markers_for_OE)
IE_pos = np.sum(GBG6[:, pos_markers_for_IE].X.toarray(), axis=1) / len(pos_markers_for_IE)
CM_pos = np.sum(GBG6[:, pos_markers_for_CM].X.toarray(), axis=1) / len(pos_markers_for_CM)
CM_neg = np.sum(GBG6[:, neg_markers_for_CM].X.toarray(), axis=1) / len(neg_markers_for_CM)

X_coor = OE_pos - IE_pos
Y_coor = CM_pos - CM_neg

plt.figure(figsize=(6, 6), dpi=100)
X_coor_ = X_coor[GBG6.obs.clusters.isin([0, 1, 3, 5, 7, 8])]
Y_coor_ = Y_coor[GBG6.obs.clusters.isin([0, 1, 3, 5, 7, 8])]
c = [GBG6.uns['clusters_colors'][i] for i in GBG6[GBG6.obs.clusters.isin([0, 1, 3, 5, 7, 8])].obs.clusters]
plt.scatter(X_coor_, Y_coor_, s=8, c=c, alpha=0.7)
plt.axis('equal')
plt.xlim(-3, 3)
plt.ylim(-3, 3)
plt.gca().spines['top'].set_visible(False)
plt.gca().spines['right'].set_visible(False)
plt.gca().spines['bottom'].set_visible(False)
plt.gca().spines['left'].set_visible(False)
plt.axhline(0, color='black', linewidth=0.8)
plt.axvline(0, color='black', linewidth=0.8)
plt.grid(True)
# plt.xticks(np.arange(-3, 4, 1))
# plt.yticks(np.arange(-3, 4, 1))
plt.text(0, 3.5, 'Chalaza', ha='center', va='bottom', fontsize=12)
plt.text(0, -3.5, 'Envelope', ha='center', va='top', fontsize=12)
plt.text(-3.5, 0, 'Inner', ha='right', va='center', fontsize=12, rotation=90)
plt.text(3.5, 0, 'Outer', ha='left', va='center', fontsize=12, rotation=90)
plt.tight_layout()
plt.show()
plt.close()



fig, axs = plt.subplots(2, 3, figsize=(18, 12))
for i in range(6):
    cluster = (0, 1, 3, 5, 7, 8)[i]
    X_coor_ = X_coor[GBG6.obs.clusters == cluster]
    Y_coor_ = Y_coor[GBG6.obs.clusters == cluster]
    c = [GBG6.uns['clusters_colors'][cluster]] * len(X_coor_)
    ax = axs[i // 3][i % 3]
    ax.scatter(X_coor_, Y_coor_, s=50, c=c, alpha=0.7)
    ax.axis('equal')
    ax.set_title(f'Cluster {cluster}')
    ax.set_xlim(-3, 3)
    ax.set_ylim(-3, 3)
    ax.set_xlabel('Inner -> Outer')
    ax.set_ylabel('Envelope -> Chalaza')
    # ax.gca().spines['top'].set_visible(False)
    # ax.gca().spines['right'].set_visible(False)
    # ax.gca().spines['bottom'].set_visible(False)
    # ax.gca().spines['left'].set_visible(False)
    ax.axhline(0, color='black', linewidth=0.8)
    ax.axvline(0, color='black', linewidth=0.8)
    # ax.xticks(np.arange(-4, 5, 1))
    # ax.yticks(np.arange(-4, 5, 1))
    # ax.text(0, 4.5, 'Chalaza', ha='center', va='bottom', fontsize=12)
    # ax.text(0, -4.5, 'Envelope', ha='center', va='top', fontsize=12)
    # ax.text(-4.5, 0, 'Inner', ha='right', va='center', fontsize=12, rotation=90)
    # ax.text(4.5, 0, 'Outer', ha='left', va='center', fontsize=12, rotation=90)
fig.tight_layout()
fig.show()


# seperated clustering result
for k, sample in enumerate([GBB15, GBE40, GBG6, GMB3, GMD26, GME37, YSC2, YSC28, YSG26]):
    for i in sample.obs.clusters.cat.categories:
        c = pd.Series([1 if j == i else 0 for j in sample.obs.clusters], dtype='category', index=sample.obs.index)
        sample.obs['tmp'] = c
        fig = plt.figure(figsize=(8, 8), dpi=200)
        ax = fig.add_subplot()
        sc.pl.spatial(
            sample, 
            color='tmp', 
            palette=['#C8C8C8', sample.uns['clusters_colors'][i]], 
            alpha_img=0.5, 
            bw=True, 
            title=f'Cluster {i}', 
            show=False, 
            ax=ax
            )
        fig.savefig(Configs.output_path/f'separated_clustering_result/{k}-cluster{i}.png')
        plt.close()


# marker gene visualization including comparison of original expression and log1p expression
YSH4 = sc.read_h5ad(Configs.h5ad_path/'YSH4_L7_clustered.h5ad')
YSH4_log1p = sc.read_h5ad(Configs.h5ad_path/'YSH4_L7_clustered.h5ad')
sc.pp.log1p(YSH4_log1p)

markers = pd.read_csv(Configs.work_path/'R_output/YSH4_total_markers.csv')

for i in range(len(markers)):
    cluster, gene = markers['cluster'].iloc[i], markers['gene'].iloc[i]
    fig, axs = plt.subplots(1, 2, figsize=(16, 8), dpi=200)
    sc.pl.spatial(
        YSH4, color=gene, title=f'cluster_{cluster}_marker:{gene}_orig', 
        crop_coord=[0, 1000, 0, 1000], bw=True, alpha_img=0.8, show=False, ax=axs[0]
        )
    sc.pl.spatial(
        YSH4_log1p, color=gene, title=f'cluster_{cluster}_marker:{gene}_log1p', 
        crop_coord=[0, 1000, 0, 1000], bw=True, alpha_img=0.8, show=False, ax=axs[1]
        )
    fig.savefig(Configs.output_path/f'YSH4/cluster_{cluster}_marker_{gene}.png')
    plt.close()
    print(f'\rOutputing figures...(gene {gene})({i + 1}/{len(markers)})', end='', flush=True)


# output seperate cluster of a single adata
adata = GBB15
for i in range(len(adata.obs.clusters.cat.categories)):
    tmp = adata.copy()
    tmp.obs['tmp'] = tmp.obs.clusters.apply(lambda x: 0 if x == i or x == str(i) else 1)
    tmp.obs['tmp'] = pd.Series(tmp.obs['tmp'], dtype='category')
    tmp.uns['tmp_colors'] = pd.array(['#ed1941', '#a1a3a6'])
    fig, ax = plt.subplots(dpi=200)
    sc.pl.spatial(tmp, color='tmp', alpha_img=0.3, title=f'cluster_{i}',
                  bw=True, legend_loc=None, ax=ax, show=False)
    ax.set_title('')
    ax.set_xlabel('')
    ax.set_ylabel('')
    for spine in ax.spines.values():
        spine.set_visible(False)
    plt.show()
    # fig.savefig(Configs.work_path/f'plotting/supplementary_figs/{sample_name}_cluster{i}.png')
    # plt.close()


# output gene heatmap of one species
gene_list = [
'TnS000859431g01',
'TnS000330997g09',
'TnS000850343g01',
# 'Pt4G30500',
# 'Pt3G18220',
# 'PtXG29400',
]

for gene_id in gene_list:
    fig, axs = plt.subplots(1, 3, figsize=(24, 8), dpi=200)
    for i, adata in enumerate([GMB3, GMD26, GME37]):
        sc.pl.spatial(
            adata, 
            color=gene_id, 
            bw=True, 
            alpha_img=0.5, 
            vmin='p1', 
            vmax='p99', 
            ax=axs[i], 
            show=False, 
            colorbar_loc=None)
    fig.tight_layout()
    plt.show()
    plt.close()


adata = read_BMK(
    report_path=Configs.report_path/'Ginkgo_biloba'/'s2', 
    level=7, 
    subdata_suffix='heAuto', 
    library_id='', 
    load_images=True
    )
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
ax = sc.pl.spatial(
    adata, 
    color='n_genes_by_counts', 
    bw=True, 
    alpha_img=0.5, 
    crop_coord=(0, 1000, 0, 1000), 
    vmin='p1', 
    vmax='p99', 
    colorbar_loc=None, 
    show=False)[0]
ax.set_title('')
ax.set_xlabel('')
ax.set_ylabel('')
for spine in ax.spines.values():
    spine.set_visible(False)
plt.show()


ax = sc.pl.spatial(
    adata, 
    color='clusters', 
    bw=True, 
    alpha_img=0.5, 
    crop_coord=(0, 1000, 0, 1000), 
    colorbar_loc=None, 
    show=False)[0]
ax.set_title('')
ax.set_xlabel('')
ax.set_ylabel('')
for spine in ax.spines.values():
    spine.set_visible(False)
plt.show()