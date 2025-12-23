# 载入包
import gzip
import os
import re
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# # 设置
# sc.settings.verbosity = 3             # 设置日志等级: errors (0), warnings (1), info (2), hints (3)
# sc.logging.print_header()
# sc.settings.set_figure_params(dpi=80, facecolor='white')

# 用于存储分析结果文件的路径
results_path = 'K:/Bioinformatics/Qi_Lab/gymnosperms_spatial_transcriptome/scanpy_output/'

# 设置原始文件路径
file_path = 'K:/Bioinformatics/Qi_Lab/gymnosperms_spatial_transcriptome/'

# 设置需要进行分析的分辨率
level = 7

GB_pathes = [
    f'Spatial_Transctiptome_Raw_Data/Ginkgo_biloba/1st_stage_GBB15/subdata/L{level}_heAuto/', 
    f'Spatial_Transctiptome_Raw_Data/Ginkgo_biloba/2nd_stage_GBE40/level_matrix/L{level}_heAuto/', 
    f'Spatial_Transctiptome_Raw_Data/Ginkgo_biloba/3rd_stage_GBG6/subdata/L{level}_heAuto/'
]

PT_pathes = [
    f'Spatial_Transctiptome_Raw_Data/Pinus_tabuliformis/1st_stage_YSC28/level_matrix/level_{level}/', 
    f'Spatial_Transctiptome_Raw_Data/Pinus_tabuliformis/2nd_stage_YSG26/subdata/L{level}_heAuto/'
]

GM_pathes = [
    f'Spatial_Transctiptome_Raw_Data/Gnetum_montanum/1st_stage_GMB3/level_matrix/L{level}_heAuto/', 
    f'Spatial_Transctiptome_Raw_Data/Gnetum_montanum/2nd_stage_GMD26/level_matrix/level_{level}/', 
    f'Spatial_Transctiptome_Raw_Data/Gnetum_montanum/3rd_stage_GME37/level_matrix/level_{level}/'
]

all_pathes = GB_pathes + PT_pathes + GM_pathes

# 设置样品名
sample_names = [
    f"GBB15_L{level}", 
    f"GBE40_L{level}", 
    f"GBG6_L{level}", 
    f"YSC28_L{level}", 
    f"YSG26_L{level}", 
    f"GMB3_L{level}", 
    f"GMD26_L{level}", 
    f"GME37_L{level}"
]

samples = []

# 载入文件
# 直接读取10X文件
for i, sample_path in enumerate(all_pathes):
    sample = sc.read_10x_mtx(
        file_path + sample_path,                # mtx 文件目录
        var_names = 'gene_symbols'              # 使用 gene_symbols 作为变量名
    )
    print(f'Sample {sample_names[i]} read.')
    sample.var_names_make_unique()
    sample.uns['id'] = sample_names[i]

    # 读取坐标信息，存入anndata
    with gzip.open(file_path + sample_path + 'barcodes_pos.tsv.gz', 'rt') as f:
        data = f.read()
    lines = data.split('\n')
    pos = pd.DataFrame(data=[_.split('\t')[1:] for _ in lines], index=[_.split('\t')[0] for _ in lines]).astype(float)
    # pos = pd.read_csv(
    #     file_path + sample_path + 'barcodes_pos.tsv',
    #     sep="\t", 
    #     header=None, 
    #     index_col=0
    # )
    sample.obs['x'] = pos.iloc[:, 0]
    sample.obs['y'] = pos.iloc[:, 1]
    sc.pp.calculate_qc_metrics(sample, percent_top=None, log1p=False, inplace=True)
    samples.append(sample)

# 从h5ad格式读取
for i in range(len(sample_names)):
    samples.append(sc.read_h5ad(results_path + sample_names[i] + '.h5ad'))

# 以h5ad格式存储
for i in range(len(sample_names)):
    samples[i].write(results_path + sample_names[i] + '.h5ad')

# 读取某个特定的样本
sample_name = 'GME37_L7_filtered_clustered.h5ad'
sample = sc.read_h5ad(results_path + sample_name)

# 以样品名给每个anndata重新命名
for i in range(len(sample_names)):
    exec(f'{sample_names[i]} = samples[i]')


# 批量处理，完成PCA与umap、tsne
for i in range(len(samples)):
    sc.pp.calculate_qc_metrics(samples[i], percent_top=None, log1p=False, inplace=True)
    sc.pp.normalize_total(samples[i], target_sum=1e4)
    sc.pp.log1p(samples[i])
    sc.pp.highly_variable_genes(samples[i], min_mean=0.0125, max_mean=3, min_disp=0.5)
    samples[i] = samples[i][:, samples[i].var['highly_variable']]
    sc.pp.regress_out(samples[i], ['total_counts'])
    sc.pp.scale(samples[i], max_value=10)
    sc.tl.pca(samples[i], svd_solver='arpack')
    sc.pp.neighbors(samples[i], n_neighbors=10, n_pcs=40)
    sc.tl.umap(samples[i])
    sc.tl.tsne(samples[i])
    print(f'{samples[i].uns["id"]} completed.')

# 预处理
# 显示在所有细胞中在每个单细胞中产生最高计数分数的基因
sc.pl.highest_expr_genes(sample, n_top=20, )

# 过滤在少于三个细胞中表达，或一个细胞中表达少于200个基因的细胞样本
sc.pp.filter_cells(sample, min_genes=25)
sc.pp.filter_genes(sample, min_cells=3)

# 过滤包含线粒体基因和表达基因过多的细胞
# sample.var['mt'] = sample.var_names.str.startswith('MT-')  # 将线粒体基因标记为 mt
# sc.pp.calculate_qc_metrics(sample, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
# sc.pl.violin(sample, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'], jitter=0.4, multi_panel=True)

# 计算常用统计量：每个细胞基因表达总数、平均数等
sc.pp.calculate_qc_metrics(sample, percent_top=None, log1p=False, inplace=True)
sc.pl.violin(sample, ['n_genes_by_counts', 'total_counts'], jitter=0.4, multi_panel=True)

sc.pl.scatter(sample, x='total_counts', y='pct_counts_mt')
sc.pl.scatter(sample, x='total_counts', y='n_genes_by_counts')

# 以上述结果为依据进行数据过滤
# 获取线粒体基因占比在 5% 以下的细胞样本
sample = sample[sample.obs.pct_counts_mt < 5, :]
# 获取表达基因数在 2500 以下的细胞样本
sample = sample[sample.obs['n_genes_by_counts'] < 2500]

# 归一化，使得不同细胞样本间可比
sc.pp.normalize_total(sample, target_sum=1e4)
sc.pp.log1p(sample)

# 将 AnnData 对象的 .raw 属性设置为归一化和对数化的原始基因表达，
# 以便以后用于基因表达的差异测试和可视化。这只是冻结了 AnnData 对象的状态。
sample.raw = sample

# 对空白区域进行直观筛选
subsample = sample[sample.obs.n_genes_by_counts >= 50]
plt.scatter(subsample.obs.x, subsample.obs.y, s=3, 
    c=[subsample.obs.total_counts], alpha=0.7)
plt.title(f"{subsample.uns['id']}_gene_expression_heatmap")
plt.colorbar()
plt.axis('equal')
plt.show()

# 以每个细胞基因表达量为区分做分布热图
plt.rcParams['figure.figsize'] = (8.0, 7.0)
plt.scatter(sample.obs.x, sample.obs.y, s=3, 
    c=[sample.obs.total_counts], alpha=0.7)
plt.title(f"{sample.uns['id']}_gene_expression_heatmap")
plt.colorbar()
plt.axis('equal')
#plt.savefig("./gene_expression_heatmap/{0}_gene_expression_heatmap.png".format('L4'), dpi=300, bbox_inches='tight', facecolor='white')
plt.show()


# STEEL结果后续处理相关

# 加载steel分类结果
# 格式：
# Bead| x   y   Cluster
# 0   | 0   0   0

#load data ("*.map.10" denotes for 10 groups clustering)
steel_clusters_list = pd.read_csv(
    ".\\output.map.5(new)", 
    sep='\t', index_col='Bead'
    )
# 将steel分组添加到anndata的obs表中
sample.obs['steel_cluster'] = steel_clusters_list['Cluster']

# ***更改需要提取的steel组别***
cluster_to_extract = 4
sample = sample[sample.obs.steel_cluster == cluster_to_extract]


# 根据坐标筛选细胞
X_range = (150, 400)
Y_range = (700, 1000)
sample = sample[(sample.obs.x >= X_range[0]) & 
                (sample.obs.x <= X_range[1]) & 
                (sample.obs.y >= Y_range[0]) & 
                (sample.obs.y <= Y_range[1])]


# 数据分析
# 识别特异性基因
# 计算
sc.pp.highly_variable_genes(sample, min_mean=0.0125, max_mean=3, min_disp=0.5)
# 绘制特异性基因散点图
sc.pl.highly_variable_genes(sample)

# 获取只有特异性基因的数据集
sample = sample[:, sample.var['highly_variable']]
# 回归每个细胞的总计数和表达的线粒体基因的百分比的影响。
sc.pp.regress_out(sample, ['total_counts'])
# 将每个基因缩放到单位方差。阈值超过标准偏差 10。
sc.pp.scale(sample, max_value=10)

# 绘制 PCA 图
sc.tl.pca(sample, svd_solver='arpack')
sc.pl.pca(sample, color='') # ''内是具体基因名

# 检查单个 PC 对数据总方差的贡献，这可以提供给我们应该考虑多少个 PC 以计算细胞的邻域关系的信息，
# 例如用于后续的聚类函数 sc.tl.louvain() 或 tSNE 聚类 sc.tl.tsne()。
sc.pl.pca_variance_ratio(sample, log=True)

# 使用数据矩阵的 PCA 表示来计算细胞的邻域图。
sc.pp.neighbors(sample, n_neighbors=10, n_pcs=40)
sc.tl.umap(sample)
sc.tl.tsne(sample)
# 如果设置了 sample 的 .raw 属性时，下图显示了“raw”（标准化、对数化但未校正）基因表达矩阵。
sc.pl.umap(sample, color=['CST3', 'NKG7', 'PPBP'])  # color里的三个参数都是基因名
sc.pl.tsne(sample, color=['CST3', 'NKG7', 'PPBP'])

resolutions = [0.8, 0.8, 0.9, 1.2, 1, 1.5, 1.1, 1.3]

# Leiden图聚类
# 计算
sc.tl.leiden(sample, resolution=0.7)
print(sample.obs.leiden.cat.categories)  # 查看聚类数量
# 绘制
sc.pl.umap(sample, color=['leiden'])
sc.pl.tsne(sample, color=['leiden'])


# 检索标记基因
# 先计算每个 leiden 分群中高度差异基因的排名，取排名前 25 的基因。
# 默认情况下，使用 AnnData 的 .raw 属性。
# T-test
# 可能会keyerror，理由是sample.uns['log1p']字典没有'base'这个key。简单粗暴定义一下
sample.uns['log1p']['base'] = None
sc.tl.rank_genes_groups(sample, 'leiden', method='t-test')
sc.pl.rank_genes_groups(sample, n_genes=25, sharey=False)

# 作高差异基因的表达量热图筛选marker gene
cluster_to_extract = 4
highly_variable_genes_list = (
    df := pd.read_csv('./output.genes.5(new)', sep='\t')
    )[df['Marker'] == str(cluster_to_extract)].loc[:, 'Gene']

feature = pd.read_csv('./Original_10X_files/L7_heAuto/features.tsv', sep='\t', header=None)
fk = {feature.iloc[i, 0]: feature.iloc[i, 1] for i in range(sample.X.shape[1])}

# 存在一部分异常高表达值，考虑将表达值top5的细胞统一成第6的细胞表达值
sub_sample = sample[:, highly_variable_genes_list]
sixth_top_list = {gene: int(sorted(sub_sample[:, i].X.toarray(), reverse=True)[5]) for i, gene in enumerate(highly_variable_genes_list)}
color_list = list()
for gene in highly_variable_genes_list:
    tmp = sub_sample[:, gene].X.T[0].toarray()[0]
    for i in range(len(tmp)):
        if tmp[i] >= sixth_top_list[gene]:
            tmp[i] = sixth_top_list[gene]
    color_list.append(tmp)


sub_sample_ = sample[:, [fk[gene_id] for gene_id in highly_variable_genes_list]]
sixth_top_list_ = {gene: int(sorted(sub_sample_[:, i].X.toarray(), reverse=True)[5]) for i, gene in enumerate(highly_variable_genes_list)}
color_list_ = list()
for gene in highly_variable_genes_list:
    tmp = sub_sample_[:, fk[gene]].X.T[0].toarray()[0]
    for i in range(len(tmp)):
        if tmp[i] >= sixth_top_list_[gene]:
            tmp[i] = sixth_top_list_[gene]
    color_list_.append(tmp)

# 写入pdf
with PdfPages('test.pdf') as pdf:
    for i, gene in enumerate(highly_variable_genes_list):
        plt.scatter(
            sub_sample.obs['x'], 
            sub_sample.obs['y'], 
            s=1, 
            c=color_list[i], 
            alpha=0.7)
        plt.title("{0}".format(gene))
        plt.colorbar()
        plt.axis('equal')
        pdf.savefig()
        plt.close()
        print('The {0[0]}th figure completed. ({0[0]}/{0[1]})'.format([i + 1, len(highly_variable_genes_list)]))

# 加测前后对比
with PdfPages('test.pdf') as pdf:
    for i, gene in enumerate(highly_variable_genes_list):
        plt.figure(figsize=(14, 6), dpi=100)
        ax1 = plt.subplot(1, 2, 1)
        plt.scatter(
            sub_sample.obs['x'], 
            sub_sample.obs['y'], 
            s=1, 
            c=color_list[i], 
            alpha=0.7)
        plt.title("{0}_new".format(gene))
        plt.colorbar()
        plt.axis('equal')
        ax2 = plt.subplot(1, 2, 2)
        plt.scatter(
            sub_sample_.obs['x'], 
            sub_sample_.obs['y'], 
            s=1, 
            c=color_list_[i], 
            alpha=0.7)
        plt.title("{0}_old".format(gene))
        plt.colorbar()
        plt.axis('equal')
        pdf.savefig()
        plt.close()
        print('The {0[0]}th figure completed. ({0[0]}/{0[1]})'.format([i + 1, len(highly_variable_genes_list)]))

# 对聚类后的细胞进行作图
plt.rcParams['figure.figsize'] = (8, 7)
plt.scatter(
    sample.obs.x, 
    sample.obs.y, 
    s=5, 
    c=[sample.uns['leiden_colors'][int(parameter)] for parameter in sample.obs['leiden']], 
    alpha=1
)
La=0
for color in range(max([int(par) for par in sample.obs['leiden']]) + 1):
    plt.scatter([], [], c=sample.uns['leiden_colors'][color], s=100, label=La)
    La += 1
plt.legend(frameon=False, bbox_to_anchor=(1.1,1.1))
plt.axis('equal')
plt.title("{0}".format(sample.uns['id']))
#plt.xlim = (350, 1050)
#plt.ylim = (150, 850)
plt.show()

# 把每个cluster的细胞单独用红色标出，其余cluster则为黑色
for i in range(len(sample.obs.leiden.cat.categories)):
    plt.rcParams['figure.figsize'] = (8, 7)
    plt.scatter(
        sample.obs.x, 
        sample.obs.y, 
        s=5, 
        c=['#FF0000' if cluster == str(i) else '#000000' for cluster in sample.obs['leiden']], 
        alpha=1
    )
    La=0
    for color in range(max([int(par) for par in sample.obs['leiden']]) + 1):
        plt.scatter([], [], c=sample.uns['leiden_colors'][color], s=100, label=La)
        La += 1
    plt.legend(frameon=False, bbox_to_anchor=(1.1,1.1))
    plt.axis('equal')
    plt.title(f"{sample.uns['id']}_cluster{i}")
    plt.savefig(results_path + f'clustered/GME37_L7/cluster{i}')
    plt.close()

sample.uns['log1p']['base'] = None
sc.tl.rank_genes_groups(sample, 'leiden', method='t-test')
# 做某些marker gene的基因表达量热图
top_25_genes = sample.uns['rank_genes_groups']['names'][:25]  # 取leiden分组后每组特异性最高的25个基因
top_10_genes = sample.uns['rank_genes_groups']['names'][:10]
whole_marker_gene_list = list(zip(*top_25_genes))
whole_marker_gene_list = list(zip(*top_10_genes))



# 写入pdf
with PdfPages('marker_genes(group_2,3,6).pdf') as pdf:
    plt.rcParams['figure.figsize'] = (8.0, 7.0)
    orig = sc.read_h5ad('L4_anndata.h5ad')
    for i, cur_marker_gene_list in enumerate(whole_marker_gene_list):
        for gene in cur_marker_gene_list:
            plt.scatter(
                orig.obs['x'], 
                orig.obs['y'], 
                s=2, 
                c=list(orig[:, gene].X.T[0].toarray()[0]), 
                alpha=0.7)
            #plt.title("The {0[0]}th cluster, {0[1]}".format([str(i), gene]))
            plt.title("{0[1]}".format([str(i), gene]))
            plt.colorbar()
            plt.axis('equal')
            pdf.savefig()
            plt.close()
        print('The {0[0]}th cluster completed. ({0[0]}/{0[1]})'.format([i + 1, len(whole_marker_gene_list)]))



# 已经获得了一些得到实验验证的marker gene信息，作这些marker gene的表达热图
marker_genes_df = pd.read_csv(file_path + 'Marker_gene_related/Verified_markers.csv')
marker_genes_df = marker_genes_df[['gene_name', 'Ginkgo_biloba', 'Gnetum_montanum', 'Pinus_tabuliformi']]

GBs = samples[0: 3]
PTs = samples[3: 5]
GMs = samples[5: ]

# 以基因名为分类创建文件夹并做图，保存
# 使用itertuples()函数按行遍历DataFrame
k, j = 0, len(marker_genes_df)
for gene in marker_genes_df.itertuples(index=True, name='Pandas'):
    k += 1
    print(f'printing gene {gene.gene_name}, {k} out of {j}.')
    if not os.path.exists(results_path + gene.gene_name):
        os.makedirs(results_path + gene.gene_name)
    for gene_id in gene.Ginkgo_biloba.split(', '):
        _gene_id = re.compile('^Gb_\d{5}').findall(gene_id)[0]
        try:
            plt.figure(figsize=(20, 12))

            for i in range(3):
                plt.subplot(2, 3, i + 1)    # 总基因表达热图
                plt.scatter(
                    GBs[i].obs['x'], 
                    GBs[i].obs['y'], 
                    s=2, 
                    c=[GBs[i].obs.total_counts], 
                    alpha=0.7
                )
                plt.title(f"{GBs[i].uns['id']}_gene_expression_heatmap")
                plt.colorbar()
                plt.axis('equal')


                plt.subplot(2, 3, i + 4)    # 目标基因表达热图
                plt.scatter(
                    GBs[i].obs['x'], 
                    GBs[i].obs['y'], 
                    s=2, 
                    c=list(GBs[i][:, _gene_id].X.T[0].toarray()[0]), 
                    alpha=0.7
                )
                plt.title('{0[0]}_{0[1]}'.format([GBs[i].uns['id'], _gene_id]))
                plt.colorbar()
                plt.axis('equal')

            plt.tight_layout()  
            plt.savefig(
                results_path + gene.gene_name + '/' + 
                f'GB_{gene_id}.png'
            )
            # plt.show()
            plt.close()
        except KeyError as e:
            print(str(e) + 'not found')

    for gene_id in gene.Pinus_tabuliformi.split(', '):
        _gene_id = re.compile('^Pt.G\d{5}').findall(gene_id)[0]
        try:
            plt.figure(figsize=(14, 12))

            for i in range(2):
                plt.subplot(2, 2, i + 1)
                plt.scatter(
                    PTs[i].obs['x'], 
                    PTs[i].obs['y'], 
                    s=2, 
                    c=[PTs[i].obs.total_counts], 
                    alpha=0.7
                )
                plt.title(f"{PTs[i].uns['id']}_gene_expression_heatmap")
                plt.colorbar()
                plt.axis('equal')

                plt.subplot(2, 2, i + 3)
                plt.scatter(
                    PTs[i].obs['x'], 
                    PTs[i].obs['y'], 
                    s=2, 
                    c=list(PTs[i][:, _gene_id].X.T[0].toarray()[0]), 
                    alpha=0.7
                )
                plt.title('{0[0]}_{0[1]}'.format([PTs[i].uns['id'], _gene_id]))
                plt.colorbar()
                plt.axis('equal')

            plt.tight_layout()  
            plt.savefig(
                results_path + gene.gene_name + '/' + 
                f'PT_{gene_id}.png'
            )
            plt.close()
        except KeyError as e:
            print(str(e) + 'not found')

    for gene_id in gene.Gnetum_montanum.split(', '):
        _gene_id = re.compile('^Tn[CS]\d{9}t\d{2}').findall(gene_id)[0]
        try:
            plt.figure(figsize=(20, 12))

            for i in range(3):
                plt.subplot(2, 3, i + 1)
                plt.scatter(
                    GMs[i].obs['x'], 
                    GMs[i].obs['y'], 
                    s=2, 
                    c=[GMs[i].obs.total_counts], 
                    alpha=0.7
                )
                plt.title(f"{GMs[i].uns['id']}_gene_expression_heatmap")
                plt.colorbar()
                plt.axis('equal')

                plt.subplot(2, 3, i + 4)
                plt.scatter(
                    GMs[i].obs['x'], 
                    GMs[i].obs['y'], 
                    s=2, 
                    c=list(GMs[i][:, _gene_id[:12] + 'g' + _gene_id[13:]].X.T[0].toarray()[0]), 
                    alpha=0.7
                )
                plt.title('{0[0]}_{0[1]}'.format([GMs[i].uns['id'], _gene_id]))
                plt.colorbar()
                plt.axis('equal')

            plt.tight_layout()  
            plt.savefig(
                results_path + gene.gene_name + '/' + 
                f'GM_{gene_id}.png'
            )
            plt.close()
        except KeyError as e:
            print(str(e) + 'not found')


cnames = [
'#1f77b4', '#ff7f0e', '#279e68', '#d62728', '#aa40fc', '#8c564b',
'#e377c2', '#b5bd61', '#17becf', '#aec7e8', '#ffbb78', '#98df8a',
'#ff9896', '#c5b0d5', '#c49c94', '#f7b6d2', '#dbdb8d', '#9edae5', 
'#ad494a', '#0000FF', '#8A2BE2', '#A52A2A', '#DEB887', '#5F9EA0', 
'#7FFF00', '#D2691E', '#FF7F50', '#6495ED', '#DC143C', '#00FFFF', 
'#00008B', '#008B8B', '#B8860B', '#A9A9A9', '#006400', '#BDB76B', 
'#8B008B', '#556B2F', '#FF8C00', '#9932CC', '#8B0000', '#E9967A', 
'#8FBC8F', '#483D8B', '#2F4F4F', '#00CED1', '#9400D3', '#FF1493', 
'#00BFFF', '#696969', '#1E90FF', '#B22222', '#FFFAF0', '#228B22', 
'#FF00FF', '#DCDCDC', '#F8F8FF', '#FFD700', '#DAA520', '#808080', 
'#008000', '#ADFF2F', '#F0FFF0', '#FF69B4', '#CD5C5C', '#4B0082', 
'#FFFFF0', '#F0E68C', '#E6E6FA', '#FFFACD', '#ADD8E6', '#F08080', 
'#E0FFFF', '#FAFAD2', '#90EE90', '#D3D3D3', '#FFB6C1', '#FFA07A', 
'#20B2AA', '#87CEFA', '#778899', '#B0C4DE', '#FFFFE0', '#00FF00', 
'#32CD32', '#FAF0E6', '#FF00FF', '#800000', '#66CDAA', '#0000CD', 
'#BA55D3', '#9370DB', '#3CB371', '#7B68EE', '#00FA9A', '#48D1CC', 
'#C71585', '#191970', '#F5FFFA', '#FFE4E1', '#FFE4B5', '#FFDEAD', 
'#000080', '#FDF5E6', '#808000', '#6B8E23', '#FFA500', '#FF4500', 
'#DA70D6', '#EEE8AA', '#98FB98', '#AFEEEE', '#DB7093', '#FFEFD5', 
'#FFDAB9', '#CD853F', '#FFC0CB', '#DDA0DD', '#B0E0E6', '#800080', 
'#FF0000', '#BC8F8F', '#4169E1', '#8B4513', '#FA8072', '#FAA460', 
'#2E8B57', '#FFF5EE', '#A0522D', '#C0C0C0', '#87CEEB', '#6A5ACD', 
'#708090', '#FFFAFA', '#00FF7F', '#4682B4', '#D2B48C', '#008080', 
'#D8BFD8', '#FF6347', '#40E0D0', '#EE82EE', '#F5DEB3', '#FFFFFF', 
'#F5F5F5', '#FFFF00', '#9ACD32', '#FFF0F5', '#7CFC00', 
]