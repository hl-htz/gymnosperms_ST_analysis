### by JinTao 2023.11.10 ###

import pandas as pd
import scanpy as sc
from distinctipy import distinctipy


def steel_result_applying(adata: sc.AnnData, input_path: str, cluster_cnt: int) -> None:
    '''Apply the steel clustering result to adata.'''
    steel_clustered_list = pd.read_csv(
        input_path + f"output.map.{cluster_cnt}", sep='\t', index_col='Bead')
    try:
        adata.obs['steel'] = steel_clustered_list['Cluster']
        adata.obs['steel'] = adata.obs['steel'].where(
            adata.obs['steel'].notnull(), 0)
        adata.obs['steel'] = (adata.obs['steel'].astype(int)).astype(str).astype('category')
        steel_colors = [(0, 0, 0)] + distinctipy.get_colors(
            len(adata.obs['steel'].cat.categories) - 1)
        adata.uns['steel_colors'] = steel_colors
    except KeyError:
        print(
            'KeyError occured, please make sure the steel result actually matches the adata.')
