import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad


def spatial_anndata_merge(adata_list: list[sc.AnnData]) -> sc.AnnData:
    '''simply merge multiple anndatas from an identical dataset'''
    if len(set([str(adata.uns['spatial'].keys()) for adata in adata_list])) > 1:
        raise KeyError('Multiple library id exist. Requiring all adata with same library id.')
    _var = adata_list[0].var
    _obsm_spatial = np.vstack([adata.obsm['spatial'] for adata in adata_list])
    new_adata = ad.concat(adata_list, uns_merge='first')
    new_adata.var = _var
    new_adata.obsm['spatial'] = _obsm_spatial
    return new_adata