import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad


def harmony_merge(adata_list: list[sc.AnnData]) -> sc.AnnData:
    '''merge multiple anndatas as preparation for following harmony integration'''
    if len(set([str(adata.var.index) for adata in adata_list])) > 1:
        raise KeyError('Multiple gene id list exist. Requiring all adata with same gene id list.')
    _var = adata_list[0].var
    _keys = [list(adata.uns['spatial'].keys())[0] for adata in adata_list]
    _obsm_spatial = np.vstack([adata.obsm['spatial'] + (i * 1000, 0) for i, adata in enumerate(adata_list)])
    new_adata = ad.concat(adata_list, uns_merge='first', label='orig_ident', keys=_keys)
    new_adata.var = _var
    new_adata.obsm['spatial'] = _obsm_spatial
    return new_adata