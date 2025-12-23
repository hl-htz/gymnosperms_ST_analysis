import gzip
import os

import pandas as pd
import scanpy as sc
from pathlib import Path
from scipy import sparse

def adata_to_mtx(adata:sc.AnnData, save_path:Path | str) -> None:
    '''Reversely output 10X files based on provided AnnData (and coordinate) file.'''

    save_path = Path(save_path)

    # the first file:barcodes.tsv
    pd.DataFrame(adata.obs.index).to_csv(
        save_path/'barcodes.tsv.gz', header=False, index=False
        )

    # the second file:matrix.mtx
    with open(save_path/'matrix.mtx.gz.tmp', 'w') as f:
        f.write(
            f'''%%MatrixMarket matrix coordinate real general
            %
            {adata.X.shape[1]}\t{adata.X.shape[0]}\t{len(adata.X.data)}
            '''
            )
        c = sparse.coo.coo_matrix(adata.X)
        for i, val in enumerate(c.data):
            f.write('{0[0]}\t{0[1]}\t{0[2]}\n'.format(
                [c.col[i] + 1, c.row[i] + 1, int(float(val))]
                ))

    with gzip.open(save_path/'matrix.mtx.gz', 'wb') as zf:
        zf.write(open(save_path/'matrix.mtx.gz.tmp', 'rb').read())

    os.remove(save_path/'matrix.mtx.gz.tmp')

    # the third file:features.tsv
    adata.var.to_csv(
        save_path/'features.tsv.gz', columns=['gene_ids', 'feature_types'], header=False, index=True, sep='\t'
        )

    # the fourth file:barcodes_pos.tsv
    pos = pd.DataFrame(adata.obsm['spatial'], index=adata.obs_names)
    pos.to_csv(
        save_path/'barcodes_pos.tsv.gz', header=False, index=True, sep='\t'
        )

    print(f'Files are stored in path {save_path}')
