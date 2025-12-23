'''
scanpy only supports spatial transciptome data in 10X visium output format, 
which can not smoothly read BMK output format. This script is used to read
BMK output files and generate Anndata object as scanpy.read_visium() does.
'''

'''
scanpy.read_visium(path, genome=None, *, count_file='filtered_feature_bc_matrix.h5', library_id=None, load_images=True, source_image_path=None)

Parameters:
path Path | str
Path to directory for visium datafiles.

genome Optional[str] (default: None)
Filter expression to genes within this genome.

count_file str (default: 'filtered_feature_bc_matrix.h5')
Which file in the passed directory to use as the count file. Typically would be one of: ‘filtered_feature_bc_matrix.h5’ or ‘raw_feature_bc_matrix.h5’.

library_id Optional[str] (default: None)
Identifier for the visium library. Can be modified when concatenating multiple adata objects.

source_image_path UnionType[Path, str, None] (default: None)
Path to the high-resolution tissue image. Path will be included in .uns[“spatial”][library_id][“metadata”][“source_image_path”].

Return type:
AnnData

Returns:
Annotated data matrix, where observations/cells are named by their barcode and variables/genes by gene name. Stores the following information:

X
The data matrix is stored

obs_names
Cell names

var_names
Gene names for a feature barcode matrix, probe names for a probe bc matrix

var [‘gene_ids’]
Gene IDs

var [‘feature_types’]
Feature types

obs [filtered_barcodes]
filtered barcodes if present in the matrix

var
Any additional metadata present in /matrix/features is read in.

uns [‘spatial’]
Dict of spaceranger output files with ‘library_id’ as key

uns [‘spatial’][library_id][‘images’]
Dict of images (‘hires’ and ‘lowres’)

uns [‘spatial’][library_id][‘scalefactors’]
Scale factors for the spots

uns [‘spatial’][library_id][‘metadata’]
Files metadata: ‘chemistry_description’, ‘software_version’, ‘source_image_path’

obsm [‘spatial’]
Spatial spot coordinates, usable as basis by embedding().
'''

import gzip
import pandas as pd
import numpy as np
import scanpy as sc

from matplotlib.image import imread
from pathlib import Path
from typing import Optional, Literal
from PIL import Image

def read_BMK(
        report_path: Path|str, 
        level: Literal[1, 2, 3, 4, 5, 6, 7, 13], 
        subdata_suffix: Optional[str]=None, 
        subdata_path: Optional[Path|str]=None, 
        library_id: Optional[str]=None, 
        load_images: bool=True, 
        ) -> sc.AnnData:
    '''Read BMK file, including HE img and position'''

    if not Path(Path(report_path)/'level_matrix').exists():
        raise FileNotFoundError(Path(report_path)/f'level_matrix does not exist.')

    if subdata_suffix:
        if not subdata_path:
            if not Path(Path(report_path)/f'subdata/L{level}_{subdata_suffix}').exists():
                raise FileNotFoundError(Path(report_path)/f'subdata/L{level}_{subdata_suffix} does not exist.')
            else:
                mtx_path = Path(report_path)/'subdata'/f'L{level}_{subdata_suffix}'
        else:
            if not Path(Path(subdata_path)/f'L{level}_{subdata_suffix}').exists():
                raise FileNotFoundError(Path(subdata_path)/f'L{level}_{subdata_suffix} does not exist.')
            else:
                mtx_path = Path(subdata_path)/f'L{level}_{subdata_suffix}'
    else:
        mtx_path = Path(report_path)/'level_matrix'/f'level_{level}'

    adata = sc.read_10x_mtx(mtx_path, var_names = 'gene_symbols')
    adata.var_names_make_unique()
    adata.uns['spatial'] = dict()

    if not library_id: # if library_id is not defined, use name of the report directory
        library_id = Path(report_path).name
    
    adata.uns['spatial'][library_id] = dict()

    if load_images:
        if not Path(Path(report_path)/'he.tif').exists():
            raise FileNotFoundError(Path(report_path)/f'he.tif does not exist.')

        if not Path(Path(report_path)/'tissue_hires_image.png').exists() or \
           not Path(Path(report_path)/'tissue_lowres_image.png').exists():
            orig_he_tif = Image.open(Path(report_path)/'he.tif')
            orig_size = orig_he_tif.size

            if orig_size[0] >= orig_size[1]:
                high_res_size = (2000, int(2000 * orig_size[1] / orig_size[0]))
                low_res_size = (600, int(600 * orig_size[1] / orig_size[0]))
            else:
                high_res_size = (int(2000 * orig_size[0] / orig_size[1]), 2000)
                low_res_size = (int(600 * orig_size[0] / orig_size[1]), 600)

            high_res = orig_he_tif.resize(high_res_size)
            low_res = orig_he_tif.resize(low_res_size)
            high_res.save(Path(report_path)/'tissue_hires_image.png')
            low_res.save(Path(report_path)/'tissue_lowres_image.png')

            orig_he_tif.close()
            high_res.close()
            low_res.close()

        # read bead position file
        def read_pos(mtx_path: Path | str) -> np.array:
            '''return pos array from barcodes_pos.tsv.gz'''
            with gzip.open(Path(mtx_path)/'barcodes_pos.tsv.gz', 'rt') as f:
                data = pd.read_csv(f, sep='\t', header=None)
            pos = np.array([data[1], data[2]], dtype='float64').T

            return pos

        unfiltered_pos = read_pos(Path(report_path)/'level_matrix'/f'level_{level}')
        sampling_size = max(max(unfiltered_pos.T[0]), max(unfiltered_pos.T[1]), 1000)

        # scale factor is calculated from image size and target size (samplint scale)
        tissue_hires_scalef = 2000 / sampling_size
        tissue_lowres_scalef = 600 / sampling_size
        paras = [0, 5, 10, 20, 27, 35, 42, 50, 0, 0, 0, 0, 0, 100]
        fiducial_diameter_fullres = 14 * paras[level] / 65
        spot_diameter_fullres = 8.3 * paras[level] / 65

        adata.uns['spatial'][library_id]['images'] = {
            'hires': imread(Path(report_path)/'tissue_hires_image.png'), 
            'lowres': imread(Path(report_path)/'tissue_lowres_image.png')
        }

        adata.uns['spatial'][library_id]['scalefactors'] = {
            'tissue_hires_scalef': tissue_hires_scalef, 
            'tissue_lowres_scalef': tissue_lowres_scalef, 
            'fiducial_diameter_fullres': fiducial_diameter_fullres, 
            'spot_diameter_fullres': spot_diameter_fullres
            }

        adata.uns['spatial'][library_id]['metadata'] = dict()

        if not subdata_suffix:
            pos = unfiltered_pos
        else:
            pos = read_pos(mtx_path)

        adata.obsm['spatial'] = pos

    return adata