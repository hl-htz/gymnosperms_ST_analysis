### by JinTao 2023.11.8 ###

import os
import gzip
import pandas as pd


def steel_preprocessing(input_path: str, output_path: str, delete: bool = False) -> None:
    '''transform data provided by BMK into standard 10X data form'''
    # barcodes_pos.tsv.gz -> barcodes_pos.csv
    # 'id\tx\ty' -> 'id,1,x,y,x,y'
    if not os.path.exists(output_path):
        user_commitment = input(f'Path {output_path} does not exist. Creating it? [Y]/N')
        if user_commitment not in ('N', 'n'):
            print(f'Creating {output_path}...')
            os.makedirs(output_path)
        else:
            raise FileExistsError('Path creation canceled.')

    with open(output_path + 'barcodes_pos.csv.tmp','wb') as tmp_f:
        zf = gzip.open(input_path + 'barcodes_pos.tsv.gz', 'rb') 
        tmp_f.write(zf.read())
        zf.close()

    tmp = pd.read_csv(output_path + 'barcodes_pos.csv.tmp', sep='\t', header=None)
    tmp.columns = ['id', 'x', 'y']
    tmp['1'] = 1
    tmp = tmp[['id', '1', 'x', 'y', 'x', 'y']]
    tmp.to_csv(output_path + 'barcodes_pos.csv', sep=',', header=False, index=False)
    os.remove(output_path + 'barcodes_pos.csv.tmp')

    # matrix.mtx.gz -> matrix.mtx
    # no changes in first 2 lines
    # others: 'x\ty\tz' -> 'x y z'
    with open(output_path + 'matrix.mtx.tmp','wb') as tmp_f:
        zf = gzip.open(input_path + 'matrix.mtx.gz', 'rb') 
        tmp_f.write(zf.read())
        zf.close()

    tmp = pd.read_csv(output_path + 'matrix.mtx.tmp', sep='\t', header=None, skiprows=2)
    tmp.to_csv(output_path + 'matrix.mtx.tmp', sep=' ', header=False, index=False)

    with open(output_path + 'matrix.mtx', 'w') as f:
        f.write('%%MatrixMarket matrix coordinate real general\n%')
        with open(output_path + 'matrix.mtx.tmp', 'r') as tmp_f:
            f.write(tmp_f.read())

    os.remove(output_path + 'matrix.mtx.tmp')

    # features.tsv.gz -> features.tsv
    with open(output_path + 'features.tsv', 'wb') as f:
        with gzip.open(input_path + 'features.tsv.gz', 'rb') as zf:
            f.write(zf.read())

    # barcodes.tsv.gz -> barcodes.tsv
    with open(output_path + 'barcodes.tsv', 'wb') as f:
        with gzip.open(input_path + 'barcodes.tsv.gz', 'rb') as zf:
            f.write(zf.read())
    
    # if preserve is False, delete the original files
    if delete:
        os.remove(input_path + 'barcodes_pos.tsv.gz')
        os.remove(input_path + 'matrix.mtx.gz')
        os.remove(input_path + 'features.tsv.gz')
        os.remove(input_path + 'barcodes.tsv.gz')


if __name__ == '__main__':
    import argparse

    description = 'transform data provided by BMK into standard 10X data form'

    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        '-i', '--input', 
        default='./', 
        metavar='./input_dir/', 
        help='input directory path'
    )
    parser.add_argument(
        '-o', '--output', 
        default='./', 
        metavar='./output_dir/', 
        help='output directory path'
    )
    parser.add_argument(
        '-d', '--delete', 
        action='store_true', 
        help='delete the input files'
    )
    args = parser.parse_args()
    input_path = args.input
    output_path = args.output
    delete = args.delete
    steel_preprocessing(input_path, output_path, delete)
    print(f'STEEL preprocessing completed. Files are stored in {output_path}')