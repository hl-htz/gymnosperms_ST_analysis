from pathlib import Path

class Configs():
    # work path
    work_path = Path('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_ST/')

    # output path
    output_path = work_path/'scanpy_output_v2/'

    # report directory path
    report_path = Path('/Volumes/SSD_HL/Bioinformatics/Data/BMK_S1000/gymnosperms_ST')

    # h5ad file path
    h5ad_path = work_path/'h5ad_files_v2/'

    # steel file path
    steel_path = work_path/'STEEL_files/'

    # GO file path
    go_path = work_path/'go_files'
