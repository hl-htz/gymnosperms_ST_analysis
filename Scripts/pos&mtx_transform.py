def tenX_to_STEEL_pre(wd: str = '.'):
    pathes = [
        ''.join([wd, "/barcodes_pos.tsv"]),
        ''.join([wd, "/barcodes_pos.csv"]),
        ''.join([wd, "/matrix.mtx"]),
        ''.join([wd, "/matrix_.mtx"]),
    ]
    with open(pathes[0], 'r') as f1:
        with open(pathes[1], 'w') as f2:
            while True:
                line = f1.readline()
                if line:
                    line = line.split()
                    id, x, y = line[0], line[1].split(sep='.')[0], line[2].split(sep='.')[0]
                    f2.write(''.join([id, ',1,', x, ',', y, ',', x, ',', y, '\n']))
                else: break

    with open(pathes[2], 'r') as f1:
        with open(pathes[3], 'w') as f2:
            while True:
                line = f1.readline()
                if line:
                    o = ''
                    for _ in line.split():
                        o += ''.join([_, ' '])
                    o = o[:-1]
                    o += '\n'
                    f2.write(o)
                else: break

if __name__ == '__main__':
    wd = '.'
    tenX_to_STEEL_pre(wd)