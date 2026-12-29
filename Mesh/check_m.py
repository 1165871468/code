import math
import time
import numpy as np
import matplotlib.pyplot as plt

def getnum(flnm):
    id1 = 0

    with open(flnm) as file:
        for line in file:
            line = line.replace('\n', '')
            cc = line.split()

            if id1 == 1:
                num_ele = int(cc[0])
                num_nod = int(cc[1])
                id1 = 2
                break

            if cc[0] == 'number':
                id1 = 1

    print('number of elements: ', num_ele)
    print('number of nodes: ', num_nod)

    return num_nod, num_ele

def getnods(flnm, num_nod):
    data1 = np.zeros((num_nod, 3))

    id1 = 0; id2 = 0

    with open(flnm) as file:
        for line in file:
            line = line.replace('\n', '')
            cc = line.split()

            if id1 == 1 and cc[0] != 'End':
                data1[id2][0] = float(cc[0])
                data1[id2][1] = float(cc[1])
                data1[id2][2] = float(cc[2])

                id2 = id2 + 1
            elif cc[0] == 'End':
                break

            if cc[0] == 'coordinates':
                id1 = 1

    return data1

def geteles(flnm, num_ele):
    data2 = np.zeros((num_ele, 6))

    id1 = 0; id2 = 0

    with open(flnm) as file:
        for line in file:
            line = line.replace('\n', '')
            cc = line.split()

            if id1 == 1 and cc[0] != 'End':
                data2[id2][0] = float(cc[0])
                data2[id2][1] = float(cc[1])
                data2[id2][2] = float(cc[2])
                data2[id2][3] = float(cc[3])
                data2[id2][4] = float(cc[4])
                data2[id2][5] = float(cc[5])

                id2 = id2 + 1
            elif id1 == 1 and cc[0] == 'End':
                break

            if cc[0] == 'elements':
                id1 = 1

    return data2


if __name__ == '__main__':

    flnm_m = 'Mesh_test.txt'

    num_nod, num_ele = getnum(flnm_m)

    data1 = getnods(flnm_m, num_nod)
    data2 = geteles(flnm_m, num_ele)
    
    data1[:, 2] = -data1[:, 2]

    count = len(data2)

    x = np.zeros(4)
    y = np.zeros(4)

    fig = plt.figure(figsize=(6, 3))

    for i in range(count):
        id1 = int(data2[i][1] - 1); id2 = int(data2[i][2] - 1)
        id3 = int(data2[i][3] - 1); id4 = int(data2[i][4] - 1)
        pml = data2[i][5]

        x = [data1[id1][1], data1[id2][1], data1[id3][1], data1[id4][1], data1[id1][1]]
        y = [data1[id1][2], data1[id2][2], data1[id3][2], data1[id4][2], data1[id1][2]]

        flg = i % 5

        if pml == 1:
            colr = (i + 1) / count
            colr = (0, 0, colr)
        else:
            colr = (1, 0, 0)

        plt.plot(x, y, color = colr, linewidth = 0.3)

        xx = np.average(x)
        yy = np.average(y)

        label = f'{i + 1}'

    plt.savefig('mesh.png', dpi = 500)
    
