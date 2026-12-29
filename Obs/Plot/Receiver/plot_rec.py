import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator # 引入自动次刻度定位器

# 你的归一化函数保留不变
def Max_min_normal(arr):
    min_v = np.min(arr)
    max_v = np.max(arr)
    return (arr - min_v) / (max_v - min_v)

def Max_min_normal2(min_v, max_v, arr):
    return (arr - min_v) / (max_v - min_v)

if __name__ == '__main__':

    Ns = 9
    num_rec = 9

    for j in range(1, Ns + 1):
        # 注意：如果你是为了对比两个不同文件夹的数据，请把下一行的 `path2 = path1` 删掉！
        # 否则你画出来的 Syn 和 Obs 是完全一样的同一个文件的数据。
        path1 = f'../../Output/Receivers_obs/'
        path2 = f'../../../Output/Receivers_syn/'
        #path2 = f'../../Obs/Receivers_syn_1/wave_s{j}'
        # path2 = path1

        for i in range(1, num_rec + 1):
            filnm1 = f'{path1}wave_s{j}_r{i}.txt'
            filnm2 = f'{path1}wave_s{j}_r{i}_win.txt'
            
            print(filnm1)
            
            try:
                data1 = np.loadtxt(filnm1)
                data2 = np.loadtxt(filnm2)
            except FileNotFoundError as e:
                print(f"找不到文件，跳过: {e}")
                continue

            # 提取数据 (通常第一列是时间 t，第二列是振幅/位移)
            x1, y1, z1 = data1[:, 0], data1[:, 1], data1[:, 2]
            x2, y2, z2 = data2[:, 0], data2[:, 1], data2[:, 2]

            # 使用更标准的面向对象绘图方式
            fig, ax = plt.subplots(figsize=(8, 6)) 
            
            ax.plot(x1, z1, color='red', label='Syn', linewidth=1.5, linestyle='-')
            # 增加一点 alpha 透明度，如果两条线重合可以看出来
            ax.plot(x2, z2, color='green', label='Obs', linewidth=1.5, linestyle='--', alpha=0.8)
            
            # --- 【修复刻度问题的核心】 ---
            # 移除硬编码的 MultipleLocator，让 matplotlib 自动寻找最合适的主刻度
            # 同时开启智能的次要刻度 (Minor Ticks)
            ax.xaxis.set_minor_locator(AutoMinorLocator())
            ax.yaxis.set_minor_locator(AutoMinorLocator())

            # 分别设置主网格和次网格的样式，更有层次感
            ax.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.7)
            ax.grid(True, which='minor', linestyle=':', linewidth=0.3, alpha=0.4)
            
            ax.legend(loc='best', fontsize=10)
            
            # 如果横坐标其实是时间，建议改成 'Time (s)'
            ax.set_xlabel('Time (s) or X Position', fontsize=12) 
            ax.set_ylabel('Amplitude or Z Position', fontsize=12)
            ax.set_title(f'Source {j} - Receiver {i}', fontsize=14)

            p_name = f's{j}_r{i}.png'
            # 将 dpi 提升到 100，真正实现高清保存
            fig.savefig(p_name, dpi=100, bbox_inches='tight')  
            plt.close(fig) # 关闭当前画布，释放内存
