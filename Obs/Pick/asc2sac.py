import numpy as np
import obspy
from obspy import Trace, Stream
from obspy.core import Stats

if __name__ == "__main__":
    numSource = 3
    numReceiver = 3
    for i in range(numSource):
        for j in range(numReceiver):

            path = f'../Receivers_obs/wave_s{i+1}_r{j+1}.txt'
            data = np.loadtxt(path)
            time = data[:, 0]          # 第一列：时间（秒）
            comp1 = data[:, 1]         # 第二列：分量1
            comp2 = data[:, 2]         # 第三列：分量2  

            # 2. 计算采样间隔（假设时间轴均匀）
            delta = np.mean(np.diff(time))   # 采样间隔（秒）
            npts = len(comp1)

            # 3. 创建 SAC 头段信息
            stats = Stats()
            stats.network = 'DD'       # 台网代码，根据需要修改
            stats.station = f'{j+1}'   # 台站名
            stats.channel = 'BHX'      # 分量代码，后面会改动
            stats.sampling_rate = 1.0 / delta
            stats.npts = npts
            stats.starttime = obspy.UTCDateTime(0) + time[0]  # 起始时刻（相对0秒）
            # 也可以不设置具体日期，直接用 1970-01-01 + time[0] 秒

            fileSac1 = f'./Data_Sac/S{i+1}_D{j+1}.BHX.sac'
            fileSac2 = f'./Data_Sac/S{i+1}_D{j+1}.BHZ.sac'

            # 4. 分量1 -> SAC
            tr1 = Trace(data=comp1, header=stats)
            tr1.write(fileSac1, format='SAC')

            # 5. 分量2 -> SAC
            stats.channel = 'BHZ'   # 假设第二分量为 BH2
            tr2 = Trace(data=comp2, header=stats)
            tr2.write(fileSac2, format='SAC')

            print(f"SAC 文件已生成：{fileSac1}, {fileSac2}")
