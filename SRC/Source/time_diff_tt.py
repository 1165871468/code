#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import sys
import numpy as np
from scipy.signal import correlate, correlation_lags

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "SRC" / "Model"))
from read_file import read_inversion_config3d

# ===================== 参数 =====================
CONFIG_FILE = ROOT / "Input/parameters_inversion3d.config"

ARRIVAL_FILE = ROOT / "Input/arrival_p.txt"
OBS_ROOT = ROOT / "Obs/Receivers_obs"
SYN_ROOT = ROOT / "Output/Receivers_syn"

ERROR_FILE = ROOT / "Output/Error/Error.txt"
SHIFT_FILE = ROOT / "Output/Error/Error_1.txt"
# ===============================================



def read_inversion_parameters(filename):
    config = read_inversion_config3d(filename)
    return config.cross_correlation_window, config.min_waveform_cc


def read_waveform(filename, component):
    """读取三列波形文件：第1列时间，第2列X，第3列Z。"""
    filename = Path(filename)

    if not filename.is_file():
        raise FileNotFoundError(f"cannot open waveform file: {filename}")

    data = np.loadtxt(filename, dtype=float, ndmin=2)

    if data.shape[0] < 3:
        raise ValueError(f"insufficient data in {filename}: {data.shape[0]} rows")

    if data.shape[1] < 3:
        raise ValueError(f"{filename} must contain at least 3 columns")

    if component not in (1, 2):
        raise ValueError("component must be 1 (X) or 2 (Z)")

    time_axis = data[:, 0]
    amplitude = data[:, component]

    if np.any(np.diff(time_axis) <= 0.0):
        raise ValueError(f"time column is not strictly increasing: {filename}")

    if not np.all(np.isfinite(time_axis)) or not np.all(np.isfinite(amplitude)):
        raise ValueError(f"{filename} contains NaN or Inf")

    return time_axis, amplitude


def cross_correlation(file_obs, file_syn, t_start, t_end, component):
    """
    计算观测波形和合成波形的互相关时间差。

    前提：
        1. Obs 与 Syn 使用完全相同的时间轴和采样率；
        2. 输入波形已经完成所需的 taper / window 处理；
        3. 此处不再重复 taper、不做振幅归一化、不做插值重采样。
    """
    if component not in (1, 2):
        raise ValueError("component must be 1 (X) or 2 (Z)")

    if t_end <= t_start:
        raise ValueError("invalid cross-correlation window")

    t_obs, y_obs_all = read_waveform(file_obs, component)
    t_syn, y_syn_all = read_waveform(file_syn, component)

    if t_obs.shape != t_syn.shape or not np.allclose(
        t_obs, t_syn, rtol=1.0e-10, atol=1.0e-12
    ):
        raise ValueError("Obs and Syn time axes are inconsistent")

    if t_start < t_obs[0] or t_end > t_obs[-1]:
        raise ValueError(
            f"window [{t_start:.6f}, {t_end:.6f}] is outside waveform range "
            f"[{t_obs[0]:.6f}, {t_obs[-1]:.6f}]"
        )

    dt_array = np.diff(t_obs)
    delta = float(np.median(dt_array))

    if delta <= 0.0:
        raise ValueError("invalid sampling interval")

    if not np.allclose(dt_array, delta, rtol=1.0e-10, atol=1.0e-12):
        raise ValueError("waveform sampling is not uniform")

    mask = (t_obs >= t_start) & (t_obs <= t_end)
    y_obs = y_obs_all[mask]
    y_syn = y_syn_all[mask]

    if y_obs.size < 2:
        raise ValueError("too few samples inside cross-correlation window")

    corr = correlate(y_syn, y_obs, mode="full", method="auto")
    lags = correlation_lags(y_syn.size, y_obs.size, mode="full")

    best_index = int(np.argmax(corr))
    best_shift = int(lags[best_index])
    max_corr = float(corr[best_index])

    norm = float(np.linalg.norm(y_obs) * np.linalg.norm(y_syn))
    coeff = 0.0 if norm == 0.0 else max_corr / norm

    time_shift = -best_shift * delta

    return float(time_shift), float(coeff)


def load_arrival_file(filename):
    filename = Path(filename)

    if not filename.is_file():
        raise FileNotFoundError(f"cannot open arrival file: {filename}")

    data = np.loadtxt(filename)

    if data.ndim == 1:
        data = data.reshape(1, -1)

    if data.shape[1] < 3:
        raise ValueError(f"{filename} must contain at least 3 columns")

    return data[:, :3]


def main():
    cross_correlation_window_len, cc_threshold = read_inversion_parameters(
        CONFIG_FILE
    )

    arrival_data = load_arrival_file(ARRIVAL_FILE)

    ERROR_FILE.parent.mkdir(parents=True, exist_ok=True)
    SHIFT_FILE.parent.mkdir(parents=True, exist_ok=True)

    accepted_count = 0
    processed_count = 0

    print(f"cross-correlation window = {cross_correlation_window_len:.6f} s")
    print(f"CC threshold             = {cc_threshold:.6f}")

    # time.sleep(1000)

    with ERROR_FILE.open("w", encoding="utf-8") as fout_error, \
         SHIFT_FILE.open("w", encoding="utf-8") as fout_shift:

        for row in arrival_data:
            ns = int(row[0])
            nr = int(row[1])
            arrival_time = float(row[2])

            file_obs = OBS_ROOT / f"wave_s{ns}_r{nr}.txt"
            file_syn = SYN_ROOT / f"wave_s{ns}_r{nr}.txt"

            # file_obs = OBS_ROOT / f"wave_s{ns}_r{nr}_win.txt"
            # file_syn = SYN_ROOT / f"wave_s{ns}_r{nr}_win.txt"

            win_start = max(0.0, arrival_time - cross_correlation_window_len)
            win_end = arrival_time

            try:
                time_x, ratio_x = cross_correlation(file_obs, file_syn, win_start, win_end, component=1)
                time_z, ratio_z = cross_correlation(file_obs, file_syn, win_start, win_end, component=2)

            except (FileNotFoundError, ValueError) as exc:
                # 批处理中单个文件有问题时跳过，而不是终止全部计算
                print(f"Skip Ns={ns} Nr={nr}: {exc}")
                continue

            error = 0.5 * time_z**2
            error = time_z

            if ratio_z >= cc_threshold:
                fout_error.write(
                    f"{ns:d} {nr:5d} {error:20.12e} {ratio_z:15.4e}\n"
                )
                accepted_count += 1

            fout_shift.write(
                f"{ns:d} {nr:5d} {time_z:20.12e} {ratio_z:15.4e}\n"
            )

            processed_count += 1

    print(
        f"total={arrival_data.shape[0]} "
        f"processed={processed_count} "
        f"accepted={accepted_count}",
        flush=True,
    )
    if accepted_count == 0 or ERROR_FILE.stat().st_size == 0:
        raise SystemExit(
            f"time_diff_tt.py: {ERROR_FILE} 为空，无有效走时记录，停止反演。"
            f"请检查波形、时间窗及互相关阈值（CC >= {cc_threshold:g}）。"
        )


if __name__ == "__main__":
    main()
