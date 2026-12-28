"""按正演配置生成两列 Ricker 震源时间函数，时间单位为秒。"""
import math
from pathlib import Path

INPUT = Path(__file__).resolve().parents[2] / "Input"
PI = math.pi

def Ricker(nT, Dt, F):
    T0 = 1.0 / F + 0.1
    T = Dt * nT
    Ft = (1.0 - 2.0*(PI*PI*F*F*(T-T0)*(T-T0))) * math.exp(
        -PI*PI*F*F*(T-T0)*(T-T0))
    return Ft

def main():
    config = (INPUT / "parameters_forward.config").read_text().splitlines()
    dt = float(config[1].split()[0])
    frequency = float(config[2].split()[0])
    arrivals = (INPUT / "arrival_p.txt").read_text().splitlines()
    duration = max(float(row.split()[2]) for row in arrivals if row.strip())
    if not all(math.isfinite(v) and v > 0 for v in (dt, frequency, duration)):
        raise ValueError("采样间隔、主频和时长必须为有限正数")

    # 一次覆盖最长测线（含终点），各源台对只读前 Nt 个样点。
    count = math.ceil(duration / dt) + 1
    path = INPUT / "pulse.txt"

    with path.open("w", encoding="ascii") as out:
        for i in range(count):
            out.write(f"{i * dt:.16e} {Ricker(i, dt, frequency):20.16e}\n")

    return dt, frequency

if __name__ == "__main__":
    main()
