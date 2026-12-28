"""Adapt inversion inputs and outputs around the original Src_sfm4 solver."""
import os
import shutil
import subprocess
import sys
import time
import numpy as np
from build_topo_mesh import read_hybrid_parameters
from pathlib import Path
from tempfile import TemporaryDirectory

########################################################
HERE = Path(__file__).resolve().parent
CASE = HERE.parent.parent
INPUT = CASE / "Input"
OUTPUT = CASE / "Output"
PROFILE = OUTPUT / "Model/Profile2d"
MESH = OUTPUT / "Mesh"
NATIVE = HERE / "Src_sfm4/SFM2D"
########################################################

def pair_index(path):
    data = np.loadtxt(path, ndmin=2)
    result = {(int(r[0]), int(r[1])): r[2:] for r in data}
    if len(result) != len(data):
        raise ValueError(f"{path}: repeated source/receiver pair")
    return result


def forward_settings():
    path = INPUT / "parameters_forward.config"
    rows = [r.split("c:", 1)[0].split() for r in path.read_text().splitlines() if r.strip()]
    if len(rows) != 16 or any(not r for r in rows):
        raise ValueError(f"{path}: expected 16 rows in the existing inversion format")
    scalars = {k: rows[i][0] for k, i in (
        ("sem_order", 0), ("dt", 1), ("print_every", 3), ("snapshot_every", 4),
        ("snapshot_mode", 5), ("pml_vp", 6), ("pml_reflection", 9),
        ("sem_pml_tag", 10), ("sem_element_size", 11), ("sem_locator_subdiv", 12))}
    size = float(scalars["sem_element_size"])
    scalars.update(sem_pml_x=float(rows[7][0])*size, sem_pml_z=float(rows[8][0])*size,
                   moment_tensor_file=INPUT / rows[13][0])
    return scalars


def solve(run, cfg, name, adjoint=False):
    config = run / "parameters.config"
    config.write_text("".join(f"{k} = {v}\n" for k, v in cfg.items()), encoding="utf-8")
    env = dict(os.environ, SFM_CAPTURE_PREFIX=str(run / name))
    env.pop("SFM_CAPTURE_ADJOINT", None)
    env.pop("SFM_PULSE_ON_GRID", None)
    if adjoint:
        env["SFM_CAPTURE_ADJOINT"] = "1"
    elif cfg["source_time_file"] == INPUT / "pulse.txt":
        env["SFM_PULSE_ON_GRID"] = "1"
    # Native output paths are relative to this working directory.
    subprocess.run([str(NATIVE), str(config)], cwd=run / "Src", env=env, check=True)


def kernel(run, pair, dt, frames):
    nodes = np.loadtxt(run / "syn.nodes", ndmin=2)
    count = len(nodes)
    syn = np.memmap(run / "syn.bin", mode="r", dtype="=f4").reshape(frames, count)
    adj = np.memmap(run / "adj.bin", mode="r", dtype="=f4").reshape(frames, count)
    total = np.zeros(count)
    for i in range(frames):
        total += np.multiply(syn[i], adj[frames-1-i], dtype=np.float64)
    total *= 5*dt*nodes[:,2]
    if not np.isfinite(total).all():
        raise ValueError(f"{pair}: non-finite SFM4 kernel")
    out = OUTPUT / "Kernel" / f"Kernel_vel_s{pair[0]}_r{pair[1]}.dat"
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(out, np.column_stack((nodes[:,:2], total)), fmt="%.17g %.17g %.8e")


def run_pair(pair, duration, base, grid, geom, shot, receiver):
    ns, nr = pair
    label = f"s{ns}_r{nr}"
    interface, dx, dz, nx, deep, rows, order, pml, points = grid
    dt = float(base["dt"])
    frames = int((duration+1.e-10)/dt)//5
    if frames < 1:
        raise ValueError(f"{label}: duration is too short for kernel sampling")
    temp_dir = OUTPUT / "Tmp"
    temp_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f"sfm4-{label}-", dir=temp_dir) as temp:
        run = Path(temp)
        (run / "Src").mkdir()
        (run / "Output/Receivers").mkdir(parents=True)
        cfg = dict(base, model_width=geom[1], model_depth=geom[2], interface_z=interface,
                   duration=duration, fdm_dx=dx, fdm_dz=dz, exchange_rows=int(rows),
                   fdm_order=int(order), fdm_pml_layers=int(pml), pml_exchange_points=int(points),
                   sem_mesh_file=MESH / f"Mesh_{label}.txt", medium_file=run / "medium.txt",
                   source_count=1, receiver_count=1, source_file=run / "shot.txt",
                   receiver_file=run / "receiver.txt")

        # Only add the header required by native SFM4; preserve every material value.
        profile = PROFILE / f"profile2d_{label}.txt"
        xy = np.loadtxt(profile, usecols=(0,1), ndmin=2)
        with cfg["medium_file"].open("wb") as out, profile.open("rb") as data:
            out.write(f"{len(np.unique(xy[:,0]))} {len(np.unique(xy[:,1]))}\n".encode())
            shutil.copyfileobj(data, out)
        np.savetxt(cfg["source_file"], [shot[:2]], fmt="%.17g")
        np.savetxt(cfg["receiver_file"], [receiver[:2]], fmt="%.17g")
        solve(run, cfg, "syn")

        dest = OUTPUT / "Receivers_syn" / f"wave_{label}.txt"
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(run / "Output/Receivers/D1", dest)
        subprocess.run([sys.executable, "wave_window.py", str(dest), str(max(0.,duration-4.)), str(duration)],
                       cwd=HERE, check=True)
        subprocess.run([sys.executable, "source_time_adj.py", str(ns), str(nr), str(dt), str(duration)],
                       cwd=HERE, check=True)
        adj = np.loadtxt(OUTPUT / "Source_adj" / f"Source_time{label}.txt", ndmin=2)
        if len(adj) != int((duration+1.e-10)/dt):
            raise ValueError(f"{label}: inconsistent adjoint time series")
        # The data objective is inherited. Inject its vertical series through SFM4.
        # Use exact time indices, independent of rounding in the adjoint output file.
        cfg["source_time_file"] = run / "adj-time.txt"
        np.savetxt(cfg["source_time_file"], np.column_stack((dt*np.arange(len(adj)), adj[:,2])), fmt="%.17g")
        # Maintain the old SEM-side adjoint tensor/sign convention.
        tensor = np.loadtxt(cfg["moment_tensor_file"], skiprows=2)
        cfg["moment_tensor_file"] = run / "adj-tensor.txt"
        np.savetxt(cfg["moment_tensor_file"], -(tensor!=0).astype(int), fmt="%d", header="Adjoint\nTensor")
        np.savetxt(cfg["source_file"], [receiver[:2]], fmt="%.17g")
        np.savetxt(cfg["receiver_file"], [shot[:2]], fmt="%.17g")
        solve(run, cfg, "adj", adjoint=True)
        kernel(run, pair, dt, frames)


def main(rank, size):
    tables = {}
    base = forward_settings()
    hybrid = read_hybrid_parameters(INPUT / "parameters_hybrid.config")

    for key in ("source_time_file", "delta_file"):
        base[key] = INPUT / hybrid[key]
        if not base[key].is_file():
            if base[key] == INPUT / "pulse.txt":
                raise FileNotFoundError(f"Run pythonx {HERE.parent / 'Model/generate_pulse.py'} first")
            raise FileNotFoundError(f"copy the original Src_sfm4 {key} to {base[key]}")

    for key, filename in (
        ("arrival", INPUT / "arrival_p.txt"), ("grid", MESH / "hybrid_grid.txt"),
        ("geometry", MESH / "mesh_summary.txt"), ("shots", PROFILE / "source_new_2d.txt"),
        ("receivers", PROFILE / "receiver_new_2d.txt")):
        tables[key] = pair_index(filename)
    arrivals = list(tables["arrival"].items())
    q, r = divmod(len(arrivals),size)
    start = rank*q+min(rank,r)
    for pair, (duration,) in arrivals[start:start+q+(rank<r)]:
        # print(f"SFM4 rank {rank}: {pair}",flush=True)
        run_pair(pair, duration, base, *(tables[k][pair] for k in ("grid","geometry","shots","receivers")))

if __name__ == "__main__":

    main(*map(int, sys.argv[1:]))
