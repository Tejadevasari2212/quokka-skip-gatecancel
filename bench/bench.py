"""
Benchmark: original Quokka vs gate fusion vs gate fusion + qubit reordering.

  original : gate_fusion=0, qubit_reorder=0  (exactly the original behaviour)
  fusion   : gate_fusion=1
  reorder  : gate_fusion=1, qubit_reorder=1

Run from the folder that contains `quokka`:
    python3 bench/bench.py                 # 20 and 22 qubits (quick)
    python3 bench/bench.py --qubits 20 24  # choose sizes yourself

Needs free disk space of about 16 bytes x 2^N  (24 qubits = 256 MB).
Each case is run --reps times and the fastest run is reported
(Quokka's own "Total" time = gate execution only).

Add --direct-io 1 to bypass the RAM cache so every pass really goes to the
disk (the out-of-core case Quokka is designed for).

Circuits
  demo_H   : 10 x H on qubit 0 (the original Quokka demo circuit)
  layers   : 5 layers of [H on every qubit + CZ chain] - a typical "random circuit" pattern
  random   : 200 random gates on random qubits
  qft      : quantum Fourier transform (authors' generator, qasm/circuit_generator.py)
"""
import argparse
import importlib.util
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
QUOKKA = os.path.join(ROOT, "quokka")
WORK = os.path.join(HERE, "work")


def load_generator():
    spec = importlib.util.spec_from_file_location(
        "circuit_generator", os.path.join(ROOT, "qasm", "circuit_generator.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def c_demo_H(n, rng):
    return ["0 0 1 0  0"] * 10


def c_layers(n, rng):
    lines = []
    for _ in range(5):
        lines += [f"0 0 1 0  {q}" for q in range(n)]
        lines += [f"10 1 1 0  {q} {q+1}" for q in range(n - 1)]
    return lines


def c_random(n, rng):
    lines = []
    for _ in range(200):
        op = int(rng.choice([0, 1, 2, 3, 5, 6, 8, 10, 11]))
        if op in (8, 10, 11):
            c, t = (int(x) for x in rng.choice(n, 2, replace=False))
            lines.append(f"{op} 1 1 1  {c} {t} {rng.uniform(-3,3):.6f} 0" if op == 11
                         else f"{op} 1 1 0  {c} {t}")
        else:
            q = int(rng.integers(n))
            lines.append(f"6 0 1 1  {q} {rng.uniform(-3,3):.6f} 0" if op == 6 else f"{op} 0 1 0  {q}")
    return lines


def c_qft(n, rng):
    cg = load_generator()
    c = cg.get_circuit()
    cg.qft(c, 0, n - 1)
    return [l.strip() for l in c]


CIRCUITS = {"demo_H": c_demo_H, "layers": c_layers, "random": c_random, "qft": c_qft}


def run(n, file_q, local_q, lines, fusion, reorder=0, window=30, direct=0):
    os.makedirs(WORK, exist_ok=True)
    paths = [os.path.join(WORK, "state", f"p{i}") for i in range(1 << file_q)]
    ini, cir = os.path.join(WORK, "b.ini"), os.path.join(WORK, "b.txt")
    with open(ini, "w") as f:
        f.write(f"[system]\ntotal_qbit={n}\nfile_qbit={file_q}\nlocal_qbit={local_q}\n"
                f"max_path=260\nmax_depth=100000\nis_density=0\ngate_fusion={fusion}\n"
                f"qubit_reorder={reorder}\nreorder_window={window}\ndirect_io={direct}\n"
                f"state_paths={','.join(paths)}\n")
    with open(cir, "w") as f:
        f.write(f"{len(lines)}\n" + "\n".join(lines) + "\n")
    out = subprocess.run([QUOKKA, "-c", cir, "-i", ini], cwd=WORK,
                         capture_output=True, text=True).stdout
    t = re.search(r"Total: (\d+)", out)
    p = re.search(r"passes over state: (\d+)(?: -> (\d+))?", out)
    if not t:
        sys.exit("quokka failed:\n" + out)
    passes = int(p.group(2) or p.group(1))
    state = np.concatenate([np.fromfile(x, dtype=np.complex128) for x in paths])
    return int(t.group(1)) / 1e6, passes, state


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qubits", type=int, nargs="+", default=[20, 22])
    ap.add_argument("--file-qbit", type=int, default=3)
    ap.add_argument("--local-qbit", type=int, default=12)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--window", type=int, default=30, help="reorder_window")
    ap.add_argument("--direct-io", type=int, default=0, help="1 = bypass the RAM cache (real disk I/O)")
    ap.add_argument("--circuits", nargs="+", default=list(CIRCUITS))
    a = ap.parse_args()
    if not os.path.exists(QUOKKA):
        sys.exit("quokka binary not found - run `make` first")

    print(f"file_qbit={a.file_qbit}, local_qbit={a.local_qbit}, reorder_window={a.window}, "
          f"direct_io={a.direct_io}, "
          f"best of {a.reps} runs\n")
    print(f"{'circuit':8} {'N':>3} {'gates':>5} | {'passes: orig  fus  reo':>22} | "
          f"{'time (s): orig':>14} {'fusion':>8} {'reorder':>8} | {'speedup: fus':>12} {'reo':>6} | same")
    print("-" * 104)
    modes = [(0, 0), (1, 0), (1, 1)]
    for n in a.qubits:
        for name in a.circuits:
            lines = CIRCUITS[name](n, np.random.default_rng(n))
            res = []
            for fu, ro in modes:
                best, passes, state = None, None, None
                for _ in range(a.reps):
                    t, passes, state = run(n, a.file_qbit, a.local_qbit, lines, fu, ro, a.window, a.direct_io)
                    best = t if best is None else min(best, t)
                res.append((best, passes, state))
            same = all(np.array_equal(res[0][2].view(np.uint8), r[2].view(np.uint8)) for r in res[1:])
            print(f"{name:8} {n:>3} {len(lines):>5} | {res[0][1]:>11} {res[1][1]:>4} {res[2][1]:>4} | "
                  f"{res[0][0]:>14.3f} {res[1][0]:>8.3f} {res[2][0]:>8.3f} | "
                  f"{res[0][0]/res[1][0]:>11.2f}x {res[0][0]/res[2][0]:>5.2f}x | {'yes' if same else 'NO'}")
    shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    main()
