"""
Correctness test for ALL Quokka gates, checked against an independent
NumPy reference (no Qiskit needed).

Run from the folder that contains `quokka`:
    python3 correctness/gates_test.py                # your 5-qubit layout
    python3 correctness/gates_test.py --all-layouts  # more file/chunk splits

Tests
  1. every gate on every qubit (and every control/target combination),
     applied to a "generic" starting state so nothing cancels by accident
  2. random circuits mixing all gates
"""
import argparse
import itertools
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FUSION = 0   # set by --fusion
REORDER = 0  # set by --reorder
WINDOW = 100 # set by --window
DIRECT = 0   # direct_io
SKIP = 0     # --skip   : skip_chunks
CANCEL = 0   # --cancel : gate_cancel
QUOKKA = os.path.join(HERE, "..", "quokka")
TOL = 1e-9
s2 = 1 / np.sqrt(2)

FIXED = {  # opcode: (name, 2x2 matrix)
    0: ("H", np.array([[s2, s2], [s2, -s2]])),
    1: ("S", np.array([[1, 0], [0, 1j]])),
    2: ("T", np.array([[1, 0], [0, np.exp(1j * np.pi / 4)]])),
    3: ("X", np.array([[0, 1], [1, 0]])),
    4: ("Y", np.array([[0, -1j], [1j, 0]])),
    5: ("Z", np.array([[1, 0], [0, -1]])),
    8: ("CX", np.array([[0, 1], [1, 0]])),
    9: ("CY", np.array([[0, -1j], [1j, 0]])),
    10: ("CZ", np.array([[1, 0], [0, -1]])),
    14: ("CCX", np.array([[0, 1], [1, 0]])),
}
NCTRL = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 0, 7: 0,
         8: 1, 9: 1, 10: 1, 11: 1, 12: 1, 13: 0, 14: 2}
NAMES = {**{k: v[0] for k, v in FIXED.items()}, 6: "Phase", 7: "U1",
         11: "CPhase", 12: "CU1", 13: "SWAP"}


def random_unitary(rng):
    z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))


# ---------------- a gate = (op, ctrls, targs, matrix) -----------------------
def line(g):
    op, ctrls, targs, m = g
    qs = " ".join(map(str, ctrls + targs))
    if op in (6, 11):
        return f"{op} {len(ctrls)} 1 1  {qs} {m:.17g} 0"
    if op in (7, 12):
        re = " ".join(f"{x.real:.17g}" for x in m.reshape(-1))
        im = " ".join(f"{x.imag:.17g}" for x in m.reshape(-1))
        return f"{op} {len(ctrls)} 1 4  {qs} {re} {im}"
    return f"{op} {len(ctrls)} {len(targs)} 0  {qs}"


def matrix_of(g):
    op, _, _, m = g
    if op in FIXED:
        return FIXED[op][1]
    if op in (6, 11):
        return np.array([[1, 0], [0, np.exp(1j * m)]])
    return m


# ---------------- independent NumPy reference (tensor axes) -----------------
def ref_run(n, gates, psi0):
    psi = psi0.reshape([2] * n).copy()    # axis k  <->  qubit n-1-k
    ax = lambda q: n - 1 - q
    for g in gates:
        op, ctrls, targs, _ = g
        if op == 13:                          # SWAP
            psi = np.swapaxes(psi, ax(targs[0]), ax(targs[1]))
            continue
        idx = [slice(None)] * n
        for c in ctrls:
            idx[ax(c)] = 1                    # only where every control is 1
        idx = tuple(idx)
        sub = psi[idx]
        t_axis = ax(targs[0]) - sum(1 for c in ctrls if ax(c) < ax(targs[0]))
        sub = np.moveaxis(np.tensordot(matrix_of(g), sub, axes=([1], [t_axis])), 0, t_axis)
        psi[idx] = sub
    return psi.reshape(-1)


# ---------------- run Quokka ----------------------------------------------
def quokka_run(n, file_q, local_q, gates, psi0, wd):
    nfile = 1 << file_q
    paths = [os.path.join(wd, "state", f"path{i+1}") for i in range(nfile)]
    os.makedirs(os.path.join(wd, "state"), exist_ok=True)
    per = (1 << n) // nfile
    for i, p in enumerate(paths):                  # write starting state
        psi0[i * per:(i + 1) * per].astype(np.complex128).tofile(p)
    ini, cir = os.path.join(wd, "t.ini"), os.path.join(wd, "c.txt")
    with open(ini, "w") as f:
        f.write(f"[system]\ntotal_qbit={n}\nfile_qbit={file_q}\nlocal_qbit={local_q}\n"
                f"max_path=260\nmax_depth=1000\nis_density=0\nskip_init_state=1\ngate_fusion={FUSION}\n"
                f"qubit_reorder={REORDER}\nreorder_window={WINDOW}\ndirect_io={DIRECT}\n"
                f"skip_chunks={SKIP}\ngate_cancel={CANCEL}\n"
                f"state_paths={','.join(paths)}\n")
    with open(cir, "w") as f:
        f.write(f"{len(gates)}\n" + "".join(line(g) + "\n" for g in gates))
    r = subprocess.run([QUOKKA, "-c", cir, "-i", ini], cwd=wd, capture_output=True, text=True)
    if r.returncode != 0 or "Total" not in r.stdout:
        raise RuntimeError(r.stdout + r.stderr)
    return np.concatenate([np.fromfile(p, dtype=np.complex128) for p in paths])


def generic_state(n, rng):
    v = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
    return v / np.linalg.norm(v)


def kind(q, n, fq, lq):
    return "file" if q >= n - fq else ("chunk" if q < lq else "middle")


def run_layout(n, fq, lq, n_random, rng, max_pairs=None):
    print(f"\n=== N={n}, file_qbit={fq}, local_qbit={lq} ===")
    print("    " + ", ".join(f"q{q}={kind(q, n, fq, lq)}" for q in reversed(range(n))))
    ok = True
    with tempfile.TemporaryDirectory() as wd:
        psi0 = generic_state(n, rng)
        stats = {}
        for op in range(15):
            nc = NCTRL[op]
            if op == 13:
                combos = [((), (a, b)) for a, b in itertools.permutations(range(n), 2)]
            else:
                combos = [(cs, (t,)) for cs in itertools.permutations(range(n), nc)
                          for t in range(n) if t not in cs]
                if op == 14:  # order of the two controls doesn't matter
                    combos = [c for c in combos if c[0][0] < c[0][1]]
            if max_pairs and len(combos) > max_pairs:
                combos = rng.permutation(np.array(combos, dtype=object))[:max_pairs].tolist()
            fails = 0
            for cs, ts in combos:
                m = rng.uniform(-np.pi, np.pi) if op in (6, 11) else (
                    random_unitary(rng) if op in (7, 12) else None)
                g = (op, list(cs), list(ts), m)
                err = np.max(abs(quokka_run(n, fq, lq, [g], psi0, wd) - ref_run(n, [g], psi0)))
                if err > TOL:
                    fails += 1
                    print(f"  [FAIL] {line(g)[:40]}  err={err:.1e}")
            stats[NAMES[op]] = (len(combos) - fails, len(combos))
            ok &= fails == 0
        print("  single gates: " + "  ".join(f"{k} {a}/{b}" for k, (a, b) in stats.items()))

        fails, worst = 0, 0.0
        for _ in range(n_random):
            gates = []
            for _ in range(rng.integers(10, 30)):
                op = int(rng.integers(0, 15))
                if op == 13:
                    gates.append((13, [], [int(x) for x in rng.choice(n, 2, replace=False)], None))
                    continue
                qs = [int(x) for x in rng.choice(n, NCTRL[op] + 1, replace=False)]
                m = rng.uniform(-np.pi, np.pi) if op in (6, 11) else (
                    random_unitary(rng) if op in (7, 12) else None)
                gates.append((op, qs[:-1], qs[-1:], m))
            err = np.max(abs(quokka_run(n, fq, lq, gates, psi0, wd) - ref_run(n, gates, psi0)))
            worst = max(worst, err)
            fails += err > TOL
        print(f"  random circuits: {n_random - fails}/{n_random} pass (worst error {worst:.1e})")
        ok &= fails == 0
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-layouts", action="store_true")
    ap.add_argument("--random", type=int, default=30)
    ap.add_argument("--fusion", action="store_true", help="run Quokka with gate_fusion=1")
    ap.add_argument("--reorder", action="store_true", help="also qubit_reorder=1")
    ap.add_argument("--window", type=int, default=100, help="reorder_window")
    ap.add_argument("--skip", action="store_true", help="skip_chunks=1")
    ap.add_argument("--cancel", action="store_true", help="gate_cancel=1")
    a = ap.parse_args()
    global FUSION, REORDER, WINDOW, SKIP, CANCEL
    SKIP = 1 if a.skip else 0
    CANCEL = 1 if a.cancel else 0
    FUSION = 1 if (a.fusion or a.reorder) else 0
    REORDER = 1 if a.reorder else 0
    WINDOW = a.window
    print("gate_fusion =", FUSION, " qubit_reorder =", REORDER, " window =", WINDOW, " skip_chunks =", SKIP, " gate_cancel =", CANCEL)
    if not os.path.exists(QUOKKA):
        sys.exit("quokka binary not found - run `make` first")
    rng = np.random.default_rng(7)
    layouts = [(5, 1, 2)]
    if a.all_layouts:
        layouts += [(5, 2, 1), (5, 1, 4), (5, 2, 3), (5, 3, 1), (6, 2, 2), (7, 3, 2)]
    res = [run_layout(n, f, l, a.random, rng) for n, f, l in layouts]
    print("\n[PASS] all gates match NumPy under 1e-9" if all(res) else "\n[FAIL] see above")
    sys.exit(0 if all(res) else 1)


if __name__ == "__main__":
    main()
