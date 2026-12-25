"""
CX (CNOT) correctness test for Quokka, checked against a NumPy reference.
No Qiskit needed.

Run from the src/ folder after `make`:
    python3 correctness/cx_test.py                 # your 5-qubit layout
    python3 correctness/cx_test.py --all-layouts   # also other file/chunk splits

Tests
  1. Bell test   : for every (control, target) pair:  H(c), CX(c, t)
                   expected: amplitude 1/sqrt2 at |0..0> and at |bit c, bit t set>
  2. Random test : random circuits of H and CX gates (states with many
                   different amplitudes and signs), compared amplitude by amplitude
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QUOKKA = os.path.join(HERE, "..", "quokka")
TOL = 1e-9


# ---------------- NumPy reference (qubit 0 = least significant bit) -------------
def ref_run(n, gates):
    psi = np.zeros(1 << n, dtype=np.complex128)
    psi[0] = 1.0
    idx = np.arange(1 << n)
    for g in gates:
        if g[0] == "h":
            q = g[1]
            lo = idx[(idx >> q) & 1 == 0]
            hi = lo | (1 << q)
            a, b = psi[lo].copy(), psi[hi].copy()
            psi[lo] = (a + b) / np.sqrt(2)
            psi[hi] = (a - b) / np.sqrt(2)
        else:  # ("cx", c, t)
            c, t = g[1], g[2]
            lo = idx[((idx >> c) & 1 == 1) & ((idx >> t) & 1 == 0)]
            hi = lo | (1 << t)
            psi[lo], psi[hi] = psi[hi].copy(), psi[lo].copy()
    return psi


# ---------------- run Quokka ----------------------------------------------------
def quokka_run(n, file_q, local_q, gates, workdir):
    nfile = 1 << file_q
    paths = [os.path.join(workdir, "state", f"path{i+1}") for i in range(nfile)]
    ini = os.path.join(workdir, "test.ini")
    cir = os.path.join(workdir, "cir.txt")
    with open(ini, "w") as f:
        f.write("[system]\n")
        f.write(f"total_qbit={n}\nfile_qbit={file_q}\nlocal_qbit={local_q}\n")
        f.write("max_path=260\nmax_depth=1000\nis_density=0\n")
        f.write("state_paths=" + ",".join(paths) + "\n")
    with open(cir, "w") as f:
        f.write(f"{len(gates)}\n")
        for g in gates:
            if g[0] == "h":
                f.write(f"0 0 1 0  {g[1]}\n")
            else:
                f.write(f"8 1 1 0  {g[1]} {g[2]}\n")
    r = subprocess.run([QUOKKA, "-c", cir, "-i", ini], cwd=workdir,
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stdout + r.stderr)
    return np.concatenate([np.fromfile(p, dtype=np.complex128) for p in paths])


def check(n, file_q, local_q, gates, workdir):
    got = quokka_run(n, file_q, local_q, gates, workdir)
    exp = ref_run(n, gates)
    return np.max(np.abs(got - exp))


def qubit_type(q, n, file_q, local_q):
    if q >= n - file_q:
        return "file"
    if q < local_q:
        return "chunk"
    return "middle"


def run_layout(n, file_q, local_q, n_random, verbose):
    print(f"\n=== N={n}, file_qbit={file_q}, local_qbit={local_q} ===")
    print("    types: " + ", ".join(f"q{q}={qubit_type(q, n, file_q, local_q)}"
                                    for q in reversed(range(n))))
    ok = True
    with tempfile.TemporaryDirectory() as wd:
        # 1. Bell test for every ordered (control, target) pair
        bell_fail = 0
        for c in range(n):
            for t in range(n):
                if c == t:
                    continue
                err = check(n, file_q, local_q, [("h", c), ("cx", c, t)], wd)
                tag = f"{qubit_type(c, n, file_q, local_q)}->{qubit_type(t, n, file_q, local_q)}"
                if err > TOL:
                    bell_fail += 1
                    print(f"  [FAIL] Bell CX({c},{t}) [{tag}]  max err = {err:.2e}")
                elif verbose:
                    print(f"  [ok]   Bell CX({c},{t}) [{tag}]")
        pairs = n * (n - 1)
        print(f"  Bell test  : {pairs - bell_fail}/{pairs} control/target pairs pass")
        ok &= bell_fail == 0

        # 2. random H + CX circuits
        rng = random.Random(1234 + 100 * n + 10 * file_q + local_q)
        rand_fail, worst = 0, 0.0
        for _ in range(n_random):
            gates = []
            for _ in range(rng.randint(10, 40)):
                if rng.random() < 0.4:
                    gates.append(("h", rng.randrange(n)))
                else:
                    c, t = rng.sample(range(n), 2)
                    gates.append(("cx", c, t))
            err = check(n, file_q, local_q, gates, wd)
            worst = max(worst, err)
            if err > TOL:
                rand_fail += 1
        print(f"  Random test: {n_random - rand_fail}/{n_random} circuits pass "
              f"(worst error {worst:.1e})")
        ok &= rand_fail == 0
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-layouts", action="store_true",
                    help="also test other file_qbit/local_qbit splits")
    ap.add_argument("--random", type=int, default=50, help="random circuits per layout")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    if not os.path.exists(QUOKKA):
        sys.exit("quokka binary not found - run `make` in src/ first")

    layouts = [(5, 1, 2)]  # your 5qubit.ini
    if args.all_layouts:
        layouts += [(5, 2, 1), (5, 1, 4), (5, 2, 3), (5, 3, 1), (6, 2, 2), (8, 3, 3)]

    results = [run_layout(n, f, l, args.random, args.verbose) for n, f, l in layouts]
    print("\n[PASS] CX matches NumPy under 1e-9 on all layouts" if all(results)
          else "\n[FAIL] see above")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
