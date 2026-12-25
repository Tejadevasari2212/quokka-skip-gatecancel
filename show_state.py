"""
Print the state vector that Quokka wrote to disk.

Usage (from the folder that contains `quokka`):
    python3 show_state.py demo/5qubit.ini          # only non-zero amplitudes
    python3 show_state.py demo/5qubit.ini --all    # every amplitude
"""
import configparser
import math
import struct
import sys

if len(sys.argv) < 2:
    sys.exit("usage: python3 show_state.py <config.ini> [--all]")

cfg = configparser.ConfigParser()
cfg.read(sys.argv[1])
n = int(cfg["system"]["total_qbit"])
file_q = int(cfg["system"]["file_qbit"])
paths = cfg["system"]["state_paths"].split(",")[: 1 << file_q]
show_all = "--all" in sys.argv

amps = []
for p in paths:
    with open(p.strip(), "rb") as f:
        data = f.read()
    for i in range(0, len(data), 16):
        amps.append(struct.unpack_from("dd", data, i))

print(f"{n} qubits, {len(amps)} amplitudes  (qubit 0 = rightmost bit)\n")
print(f"{'basis state':>13}   {'amplitude':>28}   probability")
total = 0.0
for i, (re, im) in enumerate(amps):
    prob = re * re + im * im
    total += prob
    if show_all or prob > 1e-12:
        print(f"|{i:0{n}b}> ({i:3d})   {re:+.9f} {im:+.9f}i   {prob:.6f}")
print(f"\ntotal probability = {total:.12f}")
