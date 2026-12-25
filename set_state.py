"""
Write a chosen starting basis state into Quokka's state files.

Usage (from the folder that contains `quokka`):
    python3 set_state.py demo/5qubit.ini 00001

The bit string is written like show_state.py prints it:
qubit 4 on the LEFT, qubit 0 on the RIGHT.
    00001 -> qubit 0 = 1
    00011 -> qubit 0 = 1 and qubit 1 = 1

Then run Quokka with a config that has  skip_init_state=1
(e.g. demo/5qubit_keep.ini), so it starts from this state
instead of resetting everything to |00000>.
"""
import configparser
import os
import struct
import sys

if len(sys.argv) != 3:
    sys.exit("usage: python3 set_state.py <config.ini> <bits, e.g. 00001>")

cfg = configparser.ConfigParser()
cfg.read(sys.argv[1])
n = int(cfg["system"]["total_qbit"])
file_q = int(cfg["system"]["file_qbit"])
paths = [p.strip() for p in cfg["system"]["state_paths"].split(",")[: 1 << file_q]]

bits = sys.argv[2]
if len(bits) != n or any(b not in "01" for b in bits):
    sys.exit(f"bit string must be exactly {n} characters of 0/1, e.g. {'0' * (n - 1)}1")

index = int(bits, 2)
per_file = (1 << n) // len(paths)

for f, p in enumerate(paths):
    os.makedirs(os.path.dirname(p) or ".", exist_ok=True)
    with open(p, "wb") as fh:
        for i in range(per_file):
            amp = 1.0 if f * per_file + i == index else 0.0
            fh.write(struct.pack("dd", amp, 0.0))

print(f"start state set to |{bits}>  (index {index})")
