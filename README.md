# Quokka: Skip Chunks, Gate Cancellation, Gate Fusion and Qubit Reordering

This repository extends **Quokka**, a storage-based state-vector quantum circuit simulator by Nai-Wei Hsu (NTU, 2023). Original project: https://github.com/drazermega7203/Quokka

The work here is my M.Tech MTP project at IIT Ropar. It adds four optimisations that reduce how many times the full state vector must be read from and written back to storage. Each one can be turned on or off in the `.ini` file.

## What I added

| Feature | Config key | What it does |
|---|---|---|
| Skip chunks | `skip_chunks=1` | Skips reading chunks where a high control bit is 0. A diagonal gate on a high target reads only the chunk where the target is 1. |
| Gate cancellation | `gate_cancel=1` | Removes adjacent inverse pairs (H, X, Y, Z, CX, CY, CZ, CCX, SWAP, Phase(a)/Phase(-a), CPhase), looking back 256 gates. |
| Gate fusion | `gate_fusion=1` | Runs consecutive chunk-local gates in one pass over the state. |
| Qubit reordering | `qubit_reorder=1` | Maps logical to physical qubits, inserts SWAPs so that frequently used high qubits move into chunk positions, and restores the mapping at the end. Tunable with `reorder_window` and `reorder_min_gain`. |

Source files: `cancel.c`, `fusion.c`, `reorder.c`, plus changes in `gate.c`, `init.c` and `common.c`.

## Results

Pass counts are measured with the `[io]` and `[fusion]` output lines.

| Circuit | Baseline | With my feature | Feature |
|---|---|---|---|
| `H.txt` (10 H gates) | 10 passes | 1 pass | Fusion |
| `H.txt` | 10 passes | 0 passes | Cancellation (H·H = I) |
| `skip_test.txt` (H on q19 + 10 CNOTs controlled by q19) | 11 data reads | 6 data reads (45% less) | Skip chunks |
| `mixed.txt` (12 gates) | 12 passes | 4 passes | Fusion + reordering |

For `mixed.txt`, the state file has the same md5sum (`c8c4c457...`) with every feature combination, so the optimisations do not change the result.

Timings on a laptop varied between runs. Across runs, `mixed.txt` went from about 77 ms to between 33 and 42 ms. Pass counts are the more reliable measure.

## Build and run

```bash
make
./quokka [CONFIG_FILE]     # [confirm the exact command for your build]
```

Example configs are in `ini/`: `1_skip.ini`, `1_cancel.ini`, `1_fusion.ini`, `1_reorder.ini`, `1_all.ini`. Example circuits are in `circuit/` and `demo/`.

To check a state file: `python3 show_state.py`.

## Verification

- Output amplitudes checked against Qulacs (work in progress; see `correctness/`).
- Gate-level tests in `correctness/`.

## Credit

The base simulator, storage layout and chunk design are from Nai-Wei Hsu's Quokka. The optimisations listed above are my work. The SnuQS paper (Park et al., ICS 2022) inspired the skip-chunk and reordering ideas; no SnuQS code was used.

## Author

Devasari Teja, M.Tech (CSE), IIT Ropar. Supervisor: Dr. Neeraj Goel.
