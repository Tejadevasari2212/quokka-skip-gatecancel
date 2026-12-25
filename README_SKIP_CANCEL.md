# Skipping unaffected chunks and gate cancellation

Two simple optimizations added on top of gate fusion and qubit reordering.
Each one has its own switch in the .ini file (default 0 = off):

    skip_chunks=1     # do not read/write chunks a gate cannot change
    gate_cancel=1     # remove gate pairs that undo each other

ini/1_all.ini switches on everything (fusion, reorder, skip, cancel);
ini/1_all_direct.ini does the same with direct I/O.

Quokka now also prints how much data it read, which is the fairest
measure of I/O work:

    [io]: data read = 171.00 x state size

## 1. Skipping unaffected chunks
The high bits (bit >= local_qbit) of the amplitude index are the same for
every amplitude in a chunk. So:
- Controlled gate with a high control (CX, CY, CZ, CPhase, CU1, CCX):
  in chunks where that control bit is 0, nothing can change -> skip the
  read and the write. One high control skips 1/2 of the chunks, two skip 3/4.
- Diagonal gate (Z, S, T, Phase, CZ, CPhase) on a high target:
  it only multiplies amplitudes whose target bit is 1, so only that chunk
  of each pair is read and written.
- In a fused batch, a chunk is skipped if no gate of the batch changes it.

Code: pair_update() and U_gate() in gate.c, fused_chunk_pass() in fusion.c.
Results are equal in value to the original (only the sign of an exact
zero can differ).

## 2. Gate cancellation
Self-inverse gates applied twice do nothing: H H, X X, Y Y, Z Z, CX CX,
CY CY, CZ CZ, CCX CCX, SWAP SWAP, and Phase(a) Phase(-a), CPhase(a) CPhase(-a).
For each gate, look back for the last earlier gate that shares a qubit with
it (gates on other qubits commute and are skipped over). If that gate is its
exact inverse, remove both. Done once before simulation, O(gates x 256).

Code: cancel.c. Example: the original demo circuit (10 x H on q0) becomes
0 gates.

## Correctness
- gates_test.py --all-layouts --skip, --cancel, and
  --skip --cancel --reorder --window 30: all pass
- 200-gate random circuits with many inverse pairs and high controls,
  4 layouts: error < 1e-16 vs NumPy; skip-only equal in value to the original

## Data read (x state size), 200-gate circuits with inverse pairs
| layout (N,F,L) | original | skip  | cancel | all four |
|----------------|----------|-------|--------|----------|
| 10,2,4         | 233      | 187.5 | 119    | 70.5     |
| 12,3,6         | 238      | 199   | 136    | 62.2     |
| 12,1,8         | 234      | 207.8 | 130    | 40.0     |
| 14,3,5         | 223      | 160.5 | 137    | 82.2     |

QFT, 20 qubits: data read 240 -> 171 with skipping; median time over 4
direct-I/O runs on a cloud VM 3.76 s -> 2.29 s (1.6x). Single timings on
that VM varied by up to 50%, so measure times on your own machine with
several runs.
