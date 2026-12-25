# Qubit reordering for Quokka

## The problem
Gate fusion only batches gates whose TARGET is a chunk qubit (bit < local_qbit).
Which qubits are chunk qubits is fixed by the storage layout (q0..q11 in the
original 20-qubit config), not by the circuit. Gates on high qubits each cost a
full pass and cannot be fused.

## The idea
Separate the circuit's qubit names from their storage positions:
- logical qubit q = the name used in the circuit
- physical bit p  = the bit position in the amplitude index
- mapping phys[q] = p, starting with phys[q] = q

Before a gate on a high qubit, Quokka may SWAP that qubit into the chunk region
(one pass). Its later gates then act on a chunk bit and can be fused.

The chunk region acts like a cache with local_qbit slots:
hit = target already in the chunk region (fusable), miss = own pass.

Decision (greedy, bounded look-ahead): for the next reorder_window gates, count
exactly how many passes they would cost without a swap and with the qubit swapped
into each chunk slot (+1 pass for the swap); take the cheapest, and swap only if it
saves at least reorder_min_gain passes. Finding the best swaps for the whole circuit
is NP-hard, so the window keeps the cost at O(gates x local_qbit x window), which is
negligible next to one pass over the state.

Also:
- SWAP gates in the circuit cost 0 passes: they only relabel the mapping.
- A SWAP between a chunk qubit and a high qubit now takes 1 pass (was 3 CX).
- At the end the mapping is restored, so the state files are in normal order.

## How to use (.ini)
    gate_fusion=1
    qubit_reorder=1
    reorder_window=30      # look-ahead in gates (default 30)
    reorder_min_gain=1     # swap only if it saves >= this many passes (default 1)
    direct_io=1            # optional: bypass the RAM cache (needs local_qbit >= 8)

gate_fusion=0 and qubit_reorder=0 give exactly the original Quokka behaviour.

Example (20-qubit original layout):
    ./quokka -c circuit/busy_high.txt -i ini/1.ini          # 40 passes
    ./quokka -c circuit/busy_high.txt -i ini/1_fusion.ini   # 40 -> 40 (fusion cannot help)
    ./quokka -c circuit/busy_high.txt -i ini/1_reorder.ini  # 40 -> 11

## Files
- reorder.c / reorder.h : mapping, look-ahead decision, circuit rewrite (new)
- gate.c                : SWAP_gate, one-pass SWAP (new)
- init.c                : reads the new .ini keys; direct I/O option
- common.c              : runs the rewritten circuit
- bench/bench.py        : original vs fusion vs fusion+reorder (--direct-io 1)
- correctness/gates_test.py --reorder [--window W]

## Correctness
- gates_test.py --all-layouts --reorder (window 30 and 3): all pass
- 250-gate random circuits, 6 layouts, 368 inserted swaps: original, fusion and
  fusion+reorder identical bit for bit
- same with direct I/O on: identical bit for bit
- every benchmark run: "same = yes"

## Passes over the state (original layout: file_qbit=3, local_qbit=12)
| circuit   | N  | original | fusion | fusion+reorder |
|-----------|----|----------|--------|----------------|
| busy_high | 20 | 40       | 40     | 11             |
| random    | 20 | 200      | 123    | 96             |
| qft       | 24 | 336      | 91     | 69             |
| random    | 24 | 200      | 149    | 136            |
| layers    | 24 | 235      | 130    | 130            |
| qft (local_qbit=4) | 16 | 160 | 95 | 49            |

## Time, direct I/O (every pass goes to disk), 2-core cloud VM, 1 run each
| circuit | N  | original (s) | fusion (s) | fusion+reorder (s) | speedup fusion | speedup reorder |
|---------|----|--------------|------------|--------------------|----------------|-----------------|
| demo_H  | 22 | 0.707        | 0.064      | 0.069              | 11.1x          | 10.3x           |
| random  | 22 | 13.68        | 5.01       | 4.08               | 2.7x           | 3.4x            |
| qft     | 22 | 19.70        | 5.15       | 4.33               | 3.8x           | 4.6x            |
| demo_H  | 24 | 2.75         | 0.46       | 0.24               | 5.9x           | 11.5x           |
| layers  | 24 | 66.7         | 39.9       | 37.9               | 1.7x           | 1.8x            |
| random  | 24 | 51.8         | 40.9       | 22.5               | 1.3x           | 2.3x            |

Notes
- Single runs on a shared VM disk are noisy (e.g. layers at 22 qubits gave
  original 7.1 s, fusion 8.0 s, reorder 3.4 s with equal passes for the last two);
  repeat runs with --reps 3 on your own machine before reporting.
- Without direct I/O the state stays in RAM cache at these sizes; then the
  arithmetic is a large part of the time and fewer passes help less.
- Reordering helps circuits that reuse high qubits (random, QFT, busy_high);
  it cannot help circuits that touch every qubit once per layer (layers, GHZ).
