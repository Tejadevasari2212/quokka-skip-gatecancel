# Gate fusion for Quokka

## The problem
Quokka is I/O-bound: every gate reads the whole state from disk, does a few
multiplications, and writes the whole state back. Disk traffic, not arithmetic,
decides the run time.

## The idea
A gate whose target is a CHUNK qubit (target < local_qbit) only pairs amplitudes
inside the same chunk. So a run of consecutive chunk-target gates can share ONE
pass: read a chunk once, apply all of them in memory, write it back once.

    original : 10 gates on chunk qubits = 10 passes over the state
    fusion   : 10 gates on chunk qubits =  1 pass

Control qubits can be anywhere; only the targets decide. Gates on middle/file
qubits still run the original way and end a batch.

## How to use
Add one line to the .ini file (default is 0 = original behaviour):

    gate_fusion=1

Quokka then prints how many passes over the state the circuit needs, e.g.

    [fusion]: on, 10 gates, passes over state: 10 -> 1

Quick comparison on the original 20-qubit demo:

    ./quokka -c circuit/H.txt -i ini/1.ini          # original
    ./quokka -c circuit/H.txt -i ini/1_fusion.ini   # with fusion

## Files
- fusion.c / fusion.h : schedule builder + fused chunk pass (new)
- common.c            : run_simulator walks the schedule
- init.c              : reads gate_fusion from the .ini file
- bench/bench.py      : benchmark original vs fusion
- correctness/gates_test.py --fusion : correctness test with fusion on

## Correctness
- gates_test.py --all-layouts --fusion : all gates, all qubits, random circuits, 7 layouts: pass
- 200-gate random circuits (N = 10-14): fused and original results identical bit for bit
- every benchmark run below: fused and original states identical bit for bit

## Results (file_qbit=3, local_qbit=12, 2-core cloud VM, state files in RAM cache)
| circuit | N  | gates | passes      | original (s) | fusion (s) | speedup |
|---------|----|-------|-------------|--------------|------------|---------|
| demo_H  | 20 | 10    | 10 -> 1     | 0.015        | 0.003      | 4.45x   |
| layers  | 20 | 195   | 195 -> 90   | 0.231        | 0.145      | 1.60x   |
| random  | 20 | 200   | 200 -> 123  | 0.312        | 0.229      | 1.36x   |
| qft     | 20 | 220   | 240 -> 62   | 0.298        | 0.155      | 1.92x   |
| demo_H  | 24 | 10    | 10 -> 1     | 0.295        | 0.057      | 5.15x   |
| layers  | 24 | 235   | 235 -> 130  | 6.911        | 4.488      | 1.54x   |
| random  | 24 | 200   | 200 -> 149  | 6.721        | 5.315      | 1.26x   |
| qft     | 24 | 312   | 336 -> 115  | 10.309       | 5.312      | 1.94x   |
| demo_H  | 26 | 10    | 10 -> 1     | 2.450        | 0.299      | 8.18x   |
| qft     | 26 | 364   | 390 -> 145  | 77.604       | 36.320     | 2.14x   |

Notes
- Speedup is smaller than the pass reduction because a fused pass still does all
  the arithmetic, and at these sizes the "disk" is the OS page cache (RAM).
  On a real SSD with states larger than RAM (30+ qubits) the gain should track
  the pass reduction more closely.
- The limit is gates on middle/file qubits: they cannot join a batch. Moving
  frequently used qubits into the chunk region (qubit reordering) is the next step.
