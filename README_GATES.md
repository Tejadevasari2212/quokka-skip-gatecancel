# Quokka with all single-target gates

Built on the CNOT version. H_gate and CX_gate are unchanged.

## Gate reference (circuit-file lines)
| op | gate   | line                                   | what it does |
|----|--------|----------------------------------------|--------------|
| 0  | H      | `0 0 1 0  q`                           | Hadamard |
| 1  | S      | `1 0 1 0  q`                           | multiply \|1> by i |
| 2  | T      | `2 0 1 0  q`                           | multiply \|1> by e^(i pi/4) |
| 3  | X      | `3 0 1 0  q`                           | NOT: flip 0 <-> 1 |
| 4  | Y      | `4 0 1 0  q`                           | flip with phases (-i, +i) |
| 5  | Z      | `5 0 1 0  q`                           | multiply \|1> by -1 |
| 6  | Phase  | `6 0 1 1  q  theta 0`                  | multiply \|1> by e^(i theta), theta in radians |
| 7  | U1     | `7 0 1 4  q  r00 r01 r10 r11  i00 i01 i10 i11` | any 2x2 matrix (real parts, then imaginary) |
| 8  | CX     | `8 1 1 0  c t`                         | X on t if c = 1 |
| 9  | CY     | `9 1 1 0  c t`                         | Y on t if c = 1 |
| 10 | CZ     | `10 1 1 0  c t`                        | Z on t if c = 1 |
| 11 | CPhase | `11 1 1 1  c t  theta 0`               | Phase on t if c = 1 |
| 12 | CU1    | `12 1 1 4  c t  r00 r01 r10 r11  i00 i01 i10 i11` | U1 on t if c = 1 |
| 13 | SWAP   | `13 0 2 0  a b`                        | exchange qubits a and b |
| 14 | CCX    | `14 2 1 0  c0 c1 t`                    | Toffoli: X on t if c0 = c1 = 1 |

Not implemented: measurement (20, 21, 22) and multi-qubit matrices (31, 32).
Density-matrix mode (is_density=1) is broken in the public Quokka code, so the new
gates refuse to run in it.

## New demo circuits (run with demo/5qubit.ini)
- `x_then_h.txt` : X then H on q0 -> (|0> - |1>)/sqrt2   (replaces set_state.py)
- `toffoli.txt`  : X on q0, q1, then CCX(0,1 -> 4)       -> |10011>
- `swap.txt`     : X on q0, SWAP(0,4), H on q2
- `phase_demo.txt` : H, S, T on q0 -> |1> gets phase e^(i 3pi/4)
- `qft5.txt`     : the authors' 5-qubit QFT (from qasm/circuit_generator.py)

## Tests
    python3 correctness/gates_test.py               # every gate, every qubit, random circuits
    python3 correctness/gates_test.py --all-layouts
