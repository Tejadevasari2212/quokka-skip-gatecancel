/*===================================================================
Qubit reordering
-------------------------------------------------------------------
Problem
  Only gates whose TARGET is a chunk qubit (bit < local_qbit) can be
  fused. Which qubits are chunk qubits is fixed by the storage layout,
  not by the circuit, so gates on high qubits each cost a full pass.

Idea
  Separate the circuit's qubit names from their storage positions:
      logical qubit q  (name used in the circuit)
      physical bit p   (bit position in the amplitude index)
  phys[q] = p and logi[p] = q. At the start phys[q] = q.

  Before a gate on a high qubit q that will be a target again soon,
  SWAP q into the chunk region (one pass). Its later gates then act on
  a chunk bit and can be fused.

  The chunk region behaves like a cache with local_qbit slots:
      hit   = gate target already in the chunk region  (fusable)
      miss  = gate target outside                      (own pass)
  Decision (greedy with a bounded look-ahead):
      for the next reorder_window gates, count EXACTLY how many passes
      they would cost
         - without a swap, and
         - with q swapped into each chunk slot p (+1 pass for the swap)
      (a run of consecutive chunk-local gates = 1 pass,
       any other gate = 1 pass, circuit SWAPs = 0 passes)
      take the cheapest; swap only if it saves >= reorder_min_gain passes.
  Finding the best swaps for the WHOLE circuit is NP-hard, so the
  look-ahead keeps it to O(gates * local_qbit * window).

  SWAP gates of the circuit itself cost nothing: they only exchange
  two entries of the mapping, no data is moved.

  At the end the mapping is put back to phys[q] = q with physical
  swaps, so the state files are in the original order.

Implementation
  This is a circuit rewrite done once before simulation: gateMap is
  replaced by an equivalent circuit on physical bits with the swaps
  inserted. The normal engine (gate fusion included) then runs it.
  Time: O(gates * window), negligible next to one pass over the state.
===================================================================*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "common.h"
#include "gate.h"
#include "reorder.h"

int QubitReorder = 0;        /* "qubit_reorder" in the .ini file   */
int ReorderWindow = 30;      /* "reorder_window": look-ahead gates */
int ReorderMinGain = 1;      /* "reorder_min_gain": swap only if it saves at least
                                this many passes over the look-ahead window */

static int is_target(gate *g, int q) {
    for (int j = 0; j < g->numTargs; j++)
        if (g->targs[j] == q) return 1;
    return 0;
}

static int chunk_local_phys(gate *g, const int *phys, int L) {
    for (int j = 0; j < g->numTargs; j++)
        if (phys[g->targs[j]] >= L) return 0;
    return 1;
}

/* exact number of passes the gates [from, from+window) cost with this mapping */
static int window_passes(gate *G, int total, int from, int *phys, int *logi, int L) {
    int passes = 0, in_run = 0;
    for (int k = from; k < total && k < from + ReorderWindow; k++) {
        gate *g = &G[k];
        if (g->gate_ops == 13) {            /* circuit SWAP: only relabels */
            int p1 = phys[g->targs[0]], p2 = phys[g->targs[1]];
            int q1 = logi[p1], q2 = logi[p2];
            logi[p1] = q2; phys[q2] = p1; logi[p2] = q1; phys[q1] = p2;
            continue;
        }
        if (chunk_local_phys(g, phys, L)) {
            if (!in_run) { passes++; in_run = 1; }     /* starts a fused batch */
        } else {
            passes++; in_run = 0;                       /* runs alone */
        }
    }
    return passes;
}

static gate make_swap(int p1, int p2) {
    gate s;
    memset(&s, 0, sizeof(s));
    s.gate_ops = 13;
    s.numCtrls = 0;
    s.numTargs = 2;
    s.val_num = 0;
    s.targs[0] = p1;
    s.targs[1] = p2;
    return s;
}

/* exchange the qubits stored at physical bits p1 and p2 */
static void exchange(int *phys, int *logi, int p1, int p2) {
    int q1 = logi[p1], q2 = logi[p2];
    logi[p1] = q2;  phys[q2] = p1;
    logi[p2] = q1;  phys[q1] = p2;
}

void reorder_circuit(void) {
    int total = (int)total_gate;
    gate *G = gateMap;
    int L = (int)chunk_segment;              /* number of chunk slots */
    int *phys = malloc(N * sizeof(int));
    int *logi = malloc(N * sizeof(int));
    for (int q = 0; q < (int)N; q++) phys[q] = logi[q] = q;
    int *tp = malloc(N * sizeof(int));      /* scratch copies for trying swaps */
    int *tl = malloc(N * sizeof(int));

    gate *out = malloc((2 * total + 2 * N + 1) * sizeof(gate));
    int n_out = 0, swaps_in = 0, absorbed = 0, restore = 0;

    for (int i = 0; i < total; i++) {
        gate g = G[i];

        /* a SWAP in the circuit = relabel two qubits, no data moves */
        if (g.gate_ops == 13) {
            exchange(phys, logi, phys[g.targs[0]], phys[g.targs[1]]);
            absorbed++;
            continue;
        }

        /* target outside the chunk region: try every chunk slot for it */
        int q = g.targs[0];
        if (L > 0 && phys[q] >= L) {
            memcpy(tp, phys, N * sizeof(int));  memcpy(tl, logi, N * sizeof(int));
            int base = window_passes(G, total, i, tp, tl, L);
            int best = base, best_p = -1;
            for (int p = 0; p < L; p++) {
                memcpy(tp, phys, N * sizeof(int));  memcpy(tl, logi, N * sizeof(int));
                exchange(tp, tl, p, tp[q]);
                int c = 1 + window_passes(G, total, i, tp, tl, L);   /* +1: the swap */
                if (c < best) { best = c; best_p = p; }
            }
            if (best_p >= 0 && base - best >= ReorderMinGain) {
                out[n_out++] = make_swap(best_p, phys[q]);
                exchange(phys, logi, best_p, phys[q]);
                swaps_in++;
            }
        }

        /* the gate itself, on physical bits */
        for (int j = 0; j < g.numCtrls; j++) g.ctrls[j] = phys[g.ctrls[j]];
        for (int j = 0; j < g.numTargs; j++) g.targs[j] = phys[g.targs[j]];
        out[n_out++] = g;
    }

    /* put every qubit back to its own bit so the files are in normal order */
    for (int p = 0; p < (int)N; p++) {
        while (logi[p] != p) {
            int r = phys[p];                         /* where logical qubit p is now */
            out[n_out++] = make_swap(p, r);
            exchange(phys, logi, p, r);
            restore++;
        }
    }

    free(gateMap);
    gateMap = out;
    total_gate = n_out;
    free(phys);
    free(logi);
    free(tp);
    free(tl);

    printf("[reorder]: on, window %d, swaps inserted %d, circuit SWAPs absorbed %d, restore swaps %d\n",
           ReorderWindow, swaps_in, absorbed, restore);
}
