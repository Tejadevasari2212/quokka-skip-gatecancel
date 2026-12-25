/*===================================================================
Gate cancellation (gate_cancel=1)
-------------------------------------------------------------------
Many gates are their own inverse: applying them twice does nothing.
    H H = X X = Y Y = Z Z = I,   CX CX = CZ CZ = CCX CCX = SWAP SWAP = I
    Phase(a) Phase(-a) = I,      CPhase(a) CPhase(-a) = I
If such a pair meets in the circuit, both gates can be removed before
simulation, which saves their passes completely.

The two gates do not have to be next to each other in the file: gates in
between that use OTHER qubits commute with them and can be skipped over.
So for each new gate we look back for the last earlier gate that shares
a qubit with it. If that gate is its exact inverse, both are removed;
otherwise we stop looking. Removing a pair can make an older pair meet
(e.g. H X X H -> H H -> nothing), which this handles naturally.

Time: O(gates x look-back limit). Done once before simulation, on the
circuit as written (before qubit reordering).
===================================================================*/
#include <stdio.h>
#include <stdlib.h>
#include "common.h"
#include "gate.h"

int GateCancel = 0;          /* "gate_cancel" in the .ini file */
#define LOOK_BACK 256        /* how far back to look for a partner */

static int qubits(gate *g, int *q) {
    int n = 0;
    for (int j = 0; j < g->numCtrls; j++) q[n++] = g->ctrls[j];
    for (int j = 0; j < g->numTargs; j++) q[n++] = g->targs[j];
    return n;
}

static int share_qubit(gate *a, gate *b) {
    int qa[6], qb[6];
    int na = qubits(a, qa), nb = qubits(b, qb);
    for (int i = 0; i < na; i++)
        for (int j = 0; j < nb; j++)
            if (qa[i] == qb[j]) return 1;
    return 0;
}

/* same two qubits, in any order */
static int same_pair(int a1, int b1, int a2, int b2) {
    return (a1 == a2 && b1 == b2) || (a1 == b2 && b1 == a2);
}

/* is g exactly the inverse of e? */
static int is_inverse(gate *e, gate *g) {
    if (e->gate_ops != g->gate_ops) return 0;
    switch (g->gate_ops) {
        case 0: case 3: case 4: case 5:              /* H X Y Z */
            return e->targs[0] == g->targs[0];
        case 8: case 9:                              /* CX CY: order matters */
            return e->ctrls[0] == g->ctrls[0] && e->targs[0] == g->targs[0];
        case 10:                                     /* CZ is symmetric */
            return same_pair(e->ctrls[0], e->targs[0], g->ctrls[0], g->targs[0]);
        case 13:                                     /* SWAP */
            return same_pair(e->targs[0], e->targs[1], g->targs[0], g->targs[1]);
        case 14:                                     /* CCX: controls in any order */
            return e->targs[0] == g->targs[0] &&
                   same_pair(e->ctrls[0], e->ctrls[1], g->ctrls[0], g->ctrls[1]);
        case 6:                                      /* Phase(a) Phase(-a) */
            return e->targs[0] == g->targs[0] &&
                   e->real_matrix[0] + g->real_matrix[0] == 0.0;
        case 11:                                     /* CPhase is symmetric */
            return same_pair(e->ctrls[0], e->targs[0], g->ctrls[0], g->targs[0]) &&
                   e->real_matrix[0] + g->real_matrix[0] == 0.0;
        default:                                     /* S T U1 CU1: not handled */
            return 0;
    }
}

void cancel_gates(void) {
    int n = (int)total_gate;
    int *kept = malloc((n + 1) * sizeof(int));   /* indices of gates still in the circuit */
    int nk = 0;

    for (int i = 0; i < n; i++) {
        gate *g = &gateMap[i];
        int removed = 0;
        for (int k = nk - 1, steps = 0; k >= 0 && steps < LOOK_BACK; k--, steps++) {
            gate *e = &gateMap[kept[k]];
            if (!share_qubit(e, g)) continue;      /* other qubits: commutes, look further */
            if (is_inverse(e, g)) {                /* partner found: drop both */
                for (int m = k; m < nk - 1; m++) kept[m] = kept[m + 1];
                nk--;
                removed = 1;
            }
            break;                                 /* first shared-qubit gate decides */
        }
        if (!removed) kept[nk++] = i;
    }

    for (int m = 0; m < nk; m++)                   /* keep the remaining gates, in order */
        gateMap[m] = gateMap[kept[m]];
    total_gate = nk;
    free(kept);
    printf("[cancel]: on, removed %d gates (%d -> %d)\n", n - nk, n, nk);
}
