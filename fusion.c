/*===================================================================
Gate fusion for chunk-local gates
-------------------------------------------------------------------
Problem
  In the original Quokka every gate is one full pass over the state
  files: read every chunk, change it, write it back. For a gate whose
  target is a CHUNK qubit, each chunk is processed independently of
  every other chunk.

Idea
  If several consecutive gates all have CHUNK targets, they can share
  ONE pass: read a chunk once, apply all those gates to it while it is
  in memory, write it back once.

      original : [read all -> g1 -> write all] [read all -> g2 -> write all] ...
      fused    : [read chunk -> g1 g2 g3 ... -> write chunk] for every chunk

  k gates then cost 1 pass of disk traffic instead of k.

Why it is correct
  A gate on chunk qubit t pairs amplitudes i and i ^ (1 << t). Both are
  inside the same chunk, so a chunk can be finished without looking at
  any other chunk. Control qubits may be anywhere: their value only
  depends on the global index, which is known for every amplitude.
  Applying the same gates in the same order to every chunk therefore
  gives exactly the same state as the original gate-by-gate run.

Only gate TARGETS decide whether a gate can join a batch:
  H, X, Y, Z, S, T, Phase, U1, CX, CY, CZ, CPhase, CU1, CCX -> target < local_qbit
  SWAP                                                     -> both qubits < local_qbit
===================================================================*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include <unistd.h>
#include "common.h"
#include "gate.h"
#include "fusion.h"
#include "reorder.h"

int GateFusion = 0;                // set by "gate_fusion" in the .ini file
int base_passes = -1;              // passes of the circuit as written (before reordering)

int num_steps = 0;                 // the schedule: a list of steps
int *step_first = NULL;            // first gate index of the step
int *step_count = NULL;            // number of gates in the step
int *step_fused = NULL;            // 1 = fused chunk pass, 0 = normal gate

/* can gate g be applied chunk by chunk? */
static int chunk_local(gate *g) {
    for (int j = 0; j < g->numTargs; j++)
        if (!isChunk((unsigned)g->targs[j]))
            return 0;
    return 1;
}

/* passes over the state that ONE gate costs when it runs on its own */
int gate_passes(gate *g) {
    if (g->gate_ops != 13)
        return 1;
    if ((GateFusion || QubitReorder) &&
        (isChunk((unsigned)g->targs[0]) || isChunk((unsigned)g->targs[1])))
        return 1;               /* one-pass SWAP kernel */
    return 3;                   /* original: SWAP = 3 CX */
}

/* group consecutive chunk-local gates into fused steps */
void build_schedule(void) {
    step_first = malloc((total_gate + 1) * sizeof(int));
    step_count = malloc((total_gate + 1) * sizeof(int));
    step_fused = malloc((total_gate + 1) * sizeof(int));
    num_steps = 0;

    int i = 0;
    while (i < (int)total_gate) {
        int use_fusion = GateFusion && !IsDensity;
        if (use_fusion && chunk_local(gateMap + i)) {
            int j = i;
            while (j < (int)total_gate && chunk_local(gateMap + j))
                j++;
            step_first[num_steps] = i;
            step_count[num_steps] = j - i;
            step_fused[num_steps] = 1;
            i = j;
        } else {
            step_first[num_steps] = i;
            step_count[num_steps] = 1;
            step_fused[num_steps] = 0;
            i++;
        }
        num_steps++;
    }

    /* passes over the whole state: 1 per normal gate (SWAP = 3), 1 per fused step */
    int passes_before = 0, passes_after = 0;
    for (int k = 0; k < (int)total_gate; k++)
        passes_before += gate_passes(gateMap + k);
    for (int s = 0; s < num_steps; s++)
        passes_after += step_fused[s] ? 1 : gate_passes(gateMap + step_first[s]);

    if (base_passes >= 0)
        passes_before = base_passes;
    if (GateFusion)
        printf("[fusion]: on, %u gates, passes over state: %d -> %d\n",
               total_gate, passes_before, passes_after);
    else
        printf("[fusion]: off, %u gates, passes over state: %d\n",
               total_gate, passes_before);
}

/*------------------------------------------------------------------
In-memory kernels: apply ONE gate to ONE chunk already in memory.
rd = chunk buffer, g0 = global index of rd[0].
The arithmetic is written exactly like H_gate / CX_gate / U_gate so
the fused result is bit-for-bit identical to the original run.
------------------------------------------------------------------*/
static inline void local_H(Type *rd, int targ) {
    double sqrt2 = 1./sqrt(2);
    ull half = 1ULL << targ, full = half << 1;
    for (ull i = 0; i < chunk_state; i += full)
        for (ull j = 0; j < half; j++) {
            ull up = i + j, lo = up + half;
            Type_t q_0r = rd[up].real, q_0i = rd[up].imag;
            Type_t q_1r = rd[lo].real, q_1i = rd[lo].imag;
            rd[up].real = sqrt2 * (q_0r + q_1r);
            rd[up].imag = sqrt2 * (q_0i + q_1i);
            rd[lo].real = sqrt2 * (q_0r - q_1r);
            rd[lo].imag = sqrt2 * (q_0i - q_1i);
        }
}

static inline void local_CX(Type *rd, ull g0, int ctrl, int targ) {
    ull half = 1ULL << targ, full = half << 1, cm = 1ULL << ctrl;
    for (ull i = 0; i < chunk_state; i += full)
        for (ull j = 0; j < half; j++) {
            ull up = i + j;
            if ((g0 + up) & cm) {
                Type tmp = rd[up];
                rd[up] = rd[up + half];
                rd[up + half] = tmp;
            }
        }
}

static inline void local_U(Type *rd, ull g0, int targ, ull mask, const Type_t *m) {
    ull half = 1ULL << targ, full = half << 1;
    for (ull i = 0; i < chunk_state; i += full)
        for (ull j = 0; j < half; j++) {
            ull up = i + j;
            if (((g0 + up) & mask) != mask)
                continue;
            Type *a = &rd[up], *b = &rd[up + half];
            Type_t ar = a->real, ai = a->imag, br = b->real, bi = b->imag;
            a->real = m[0]*ar - m[1]*ai + m[2]*br - m[3]*bi;
            a->imag = m[0]*ai + m[1]*ar + m[2]*bi + m[3]*br;
            b->real = m[4]*ar - m[5]*ai + m[6]*br - m[7]*bi;
            b->imag = m[4]*ai + m[5]*ar + m[6]*bi + m[7]*br;
        }
}

static inline void local_gate(Type *rd, ull g0, int k) {
    gate *g = gateMap + k;
    switch (g->gate_ops) {
        case 0:  local_H(rd, g->targs[0]); break;
        case 8:  local_CX(rd, g0, g->ctrls[0], g->targs[0]); break;
        case 13: /* SWAP = CX CX CX, same as the unfused version */
                 local_CX(rd, g0, g->targs[0], g->targs[1]);
                 local_CX(rd, g0, g->targs[1], g->targs[0]);
                 local_CX(rd, g0, g->targs[0], g->targs[1]);
                 break;
        default: local_U(rd, g0, g->targs[0], gate_mask[k], gate_mat[k]); break;
    }
}

/* one fused step: every thread streams its own file chunk by chunk */
void fused_chunk_pass(int first, int count) {
    int t = omp_get_thread_num();
    setStreamv2 *s = &thread_settings[t];
    Type *rd = (Type *) s->rd;
    s->fd[0] = fd_arr[t];
    ull file_base = (ull)t << (N - file_segment);

    ull high = ~((1ULL << chunk_segment) - 1);       /* bits that are fixed per chunk */
    for (ull c = 0; c < thread_state; c += chunk_state) {
        ull off = c * sizeof(Type);
        ull g0 = file_base + c;
        if (SkipChunks) {          /* does ANY gate of the batch change this chunk? */
            int any = 0;
            for (int k = first; k < first + count && !any; k++) {
                ull hm = gate_mask[k] & high;
                any = ((g0 & hm) == hm);
            }
            if (!any) continue;    /* no: skip the read and the write */
        }
        if (qpread(s->fd[0], (void *)rd, chunk_size, off));
        for (int k = first; k < first + count; k++) {
            ull hm = gate_mask[k] & high;
            if (!SkipChunks || (g0 & hm) == hm)
                local_gate(rd, g0, k);
        }
        if (pwrite(s->fd[0], (void *)rd, chunk_size, off));
    }
}
