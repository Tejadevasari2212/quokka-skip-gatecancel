#ifndef FUSION_H_
#define FUSION_H_

extern int GateFusion;      // 1 = fuse consecutive chunk-local gates
extern int base_passes;     // passes before any rewriting
extern int num_steps;
extern int *step_first;
extern int *step_count;
extern int *step_fused;

extern Type_t (*gate_mat)[8];   // per-gate 2x2 matrix (built in common.c)
extern ull *gate_mask;          // per-gate control mask

int gate_passes(gate *g);
void build_schedule(void);
void fused_chunk_pass(int first, int count);

#endif
