#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <string.h>
#include <dirent.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <omp.h>
#include <time.h>
#include <math.h>
#include "common.h"
#include "gate.h"
#include "fusion.h"
#include "reorder.h"

unsigned int N;
unsigned int thread_segment;
unsigned int file_segment;
unsigned int chunk_segment;
unsigned int max_path;
//unsigned int MAX_QUBIT; // FP16
unsigned int max_depth; // 最多一千的 gates
//char *state_file;
char **state_paths;
int **fd_arr_set; //int fd_arr_set [set][num_file];
int *fd_arr; //int fd_arr [num_file];
int **multi_res;
int *single_res;

ull num_file; // for extending to more devices
ull num_thread; // number of thread
ull half_num_thread;
ull quarter_num_thread;
ull eighth_num_thread;
ull file_state; // number of states in single file
ull thread_state; // number of states in single thread
ull file_size;
ull thread_size;
ull chunk_state; // unit: Type
ull chunk_size;
ull buffer_size; // buffer_size for each thread

Type *q_read;
int IsDensity;
int SkipInithread_state;
int SetOfSaveState;

inline int file_exists(char *filename) {
    struct stat buffer;
    return (stat (filename, &buffer) == 0);
}

inline int mk_dir(char *dir) {
    DIR *mydir = NULL;
    if((mydir = opendir(dir)) == NULL) { // check is dir or not
        int ret = mkdir(dir,(S_IRWXU | S_IRWXG | S_IRWXO));
        if (ret != 0)
            return -1;
        printf("[DIR]: %s created sucess! \n", dir);
    }
    else
        printf("[DIR]: %s exist! \n", dir);
    closedir(mydir);
    return 0;
}

/*===================================================================
Supported gates (circuit-file line format, same as qasm/circuit_generator.py):

  op  name     line                                   matrix on target
  0   H        0 0 1 0  q                             1/sqrt2 [[1,1],[1,-1]]
  1   S        1 0 1 0  q                             [[1,0],[0,i]]
  2   T        2 0 1 0  q                             [[1,0],[0,e^(i pi/4)]]
  3   X        3 0 1 0  q                             [[0,1],[1,0]]
  4   Y        4 0 1 0  q                             [[0,-i],[i,0]]
  5   Z        5 0 1 0  q                             [[1,0],[0,-1]]
  6   Phase    6 0 1 1  q  theta 0                    [[1,0],[0,e^(i theta)]]
  7   U1       7 0 1 4  q  r00 r01 r10 r11  i00 i01 i10 i11   any 2x2 matrix
  8   CX       8 1 1 0  c t                           X on t if c = 1
  9   CY       9 1 1 0  c t                           Y on t if c = 1
  10  CZ      10 1 1 0  c t                           Z on t if c = 1
  11  CPhase  11 1 1 1  c t  theta 0                  Phase on t if c = 1
  12  CU1     12 1 1 4  c t  r00 r01 r10 r11  i00 i01 i10 i11
  13  SWAP    13 0 2 0  a b                           exchange qubits a, b
  14  CCX     14 2 1 0  c0 c1 t                       X on t if c0 = c1 = 1
===================================================================*/
typedef struct { int op, nc, nt, nv; const char *name; } gate_spec;
static const gate_spec SPECS[] = {
    {0,0,1,0,"H"}, {1,0,1,0,"S"}, {2,0,1,0,"T"}, {3,0,1,0,"X"}, {4,0,1,0,"Y"},
    {5,0,1,0,"Z"}, {6,0,1,1,"Phase"}, {7,0,1,4,"U1"}, {8,1,1,0,"CX"},
    {9,1,1,0,"CY"}, {10,1,1,0,"CZ"}, {11,1,1,1,"CPhase"}, {12,1,1,4,"CU1"},
    {13,0,2,0,"SWAP"}, {14,2,1,0,"CCX"},
};
#define NUM_SPECS (int)(sizeof(SPECS)/sizeof(SPECS[0]))

Type_t (*gate_mat)[8];          // 2x2 matrix per gate (for U_gate)
ull *gate_mask;                 // control mask per gate

static void set_m(Type_t *m, Type_t r00, Type_t i00, Type_t r01, Type_t i01,
                  Type_t r10, Type_t i10, Type_t r11, Type_t i11) {
    m[0]=r00; m[1]=i00; m[2]=r01; m[3]=i01; m[4]=r10; m[5]=i10; m[6]=r11; m[7]=i11;
}

// check every gate line BEFORE simulating, and build its matrix
static void check_and_build() {
    gate_mat  = malloc(total_gate * sizeof(*gate_mat));
    gate_mask = malloc(total_gate * sizeof(ull));
    for (int i = 0; i < total_gate; i++) {
        gate *g = gateMap + i;
        const gate_spec *sp = NULL;
        for (int k = 0; k < NUM_SPECS; k++)
            if (SPECS[k].op == g->gate_ops) sp = &SPECS[k];
        if (sp == NULL) {
            printf("gate %d: opcode %d is not supported.\n", i+1, g->gate_ops);
            exit(1);
        }
        if (g->numCtrls != sp->nc || g->numTargs != sp->nt || g->val_num != sp->nv) {
            printf("gate %d (%s): expected '%d %d %d %d ...' but got '%d %d %d %d ...'\n",
                   i+1, sp->name, sp->op, sp->nc, sp->nt, sp->nv,
                   g->gate_ops, g->numCtrls, g->numTargs, g->val_num);
            exit(1);
        }
        int q[6], nq = 0;
        for (int j = 0; j < g->numCtrls; j++) q[nq++] = g->ctrls[j];
        for (int j = 0; j < g->numTargs; j++) q[nq++] = g->targs[j];
        for (int a = 0; a < nq; a++) {
            if (q[a] < 0 || q[a] >= (int)N) {
                printf("gate %d (%s): qubit %d out of range 0..%u\n", i+1, sp->name, q[a], N-1);
                exit(1);
            }
            for (int b = a+1; b < nq; b++)
                if (q[a] == q[b]) {
                    printf("gate %d (%s): qubit %d used twice\n", i+1, sp->name, q[a]);
                    exit(1);
                }
        }
        if (IsDensity && g->gate_ops != 0 && g->gate_ops != 8) {
            printf("gate %d (%s): density-matrix mode only supports H and CX.\n", i+1, sp->name);
            exit(1);
        }

        ull mask = 0;
        for (int j = 0; j < g->numCtrls; j++) mask |= 1ULL << g->ctrls[j];
        gate_mask[i] = mask;

        Type_t *m = gate_mat[i];
        double r = 1. / sqrt(2);
        double th;
        switch (g->gate_ops) {
            case 1:  set_m(m, 1,0, 0,0, 0,0, 0,1);           break; // S
            case 2:  set_m(m, 1,0, 0,0, 0,0, r,r);           break; // T
            case 3: case 8: case 14:
                     set_m(m, 0,0, 1,0, 1,0, 0,0);           break; // X
            case 4: case 9:
                     set_m(m, 0,0, 0,-1, 0,1, 0,0);          break; // Y
            case 5: case 10:
                     set_m(m, 1,0, 0,0, 0,0, -1,0);          break; // Z
            case 6: case 11:
                     th = g->real_matrix[0];
                     set_m(m, 1,0, 0,0, 0,0, cos(th),sin(th)); break; // Phase
            case 7: case 12:
                     set_m(m, g->real_matrix[0], g->imag_matrix[0],
                              g->real_matrix[1], g->imag_matrix[1],
                              g->real_matrix[2], g->imag_matrix[2],
                              g->real_matrix[3], g->imag_matrix[3]); break; // U1
            default: set_m(m, 1,0, 0,0, 0,0, 1,0);           break; // unused
        }
    }
}

void prepare_circuit() {
    check_and_build();                       // check the circuit as written
    base_passes = 0;
    for (int i = 0; i < (int)total_gate; i++)
        base_passes += gate_passes(gateMap + i);
    if (GateCancel && !IsDensity)            // remove pairs that undo each other
        cancel_gates();
    if (QubitReorder && !IsDensity)          // rewrite it on physical bits
        reorder_circuit();
    if ((GateCancel || QubitReorder) && !IsDensity) {
        free(gate_mat);
        free(gate_mask);
        check_and_build();                   // matrices/masks for the new circuit
    }
    build_schedule();
}

unsigned long long io_read_bytes[64 * 8];   // bytes read per thread (padded)

void run_simulator (){
    srand(time(NULL));
    #pragma omp parallel
    {
        int t = omp_get_thread_num();

        for (int st = 0; st < num_steps; st++){
            if (step_fused[st]) {           // several chunk-local gates, one pass
                fused_chunk_pass(step_first[st], step_count[st]);
                #pragma omp barrier
                continue;
            }
            int i = step_first[st];
            gate *g = gateMap+i;

            switch(g->gate_ops){
                case 0: // H gate (original Quokka code)
                    H_gate (g->targs[0]);
                    break;

                case 8: // CX (CNOT) gate
                    if (SkipChunks)           // general kernel knows how to skip chunks
                        U_gate (g->targs[0], gate_mask[i], gate_mat[i]);
                    else
                        CX_gate (g->ctrls[0], g->targs[0]);
                    break;

                case 13: // SWAP
                    if ((GateFusion || QubitReorder) &&
                        (isChunk((unsigned)g->targs[0]) || isChunk((unsigned)g->targs[1]))) {
                        SWAP_gate (g->targs[0], g->targs[1]);      // one pass (new)
                    } else {                                       // original way:
                        CX_gate (g->targs[0], g->targs[1]);        // SWAP = 3 CX
                        #pragma omp barrier
                        CX_gate (g->targs[1], g->targs[0]);
                        #pragma omp barrier
                        CX_gate (g->targs[0], g->targs[1]);
                    }
                    break;

                default: // S T X Y Z Phase U1 CY CZ CPhase CU1 CCX
                    U_gate (g->targs[0], gate_mask[i], gate_mat[i]);
                    break;
            }

            #pragma omp barrier

            if(IsDensity){
                switch(g->gate_ops){
                    case 0: // H gate
                        H_gate(g->targs[0] + N/2);
                        break;

                    case 8: // CX is a real matrix, so conj(CX) = CX
                        CX_gate(g->ctrls[0] + N/2, g->targs[0] + N/2);
                        break;
                }
                #pragma omp barrier
            }
        }
    }
    unsigned long long total = 0;
    for (int t = 0; t < 64; t++) total += io_read_bytes[t * 8];
    double state_bytes = (double)sizeof(Type) * (double)(1ULL << N);
    printf("[io]: data read = %.2f x state size\n", total / state_bytes);
}
