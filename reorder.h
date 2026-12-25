#ifndef REORDER_H_
#define REORDER_H_

extern int QubitReorder;     // 1 = move busy qubits into the chunk region
extern int ReorderWindow;    // look-ahead (number of gates)
extern int ReorderMinGain;   // swap only if it saves this many passes in the window

void reorder_circuit(void);

#endif
