# CHORD Protocol in MPI

This project is a C implementation of the CHORD Distributed Hash Table (DHT) routing protocol using MPI (Message Passing Interface). The implementation simulates a static topology where nodes and their IDs are known at startup, ensuring that lookup messages are routed with a logarithmic complexity of `O(log N)`.

## Core Architecture

* **Finger Table Construction:** Each node dynamically generates its own finger table. For each entry `k`, the theoretical start value is calculated using the formula `(ID_current + 2^k) mod 2^m`. The closest existing node responsible for that interval is then identified and stored.
* **Logarithmic Routing (`closest_preceding_finger`):** To avoid linear traversal, the routing algorithm searches the finger table in reverse order (from `M-1` down to `0`). It finds the furthest node that strictly precedes the target key, ensuring large, efficient jumps across the ring without creating routing cycles.
* **Request Handling:** When a node receives a `TAG_LOOKUP_REQ`, it checks if its immediate successor is responsible for the key. If so, the search terminates and a `TAG_LOOKUP_REP` is sent directly to the initiator. Otherwise, the request is forwarded to the best candidate found in the finger table.

## Communication and Synchronization

The execution follows a strict, synchronized pipeline:
1. **Initialization:** Nodes read their assigned keys from the input files and send an initial `TAG_LOOKUP_REQ` to themselves.
2. **Service Loop:** Nodes enter a listening state using `MPI_Recv` to process incoming messages:
   * `TAG_LOOKUP_REQ`: Triggers the core routing logic.
   * `TAG_LOOKUP_REP`: The initiating node receives the full routing path and outputs the formatted result.
   * `TAG_DONE`: Tracks the termination signals from other nodes in the system.
3. **Termination:** Once a node completes all its own lookups, it broadcasts a `TAG_DONE` message to all other processes. The program gracefully exits only when a node has received this signal from every other participant.

## Build and Execute

The project uses a standard `Makefile` for compilation.

**Compilation and Execution:**
```bash
cd src
make build
mpirun -np <num_nodes> ./tema2