# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

ParMETIS is an MPI-based C library for parallel graph partitioning, mesh partitioning, and computing fill-reducing orderings (nested dissection) for sparse matrices. It implements multilevel recursive-bisection, multilevel k-way, and multi-constraint partitioning, plus adaptive repartitioning for dynamic workloads.

## Building

The build is a thin `make` wrapper around CMake. `make config` generates a CMake build tree under `build/<systype>-<cputype>/` (e.g. `build/Darwin-arm64/`); plain `make`/`make install`/`make clean` proxy into that tree. There is no in-tree build.

```sh
make config cc=mpicc prefix=~/local   # configure (MPI compiler required)
make                                  # build into build/<systype>-<cputype>/
make install                          # install lib/headers/binaries under prefix
make clean                            # remove objects, keep config
make distclean                        # delete the whole build/ tree
make uninstall                        # remove installed files (via install_manifest.txt)
```

`make config` runs `distclean` first, so re-running it discards prior CMake state. To build the library directly from CMake without the wrapper, configure `build/<...>/` yourself passing the same `-D` flags the `Makefile` derives.

### Required external dependencies
ParMETIS depends on **GKlib** and **METIS** (both from KarypisLab), which must be built and installed first. Point the build at them with `gklib_path=` and `metis_path=` if they are not under the same `prefix`. An MPI library (mpich/openmpi) is also required; the default compiler is `mpicc`.

### Config options (passed to `make config`)
`make config help` prints every option with its default and configures nothing; `make help` prints the same list. The options are `cc=`, `prefix=`, `gklib_path=`, `metis_path=`, `shared=1` (shared instead of static lib; `shared=0` gives a static lib), `openmp=1`, `native=1` (`-march=native` on GCC, `-mtune=native` on PPC), `gdb=1` (`-g`, no `-O3`), `debug=1` (`-Og -DDEBUG`), `assert=1` (drops `-DNDEBUG`), `assert2=1` (drops `-DNDEBUG2`, expensive checks), and `gprof=1` (`-pg` in place of `-O3`).

Optimized builds default to `-O3`. `-march=native` is opt-in (`native=1`), because a binary compiled with it can fail with an illegal instruction on a CPU other than the one that built it. GCC builds compile with `-std=c99 -Werror`, so a new warning fails the build; both flags sit inside `if(CMAKE_COMPILER_IS_GNUCC)` in `conf/gkbuild.cmake`, so clang builds get neither.

When you **add a `make config` option**, add it in five places: the variable and its `CONFIG_FLAGS` line in `Makefile`, a line in the `help` target of `Makefile`, and a line in `README.md` and in `BUILD.txt`.

## Running / testing

There is no unit-test framework. Validation is done by running the driver programs (built into `build/<...>/programs/`, installed as `pm_*`) under `mpirun`. Test graphs live in `graphs/`: `rotor.graph` (METIS CSR graph), `rotor.graph.xyz` (3D coordinates), `bricks.hex3d` (hex mesh).

```sh
# General partition/refine/repartition driver. op-type: 1=PartKway 2=RefineKway
# 3=AdaptiveRepart 4=NodeND 20=PartGeomKway (see programs/parmetis.c for the full switch)
mpirun -np 4 pm_parmetis graphs/rotor.graph 1 4 1 0.0 0 0
#   args: <graph> <op-type> <nparts> <adapt-factor> <ipc2redist> <dbglvl> <seed>

# Self-checking regression driver: runs many nparts/ncon combinations and verifies results
mpirun -np 4 pm_ptest graphs/rotor.graph graphs/rotor.graph.xyz

# Ordering / nested dissection driver
mpirun -np 4 pm_pometis graphs/rotor.graph 2 0 0 1 1 4 8 1.1
#   args: <graph> <op-type> <seed> <dbglvl> <mtype> <rtype> <p_nseps> <s_nseps> <ubfrac>

mpirun -np 4 pm_mtest graphs/bricks.hex3d        # mesh partitioning test
mpirun -np 4 pm_dglpart <fstem> <nparts-per-pe>  # DistDGL distributed partitioning
```

`dbglvl` is a bitmask of `PARMETIS_DBGLVL_*` flags (see `include/parmetis.h`), e.g., `1`=timing, `2`=info, `4`=coarsening progress.

## Architecture

### The multilevel pipeline
Every partitioner follows the same multilevel paradigm on a **distributed CSR graph**: **coarsen** (heavy-edge matching contracts the graph across MPI ranks) → **initial partition** (the small coarsest graph is assembled onto few ranks and partitioned with serial METIS) → **uncoarsen + refine** (project the partition back up, running parallel Fiduccia-Mattheyses-style refinement and load balancing at each level). The graph is held as a linked list of `graph_t` levels via the `coarser`/`finer` pointers.

### Two central structs (`libparmetis/struct.h`)
- **`ctrl_t`**. The per-call control block: MPI rank/size, operation type (`pmoptype_et`), algorithm parameters (matching/refinement/initial-partition types, target weights `tpwgts`, imbalance `ubvec`), the GKlib memory core (`mcore`), the refinement neighbor pool (`cnbrpool`), MPI request/status buffers, and all the timers. Created by `SetupCtrl()` in `ctrl.c`, freed by `FreeCtrl()`. Threaded through essentially every function.
- **`graph_t`**. One level of the distributed graph: CSR (`xadj`/`adjncy`/`vwgt`/`adjwgt`), the global vertex distribution `vtxdist`, coarsening maps (`match`/`cmap`), the partition vector `where`, per-vertex k-way refinement info (`ckrinfo`), and the communication layout (`peind`/`sendptr`/`recvptr`/`lperm`/`imap`) computed by `CommSetup()`.

### Code layout (`libparmetis/`, 40 .c files)
- **Public API entry points**. One file per algorithm: `kmetis.c` (`ParMETIS_V3_PartKway`), `gkmetis.c` (geometric), `rmetis.c` (`RefineKway`), `ametis.c` (`AdaptiveRepart`), `ometis.c` (nested-dissection ordering), `mesh.c` (`PartMeshKway`/`Mesh2Dual`). Each validates inputs (`weird.c`), builds `ctrl`/`graph`, and drives the pipeline.
- **Coarsening/matching**: `match.c`, `csrmatch.c` (HEM, local + global/remote-vertex variants). **Initial partitioning**: `initpart.c` (recursive bisection via METIS), `initmsection.c` (multisection for ND), `initbalance.c`. **Refinement**: `kwayrefine.c`, `akwayfm.c` (adaptive), `node_refine.c` (separators). **Adaptive/diffusion balancing**: `wave.c`, `mdiffusion.c`, `diffutil.c`, `balancemylink.c`, `redomylink.c`, `remap.c`.
- **Infrastructure**: `comm.c` (neighbor discovery + halo exchange setup), `gkmpi.c` (MPI wrappers bridging `idx_t`↔`int`), `wspace.c` (memory pooling), `graph.c`/`move.c`/`msetup.c` (graph setup & migration), `xyzpart.c` (coordinate/space-filling-curve partitioning), `renumber.c` (0- vs 1-based), `pspases.c` (assemble whole graph to one rank), `serial.c` (single-rank fallbacks), `selectq.c`, `util.c`, `debug.c`/`stat.c`/`timer.c`.
- **Fortran**: `frename.c` provides the `parmetis_*` Fortran-callable wrappers (4 name-mangling variants each).

### Symbol renaming (important when editing)
`libparmetis/rename.h` and `gklib_rename.h` `#define` every internal function to a `libparmetis__*` name so ParMETIS, METIS, and GKlib can be statically linked together without symbol clashes. These are pulled in via `parmetislib.h` (the single header every .c file includes). When you **add a new internal function**, add its `#define` to `rename.h`; otherwise it will collide or won't link as expected. `gklib.c` instantiates GKlib templates (sorts, priority queues, BLAS-like array ops) under these renamed symbols.

### Include convention
Library `.c` files include only `<parmetislib.h>` (not individual headers); it chains `mpi.h` → `GKlib.h` → `parmetis.h` → `gklib_defs.h` → `rename.h` → `defs.h` → `struct.h` → `macros.h` → `proto.h`. Add new prototypes to `proto.h`, new constants/tunables to `defs.h`.

### Integer/real width
`idx_t` and `real_t`, and the macros `IDXTYPEWIDTH`/`REALTYPEWIDTH`, come from **METIS's `metis.h`** (32- vs 64-bit chosen when METIS/GKlib were built; ParMETIS inherits it and does not configure it). `include/parmetis.h` maps these to the matching MPI datatypes `IDX_T`/`REAL_T`. Always use `idx_t`/`real_t` and the GKlib typed helpers (`iset`, `icopy`, `ismalloc`, …) rather than raw `int`/`double` so the code stays width-agnostic, and pass `IDX_T`/`REAL_T` to MPI calls.
