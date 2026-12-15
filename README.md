# even-rootless

This repository contains supporting code and data for the paper "Determinant bounds for even rootless lattices" available at the author's website (https://kskedlaya.org/papers). Some code and data is also included that goes beyond the extent of that paper.

Scripts written in SageMath (v11.0beta5):

- `verify_certificates.sage`: Check that files provided in `data/`  are valid certificates for the nonexistence of rootless lattices in particular genera.
- `classify_genera.sage` : Match genera to certificates provided in `data/`, then write a new file `data/cert_failures.csv` recording genera which need further handling.
- `separate_overlattices.sage`: Read `data/cert_failures.csv` and separate genera into:
  - those with a proper even overlattice complementary to a root lattice (written to `data/overlattices_coroot.csv`);
  - those with no proper even overlattice (written to `data/nonoverlattices.csv`).

Scripts written in Julia (v1.12.5):

- `enumerate_rootless.jl`: perform direct enumeration of genera of rank at most 7, plus genera of rank 8 listed in `data/nonoverlattices.csv`, checking for the nonexistence of rootless lattices with specified determinants.
- `verify_coroot.jl`: compute root systems in genera listed in `data/overlattices_coroot.csv`
 
All scripts were written by the author without recourse to AI. Data was collected using AI in a manner described in the paper.

Julia code uses the following packages: CSV (v0.10.17), DefLatDB (v0.1.0), Oscar (v1.8.1).

All code is released into the public domain.
