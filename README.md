# even-rootless

This repository contains supporting code and data for the paper "Determinant bounds for even rootless lattices" available at the author's website (https://kskedlaya.org/papers).

Sequencing: `verify_certificates.sage` generates output read by `separate_overlattices.sage`, which in turn generates output read by `verify_coroot.jl`, `verify_nocoroot.jl`, and `enumerate_rootless.jl`. All generated output will appear in the `data` directory.

All SageMath and Julia code was written by the author without recourse to AI. Data was collected using AI in a manner described in the paper.

Julia code uses the following crates: CSV, DefLatDB, Oscar