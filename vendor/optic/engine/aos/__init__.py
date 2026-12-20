"""optic_RCWA_inspect engine (from array-optics-sim): 2D RCWA for periodic arrays.

Multithreaded OpenBLAS is several times slower than one thread for these matrix sizes on hybrid-core CPUs, so the
engine uses one BLAS thread per process and runs independent work (layers, wavelengths, angles) in parallel
processes. This must be set before numpy is imported.
"""
import os

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
