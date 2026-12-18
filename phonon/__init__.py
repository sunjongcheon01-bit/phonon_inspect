"""phonon_inspect engine.

BLAS threads: the RCWA eigen-solves (optic_RCWA_inspect's aos) are small dense matrices; 8 OpenBLAS threads made them
2-4x SLOWER than 1-2 on this class of PC (verification 2026-12-18: OP solve 2.31 s with 8, 0.72 s with 1, 0.56 s with
2). The FDTD kernels use numba's own threads. Set before numpy loads when possible (server, job processes); when numpy
is already loaded (scripts, tests) numpy's bundled OpenBLAS is told directly.
"""
import os
import sys

BLAS_THREADS = 2


def _blas_threads(n):
    if 'numpy' not in sys.modules:
        for v in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):     # not OMP: numba may use an OpenMP layer
            os.environ.setdefault(v, str(n))
        return
    if os.environ.get('OPENBLAS_NUM_THREADS'):               # chosen by the user / already set before numpy
        return
    try:
        import ctypes
        import glob
        import numpy
        d = os.path.dirname(numpy.__file__)
        for p in glob.glob(os.path.join(d, '..', 'numpy.libs', '*openblas*')) + glob.glob(os.path.join(d, '.libs', '*openblas*')):
            lib = ctypes.CDLL(p)
            for f in ('scipy_openblas_set_num_threads64_', 'openblas_set_num_threads64_', 'openblas_set_num_threads'):
                if hasattr(lib, f):
                    getattr(lib, f)(n)
                    break
    except Exception:
        pass


_blas_threads(BLAS_THREADS)
