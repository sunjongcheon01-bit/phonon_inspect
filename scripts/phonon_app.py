"""phonon_inspect as a stand-alone program (PyInstaller, see scripts/build_exe.py): starts the local server and opens
the page in the default browser. Closing this console window stops the server.

Bundle layout (onedir): PHONON.exe next to _internal/ (Python, numpy, scipy, numba, llvmlite) and
_internal/app/ = this repository's index.html, web/, studio/projects/, phonon/ and scripts/server.py, and
_internal/app/optic/ = optic_RCWA_inspect's engine/aos, web/, vendor/ (read-only). The phonon / optic Python packages
are kept as source files on disk (not in the frozen archive) so numba can cache its compiled kernels next to them.
Writable data goes next to the exe: out/frames (3D frame stores), out/numba_cache.
"""
import os
import sys

FROZEN = getattr(sys, 'frozen', False)
if FROZEN:
    BASE = os.path.join(sys._MEIPASS, 'app')
    HOME = os.path.dirname(sys.executable)
    os.environ.setdefault('OPTIC_REPO', os.path.join(BASE, 'optic'))
    os.environ.setdefault('PHONON_OUT', os.path.join(HOME, 'out'))
    os.environ.setdefault('NUMBA_CACHE_DIR', os.path.join(HOME, 'out', 'numba_cache'))
    for p in (os.path.join(BASE, 'scripts'), BASE):     # also in the job processes (they re-run this module first)
        if p not in sys.path:
            sys.path.insert(0, p)
else:
    BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sys.path.insert(0, os.path.join(BASE, 'scripts'))
    sys.path.insert(0, BASE)

if False:     # noqa: SIM108 - for PyInstaller's analysis only: the libraries the source packages import at run time
    import concurrent.futures, http.server, uuid, base64, ctypes, threading, dataclasses, posixpath, urllib.parse  # noqa
    import numpy, numpy.fft, scipy.linalg, scipy.ndimage, numba, numba.core, llvmlite  # noqa


def free_port(start=8791):
    import socket
    for p in range(start, start + 20):
        with socket.socket() as s:
            try:
                s.bind(('127.0.0.1', p))
                return p
            except OSError:
                continue
    return start


def main():
    for st in (sys.stdout, sys.stderr):          # a console code page must not stop the program over a character
        try:
            st.reconfigure(errors='replace')
        except Exception:
            pass
    import threading
    import webbrowser
    port = free_port()
    import server
    if not os.environ.get('PHONON_NO_BROWSER'):          # (set for automated tests)
        threading.Timer(1.5, lambda: webbrowser.open(f'http://127.0.0.1:{port}/')).start()
    print('phonon_inspect - 이 창을 닫으면 프로그램이 끝납니다.', flush=True)
    sys.argv = [sys.argv[0], str(port)]
    server.main()


if __name__ == '__main__':
    import multiprocessing
    multiprocessing.freeze_support()
    main()
