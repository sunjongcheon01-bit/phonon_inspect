"""On-disk cache of optical maps and the measured speed of this PC.

Optical maps (fdtd.rcwa_maps): the RCWA (or local thin-film) pump / probe maps of a padded voxel grid are reused by
any later job with the same key - the exact voxel grid, voxel size, materials and their optical constants at both
wavelengths, the wavelengths, orders, optics mode (3d / 1d, rcwa / local), the optical layer grouping, the buried
window and CACHE_VERSION (raise it when the optics code changes). So stage 4 reuses stage 3's unit-cell optics, and a
re-run with another time / attenuation / source / spot reuses them too. Files: <out>/optcache/<key>.pkl, the least
recently used removed beyond MAX_BYTES.

Speed (speed.json): the RCWA eigen-solve time per distinct layer at 121 orders and the FDTD time per cell and step,
measured in every job and smoothed (each new value counts half), so the page's time estimates follow this PC and its
power state (a laptop on battery is 2-3x slower).
"""
import hashlib
import json
import os
import pickle
import time

import numpy as np

CACHE_VERSION = 7      # 2: pe per wavelength; 3: SpeM; 4: XI 2.2, carbon DB; 5: no RCWA solution object (was up to 0.5 GB); 6: depth runs; 7: side walls
MAX_BYTES = 1.5e9
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NOTE = None          # callable(msg): a job shows "optics reused" in its progress line (set by jobs.worker)
HITS = 0


def out_dir():
    return os.environ.get('PHONON_OUT') or os.path.join(_ROOT, 'out')


def _dir():
    d = os.path.join(out_dir(), 'optcache')
    os.makedirs(d, exist_ok=True)
    return d


_ENGINE = None


def engine_version():
    """Fingerprint of the optic_RCWA_inspect engine code (aos/*.py size + mtime): a changed or pulled engine does not
    reuse maps computed by the old one."""
    global _ENGINE
    if _ENGINE is None:
        try:
            import aos
            d = os.path.dirname(aos.__file__)
            _ENGINE = str(sorted((f, os.path.getsize(os.path.join(d, f)), int(os.path.getmtime(os.path.join(d, f))))
                                 for f in os.listdir(d) if f.endswith('.py')))
        except Exception:
            _ENGINE = '?'
    return _ENGINE


def key(ids_pad, n_air, grid, eps, *rest):
    h = hashlib.sha256()
    h.update(engine_version().encode())
    h.update(str((CACHE_VERSION, ids_pad.shape, str(ids_pad.dtype), n_air, list(grid.mats), float(grid.hx), float(grid.hy),
                  float(grid.hz), dict(grid.info or {}), [(complex(a), complex(b)) for a, b in eps], rest)).encode())
    h.update(np.ascontiguousarray(ids_pad).tobytes())
    return h.hexdigest()[:32]


def digest(cut):
    """Of the rows cut at the height of the films (mix.layers)."""
    h = hashlib.sha256()
    for k, q in sorted(cut.items()):
        for a, b, plane in q:
            h.update(f'{k} {a} {b}'.encode() + np.ascontiguousarray(plane).tobytes())
    return h.hexdigest()


def load(k):
    p = os.path.join(_dir(), k + '.pkl')
    try:
        with open(p, 'rb') as f:
            v = pickle.load(f)
        os.utime(p, None)                     # recently used
        return v
    except Exception:
        return None


def save(k, v):
    try:
        d = _dir()
        tmp = os.path.join(d, k + '.tmp')
        with open(tmp, 'wb') as f:
            pickle.dump(v, f, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, os.path.join(d, k + '.pkl'))
        files = sorted((os.path.join(d, n) for n in os.listdir(d) if n.endswith('.pkl')), key=os.path.getmtime)
        total = sum(os.path.getsize(f) for f in files)
        while files and total > MAX_BYTES:
            total -= os.path.getsize(files[0])
            os.remove(files.pop(0))
    except Exception:
        pass


# ---- measured speed ----
def _speed_path():
    return os.path.join(out_dir(), 'speed.json')


def speed():
    try:
        with open(_speed_path()) as f:
            return json.load(f)
    except Exception:
        return {}


def record_speed(**vals):
    """vals: rcwa (s per distinct layer at 121 orders), fdtd (s per cell and step). New values count half. A run during which the PC slept looks
    hundreds of times slower: a value raises the stored one by half at most, and one far below it replaces it."""
    s = speed()
    for k, v in vals.items():
        if v and np.isfinite(v) and v > 0:
            old = float(s.get(k) or 0)
            s[k] = float(v) if v < old / 5 or not old else 0.5 * old + 0.5 * min(float(v), 2 * old)
    s['t'] = time.time()
    try:
        os.makedirs(out_dir(), exist_ok=True)
        with open(_speed_path(), 'w') as f:
            json.dump(s, f)
    except Exception:
        pass
