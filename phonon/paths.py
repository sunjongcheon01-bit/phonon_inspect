"""Where the optic_RCWA_inspect files are (its Studio engine, RCWA engine and web modules are used read-only).

Search order: the OPTIC_REPO environment variable; vendor/optic in this repository (the copy made by
scripts/sync_optic.py, committed, so the app runs on its own); a folder next to this repository (optic_RCWA_inspect, or
the names a GitHub ZIP download gives: optic_RCWA_inspect-main / -master); C:/Github/optic_RCWA_inspect. The first that
contains engine/aos and web/geom wins. To try a newer optic without copying it, set OPTIC_REPO to its folder.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VENDOR = os.path.join(ROOT, 'vendor', 'optic')
NAMES = ('optic_RCWA_inspect', 'optic_RCWA_inspect-main', 'optic_RCWA_inspect-master')


def candidates():
    env = os.environ.get('OPTIC_REPO')
    if env:
        yield env
    yield VENDOR
    parent = os.path.dirname(ROOT)
    for n in NAMES:
        yield os.path.join(parent, n)
    yield 'C:/Github/optic_RCWA_inspect'


def is_optic(p):
    return os.path.isdir(os.path.join(p, 'engine', 'aos')) and os.path.isdir(os.path.join(p, 'web', 'geom'))


def optic_repo():
    for p in candidates():
        if p and is_optic(p):
            return os.path.abspath(p)
    return os.environ.get('OPTIC_REPO') or VENDOR


def optic_version(p=None):
    """Which optic the app uses: VERSION of a copy (vendor/optic, the program's bundle), else the folder's git commit."""
    p = p or optic_repo()
    try:
        with open(os.path.join(p, 'VERSION'), encoding='utf-8') as f:
            return f.read().strip()
    except OSError:
        pass
    try:
        import subprocess
        out = subprocess.run(['git', '-C', p, 'log', '-1', '--format=%h %cs %s'], capture_output=True, text=True, encoding='utf-8', timeout=5).stdout.strip()
        return (out + '  (live folder)') if out else 'unknown'
    except Exception:
        return 'unknown'
