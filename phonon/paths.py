"""Where the optic_RCWA_inspect folder is (its Studio engine, RCWA engine and web modules are used read-only).

Search order: the OPTIC_REPO environment variable; a folder next to this repository (optic_RCWA_inspect, or the
names a GitHub ZIP download gives: optic_RCWA_inspect-main / -master); C:/Github/optic_RCWA_inspect. The first that
contains engine/aos and web/geom wins, so on another PC it is enough to unpack both projects side by side.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAMES = ('optic_RCWA_inspect', 'optic_RCWA_inspect-main', 'optic_RCWA_inspect-master')


def candidates():
    env = os.environ.get('OPTIC_REPO')
    if env:
        yield env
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
    return os.environ.get('OPTIC_REPO') or os.path.join(os.path.dirname(ROOT), 'optic_RCWA_inspect')
