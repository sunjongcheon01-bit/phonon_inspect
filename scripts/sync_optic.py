"""Copy the parts of optic_RCWA_inspect that this app uses into vendor/optic, so phonon_inspect runs on its own.

  python scripts/sync_optic.py                 (source: OPTIC_SRC, else ../optic_RCWA_inspect, else C:/Github/...)
  python scripts/sync_optic.py D:/path/to/optic_RCWA_inspect

What is copied (same layout as the optic repository, so phonon/paths.py and optic's own engine find everything):
  engine/aos/*.py   RCWA engine (Python, used by phonon/optics_rcwa.py)
  data/nk.json      optical constants (aos.materials reads <root>/data/nk.json)
  web/              Studio geometry engine, 3D view, charts, lattice detection (imported by the page as /optic/...)
  vendor/           manifold (geometry kernel) and three.js
vendor/optic/VERSION records the optic commit copied (and "+ local changes" when its working tree was not clean).
The copy is replaced as a whole; optic changes reach this app only when this script is run again and the result is
committed. The optical-map cache keys on the engine files (phonon/cache.py), so a changed engine is recomputed.
"""
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, 'vendor', 'optic')
SKIP = {'__pycache__', '.git', 'node_modules', '.venv'}
SKIP_FILES = {'ref.json', 'ref2.json', 'make_ref.py', 'make_ref2.py'}    # optic's own test references


def source():
    if len(sys.argv) > 1:
        return sys.argv[1]
    for p in (os.environ.get('OPTIC_SRC'), os.path.join(os.path.dirname(ROOT), 'optic_RCWA_inspect'), 'C:/Github/optic_RCWA_inspect'):
        if p and os.path.isdir(os.path.join(p, 'engine', 'aos')):
            return p
    sys.exit('optic_RCWA_inspect 폴더를 찾지 못했습니다: python scripts/sync_optic.py <경로>')


def copytree(src, dst, py_only=False):
    def ignore(d, names):
        out = {n for n in names if n in SKIP or n in SKIP_FILES}
        if py_only:
            out |= {n for n in names if os.path.isfile(os.path.join(d, n)) and not n.endswith('.py')}
        return out
    shutil.copytree(src, dst, ignore=ignore)


def git(src, *args):
    try:
        return subprocess.run(['git', '-C', src, *args], capture_output=True, text=True, encoding='utf-8').stdout.strip()
    except Exception:
        return ''


def main():
    src = os.path.abspath(source())
    if os.path.abspath(src) == os.path.abspath(DEST):
        sys.exit('원본이 vendor/optic 자신입니다 — optic_RCWA_inspect 경로를 주세요.')
    shutil.rmtree(DEST, ignore_errors=True)
    copytree(os.path.join(src, 'engine', 'aos'), os.path.join(DEST, 'engine', 'aos'), py_only=True)
    copytree(os.path.join(src, 'web'), os.path.join(DEST, 'web'))
    copytree(os.path.join(src, 'vendor'), os.path.join(DEST, 'vendor'))
    os.makedirs(os.path.join(DEST, 'data'))
    shutil.copy2(os.path.join(src, 'data', 'nk.json'), os.path.join(DEST, 'data'))
    rev = git(src, 'log', '-1', '--format=%h %cs %s') or 'unknown'
    dirty = git(src, 'status', '--porcelain', '--', 'engine/aos', 'web', 'vendor', 'data/nk.json')
    with open(os.path.join(DEST, 'VERSION'), 'w', encoding='utf-8', newline='\n') as f:
        f.write(f'{rev}{"  + local changes" if dirty else ""}\n')
    n = sum(len(fs) for _, _, fs in os.walk(DEST))
    size = sum(os.path.getsize(os.path.join(d, x)) for d, _, fs in os.walk(DEST) for x in fs)
    print(f'{src} -> vendor/optic: {n} files, {size / 1e6:.1f} MB, optic {rev}{" + local changes" if dirty else ""}')


if __name__ == '__main__':
    main()
