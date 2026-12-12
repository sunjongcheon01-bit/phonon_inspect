"""Build the stand-alone program (Windows, PyInstaller onedir): dist/PHONON/PHONON.exe + _internal/.

  python scripts/build_exe.py            (needs PyInstaller; with numba installed the 3D kernels are included)

Stages the app files (this repository's page and Python sources, optic_RCWA_inspect's engine/aos, web, vendor and its
optical constants data/nk.json) into build/stage, then freezes scripts/phonon_app.py with them as data. The Python
sources stay plain files in the bundle (phonon_app.py puts them on sys.path) so numba can cache compiled kernels.
PyInstaller is taken from this Python, or from the PYI_SITE folder (e.g. another environment's site-packages that
has it: only PyInstaller and its helper packages are used from there).
"""
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from phonon.paths import optic_repo  # noqa: E402

OPTIC = optic_repo()
BUILD = os.path.join(ROOT, 'build')
STAGE = os.path.join(BUILD, 'stage')
PYI_PKGS = ('PyInstaller', '_pyinstaller_hooks_contrib', 'altgraph', 'pefile.py', 'peutils.py', 'ordlookup', 'win32ctypes', 'packaging')


def copytree(src, dst, py_only=False):
    def ignore(d, names):
        out = {n for n in names if n in ('__pycache__', '.git', 'node_modules', 'out', 'dist', '.venv')}
        if py_only:
            out |= {n for n in names if os.path.isfile(os.path.join(d, n)) and not n.endswith('.py')}
        return out
    shutil.copytree(src, dst, ignore=ignore, dirs_exist_ok=True)


def stage():
    shutil.rmtree(STAGE, ignore_errors=True)
    app = os.path.join(STAGE, 'app')
    os.makedirs(os.path.join(app, 'scripts'))
    shutil.copy2(os.path.join(ROOT, 'index.html'), app)
    copytree(os.path.join(ROOT, 'web'), os.path.join(app, 'web'))
    copytree(os.path.join(ROOT, 'studio', 'projects'), os.path.join(app, 'studio', 'projects'))
    copytree(os.path.join(ROOT, 'phonon'), os.path.join(app, 'phonon'), py_only=True)
    shutil.copy2(os.path.join(ROOT, 'scripts', 'server.py'), os.path.join(app, 'scripts'))
    opt = os.path.join(app, 'optic')
    copytree(os.path.join(OPTIC, 'engine', 'aos'), os.path.join(opt, 'engine', 'aos'), py_only=True)
    copytree(os.path.join(OPTIC, 'web'), os.path.join(opt, 'web'))
    copytree(os.path.join(OPTIC, 'vendor'), os.path.join(opt, 'vendor'))
    os.makedirs(os.path.join(STAGE, 'data'))
    shutil.copy2(os.path.join(OPTIC, 'data', 'nk.json'), os.path.join(STAGE, 'data'))   # aos.materials reads _MEIPASS/data
    try:              # which optic_RCWA_inspect commit is bundled (app/optic/VERSION)
        rev = subprocess.run(['git', '-C', OPTIC, 'log', '-1', '--format=%h %cs %s'], capture_output=True, text=True).stdout.strip()
    except Exception:
        rev = ''
    with open(os.path.join(opt, 'VERSION'), 'w', encoding='utf-8') as f:
        f.write((rev or 'unknown') + '\n')
    print('optic_RCWA_inspect:', rev or 'unknown', flush=True)


def pyi_env():
    env = dict(os.environ)
    site = os.environ.get('PYI_SITE')
    if site:          # only PyInstaller and its helpers from there (not their numpy etc.)
        pk = os.path.join(BUILD, 'pyi_pkgs')
        shutil.rmtree(pk, ignore_errors=True)
        os.makedirs(pk)
        for n in os.listdir(site):
            base = n.split('-')[0].lower()
            if n in PYI_PKGS or (n.endswith('.dist-info') and base in ('pyinstaller', 'pyinstaller_hooks_contrib', 'altgraph', 'pefile', 'pywin32_ctypes', 'packaging')):
                src, dst = os.path.join(site, n), os.path.join(pk, n)
                (shutil.copytree if os.path.isdir(src) else shutil.copy2)(src, dst)
        env['PYTHONPATH'] = pk
    return env


def main():
    stage()
    sep = ';' if os.name == 'nt' else ':'
    cmd = [sys.executable, '-m', 'PyInstaller', '--noconfirm', '--clean', '--onedir', '--console', '--name', 'PHONON',
           '--distpath', os.path.join(ROOT, 'dist'), '--workpath', os.path.join(BUILD, 'pyi'), '--specpath', BUILD,
           '--add-data', f'{os.path.join(STAGE, "app")}{sep}app', '--add-data', f'{os.path.join(STAGE, "data")}{sep}data',
           '--exclude-module', 'tkinter', '--exclude-module', 'matplotlib', '--exclude-module', 'pandas',
           '--exclude-module', 'IPython', '--exclude-module', 'pytest', '--exclude-module', 'phonon', '--exclude-module', 'aos',
           os.path.join(ROOT, 'scripts', 'phonon_app.py')]
    print(' '.join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=pyi_env(), cwd=ROOT)
    out = os.path.join(ROOT, 'dist', 'PHONON')
    size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(out) for f in fs)
    print(f'built {out}  ({size / 1e6:.0f} MB)')


if __name__ == '__main__':
    main()
