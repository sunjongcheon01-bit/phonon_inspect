"""The oxide / poly-Si example as voxels: made with studio/studio2vox.mjs when out/ does not have it yet."""
import os
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))


def path(U=0):
    p = os.path.join(ROOT, 'out', f'sf_OP_K10{f"_U{U}" if U else ""}.vox.json')
    if not os.path.exists(p):
        subprocess.run(['node', os.path.join(ROOT, 'studio', 'studio2vox.mjs'), '--project', os.path.join(ROOT, 'studio', 'projects', 'stairfree_OP.json'),
                        '--set', f'U={U}', '--out', p], check=True, capture_output=True, stdin=subprocess.DEVNULL)
    return p
