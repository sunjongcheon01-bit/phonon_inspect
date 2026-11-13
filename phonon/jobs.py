"""Background jobs for the web page: each job runs in its own process (cancel = terminate), reporting progress and
results through a queue. Kinds:

  optics  RCWA pump absorption and probe sensitivity maps of one voxel grid
  run     FDTD of one voxel grid: the 1D effective medium (always, reported first as a partial result) and, with
          settings.dims == '3d', the 3D voxel model; optical maps from RCWA are computed once and shared

Request: { kind, vox: (studio2vox / web voxFile format), mats: { studioId: { key, edit: {rho, vL, ...} } },
           settings: { pump, probe, tEnd, atten, nharm, dims, framePs } }
"""
import base64
import json
import multiprocessing as mp
import os
import threading
import time
import traceback
import uuid
from dataclasses import replace

import numpy as np

EDITABLE = ('rho', 'vL', 'vT', 'alpha100', 'gamma')


def b64f(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype='<f4').tobytes()).decode()


def grid_from_vox(d):
    from .structure import Grid
    ids = np.frombuffer(base64.b64decode(d['ids']), dtype=np.uint8).reshape(d['nz'], d['ny'], d['nx']).copy()
    return Grid(ids, list(d['mats']), d['hx'], d['hy'], d['hz'], name=d.get('name', ''))


def apply_materials(cfg):
    """Studio material ids -> (possibly edited) entries of the acoustic table, and their optical mapping."""
    from . import materials as M
    from . import optics_rcwa as O
    for sid, c in (cfg or {}).items():
        key = c.get('key') or sid
        base = M.get(key)
        edit = {k: float(v) for k, v in (c.get('edit') or {}).items() if k in EDITABLE}
        M._T[sid.lower()] = replace(base, key=sid, **edit)
        if sid not in O.OPT_MAP and key in O.OPT_MAP:
            O.OPT_MAP[sid] = O.OPT_MAP[key]


def highpass(t, x, ps=20.0):
    n = max(3, int(round(ps / (t[1] - t[0]))))
    k = np.ones(n) / n
    return x - np.convolve(np.pad(x, (n // 2, n - 1 - n // 2), mode='edge'), k, mode='valid')


def pack_optics(sim):
    pump, probe = sim.optmaps
    ks, j = sim.k_surf, sim.ny // 2
    dT = sim.dT if sim.dT.ndim == 3 and sim.dT.shape[1] > 1 else None
    q = pump['q']
    qn = q / (q.max() or 1)
    G = np.abs(probe['Wpe'])
    return {
        'nzPad': int(q.shape[0]), 'nx': int(q.shape[2]), 'ny': int(q.shape[1]), 'kSurf': int(ks),
        'dTsec': b64f(qn[:, j, :]), 'dTprof': b64f(qn.mean(axis=(1, 2))),
        'sensSec': b64f(G[:, j, :] / (G.max() or 1)), 'sensProf': b64f(G.sum(axis=(1, 2)) / (G.sum(axis=(1, 2)).max() or 1)),
        'R': pump['R'], 'A': pump['A'], 'absGrid': pump['qsum'], 'Rprobe': probe['R'], 'dTmax3d': dT is not None,
    }


def pack_run(r, sim, dims, frame_every):
    t = r['t']
    out = {'dims': dims, 't': b64f(t), 'nt': int(len(t)), 'dR': b64f(r['dR']), 'us': b64f(np.array(r['us']) * 1e12),
           'dRac': b64f(highpass(t, r['dR'])), 'usac': b64f(highpass(t, np.array(r['us']) * 1e12)),
           'kSurf': int(r['k_surf']), 'dz': float(r['dz'] * 1e9), 'dt': float(r['dt'] * 1e12), 'steps': int(r['steps']),
           'wall': float(r['wall'])}
    eta = r['eta'][::2]                                       # every 1 ps (records are 0.5 ps)
    out.update(etaNt=int(eta.shape[0]), etaNz=int(eta.shape[1]), eta=b64f(eta), etaT0=float(t[0]), etaDt=float(t[2] - t[0]))
    if r['snaps']:
        fr = np.array([s[1] for s in r['snaps']], np.float32)   # (nf, nz, nx)
        sc = float(np.percentile(np.abs(fr), 99.7)) or 1.0
        q = np.clip(np.round(fr / sc * 127), -127, 127).astype(np.int8)
        out.update(frames=base64.b64encode(q.tobytes()).decode(), frameT=[float(s[0]) for s in r['snaps']],
                   frameShape=list(fr.shape[1:]), frameScale=sc)
    return out


def worker(req, q):
    try:
        from . import fdtd as F
        apply_materials(req.get('mats'))
        g = grid_from_vox(req['vox'])
        s = req.get('settings') or {}
        pump, probe = float(s.get('pump', 400)), float(s.get('probe') or s.get('pump', 400))
        tEnd, atten, nharm = float(s.get('tEnd', 800)), float(s.get('atten', 1.0)), int(s.get('nharm', 121))
        dims = s.get('dims', '1d')
        q.put(('progress', 0.01, 'RCWA 광학 맵'))
        w_opt = 0.15 if (req['kind'] == 'run' and dims == '3d') else (0.6 if req['kind'] == 'run' else 1.0)
        sim3 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', nharm=nharm, atten=atten,
                     progress=lambda f: q.put(('progress', w_opt * f, 'RCWA 광학 맵')))
        opt = pack_optics(sim3)
        if req['kind'] == 'optics':
            q.put(('done', {'optics': opt}))
            return
        q.put(('partial', {'optics': opt}))
        q.put(('progress', w_opt, '1D 계산'))
        s1 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', effective_1d=True, optmaps=sim3.optmaps, atten=atten)
        r1 = pack_run(s1.run(tEnd, progress=False), s1, '1d', 0)
        q.put(('partial', {'optics': opt, 'r1': r1}))
        if dims != '3d':
            q.put(('done', {'optics': opt, 'r1': r1}))
            return
        fps = float(s.get('framePs', 10))
        snaps = tuple(np.arange(0, tEnd + 1e-9, fps))
        store = FrameStore(req.get('_store'), sim3) if req.get('_store') else None
        def cb(f):
            q.put(('progress', w_opt + (1 - w_opt) * f, '3D 계산'))
        r3 = pack_run(sim3.run(tEnd, snap_ps=snaps, progress=False, cb=cb, on_snap=store.add if store else None), sim3, '3d', fps)
        if store:
            q.put(('progress', 0.99, '3D 프레임 저장'))
            r3['store'] = store.save()
        q.put(('done', {'optics': opt, 'r1': r1, 'r3': r3}))
    except Exception as e:
        q.put(('error', f'{type(e).__name__}: {e}', traceback.format_exc()))


class FrameStore:
    """Full 3D frames (eta_zz, down part, up part) at every snapshot, int8 with a scale per frame and component,
    laterally decimated to at most ~64 x 64. Saved as <path>.npy (nf, 3, nz, ny', nx') int8 + <path>.json."""

    def __init__(self, path, sim):
        self.path, self.sim = path, sim
        self.s = max(1, int(np.ceil(np.sqrt(sim.nx * sim.ny / 4096))))
        self.q, self.sc, self.t = [], [], []

    def add(self, t, sim):
        e = sim.strain()
        d, u = sim.split_strain()
        fr, sc = [], []
        for a in (e, d, u):
            a = a[:, ::self.s, ::self.s]
            m = float(np.abs(a).max()) or 1.0
            fr.append(np.clip(np.round(a / m * 127), -127, 127).astype(np.int8))
            sc.append(m)
        self.q.append(np.stack(fr))
        self.sc.append(sc)
        self.t.append(float(t))

    def save(self):
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        arr = np.stack(self.q)
        np.save(self.path + '.npy', arr)
        sim = self.sim
        meta = {'t': self.t, 'scale': self.sc, 'shape': list(arr.shape), 'stride': self.s, 'kSurf': int(sim.k_surf),
                'hx': float(sim.dx * 1e9 * self.s), 'hy': float(sim.dy * 1e9 * self.s), 'hz': float(sim.dz * 1e9)}
        with open(self.path + '.json', 'w') as f:
            json.dump(meta, f)
        return {'id': os.path.basename(self.path), **{k: meta[k] for k in ('shape', 'stride', 'hx', 'hy', 'hz')}}


def read_slice(root, sid, plane, pos, comp):
    """One plane of every frame of a store, re-quantized to int8 with one scale for all frames (99.7th percentile)."""
    base = os.path.join(root, os.path.basename(sid))
    with open(base + '.json') as f:
        meta = json.load(f)
    a = np.load(base + '.npy', mmap_mode='r')                       # (nf, 3, nz, ny, nx)
    ci = {'all': 0, 'down': 1, 'up': 2}[comp]
    nf, _, nz, ny, nx = a.shape
    if plane == 'xz':
        pos = int(np.clip(pos, 0, ny - 1)); sl = np.asarray(a[:, ci, :, pos, :], np.float32)
    elif plane == 'yz':
        pos = int(np.clip(pos, 0, nx - 1)); sl = np.asarray(a[:, ci, :, :, pos], np.float32)
    else:
        pos = int(np.clip(pos, 0, nz - 1)); sl = np.asarray(a[:, ci, pos, :, :], np.float32)
    sc = np.array([s[ci] for s in meta['scale']], np.float32) / 127
    sl *= sc[:, None, None]
    m = float(np.percentile(np.abs(sl), 99.7)) or 1.0
    q = np.clip(np.round(sl / m * 127), -127, 127).astype(np.int8)
    return {'t': meta['t'], 'shape': list(q.shape), 'scale': m, 'pos': pos, 'plane': plane, 'comp': comp,
            'frames': base64.b64encode(q.tobytes()).decode(), 'kSurf': meta['kSurf'],
            'hx': meta['hx'], 'hy': meta['hy'], 'hz': meta['hz'], 'dims': [nz, ny, nx]}


class Jobs:
    def __init__(self, store_root=None):
        self.store_root = store_root
        self.jobs = {}
        self.ctx = mp.get_context('spawn')
        self.lock = threading.Lock()

    def submit(self, req):
        jid = uuid.uuid4().hex[:12]
        if self.store_root and req.get('kind') == 'run' and (req.get('settings') or {}).get('dims') == '3d':
            req['_store'] = os.path.join(self.store_root, 'f' + jid)
            self._prune()
        q = self.ctx.Queue()
        p = self.ctx.Process(target=worker, args=(req, q), daemon=True)
        job = {'status': 'running', 'progress': 0.0, 'message': '시작', 'partial': None, 'result': None, 'error': None,
               't0': time.time(), 'kind': req.get('kind')}
        with self.lock:
            self.jobs[jid] = (job, p, q)
        p.start()
        threading.Thread(target=self._pump, args=(jid,), daemon=True).start()
        return jid

    def _pump(self, jid):
        job, p, q = self.jobs[jid]
        while job['status'] == 'running':
            try:
                m = q.get(timeout=0.5)
            except Exception:
                if not p.is_alive() and job['status'] == 'running':
                    job.update(status='error', error='계산 프로세스가 끝났습니다 (메모리 부족이거나 강제 종료)')
                continue
            if m[0] == 'progress':
                job.update(progress=m[1], message=m[2])
            elif m[0] == 'partial':
                job['partial'] = m[1]
                job['seq'] = job.get('seq', 0) + 1
            elif m[0] == 'done':
                job.update(status='done', result=m[1], progress=1.0)
            elif m[0] == 'error':
                job.update(status='error', error=m[1], trace=m[2])

    def status(self, jid, since=-1):
        e = self.jobs.get(jid)
        if not e:
            return None
        job = e[0]
        out = {k: job[k] for k in ('status', 'progress', 'message', 'error', 'kind')}
        out['elapsed'] = time.time() - job['t0']
        out['seq'] = job.get('seq', 0)
        if job['status'] == 'done':
            out['result'] = job['result']
        elif out['seq'] > since:
            out['partial'] = job['partial']
        return out

    def _prune(self, keep=6):
        try:
            fs = sorted((f for f in os.listdir(self.store_root) if f.endswith('.npy')), key=lambda f: os.path.getmtime(os.path.join(self.store_root, f)))
            for f in fs[:-keep]:
                for ext in ('.npy', '.json'):
                    try:
                        os.remove(os.path.join(self.store_root, f[:-4] + ext))
                    except OSError:
                        pass
        except OSError:
            pass

    def cancel(self, jid):
        e = self.jobs.get(jid)
        if not e:
            return False
        job, p, _ = e
        if job['status'] == 'running':
            p.terminate()
            job['status'] = 'cancelled'
        return True
