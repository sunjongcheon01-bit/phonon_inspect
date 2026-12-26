"""Work units for the worker pool and the job runner used by the local server.

Workers read the model from its JSON file (written once by the server) and keep the decoded rasters per file, so
a spectrum over many wavelengths sends only the file path and the condition to each task.

Workers are processes (source runs) or threads (the single-file program, where some antivirus products kill a
program that keeps starting copies of itself). The heavy linear algebra releases the GIL, so threads also run in
parallel. If worker processes die anyway, the runner switches to threads and repeats the job.
"""
import json
import os
import sys
import threading
import time
import traceback
import uuid
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

import aos  # noqa: F401  (one BLAS thread per process, before numpy)
import numpy as np

from . import analysis, resonance, defect, lightpath, materials, restype
from .lattice import harmonics, kvectors
from .model import b64f, decode_rasters, epsmap
from .model import stack as make_stack
from .rcwa import layer_modes, unique_keys

_WCACHE = {}
_WLOCK = threading.Lock()


def _load(path):
    with _WLOCK:
        if path not in _WCACHE:
            with open(path, encoding='utf-8') as f:
                model = json.load(f)
            if len(_WCACHE) >= 4:
                _WCACHE.pop(next(iter(_WCACHE)))
            _WCACHE[path] = (model, decode_rasters(model))
        return _WCACHE[path]


def _ram_bytes():
    """Physical memory of this PC in bytes (0 if it cannot be read)."""
    try:
        if sys.platform == 'win32':
            import ctypes

            class _MS(ctypes.Structure):
                _fields_ = [('dwLength', ctypes.c_ulong), ('dwMemoryLoad', ctypes.c_ulong)] + \
                           [(n, ctypes.c_ulonglong) for n in ('total', 'avail', 'tpage', 'apage', 'tvirt', 'avirt', 'aext')]
            s = _MS()
            s.dwLength = ctypes.sizeof(_MS)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
            return int(s.total)
        return os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES')
    except Exception:
        return 0


RAM = _ram_bytes()


def task_bytes(nharm, ndistinct, nlayers=0):
    """Memory one RCWA task can hold at once, in 2N x 2N complex matrices (at 3721 orders one is 0.9 GB): the
    modes of every distinct cross-section (W, V, their inverses and the Fourier blocks, about 5), per layer the
    reflection matrix and LU factors kept for the fields (2), per neighbouring pair of cross-sections 2 more, and
    work arrays."""
    n2 = 2 * int(nharm)
    nd, nl = max(1, int(ndistinct)), max(0, int(nlayers))
    return (5 * nd + 2 * nl + 2 * min(nl + 1, nd * nd) + 8) * n2 * n2 * 16


try:
    from threadpoolctl import threadpool_limits
except Exception:       # optional: without it every task keeps one BLAS thread, as before
    threadpool_limits = None


def _in_threads(n, fn, *args):
    """Runs one task with n BLAS threads. The engine keeps one BLAS thread per task (many tasks in parallel are
    faster for ordinary sizes); a task with thousands of orders, when memory lets only a few run at once, gets the
    idle cores instead (eig about 1.8x, inverses and products about 4x faster on 7 cores). In thread mode the
    limit is process-wide while the task runs."""
    if n <= 1 or threadpool_limits is None:
        return fn(*args)
    # the limit is process-wide in thread mode: tasks that overlap share one raise, and the last one out restores the
    # original (nested with-blocks left in another order would leave the raised count behind for every later task)
    global _RAISED, _RAISE_N
    with _RAISE_LOCK:
        if _RAISE_N == 0:
            _RAISED = threadpool_limits(limits=n, user_api='blas')
        _RAISE_N += 1
    try:
        return fn(*args)
    finally:
        with _RAISE_LOCK:
            _RAISE_N -= 1
            if _RAISE_N == 0 and _RAISED is not None:
                _RAISED.restore_original_limits()
                _RAISED = None


_RAISE_LOCK, _RAISED, _RAISE_N = threading.Lock(), None, 0


def _watch_parent():
    """Worker initializer: exit when the server process goes away (a killed server would otherwise leave its
    workers running on Windows)."""
    import multiprocessing
    import multiprocessing.connection
    p = multiprocessing.parent_process()
    if p is None:
        return

    def watch():
        multiprocessing.connection.wait([p.sentinel])
        os._exit(0)
    threading.Thread(target=watch, daemon=True).start()


def task_modes(path, lam, kx, ky, nharm, factor, key):
    model, rasters = _load(path)
    st = make_stack(model, lam, rasters)
    mn = harmonics(st.a1, st.a2, int(nharm), st.one_d)
    k0 = 2 * np.pi / lam
    Kx, Ky = kvectors(st.a1, st.a2, mn, kx, ky, k0)
    return key, layer_modes(st, key, Kx, Ky, mn, factor)


def task_reach(path, spec_json, lam, theta, phi, nharm, factor, regions=None):
    """R, T (as task_quick) and the light reaching the drawn defect: mean |E|^2 over the defect for s and p
    (incident = 1, defect.field_gram) and the defect's scattering strength at this wavelength."""
    model, rasters = _load(path)
    st, vox = _defect_model(path, spec_json, lam)
    kx, ky = analysis.incidence(lam, theta, phi, st.ambient)
    sol = defect.solve_at(st, lam, kx, ky, nharm, factor)
    en = sol.energy()
    out = {'lam': lam, 'theta': theta, 'nharm': int(sol.N), 'R': en['R'].tolist(), 'T': en['T'].tolist(), 'A': en['A'].T.tolist(),
           'R0': sol.reflected()[0][sol.i0].tolist()}
    G = defect.field_gram(vox, [defect.group_fields(sol, g) for g in vox['groups']])
    out['reach'] = [float(np.real(G[0, 0])), float(np.real(G[1, 1]))]
    out['Sd'] = defect.defect_strength(vox, lam)
    if regions:
        out['regions'] = analysis.region_indices(sol, rasters, float(regions.get('side', 10.0)), int(regions.get('nz', 60)),
                                                 ng=40, rois=regions.get('rois') or (), compact=True)
    return out


def task_quick(path, lam, theta, phi, nharm, factor, regions=None, fast=False):
    model, rasters = _load(path)
    st = make_stack(model, lam, rasters)
    return analysis.quick(st, lam, theta, phi, nharm, factor, rasters, regions, fast=fast)


def task_path(path, spec_json, lam, kx, ky, nharm, factor, states, cut, budget):
    """One direction of the light path view (lightpath.direction_maps) of the perfect structure."""
    model, rasters = _load(path)
    if spec_json:
        st, vox = _defect_model(path, spec_json, lam)
    else:
        st, vox = make_stack(model, lam, rasters), None
    states = [(np.array([complex(*a) for a in c]), float(w)) for c, w in states]
    r = lightpath.direction_maps(st, rasters, vox, lam, kx, ky, nharm, factor, states, cut, budget=budget)
    r.pop('n', None)
    return r


def task_restype_field(path, lam, lam_base, theta, phi, nharm, factor, pol):
    """Where the extra field of a line sits (restype.field_evidence): solves at the line and just off it."""
    model, rasters = _load(path)
    sols = []
    for l in (lam, lam_base):
        st = make_stack(model, l, rasters)
        kx, ky = analysis.incidence(l, theta, phi, st.ambient)
        sols.append(defect.solve_at(st, l, kx, ky, nharm, factor))
    w = {'s': [1.0, 0.0], 'p': [0.0, 1.0]}.get(pol, [0.5, 0.5])
    return restype.field_evidence(sols[0], sols[1], rasters, np.array(w))


_VCACHE = {}
_PCACHE = {}
_BLOCK = threading.Lock()


def _defect_model(path, spec_json, lam):
    """Stack and defect voxels of (model file, defect spec, wavelength), built once per worker (threads share it)."""
    key = (path, spec_json, float(lam))
    with _BLOCK:
        if key not in _VCACHE:
            model, rasters = _load(path)
            st = make_stack(model, lam, rasters)
            spec = json.loads(spec_json)
            vox = defect.build_drawn(st, model, spec, lam) if spec.get('kind') == 'drawn' else defect.build(st, spec, lam)
            if any(not np.all(np.isfinite(g['T'])) for g in vox['groups']):
                raise ValueError('결함 유전율 계산에 숫자가 아닌 값(NaN)이 생겼습니다 — 결함 재료의 n, k 데이터가 이 파장에 있는지 확인하세요.')
            vox['bins'] = defect.depth_bins(vox)
            if len(_VCACHE) >= 2:
                _VCACHE.pop(next(iter(_VCACHE)))
            _VCACHE[key] = (st, vox)
        return _VCACHE[key]


def task_defect_ill(path, spec_json, lam, kx, ky, nharm, factor, na):
    """One illumination direction: drive fields at the defect (s, p), the perfect array's orders in the NA, and
    the Gram of the perfect array's field at the defect (the light index 1 'reach' is that field in every mode, as in
    the spectrum: with the periodic-defect field the drive field is another quantity)."""
    st, vox = _defect_model(path, spec_json, lam)
    sol = defect.solve_at(st, lam, kx, ky, nharm, factor)
    orders = defect.orders_in_na(sol, na)
    drive, zoff = vox.get('pstack'), vox.get('zoff', 0.0)
    gperf = None
    if drive is not None:           # a supercell (cells n1 x n2) keeps the reciprocal resolution: orders x n1 n2
        gperf = defect.field_gram(vox, [defect.group_fields(sol, g) for g in vox['groups']])
        sol = defect.solve_at(drive, lam, kx, ky, int(nharm) * vox.get('pmult', 1), factor)
    return [defect.group_fields(sol, g, zoff if drive is not None else 0.0).astype(np.complex64) for g in vox['groups']], orders, gperf


def task_area_ill(path, spec_json, lam, kx, ky, nharm, factor, na):
    """Area field, one illumination direction: the perfect array's orders in the NA (background) and the change of
    every propagating reflected order with the defect in every cell (s, p), referred to the old surface."""
    st, vox = _defect_model(path, spec_json, lam)
    s0 = defect.solve_at(st, lam, kx, ky, nharm, factor)
    s1 = defect.solve_at(vox['pstack'], lam, kx, ky, nharm, factor)
    o0, a0, a1 = defect.orders_in_na(s0, na), defect.orders_in_na(s0, 0.999), defect.orders_in_na(s1, 0.999)
    if a0['k'].shape != a1['k'].shape or not np.allclose(a0['k'], a1['k']):
        raise ValueError('면적 반사율: 정상 구조와 결함 구조의 회절 차수가 다릅니다')
    zoff = float(vox.get('zoff', 0.0))
    amp1 = a1['amp']
    if zoff > 0:                    # the defect stack starts zoff above the old surface (changes in the air)
        kk = s0.k0 * np.sqrt(np.real(st.ambient))
        kz = np.sqrt(np.maximum(kk * kk - (a1['k'] ** 2).sum(axis=1), 0))
        amp1 = amp1 * np.exp(-1j * kz * zoff)[:, None, None]
    return o0, {'k': a0['k'], 'amp': amp1 - a0['amp']}


def task_defect_det(path, spec_json, lam, kx, ky, nharm, factor, ppath):
    """One detection direction: overlaps of its reciprocal field with the polarization currents (file ppath)."""
    st, vox = _defect_model(path, spec_json, lam)
    with _BLOCK:
        if ppath not in _PCACHE:
            with np.load(ppath) as z:
                _PCACHE.clear()
                _PCACHE[ppath] = [z[f'g{i}'] for i in range(len(vox['groups']))]
        Pc = _PCACHE[ppath]
    return defect.overlap(st, vox, Pc, vox['bins'], lam, kx, ky, nharm, factor, light=True)


class Jobs:
    """Background jobs (one thread each) sharing one worker pool (processes or threads, see the module note)."""

    MODEL_KEEP = 20      # model files handed to the workers: the latest few are reused, older ones deleted

    def __init__(self, cache_dir, workers=None, mode=None):
        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)
        self._clean_cache(older_than=1800)      # earlier sessions' model / polarization files (30 min: another server may share it)
        self.workers = workers or os.cpu_count() or 4
        self.mode = mode or os.environ.get('AOS_WORKERS') or ('thread' if getattr(sys, 'frozen', False) else 'process')
        self.pool = self._make_pool()
        self.jobs = {}
        self.lock = threading.Lock()
        self.last = None            # last solved condition {key, model, rasters, sol} for detail jobs
        self.last_defect = {}       # recent inspections' overlaps by condition, so images can be redrawn (focus, polarization, window)
        # Memory budget: tasks of a job with many orders wait for room instead of all running at once (each holds
        # task_bytes); one task always runs, so a job never stalls.
        self.budget = int(RAM * 0.6) if RAM else 1 << 62
        self.mem_free = self.budget
        self.mem_busy = 0
        self.mem_cv = threading.Condition()
        self._tl = threading.local()

    def _submit(self, fn, *args):
        need = min(getattr(self._tl, 'need', 0), self.budget)
        # when memory lets only a few tasks run at once, each gets the cores the others would have used
        conc = max(1, min(self.workers, self.budget // max(need, 1), getattr(self._tl, 'ntask', self.workers)))
        threads = max(1, self.workers // conc)
        with self.mem_cv:
            while self.mem_busy and need > self.mem_free:
                self.mem_cv.wait()
            self.mem_free -= need
            self.mem_busy += 1

        def done(_):
            with self.mem_cv:
                self.mem_free += need
                self.mem_busy -= 1
                self.mem_cv.notify_all()
        try:
            fut = self.pool.submit(_in_threads, threads, fn, *args)
        except Exception:
            done(None)
            raise
        fut.add_done_callback(done)
        return fut

    def _plan_memory(self, path, s):
        """Memory per task for this job; refuses a job that cannot fit in this PC's memory even one task at a time."""
        n = s.get('nharms') or [s.get('nharm') or 0]
        nh = max(int(v or 0) for v in n)
        try:
            with open(path, encoding='utf-8') as f:
                m = json.load(f)
            nd, nl = len(m.get('rasters') or {}), len(m.get('layers') or [])
        except Exception:
            nd, nl = 1, 0
        dspec = s.get('defect') or {}
        mult = defect.supercell_mult(dspec) if dspec.get('field') == 'periodic' else 1
        if mult > 1:            # the defect's supercell stack: orders x cells, plus up to 40 changed layers
            nh, nd, nl = nh * mult, nd + 40, nl + 80
        elif dspec.get('field') == 'area':      # the defect-in-every-cell stack at the same orders
            nd, nl = nd + 40, nl + 80
        need = task_bytes(nh, nd, nl)
        self._tl.need = need
        # a convergence check knows its task count up front; a short one gives each task the idle cores
        self._tl.ntask = max(1, len(n) * len(s.get('factors') or [1])) if s.get('nharms') else self.workers
        if RAM and need > RAM * 0.85:
            gb = 1 << 30
            raise ValueError(f'메모리가 부족합니다: 차수 {nh}, 서로 다른 단면 {nd}개면 계산 하나에 약 {need / gb:.0f} GB가 필요한데 '
                             f'이 PC 메모리는 {RAM / gb:.0f} GB입니다. 차수를 줄이거나, 단위셀 단계의 "같은 단면 재사용 기준"을 키우거나 '
                             f'테이퍼를 계단으로 단순화해 서로 다른 단면 수를 줄이세요.')

    def _make_pool(self):
        if self.mode == 'thread':
            return ThreadPoolExecutor(max_workers=self.workers)
        return ProcessPoolExecutor(max_workers=self.workers, initializer=_watch_parent)

    def _to_threads(self):
        """Worker processes died (usually an antivirus stopping them): continue with threads."""
        with self.lock:
            if self.mode != 'thread':
                old = self.pool
                self.mode = 'thread'
                self.pool = self._make_pool()
                try:
                    old.shutdown(wait=False, cancel_futures=True)
                except Exception:
                    pass

    def _clean_cache(self, older_than=None, keep=None):
        """Delete cached worker inputs: those older than `older_than` s, or all but the `keep` newest model files.
        They are only inputs for the worker processes (the structure model, polarization data), never results."""
        try:
            fs = [os.path.join(self.cache_dir, f) for f in os.listdir(self.cache_dir)
                  if f.startswith(('model_', 'pol_')) and f.endswith(('.json', '.npz', '.tmp'))]
        except OSError:
            return
        now = time.time()
        if older_than is not None:
            drop = [p for p in fs if now - os.path.getmtime(p) > older_than]
        else:
            models = sorted((p for p in fs if os.path.basename(p).startswith('model_')), key=os.path.getmtime)
            drop = models[:-keep] if keep and len(models) > keep else []
        for p in drop:
            try:
                os.remove(p)
            except OSError:
                pass

    def model_file(self, model, model_id):
        path = os.path.join(self.cache_dir, f'model_{model_id}.json')
        if not os.path.exists(path):
            tmp = path + '.tmp'
            with open(tmp, 'w', encoding='utf-8') as f:
                json.dump(model, f)
            os.replace(tmp, path)
            self._clean_cache(keep=self.MODEL_KEEP)
        else:
            os.utime(path, None)                # recently used: kept by the count limit
        return path

    def start(self, kind, model, model_id, settings):
        jid = uuid.uuid4().hex[:10]
        job = {'id': jid, 'kind': kind, 'status': 'running', 'progress': 0.0, 'message': '', 'result': None,
               'partial': [], 'cancel': False, 't0': time.time()}
        with self.lock:
            self.jobs[jid] = job
            # keep only the last few finished jobs
            done = [k for k, j in self.jobs.items() if j['status'] != 'running']
            for k in done[:-6]:
                self.jobs.pop(k, None)
        path = self.model_file(model, model_id)
        fns = {'solve': self._solve, 'detail': self._detail, 'spectrum': self._spectrum, 'converge': self._converge,
               'dispersion': self._dispersion, 'resonance': self._resonance, 'explore': self._explore, 'path': self._path, 'classify': self._classify,
               'defectgeo': self._defectgeo, 'defect': self._defect, 'defectimg': self._defectimg}
        if kind not in fns:
            raise ValueError(f"이 계산 서버는 '{kind}' 작업을 모릅니다 (이전 버전) — 서버 창을 닫고 OPTIC_SIMULATOR.bat를 다시 실행하세요")
        fn = fns[kind]
        threading.Thread(target=self._run, args=(job, fn, path, settings), daemon=True).start()
        return jid

    def _run(self, job, fn, path, settings):
        try:
            self._plan_memory(path, settings)
            try:
                job['result'] = fn(job, path, settings)
            except BrokenProcessPool:
                self._to_threads()
                try:   # the console may be cp949: report without characters it cannot show, and never fail here
                    print('계산 프로세스가 강제로 종료되었습니다 (보안 프로그램?). 스레드 방식으로 바꿔 다시 계산합니다.', flush=True)
                except Exception:
                    pass
                job['message'] = '계산 프로세스가 막혀 스레드 방식으로 다시 계산 중'
                job['result'] = fn(job, path, settings)
            job['status'] = 'cancelled' if job['cancel'] else 'done'
        except Exception as e:  # reported to the page, with where in the engine it happened
            job['status'] = 'error'
            tb = traceback.extract_tb(e.__traceback__)
            mine = [f for f in tb if os.sep + 'aos' + os.sep in f.filename] or tb
            where = f' (위치: {os.path.basename(mine[-1].filename)} {mine[-1].lineno}줄 {mine[-1].name})' if mine else ''
            job['message'] = f'{type(e).__name__}: {e}{where}'
            try:   # full traceback for a bug report: <cache>/errors.log
                with open(os.path.join(self.cache_dir, 'errors.log'), 'a', encoding='utf-8') as f:
                    f.write(time.strftime('%Y-%m-%d %H:%M:%S') + f' job {job["kind"]}\n' + ''.join(traceback.format_exception(e)) + '\n')
            except Exception:
                pass
            try:
                traceback.print_exc()
            except Exception:
                pass
        job['elapsed'] = time.time() - job['t0']

    def status(self, jid, with_result=True):
        j = self.jobs.get(jid)
        if not j:
            return None
        out = {k: j[k] for k in ('id', 'kind', 'status', 'progress', 'message')}
        out['elapsed'] = j.get('elapsed', time.time() - j['t0'])
        out['partial'] = j['partial']
        if with_result and j['status'] in ('done', 'cancelled'):
            out['result'] = j['result']
        return out

    def cancel(self, jid):
        j = self.jobs.get(jid)
        if j:
            j['cancel'] = True

    # --- job kinds --------------------------------------------------------------------------------------------
    @staticmethod
    def _cond_key(path, s):
        return path + '|' + json.dumps({k: s.get(k) for k in ('lam', 'theta', 'phi', 'nharm', 'factor')}, sort_keys=True)

    def _solution(self, job, path, s, share=0.7):
        """RCWA solution of a condition: the cached one when the model and condition are the same (zoom, other cuts,
        modes of the last result), else layer modes in the process pool and the stack solve here."""
        key = self._cond_key(path, s)
        c = self.last
        if c and c['key'] == key:
            return c['model'], c['rasters'], c['sol'], 0.0
        t0 = time.time()
        model, rasters = _load(path)
        lam = float(s['lam'])
        st = make_stack(model, lam, rasters)
        kx, ky = analysis.incidence(lam, s.get('theta', 0), s.get('phi', 0), st.ambient)
        factor, nharm = s.get('factor', 'nv'), int(s.get('nharm', 121))
        keys = [k for k in unique_keys(st) if st.uniform_eps(k) is None]
        modes = {}
        job['message'] = f'층 모드 계산 ({len(keys)}개 패턴 층)'
        futs = [self._submit(task_modes, path, lam, kx, ky, nharm, factor, k) for k in keys]
        for i, f in enumerate(as_completed(futs)):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                return None
            k, M = f.result()
            modes[k] = M
            job['progress'] = share * (i + 1) / max(1, len(keys))
        job['message'] = '층 연결'
        sol = analysis.solve_condition(st, s, modes)
        self.last = {'key': key, 'model': model, 'rasters': rasters, 'sol': sol}
        return model, rasters, sol, time.time() - t0

    def _solve(self, job, path, s):
        got = self._solution(job, path, s)
        if got is None:
            return None
        model, rasters, sol, t_solve = got
        job['message'] = '장 분포 계산'
        res = analysis.report(model, rasters, sol, s, t_solve)
        job['progress'] = 1.0
        return res

    def _detail(self, job, path, s):
        """Extra pictures of a condition (custom cuts, plan views at any depth, one mode) from the cached solution."""
        got = self._solution(job, path, s, share=0.8)
        if got is None:
            return None
        model, rasters, sol, _ = got
        job['message'] = '그림 계산'
        res = analysis.detail(model, rasters, sol, s.get('requests', {}))
        job['progress'] = 1.0
        return res

    def _spectrum(self, job, path, s):
        lams = [float(v) for v in s['lams']]
        # without region indices only R and T are needed: the fast path (repeated layer runs by S-matrix doubling)
        th, ph, nh, fa = float(s.get('theta', 0)), float(s.get('phi', 0)), int(s.get('nharm', 121)), s.get('factor', 'nv')
        if s.get('reach'):       # light at the drawn defect too: a full solve per wavelength
            spec_json = self._reach_spec(path)
            futs = {self._submit(task_reach, path, spec_json, lam, th, ph, nh, fa, s.get('regions')): lam for lam in lams}
        else:
            futs = {self._submit(task_quick, path, lam, th, ph, nh, fa, s.get('regions'), not s.get('regions')): lam for lam in lams}
        rows = []
        for f in as_completed(futs):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                break
            rows.append(f.result())
            job['partial'] = sorted(rows, key=lambda r: r['lam'])
            job['progress'] = len(rows) / len(lams)
            job['message'] = f'{len(rows)}/{len(lams)} 파장'
        return {'rows': sorted(rows, key=lambda r: r['lam'])}

    @staticmethod
    def _reach_spec(path):
        """Defect spec of the drawn defect for reach maps (the field as it is in the perfect structure)."""
        if not _load(path)[0].get('defect'):
            raise ValueError('결함 위치 도달을 계산하려면 1단계에서 결함을 그려야 합니다')
        return json.dumps({'kind': 'drawn', 'field': 'local'}, sort_keys=True)

    def _dispersion(self, job, path, s):
        """Angle x wavelength map: R, T, R0 at every (theta, lambda) of the grid (fast R/T path), one task each."""
        lams, thetas = [float(v) for v in s['lams']], [float(v) for v in s['thetas']]
        phi, nharm, factor = float(s.get('phi', 0)), int(s.get('nharm', 121)), s.get('factor', 'nv')
        if s.get('reach'):
            spec_json = self._reach_spec(path)
            futs = {self._submit(task_reach, path, spec_json, lam, th, phi, nharm, factor): (th, lam) for th in thetas for lam in lams}
        else:
            futs = {self._submit(task_quick, path, lam, th, phi, nharm, factor, None, True): (th, lam)
                    for th in thetas for lam in lams}
        rows = []
        for f in as_completed(futs):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                break
            r = f.result()
            rows.append({'theta': futs[f][0], 'lam': r['lam'], 'R': r['R'], 'T': r['T'], 'R0': r['R0'],
                         **({'reach': r['reach'], 'Sd': r['Sd']} if 'reach' in r else {})})
            job['progress'] = len(rows) / len(futs)
            job['message'] = f'{len(rows)}/{len(futs)} 조건'
            if len(rows) % 8 == 0 or len(rows) == len(futs):
                job['partial'] = list(rows)
        return {'rows': rows}

    def _resonance(self, job, path, s):
        """One resonance measured precisely: finer and finer sweeps around it (resonance.refine), R/T fast path."""
        theta, phi = float(s.get('theta', 0)), float(s.get('phi', 0))
        nharm, factor, qty, pol = int(s.get('nharm', 121)), s.get('factor', 'nv'), s.get('qty', 'A'), s.get('pol', 'avg')
        done = []

        def evaluate(lams):
            futs = [self._submit(task_quick, path, lam, theta, phi, nharm, factor, None, True) for lam in lams]
            out = [resonance.value(f.result(), qty, pol) for f in futs]
            done.extend(lams)
            job['progress'] = min(0.95, len(done) / 75)
            job['message'] = f'공진 정밀화 {len(done)}파장'
            return out

        res = resonance.refine(evaluate, float(s['lam']), float(s.get('w', 20)), int(s.get('sign', 1)), s.get('lamMin'),
                               s.get('lamMax'), cancelled=lambda: job['cancel'],
                               seed=(s['seed']['lams'], s['seed']['values']) if s.get('seed') else None)
        job['progress'] = 1.0
        return {**res, 'theta': theta, 'qty': qty, 'pol': pol}

    def _classify(self, job, path, s):
        """Likely type of each line (restype): its position and width come from the page; here the line is
        looked at in s and p, at a tilted angle, against the phase-matching conditions of the structure, the
        materials' own absorption, the neighbouring lines and where its extra field sits."""
        theta, phi = float(s.get('theta', 0)), float(s.get('phi', 0))
        nharm, factor, qty, pol = int(s.get('nharm', 121)), s.get('factor', 'nv'), s.get('qty', 'A'), s.get('pol', 'avg')
        lo, hi = float(s.get('lamMin', materials.lam_range()[0])), float(s.get('lamMax', materials.lam_range()[1]))
        model, rasters = _load(path)
        seed = s.get('seed') or {}
        delta = 4.0 if theta + 4 <= 85 else -4.0
        plans, futs = [], {}
        for i, p in enumerate(s['peaks']):
            lam, w = float(p['lam']), p.get('fwhm')
            off = max(2.5 * w if w else 0, 0.03 * lam)
            base = [l for l in (lam - off, lam + off) if lo <= l <= hi] or [lam + off]
            W = min(0.1 * lam + 1.5 * (w or 0.05 * lam), 0.25 * lam)
            grid = [float(l) for l in np.linspace(max(lo, lam - W), min(hi, lam + W), 31)]
            plans.append({'lam': lam, 'base': base, 'grid': grid, 'p': p})
            for l in [lam] + base:
                futs[self._submit(task_quick, path, l, theta, phi, nharm, factor, None, True)] = (i, 'pol', l)
            for l in grid:
                futs[self._submit(task_quick, path, l, theta + delta, phi, nharm, factor, None, True)] = (i, 'ang', l)
            futs[self._submit(task_restype_field, path, lam, base[-1], theta, phi, nharm, factor, pol)] = (i, 'field', None)
        got = [{'pol': {}, 'ang': {}, 'field': None} for _ in plans]
        for n, f in enumerate(as_completed(futs)):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                return None
            i, kind, l = futs[f]
            if kind == 'field':
                got[i]['field'] = f.result()
            else:
                got[i][kind][l] = f.result()
            job['progress'] = (n + 1) / len(futs)
            job['message'] = f'공진 유형 판정 {n + 1}/{len(futs)} 계산'
        out = []
        for pl, g in zip(plans, got):
            p, lam = pl['p'], pl['lam']
            sign = int(p.get('sign', 1))
            st = make_stack(model, lam, rasters)
            ev = restype.geometry_evidence(st, lam, theta, phi, p.get('fwhm'))
            rows = [g['pol'][l] for l in [lam] + pl['base']]
            ev['pol'] = restype.pol_evidence([resonance.value(r, qty, 's') for r in rows], [resonance.value(r, qty, 'p') for r in rows], sign)
            xs = sorted(g['ang'])
            ev['angle'] = restype.angle_evidence(xs, [resonance.value(g['ang'][l], qty, pol) for l in xs], lam, sign, abs(delta), float(p.get('prom', 0)))
            ev['fp'] = restype.fp_evidence(seed.get('lams'), seed.get('values'), lam, sign, float(p.get('prom', 0.01)))
            ev['kpeak'] = restype.kpeak_evidence(lambda l: epsmap(model, l), sorted(st.epsmap), lam)
            ev['field'] = g['field']
            types, conf = restype.score(ev, p.get('Q'), qty, sign, st.one_d, theta, s.get('names'))
            out.append({'lam': lam, 'sign': sign, 'types': types, 'confidence': conf, 'evidence': ev})
        job['progress'] = 1.0
        return {'peaks': out, 'theta': theta, 'qty': qty, 'pol': pol}

    def _converge(self, job, path, s):
        ns = [int(v) for v in s['nharms']]
        lam = float(s['lam'])
        futs = {self._submit(task_quick, path, lam, float(s.get('theta', 0)), float(s.get('phi', 0)), n, f): (n, f)
                for n in ns for f in s.get('factors', [s.get('factor', 'nv')])}
        rows = []
        for f in as_completed(futs):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                break
            r = f.result()
            r['factor'] = futs[f][1]
            r['requested'] = futs[f][0]
            rows.append(r)
            job['partial'] = sorted(rows, key=lambda r: (r['factor'], r['nharm']))
            job['progress'] = len(rows) / len(futs)
            job['message'] = f'{len(rows)}/{len(futs)} 조건'
        return {'rows': sorted(rows, key=lambda r: (r['factor'], r['nharm']))}

    def _defectgeo(self, job, path, s):
        """The defect's shape only (fast preview before the inspection run)."""
        lam = float(s.get('lam', 500))
        st, vox = _defect_model(path, json.dumps(s['defect'], sort_keys=True), lam)
        job['progress'] = 1.0
        return {'info': vox['info'], 'preview': vox['preview']}

    def _defect(self, job, path, s, keep=True, span=(0.0, 1.0)):
        """Bright- and dark-field images of a defect: illumination solves (drive fields), polarization currents,
        detection solves (reciprocal fields), then images. Every solve runs in the pool. keep: remember the solves
        for redrawing; span: the part of the job's progress bar this run fills (the exploration runs many)."""
        tag = s.get('tag', '')
        lam = float(s.get('lam', 500))
        nharm, factor = int(s.get('nharm', 121)), s.get('factor', 'nv')
        opt = s.get('optics', {})
        spec_json = json.dumps(s['defect'], sort_keys=True)
        job['message'] = tag + '결함 형상 만들기'
        st, vox = _defect_model(path, spec_json, lam)
        P = defect.plan(st, lam, opt)
        if s['defect'].get('field') == 'area':
            return self._area(job, path, s, st, vox, P, keep, span)
        c = self.last_defect.get(self._defect_key(path, s))
        if c:   # the same solves as a recent run: only the images (focus, polarization, detector) are new
            job['message'] = tag + '이전 RCWA 풀이 재사용 · 영상 합성'
            res = defect.finish(c['st'], c['vox'], c['lam'], opt, P, c['orders'], c['ovs'], c['ovb'], c['vox']['bins'], c.get('light'))
            res['solves'] = {**c['solves'], 'reused': True}
            job['progress'] = span[0] + span[1]
            return res
        nd, nk = len(P['dirs']), len(P['kdet'])
        total = nd + nk
        job['message'] = tag + f'조명 {nd}방향 계산 (결함 위치의 장)'
        futs = {self._submit(task_defect_ill, path, spec_json, lam, kx, ky, nharm, factor, P['naMax']): i
                for i, (kx, ky, w) in enumerate(P['dirs'])}
        fields, orders, gperf = [None] * nd, [None] * nd, [None] * nd
        for n, f in enumerate(as_completed(futs)):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                return None
            i = futs[f]
            fields[i], orders[i], gperf[i] = f.result()
            job['progress'] = span[0] + span[1] * (n + 1) / total
        ws = defect.voxel_weights(vox)
        Gill = np.array([defect.field_gram(vox, fields[i], ws) for i in range(nd)])
        # reach (light index 1) from the perfect array's field, as everywhere else; the drive field's own Gram is
        # kept as 'self' (the light inside the defect with the periodic-defect field)
        Gself = Gill if gperf[0] is not None else None
        if Gself is not None:
            Gill = np.array(gperf)
        Einc = [np.concatenate([fields[i][gi] for i in range(nd)], axis=-1) for gi in range(len(vox['groups']))]
        Pc = defect.polarization_currents(vox, Einc)
        del Einc, fields
        ppath = os.path.join(self.cache_dir, 'pol_' + job['id'] + '_' + uuid.uuid4().hex[:6] + '.npz')   # one per run: workers cache it by name
        np.savez(ppath, **{f'g{i}': p.astype(np.complex64) for i, p in enumerate(Pc)})
        del Pc
        job['message'] = tag + f'검출 {nk}방향 계산 (상반 장)'
        try:
            futs = {self._submit(task_defect_det, path, spec_json, lam, kx, ky, nharm, factor, ppath): i
                    for i, (kx, ky) in enumerate(P['kdet'])}
            ovs, ovb, gdet = [None] * nk, [None] * nk, np.zeros(nk)
            for n, f in enumerate(as_completed(futs)):
                if job['cancel']:
                    for g in futs:
                        g.cancel()
                    return None
                i = futs[f]
                ovs[i], ovb[i], g2 = f.result()
                gdet[i] = float(np.mean(g2))
                job['progress'] = span[0] + span[1] * (nd + n + 1) / total
                job['message'] = tag + f'검출 {n + 1}/{nk}방향'
        finally:
            try:
                os.remove(ppath)
            except OSError:
                pass
        job['message'] = tag + '영상 합성'
        light = {'ill': Gill, 'det': gdet, **({'self': Gself} if Gself is not None else {})}
        if keep:
            key = self._defect_key(path, s)
            self.last_defect.pop(key, None)
            while len(self.last_defect) >= 12:
                self.last_defect.pop(next(iter(self.last_defect)))
            self.last_defect[key] = {'st': st, 'vox': vox, 'P': P, 'orders': orders, 'ovs': ovs, 'ovb': ovb, 'light': light,
                                     'lam': lam, 'solves': {'ill': nd, 'det': nk, 'nharm': nharm}}
        res = defect.finish(st, vox, lam, opt, P, orders, ovs, ovb, vox['bins'], light)
        res['solves'] = {'ill': nd, 'det': nk, 'nharm': nharm}
        job['progress'] = span[0] + span[1]
        return res

    def _area(self, job, path, s, st, vox, P, keep, span):
        """Area-reflectance field: two solves per illumination direction (perfect, defect in every cell), no
        detection solves; the region's spectrum spreads the change of the orders over the pupil."""
        tag, lam = s.get('tag', ''), float(s.get('lam', 500))
        nharm, factor, opt = int(s.get('nharm', 121)), s.get('factor', 'nv'), s.get('optics', {})
        spec_json = json.dumps(s['defect'], sort_keys=True)
        key = self._defect_key(path, s)
        c = self.last_defect.get(key)
        if c and c.get('A') is not None:
            res = defect.finish(st, vox, lam, opt, P, c['orders'], None, None, None, None, A_pre=c['A'])
            res['solves'] = {**c['solves'], 'reused': True}
            job['progress'] = span[0] + span[1]
            return res
        nd = len(P['dirs'])
        job['message'] = tag + f'면적 반사율: 조명 {nd}방향 × 2 구조'
        futs = {self._submit(task_area_ill, path, spec_json, lam, kx, ky, nharm, factor, P['naMax']): i for i, (kx, ky, w) in enumerate(P['dirs'])}
        orders, dord = [None] * nd, [None] * nd
        for n, f in enumerate(as_completed(futs)):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                return None
            i = futs[f]
            orders[i], dord[i] = f.result()
            job['progress'] = span[0] + span[1] * (n + 1) / nd
        A = defect.area_amplitudes(P, orders, dord, vox['region'])
        solves = {'ill': 2 * nd, 'det': 0, 'nharm': nharm}
        if keep:
            self.last_defect.pop(key, None)
            while len(self.last_defect) >= 12:
                self.last_defect.pop(next(iter(self.last_defect)))
            self.last_defect[key] = {'st': st, 'vox': vox, 'P': P, 'orders': orders, 'A': A, 'lam': lam, 'solves': solves}
        job['message'] = tag + '영상 합성'
        res = defect.finish(st, vox, lam, opt, P, orders, None, None, None, None, A_pre=A)
        res['solves'] = solves
        job['progress'] = span[0] + span[1]
        return res

    def _explore(self, job, path, s):
        """Condition search: the defect inspection at coarse sampling for every wavelength of the list, all modes
        (and their polarization variants) at once. Per wavelength and mode: SNR, its limit, the light indices
        (reach, return, background) and the signal; no images (they are redrawn by the precise run)."""
        lams = [float(v) for v in s['lams']]
        rows = []
        for i, lam in enumerate(lams):
            if job['cancel']:
                break
            sub = {**s, 'lam': lam, 'tag': f'{i + 1}/{len(lams)} 파장 (λ {lam:g} nm) · '}
            res = self._defect(job, path, sub, keep=False, span=(i / len(lams), 1 / len(lams)))
            if res is None:
                break
            rows.append({'lam': lam, 'solves': res['solves'], 'modes': [
                {'id': m['id'], 'cid': m.get('cid'), 'name': m['name'], 'pol': m['pol'], 'analyzer': m['analyzer'], 'light': m.get('light'),
                 'focus': (m.get('focusSweep') or {}).get('best'),
                 'num': {k: m['num'][k] for k in ('Iref_mean', 'Idef_max', 'dI_peak', 'contrast', 'sigma_na')},
                 'snr': {k: m['snr'][k] for k in ('snr', 'detected', 'threshold', 'limit', 'share', 'N0', 'peak', 'sigma')}}
                for m in res['modes']]})
            job['partial'] = list(rows)
        return {'rows': rows}

    def _path(self, job, path, s):
        """Light path view: the illumination (source positions ill = [[sx, sy, w]], polarization pol) and the return
        (detection directions ret = [[sx, sy, w]], unpolarized; by reciprocity light sent in from there), each
        summed in intensity over its directions, through the defect of the drawn model (if any). band = [[lam, w]]:
        broadband light, the wavelengths summed in intensity with weights w (the source spectrum), all on one depth
        grid; the illumination's depth profile and reach of every wavelength are kept for comparison."""
        lam = float(s['lam'])
        nharm, factor = int(s.get('nharm', 121)), s.get('factor', 'nv')
        model, rasters = _load(path)
        spec_json = json.dumps({'kind': 'drawn', 'field': 'local'}, sort_keys=True) if model.get('defect') else None
        band = [(float(l), float(w)) for l, w in (s.get('band') or [[lam, 1.0]])]
        wsum = sum(w for _, w in band) or 1.0
        band = [(l, w / wsum) for l, w in band]
        st = make_stack(model, lam, rasters)
        vox = _defect_model(path, spec_json, band[0][0])[1] if spec_json else None
        depth = float(sum(L['d'] for L in model['layers']))
        air = 150.0
        # one depth grid for every wavelength (analysis.depth_grid at the longest one)
        cut = {'dir': s.get('dir', 'a1'), 'nx': int(s.get('nx', 160)), 'nz': int(s.get('nz', 300)), 'offset': float(s.get('offset', 0.0)),
               'z0': -air, 'z1': depth + max(0.15 * depth, 0.5 * max(l for l, _ in band))}

        def plan(pts, pol, lw):
            k0 = 2 * np.pi / lw
            kk = k0 * np.sqrt(np.real(st.ambient))
            dirs = [(-kk * a, -kk * b, 1.0) for a, b, _ in pts]
            mode = {'ill': [(i, float(p[2])) for i, p in enumerate(pts)], 'pol': pol}
            per = [[] for _ in pts]
            for g, cf, w in defect.mode_states(mode, dirs, k0, float(np.real(st.ambient))):
                per[g].append(([[float(v.real), float(v.imag)] for v in cf], float(w)))
            return dirs, per
        ret_pts = s.get('ret') or [[0.0, 0.0, 1.0]]
        nill, nret = len(s['ill']), len(ret_pts)
        futs = {}
        for lw, wl in band:
            groups = {'ill': plan(s['ill'], s.get('pol', 'unpol'), lw), 'ret': plan(ret_pts, 'unpol', lw)}
            for name, (dirs, per) in groups.items():
                for (kx, ky, _), states in zip(dirs, per):
                    futs[self._submit(task_path, path, spec_json, lw, kx, ky, nharm, factor, states, cut, name == 'ill')] = (name, lw, wl)
        acc = {'ill': None, 'ret': None}
        per_lam = {}
        for n, f in enumerate(as_completed(futs)):
            if job['cancel']:
                for g in futs:
                    g.cancel()
                return None
            (name, lw, wl), r = futs[f], f.result()
            if name == 'ill':
                q = per_lam.setdefault(lw, {'lam': lw, 'w': wl, 'all': np.zeros(len(r['z'])), 'reach': 0.0})
                q['all'] += np.array(r['profile']['all'])
                q['reach'] += r.get('reach') or 0.0
            # weight of this wavelength in the source spectrum (the states' weights already sum to 1 per direction set)
            for k in r['maps']:
                r['maps'][k] = r['maps'][k] * wl
            r['profile'] = {k: (np.array(v) * wl).tolist() for k, v in r['profile'].items()}
            if 'reach' in r:
                r['reach'] *= wl
            if 'budget' in r:
                b = r['budget']
                for k in ('R', 'T', 'R_nosub'):
                    b[k] *= wl
                b['materials'] = {m: v * wl for m, v in b['materials'].items()}
            a = acc[name]
            if a is None:
                acc[name] = r
            else:
                for k in r['maps']:
                    a['maps'][k] += r['maps'][k]
                for k in r['profile']:
                    a['profile'][k] = (np.array(a['profile'][k]) + np.array(r['profile'][k])).tolist()
                if 'reach' in r:
                    a['reach'] += r['reach']
                if 'budget' in r:
                    b, rb = a['budget'], r['budget']
                    for k in ('R', 'T', 'R_nosub'):
                        b[k] += rb[k]
                    for m, v in rb['materials'].items():
                        b['materials'][m] = b['materials'].get(m, 0.0) + v
            job['progress'] = (n + 1) / len(futs)
            job['message'] = f'{n + 1}/{len(futs)} 풀이 (조명 {nill}, 귀환 {nret}방향' + (f' × {len(band)}파장)' if len(band) > 1 else ')')
        out = {'lam': lam, 'defect': vox is not None}
        if len(band) > 1:
            out['band'] = [[l, w] for l, w in band]
        for name, a in acc.items():
            # the states' weights sum to 1 per group (mode_states) and the band weights to 1: the sums are the averages
            out[name] = {'maps': {k: b64f(v) for k, v in a['maps'].items()}, 'profile': a['profile'], 'reach': a.get('reach'),
                         'budget': a.get('budget'), 'n': nill if name == 'ill' else nret}
        if len(band) > 1:
            out['ill']['bands'] = [{'lam': q['lam'], 'w': q['w'], 'all': q['all'].tolist(), 'reach': q['reach'] if vox is not None else None}
                                   for q in sorted(per_lam.values(), key=lambda q: q['lam'])]
        a = acc['ill']
        if model.get('defect'):
            mask = lightpath.drawn_mask(model['defect'], a['d'], a['c'], a['s'], a['z'])
        else:
            mask = lightpath.defect_mask(vox, a['d'], np.array([-a['d'][1], a['d'][0]]), a['c'], a['s'], a['z'])
        out.update({'s': a['s'].tolist(), 'z': a['z'].tolist(), 'dir': a['d'].tolist(), 'center': a['c'].tolist(), 'L': a['L'],
                    'mat': b64f(a['mat'].astype(np.float32)), 'mats': a['mats'], 'mask': b64f(mask.astype(np.float32)),
                    'zrange': a['zrange'], 'depth': depth})
        job['progress'] = 1.0
        return out

    # optics settings that only change how the image is formed from the same scattered amplitudes
    IMAGE_ONLY = ('focus', 'analyzer', 'win', 'npx', 'det', 'focusSweep')

    def _defect_key(self, path, s):
        o = {k: v for k, v in s.get('optics', {}).items() if k not in self.IMAGE_ONLY}
        o['modes'] = [{k: v for k, v in m.items() if k not in ('pol', 'name', 'analyzer', 'focus', 'cid')} for m in o.get('modes', [])]
        return path + '|' + json.dumps({'lam': s.get('lam'), 'nharm': s.get('nharm'), 'factor': s.get('factor'),
                                        'defect': s.get('defect'), 'optics': o}, sort_keys=True)

    def _defectimg(self, job, path, s):
        """Images again from the last inspection (new focus, polarization or window): no RCWA solves."""
        c = self.last_defect.get(self._defect_key(path, s))
        if not c:
            raise ValueError('이전 결함 계산과 조건이 달라 영상만 다시 그릴 수 없습니다 — "결함 검사 계산"을 다시 누르세요.')
        res = defect.finish(c['st'], c['vox'], c['lam'], s.get('optics', {}), c['P'], c['orders'], c.get('ovs'), c.get('ovb'), c['vox']['bins'], c.get('light'), A_pre=c.get('A'))
        res['solves'] = c['solves']
        job['progress'] = 1.0
        return res
