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


def _awake(on):
    """Windows: keep the PC (and the screen) from going to sleep while a job runs. On Modern Standby laptops the
    system sleeps when the screen turns off and every process stops, so a long run otherwise just pauses for hours.
    Closing the lid or pressing the power button still puts it to sleep. Per thread (each job's pump thread)."""
    if os.name != 'nt':
        return
    try:
        import ctypes
        ES_CONTINUOUS, ES_SYSTEM_REQUIRED, ES_DISPLAY_REQUIRED = 0x80000000, 0x00000001, 0x00000002
        ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | (ES_SYSTEM_REQUIRED | ES_DISPLAY_REQUIRED if on else 0))
    except Exception:
        pass

EDITABLE = ('rho', 'vL', 'vT', 'alpha100', 'gamma', 'kth', 'cv')


def b64f(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype='<f4').tobytes()).decode()


def grid_from_vox(d):
    from .structure import Grid
    ids = np.frombuffer(base64.b64decode(d['ids']), dtype=np.uint8).reshape(d['nz'], d['ny'], d['nx']).copy()
    from .mix import load
    over = float(d.get('over') or 0)
    mix, parts = load(d.get('mix'), ids, len(d['mats']), over > 0)
    return Grid(ids, list(d['mats']), d['hx'], d['hy'], d['hz'], name=d.get('name', ''), info={'over': over}, mix=mix, parts=parts)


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


def pack_run(r, sim, dims, frame_every):
    t = r['t']
    out = {'dims': dims, 't': b64f(t), 'nt': int(len(t)), 'dR': b64f(r['dR']), 'us': b64f(np.array(r['us']) * 1e12),
           'dRac': b64f(highpass(t, r['dR'])), 'usac': b64f(highpass(t, np.array(r['us']) * 1e12)),
           'kSurf': int(r['k_surf']), 'dz': float(r['dz'] * 1e9), 'dt': float(r['dt'] * 1e12), 'steps': int(r['steps']),
           'wall': float(r['wall'])}
    if r.get('dRwall') is not None:                           # the side walls' part of the 3D signal
        out['dRwallac'] = b64f(highpass(t, r['dRwall']))
    pp = _pe_parts(r, sim) if dims == '1d' else None
    if pp:
        out['peParts'] = pp
    eta = r['eta'][::2]                                       # every 1 ps (records are 0.5 ps)
    out.update(etaNt=int(eta.shape[0]), etaNz=int(eta.shape[1]), eta=b64f(eta), etaT0=float(t[0]), etaDt=float(t[2] - t[0]))
    if r['snaps']:
        fr = np.array([s[1] for s in r['snaps']], np.float32)   # (nf, nz, nx)
        sc = float(np.percentile(np.abs(fr), 99.7)) or 1.0
        q = np.clip(np.round(fr / sc * 127), -127, 127).astype(np.int8)
        out.update(frames=base64.b64encode(q.tobytes()).decode(), frameT=[float(s[0]) for s in r['snaps']],
                   frameShape=list(fr.shape[1:]), frameScale=sc)
    return out


def _pe_parts(r, sim):
    """1D: the photo-elastic part of dR/R carried by each material that holds >= 1 % of the detection, high-passed
    as dRac (real part of the weight) and dRacI (with the weight times -i, i.e. what a 90 deg phase turn adds).
    dR is linear in each material's dn/deta, so the page rescales and turns these to show what the coefficient's
    uncertainty (materials.UNC, and a phase spread for spectrum-model / estimated values) does to the verdict."""
    from . import materials as M
    D = getattr(sim, 'DpeM', None)
    probe = (getattr(sim, 'optmaps', None) or (None, None))[1]
    if D is None or probe is None or probe.get('sshare') is None:
        return None
    eta = np.asarray(r['eta'], float)
    if eta.shape[1] != D.shape[0]:
        return None
    mats, sh, out = probe['mats'], probe['sshare'], []
    for i, m in enumerate(mats):
        if sh[i + 1] < 0.01:
            continue
        src = M.pe_src(M.get(m))
        out.append({'mat': m, 'share': float(sh[i + 1]), 'src': src, 'unc': M.UNC[src],
                    'dRac': b64f(highpass(r['t'], eta @ D[:, i + 1].real)), 'dRacI': b64f(highpass(r['t'], -(eta @ D[:, i + 1].imag)))})
    return out


def _sens_info(probe):
    """Which materials carry the detection (share of |sensitivity|) and their photo-elastic coefficients at the probe
    wavelength with source and uncertainty (materials.pe) - shown next to verdicts and condition comparisons."""
    from . import materials as M
    from . import optics_rcwa as O
    mats, sh = probe.get('mats'), probe.get('sshare')
    lam = probe.get('lam')
    if mats is None or sh is None:
        return None
    out = []
    for i, m in enumerate(mats):
        if sh[i + 1] < 0.005:
            continue
        mat = M.get(m)
        row = {'mat': m, 'share': float(sh[i + 1]), 'src': M.pe_src(mat), 'unc': M.UNC[M.pe_src(mat)]}
        if lam:
            n = np.sqrt(complex(O.eps_of(m, lam)))
            dn = complex(O.pe_table([m], lam)[1] / (2 * n))
            row['dndeta'] = [dn.real, dn.imag]
        out.append(row)
    return {'lam': lam, 'mats': sorted(out, key=lambda r: -r['share'])}


def pack_optics(optmaps, k_surf):
    """Display data of the optics (both optics modes carry the y-middle sections and the row profiles)."""
    pump, probe = optmaps
    qn, sn = pump['qmax'] or 1.0, probe['smax'] or 1.0
    return {
        'nzPad': int(pump['nz']), 'nx': int(pump['nx']), 'ny': int(pump['ny']), 'kSurf': int(k_surf),
        'dTsec': b64f(pump['qsec'] / qn), 'dTprof': b64f(pump['qprof'] / qn),
        'sensSec': b64f(probe['ssec'] / sn), 'sensProf': b64f(probe['sprof'] / (probe['sprof'].max() or 1.0)),
        'R': pump['R'], 'A': pump['A'], 'absGrid': pump['qsum'], 'Rprobe': probe['R'],
        'sens': _sens_info(probe),
        'top': _top_maps(pump, probe),
        'buried': {k: (v if not isinstance(v, complex) else [v.real, v.imag]) for k, v in pump['buried'].items()} if pump.get('buried') else None,
        'buriedProbe': {k: (v if not isinstance(v, complex) else [v.real, v.imag]) for k, v in probe['buried'].items()} if probe.get('buried') else None,
    }


def _optx(s):
    """Optics extras: local thin-film optics, laser spot (1/e^2 diameter, nm; 0 = uniform) and its centre offset
    from the cell centre (nm)."""
    return {'local': s.get('optMode') == 'local', 'spot': float(s.get('spot') or 0),
            'off': (float(s.get('spotX') or 0), float(s.get('spotY') or 0))}


def _top_maps(pump, probe):
    """Seen from the top (3D maps only): absorbed energy per area (depth-integrated q), probe sensitivity per area
    (depth sum of |Wpe|), each normalised to its maximum; shape (ny, nx)."""
    if pump.get('q') is None or probe.get('Wpe') is None:
        return None
    qa = np.asarray(pump['q'], float).sum(axis=0)
    sa = np.abs(np.asarray(probe['Wpe'])).sum(axis=0)
    return {'shape': list(qa.shape), 'q': b64f(qa / (qa.max() or 1)), 's': b64f(sa / (sa.max() or 1))}


def _cond(s):
    flu = s.get('fluence')
    return (float(s.get('pump', 400)), float(s.get('probe') or s.get('pump', 400)), float(s.get('tEnd', 800)),
            float(s.get('atten', 1.0)), int(s.get('nharm', 121)), s.get('dims', '1d'), float(s.get('framePs', 10)),
            None if flu in (None, '') else float(flu))


def _structure(F, g, cond, q, w0, w1, label, ox=None, maps3d=False):
    """Optics and the 1D run of one structure. 1D only: light optics (row summaries, no 3D arrays) and no 3D model;
    with 3D: full optical maps and the 3D model (returned for the 3D run). Returns (optics, r1, sim3 or None)."""
    pump, probe, tEnd, atten, nharm, dims, _, flu = cond
    ox = ox or {'local': False, 'spot': 0.0, 'off': (0.0, 0.0)}
    prog = lambda f: q.put(('progress', w0 + (w1 - w0) * f, f'{"국소 박막 광학" if ox["local"] else "RCWA 광학 맵"}{label}'))
    sim3 = None
    if ox['spot'] or maps3d:
        # 3D maps (Gaussian pump / probe on the cell when a spot is set: periodic, the spot repeats every cell)
        from . import supercell as S
        from .structure import Grid
        from .optics_local import summarize
        maps = S.unit_maps(g, pump, probe, nharm, prog, ox['local'])
        if ox['spot']:
            maps = S.super_maps(maps, None, 1, g, ox['spot'], ox['off'])
        if dims == '3d':
            sim3 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', optmaps=maps, atten=atten, fluence=flu)
        ip = S.padded(g)
        sm = tuple(summarize(m, ip, len(g.mats)) for m in maps) if maps[0] is not maps[1] else (summarize(maps[0], ip, len(g.mats)),) * 2
        s1 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', effective_1d=True, optmaps=sm, atten=atten, fluence=flu)
        opt = pack_optics(maps, s1.k_surf)
        opt.update(fluence=flu, dTpeak=(sim3 or s1).dTpeak, dTmean=(sim3 or s1).dTmean, local=ox['local'], spot=ox['spot'])
        _add_rmap(F, g, opt, probe)
        return opt, s1, sim3
    if dims == '3d':
        sim3 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', nharm=nharm, atten=atten, progress=prog, fluence=flu, optlocal=ox['local'])
        # the 1D run from row summaries of the 3D maps: the light path (no 3D float64 arrays; same result to 1e-6)
        from .optics_local import summarize
        m3, nm = sim3.optmaps, len(g.mats)
        sm = (summarize(m3[0], sim3.ids, nm),) * 2 if m3[0] is m3[1] else tuple(summarize(m, sim3.ids, nm) for m in m3)
        s1 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', effective_1d=True, optmaps=sm, atten=atten, fluence=flu)
    else:
        s1 = F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', nharm=nharm, effective_1d=True, atten=atten, progress=prog, fluence=flu, optlocal=ox['local'])
    opt = pack_optics((sim3 or s1).optmaps, s1.k_surf)
    opt['fluence'], opt['dTpeak'], opt['dTmean'], opt['local'] = flu, (sim3 or s1).dTpeak, (sim3 or s1).dTmean, ox['local']
    if sim3 is not None:
        _add_rmap(F, g, opt, probe)
    return opt, s1, sim3


def _add_rmap(F, g, opt, probe_wl):
    """Local (column-wise) static reflectance image at the probe wavelength, for the top view."""
    try:
        from .optics_local import local_R_map
        from .optics_rcwa import eps_of
        ids, n_air = F.pad_ids(g)
        amb = complex(eps_of(F.over_material(g), probe_wl).real) if F.buried(g) else None
        rm = local_R_map(ids, n_air, g.mats, g.hx, g.hy, g.hz, probe_wl, amb)
        if opt.get('top') is not None:
            opt['top']['R'] = b64f(rm)
            opt['top']['Rrange'] = [float(rm.min()), float(rm.max())]
    except Exception:
        pass


def _rec_fdtd(r, sims):
    """This PC's FDTD speed (s per cell and step) for the page's estimates (cache.record_speed)."""
    try:
        from . import cache as Ca
        cells = sum(s.nx * s.ny * s.nz for s in sims)
        if cells > 2e5 and r.get('steps'):
            Ca.record_speed(fdtd=r['wall'] / (cells * r['steps']))
    except Exception:
        pass


def worker(req, q):
    try:
        try:                                    # optical maps reused from the cache: say so in the progress line
            from . import cache as _Ca
            _Ca.NOTE = lambda msg: q.put(('note', msg))
        except Exception:
            pass
        try:                                    # optical layer grouping for this job's process (optics_rcwa.GROUP_TOL)
            from . import optics_rcwa as _O
            _O.GROUP_TOL, _O.GROUP_SKIP_NM = _O.GROUP_PRESETS.get((req.get('settings') or {}).get('optGroup') or 0, (0.0, 0.0))
            from . import fdtd as _F                # electronic (deformation-potential) generation in Si-type layers
            _F.ELECTRONIC = bool((req.get('settings') or {}).get('elec', False))
            _F.SI_CUT = {'100': '100', 'iso': 'iso'}.get(str((req.get('settings') or {}).get('siCut')), '110')
        except Exception:
            pass
        if req.get('kind') == 'pair':
            return worker_pair(req, q)
        if req.get('kind') == 'super':
            return worker_super(req, q)
        if req.get('kind') == 'heat':
            return worker_heat(req, q)
        from . import fdtd as F
        apply_materials(req.get('mats'))
        g = grid_from_vox(req['vox'])
        cond = _cond(req.get('settings') or {})
        tEnd, dims, fps = cond[2], cond[5], cond[6]
        if req['kind'] == 'optics':
            cond = cond[:5] + ('1d',) + cond[6:]
        w_opt = 0.15 if dims == '3d' else 0.9
        opt, s1, sim3 = _structure(F, g, cond, q, 0.0, w_opt, '', _optx(req.get('settings') or {}), maps3d=req['kind'] == 'optics')
        if req['kind'] == 'optics':
            q.put(('done', {'optics': opt}))
            return
        q.put(('progress', w_opt, '1D 계산'))
        r1 = pack_run(s1.run(tEnd, progress=False), s1, '1d', 0)
        if dims != '3d':
            q.put(('done', {'optics': opt, 'r1': r1}))
            return
        q.put(('partial', {'optics': opt, 'r1': r1}))
        snaps = tuple(np.arange(0, tEnd + 1e-9, fps))
        store = FrameStore(req.get('_store'), sim3) if req.get('_store') else None
        cr = ColRec(req.get('_store'), sim3) if req.get('_store') else None
        raw3 = sim3.run(tEnd, snap_ps=snaps, progress=False, cb=lambda f: q.put(('progress', w_opt + (1 - w_opt) * f, '3D 계산')),
                        on_snap=store.add if store else None, on_rec=cr.add if cr else None)
        _rec_fdtd(raw3, [sim3])
        r3 = pack_run(raw3, sim3, '3d', fps)
        if store:
            q.put(('progress', 0.99, '3D 프레임 저장'))
            r3['store'] = store.save()
            r3['cols'] = cr.save()
        q.put(('done', {'optics': opt, 'r1': r1, 'r3': r3}))
    except Exception as e:
        q.put(('error', f'{type(e).__name__}: {e}', traceback.format_exc()))


def frame_parts(view, s):
    """(eta_zz, down, up) of a sim or a supercell view (Tiled / Mirrored) on every s-th row and column, and the
    surface displacement there (pm): computed on those columns of the underlying sim only - the same numbers as
    computing the full fields and decimating (z-local operations), several times less work (verification 2026-12-18:
    frame storage was 21 % of an OP pair and 33 % of a 5 x 5 supercell run)."""
    base = getattr(view, 'sim', view)
    iy, ix = view.index_maps() if hasattr(view, 'index_maps') else (np.arange(view.ny), np.arange(view.nx))
    uy, ry = np.unique(iy[::s], return_inverse=True)
    ux, rx = np.unique(ix[::s], return_inverse=True)
    pick = lambda a: a[:, ry][:, :, rx] if a.ndim == 3 else a[ry][:, rx]
    parts = tuple(pick(a) for a in base.comps_at(uy, ux))
    surf = pick(base.uz[base.k_top][np.ix_(uy, ux)] * 1e12)
    return parts, surf


def pair_snap(stores, vA, vB):
    """on_snap for a pair: reference, defect and defect - reference (the scattered wave) from one pass."""
    s = stores[0].s

    def snap(t, _ss=None):
        (pa, sa), (pb, sb) = frame_parts(vA, s), frame_parts(vB, s)
        stores[0].add_parts(t, pa, sa)
        stores[1].add_parts(t, pb, sb)
        stores[2].add_parts(t, tuple(b - a for a, b in zip(pa, pb)))
    return snap


def worker_pair(req, q):
    """Reference (vox) and defect (vox2) under the same condition, each with its full results (optics, 1D, and with
    dims '3d' the 3D run and its frames), the two 3D models stepped together so the defect-minus-reference field is
    exact (stored as the scattered wave)."""
    from . import fdtd as F
    apply_materials(req.get('mats'))
    gA, gB = grid_from_vox(req['vox']), grid_from_vox(req['vox2'])
    cond = _cond(req.get('settings') or {})
    tEnd, dims, fps = cond[2], cond[5], cond[6]
    w = 0.12 if dims == '3d' else 0.9
    out, s1s, sims = {}, [], []
    for i, (g, tag, lab) in enumerate(((gA, 'A', ' (정상)'), (gB, 'B', ' (불량)'))):
        opt, s1, sim3 = _structure(F, g, cond, q, w * i / 2, w * (i + 1) / 2, lab, _optx(req.get('settings') or {}))
        out['opt' + tag] = opt
        s1s.append(s1)
        sims.append(sim3)
    F.common_clock(s1s)                    # the defect may bring a faster material: both 1D runs on one time axis
    for s1, tag in zip(s1s, 'AB'):
        out['r1' + tag] = pack_run(s1.run(tEnd, progress=False), s1, '1d', 0)
    if dims != '3d':
        q.put(('done', out))
        return
    q.put(('partial', dict(out)))
    base = req.get('_store')
    stores = [FrameStore(base + '_A', sims[0]), FrameStore(base + '_B', sims[1]), FrameStore(base, sims[0])] if base else None
    snap = pair_snap(stores, sims[0], sims[1]) if base else None
    crs = [ColRec(base + '_A', sims[0]), ColRec(base + '_B', sims[1])] if base else None
    rs = F.run_lockstep(sims, tEnd, snap_ps=tuple(np.arange(0, tEnd + 1e-9, fps)), on_snap=snap if stores else None,
                        cb=lambda f: q.put(('progress', w + (1 - w) * f, '3D 계산 (정상 · 불량 함께)')),
                        on_rec=(lambda t, ss: (crs[0].add(t, ss[0]), crs[1].add(t, ss[1]))) if crs else None)
    _rec_fdtd(rs[0], sims)
    out['r3A'] = pack_run(rs[0], sims[0], '3d', fps)
    out['r3B'] = pack_run(rs[1], sims[1], '3d', fps)
    if stores:
        q.put(('progress', 0.99, '3D 프레임 저장 (정상 · 불량 · 불량 산란파)'))
        out['r3A']['store'], out['r3B']['store'], out['store'] = (st.save() for st in stores)
        out['r3A']['cols'], out['r3B']['cols'] = crs[0].save(), crs[1].save()
    q.put(('done', out))


def heat_one(g, st, q, w0, w1, label, maps=None):
    """Heat after the pump of one structure (phonon/heat.py): optics as the acoustic run (RCWA or local, buried
    window, spot), T0 = F q / rho c, thermoreflectance map W_pe * dndT / dndeta. Returns the packed result."""
    from . import fdtd as F
    from . import supercell as S
    from . import heat as H
    pump, probe, _, _, nharm, _, _, flu = _cond(st)
    ox = _optx(st)
    dims = st.get('heatDims') or '1d'
    t_end = float(st.get('heatEnd') or 12.5) * 1000.0
    R_int = float(st.get('rInt') if st.get('rInt') not in (None, '') else 5.0) * 1e-9
    prog = lambda f: q.put(('progress', w0 + (w1 - w0) * 0.3 * f, f'광학 맵{label}'))
    if maps is None:                                         # (a supercell passes its tiled maps)
        maps = S.unit_maps(g, pump, probe, nharm, prog, ox['local'])
        if ox['spot']:
            maps = S.super_maps(maps, None, 1, g, ox['spot'], ox['off'])
    pm, sm = maps
    ids_pad, ks = F.pad_ids(g)
    top = 0 if F.buried(g) else ks                            # heat grid: from the surface (a buried window keeps its overlayer rows)
    ids = ids_pad[top:]
    k, cv, ratio = H.props(g.mats, probe)
    Fq = (flu if flu is not None else 1.0) * 10.0 * 1e9
    T0 = np.asarray(pm['q'][top:], float) * Fq / np.where(cv[ids] > 0, cv[ids], np.inf)
    dV = g.hx * g.hy * g.hz
    Wth = np.asarray(sm['Wpe'][top:]) * dV * ratio[ids]
    h = H.Heat(ids, g.mats, g.hx, g.hy, g.hz, T0, Wth, dims=dims, R_int=R_int)
    q.put(('progress', w0 + (w1 - w0) * 0.3, f'열 계산 {dims.upper()}{label}'))
    r = h.run(t_end, n_out=160, snap_ps=(10.0, 100.0, 1000.0, t_end),
              cb=lambda f: q.put(('progress', w0 + (w1 - w0) * (0.3 + 0.7 * f), f'열 계산 {dims.upper()}{label}')))
    snaps = [{'t': t, 'shape': list(a.shape), 'T': b64f(a)} for t, a in r['snaps']] if dims == '3d' else []
    # for the repeated-pulse estimate on the page: vertical thermal resistance of the structure rows (per row the
    # parallel mean conductivity, voids 0), the substrate conductivity, the absorbed fraction
    kr = k[ids[(ks if top == 0 else 0):][:g.ids.shape[0]]].mean(axis=(1, 2))
    Rfilm = float(np.sum(g.hz * 1e-9 / np.where(kr > 0, kr, np.inf)))
    kPar, tFilm = float(kr.mean()), float(len(kr) * g.hz * 1e-9)      # in-plane (along the layers) mean, thickness
    kSub = float(k[int(g.ids[-1].flat[0])]) if g.ids[-1].flat[0] else 0.0
    return {'dims': dims, 't': b64f(r['t']), 'dR': b64f(r['dR']), 'left': b64f(r['left']), 'top': b64f(r['top']),
            'prof': b64f(r['prof']), 'nt': int(len(r['t'])), 'nz': int(r['prof'].shape[1]), 'dz': float(g.hz), 'kTop': int(ks - top),
            'snaps': snaps, 'T0mean': float((T0 * T0).sum() / (T0.sum() or 1.0)), 'T0max': float(T0.max()),
            'tEnd': t_end, 'rInt': R_int * 1e9, 'fluence': flu, 'buried': bool(F.buried(g)),
            'absFrac': float(pm['qsum']), 'Rfilm': Rfilm, 'kSub': kSub, 'kPar': kPar, 'tFilm': tFilm,
            'surf': ({'t': [float(x) for x in r['surf_t']], 'shape': list(r['surf'].shape), 'T': b64f(r['surf'])} if r.get('surf') is not None else None),
            'cap': b64f((h.C if h.dims == '1d' else h.C.mean(axis=(1, 2)))[:h.nz0]),          # row heat capacity J/(m^3 K)
            'Dtop': _dtop(ids, g.mats, ks - top)}


def _dtop(ids, mats, k0):
    """Thermal diffusivity k / (rho c) [m^2/s] of the most common material in the top row (for a sqrt(D t) guide)."""
    from . import materials as Mt
    row = ids[k0].ravel()
    row = row[row > 0]
    if not row.size:
        return None
    m = Mt.get(mats[int(np.bincount(row).argmax()) - 1])
    return float(m.kth / m.cv)


def worker_heat(req, q):
    """Heat after the pump: the structure (vox) and, with vox2, the defect structure too."""
    try:
        apply_materials(req.get('mats'))
        st = req.get('settings') or {}
        gs = [grid_from_vox(req['vox'])] + ([grid_from_vox(req['vox2'])] if req.get('vox2') else [])
        out = {}
        N = int(st.get('N') or 0)
        if N and len(gs) == 2:                               # single-contact defect: N x N supercell, centre cell defective
            from . import supercell as S
            pump, probe, _, _, nharm, _, _, _ = _cond(st)
            loc = st.get('optMode') == 'local'
            spot, off = float(st.get('superSpot') or 0), (float(st.get('offX') or 0), float(st.get('offY') or 0))
            mA = S.unit_maps(gs[0], pump, probe, nharm, None, loc)
            mB = S.unit_maps(gs[1], pump, probe, nharm, None, loc)
            sgA, sgB = S.grids(gs[0], gs[1], N)
            # uniform illumination: the reference supercell is the unit cell repeated -> heat of the unit cell (exact)
            refA = (gs[0], mA) if not spot else (sgA, S.super_maps(mA, None, N, gs[0], spot, off))
            for i, (sg, m, tag, lab) in enumerate(((refA[0], refA[1], 'A', ' (정상)'),
                                                   (sgB, S.super_maps(mA, mB, N, gs[0], spot, off), 'B', ' (가운데 불량)'))):
                out['heat' + tag] = heat_one(sg, st, q, i / 2, (i + 1) / 2, lab, maps=m)
            out['N'] = N
            q.put(('done', out))
            return
        for i, (g, tag) in enumerate(zip(gs, 'AB')):
            w0, w1 = i / len(gs), (i + 1) / len(gs)
            out['heat' + tag] = heat_one(g, st, q, w0, w1, '' if len(gs) == 1 else (' (정상)' if tag == 'A' else ' (불량)'))
        q.put(('done', out))
    except Exception as e:
        q.put(('error', f'{type(e).__name__}: {e}', traceback.format_exc()))


def worker_super(req, q):
    """Single-contact defect: reference and defect N x N supercells (unit cell vox, defect unit cell vox2, the centre
    cell defective) under a Gaussian spot, 3D in lockstep (phonon/supercell.py). settings: as 'pair' plus N, spot
    (1/e^2 diameter, nm; 0 = uniform), offX / offY (spot centre relative to the defect, nm)."""
    try:
        from . import fdtd as F
        from . import supercell as S
        from .structure import Grid
        apply_materials(req.get('mats'))
        gA, gB = grid_from_vox(req['vox']), grid_from_vox(req['vox2'])
        st = req.get('settings') or {}
        pump, probe, tEnd, atten, nharm, _, fps, flu = _cond(st)
        N = max(1, int(st.get('N', 5)))
        spot, off = float(st.get('spot') or 0), (float(st.get('offX') or 0), float(st.get('offY') or 0))
        prog = lambda a, b, msg: (lambda f: q.put(('progress', a + (b - a) * f, msg)))
        loc = st.get('optMode') == 'local'
        # faster: (1) with uniform illumination the reference supercell is the unit cell repeated -> computed as the
        # unit cell and tiled where needed (exact); (2) optionally only down to where no echo from below can come back
        # within the computed time (margin below the defect = fastest sound speed x time / 2: exact in the window)
        if float(st.get('superEnd') or 0) > 0:
            tEnd = float(st['superEnd'])
        cut, vmax_full = None, None
        if st.get('cut'):
            from . import materials as Mt
            vmax_full = max(Mt.get(m).vL for m in set(gA.mats) | set(gB.mats))      # m/s = nm/ns
            gA, gB, cut = S.cut_depth(gA, gB, vmax_full * 1e-3 * tEnd / 2)
        mA = S.unit_maps(gA, pump, probe, nharm, prog(0.0, 0.05, '광학 맵 (정상 단위셀)'), loc)
        mB = S.unit_maps(gB, pump, probe, nharm, prog(0.05, 0.10, '광학 맵 (불량 단위셀)'), loc)
        q.put(('progress', 0.10, f'슈퍼셀 {N} × {N} 만드는 중'))
        unitRef = not spot and not st.get('refFull')
        sgA, sgB = S.grids(gA, gB, N)
        oB = S.super_maps(mA, mB, N, gA, spot, off)
        oA = mA if unitRef else S.super_maps(mA, None, N, gA, spot, off)
        # mirror symmetry (phonon/supercell.py): when the supercells and their optical maps are mirror-symmetric about
        # planes through the defect, compute a quarter (half) with mirror boundaries and unfold the results - exact
        mx = my = False
        from . import kernels as KN
        if st.get('sym', True) and KN.AVAILABLE:
            (mx, my), (X0, Y0), (NX, NY) = S.mirror_axes(gA, sgA, sgB, oB, N)
            if not unitRef:
                (ax_, ay_), _, _ = S.mirror_axes(gA, sgA, sgA, oA, N)
                mx, my = mx and ax_, my and ay_
        def mk(g, maps, mirror):
            if not any(mirror):
                return F.Sim(g, wl=pump, probe_wl=probe, optics='rcwa', optmaps=maps, atten=atten, fluence=flu), None
            gq = Grid(S.crop(g.ids, mx, my, X0, Y0, NX, NY), g.mats, g.hx, g.hy, g.hz, name=g.name, info=dict(g.info or {}),
                      mix=None if g.mix is None else S.crop(g.mix, mx, my, X0, Y0, NX, NY), parts=g.parts)
            sq = F.Sim(gq, wl=pump, probe_wl=probe, optics='rcwa', optmaps=S.crop_maps(maps, mx, my, X0, Y0, NX, NY), atten=atten, fluence=flu)
            sq.mirror = (mx, my)
            return sq, S.Mirrored(sq, mx, my, X0, Y0)
        if unitRef:
            simA, mviewA = F.Sim(gA, wl=pump, probe_wl=probe, optics='rcwa', optmaps=mA, atten=atten, fluence=flu), None
        else:
            simA, mviewA = mk(sgA, oA, (mx, my))
        simB, viewB = mk(sgB, oB, (mx, my))
        viewB = viewB or simB
        mult = (2 if mx else 1) * (2 if my else 1)                    # signal of the kept part x mult = whole supercell
        sims = [simA, simB]
        # the cut grids keep the uncut material list, so the time step is the uncut one (fdtd.Sim._setup)
        viewA = S.Tiled(simA, N) if unitRef else (mviewA or simA)     # what the stores / records of the reference see
        out = {}
        for s, tag, o in zip(sims, 'AB', (oA, oB)):
            p = pack_optics(o, s.k_surf)
            p.update(fluence=flu, dTpeak=s.dTpeak, dTmean=s.dTmean)
            out['opt' + tag] = p
        out['info'] = {'N': N, 'spot': spot, 'off': list(off), 'L': [N * gA.ids.shape[2] * gA.hx, N * gA.ids.shape[1] * gA.hy],
                       'cells': int(simB.nx * simB.ny * simB.nz), 'unitRef': unitRef, 'cut': cut, 'tEnd': tEnd,
                       'sym': [bool(mx), bool(my)]}
        q.put(('partial', dict(out)))
        base = req.get('_store')
        stores = [FrameStore(base + '_A', viewA), FrameStore(base + '_B', viewB), FrameStore(base, viewA)] if base else None
        snap = pair_snap(stores, viewA, viewB) if base else None
        crs = [ColRec(base + '_A', viewA), ColRec(base + '_B', viewB)] if base else None
        rs = F.run_lockstep(sims, tEnd, snap_ps=tuple(np.arange(0, tEnd + 1e-9, fps)), on_snap=snap if stores else None,
                            cb=lambda f: q.put(('progress', 0.12 + 0.86 * f, f'3D 계산 (슈퍼셀 {N} × {N}{", 정상은 단위셀로" if unitRef else ", 정상 · 불량 함께"}{", 대칭 1/" + str(mult) if mult > 1 else ""})')),
                            on_rec=(lambda t, ss: (crs[0].add(t, viewA), crs[1].add(t, viewB))) if crs else None)
        _rec_fdtd(rs[0], sims)
        if mult > 1:                                                 # the kept part carries 1 / mult of the signal
            for r in rs[1:] if unitRef else rs:
                for k in ('dR', 'dRwall'):
                    if r.get(k) is not None:
                        r[k] = r[k] * mult
        out['r3A'] = pack_run(rs[0], sims[0], '3d', fps)
        out['r3B'] = pack_run(rs[1], sims[1], '3d', fps)
        if stores:
            q.put(('progress', 0.99, '3D 프레임 저장'))
            out['r3A']['store'], out['r3B']['store'], out['store'] = (s.save() for s in stores)
            out['r3A']['cols'], out['r3B']['cols'] = crs[0].save(), crs[1].save()
        q.put(('done', out))
    except Exception as e:
        q.put(('error', f'{type(e).__name__}: {e}', traceback.format_exc()))


class ColRec:
    """Each surface position's share of dR/R (fdtd.Sim.column_signal) every ~2 ps, block-summed to <= 64 x 64 - the raw
    material of the scanned-spot (C-scan) images. Saved as <path>.cols.npy (nt, ny', nx'), .colt.npy, .cols.json."""

    def __init__(self, path, sim, every_ps=2.0):
        self.path, self.sim = path, sim
        self.s = max(1, int(np.ceil(np.sqrt(sim.nx * sim.ny / 4096))))
        self.every, self.next, self.t, self.c = every_ps, 0.0, [], []

    def add(self, t, sim):
        if t + 1e-6 < self.next:
            return
        a = sim.column_signal()
        if a is None:
            return
        s = self.s
        ny, nx = a.shape
        a = a[:ny // s * s, :nx // s * s].reshape(ny // s, s, nx // s, s).sum(axis=(1, 3)) if s > 1 else a
        self.c.append(a.astype(np.float32))
        self.t.append(float(t))
        self.next = t + self.every

    def save(self):
        if not self.c:
            return None
        np.save(self.path + '.cols.npy', np.stack(self.c))
        np.save(self.path + '.colt.npy', np.array(self.t, np.float32))
        with open(self.path + '.cols.json', 'w') as f:
            json.dump({'hx': float(self.sim.dx * 1e9 * self.s), 'hy': float(self.sim.dy * 1e9 * self.s), 'stride': self.s}, f)
        return os.path.basename(self.path)


def _find(root, name):
    base = os.path.join(root, os.path.basename(name))
    if not os.path.exists(base + '.json') and not os.path.exists(base + '.cols.json'):
        base = os.path.join(root, 'keep', os.path.basename(name))
    return base


def read_surface(root, sid):
    """Surface displacement u_z (pm) at every animation frame of a single-structure store: (nf, ny', nx')."""
    base = _find(root, sid)
    a = np.load(base + '.surf.npy')
    with open(base + '.json') as f:
        meta = json.load(f)
    m = float(np.percentile(np.abs(a), 99.7)) or 1.0
    return {'t': meta['t'], 'shape': list(a.shape), 'scale': m, 'hx': meta['hx'], 'hy': meta['hy'], 'u': b64f(a)}


def _hp(C, dt, ps=20.0):
    """C (nt, ...) minus its moving average over `ps` along time (like highpass / dRac)."""
    n = max(3, int(round(ps / dt)))
    cs = np.cumsum(np.concatenate([np.zeros((1,) + C.shape[1:]), C], axis=0), axis=0)
    out = np.empty_like(C)
    nt = C.shape[0]
    for i in range(nt):
        a, b = max(0, i - n // 2), min(nt, i + n // 2 + 1)
        out[i] = C[i] - (cs[b] - cs[a]) / (b - a)
    return out


def cscan(root, a, b=None, spot=2000.0, t0=None, t1=None):
    """Scanned-spot images from the recorded column signals: at every spot position p, the measured acoustic signal
    S(p, t) = sum_r K(r - p) d(r, t), K = Ip Iq / <Iq> (Gaussian pump and probe of 1/e^2 diameter `spot`, peak fluence
    at the spot centre, probe normalised), periodic cell; then max |S| over the time gate [t0, t1] (normal 'A', defect
    'B') and max |S_B - S_A| ('D'), in % of the uniform-illumination reference peak (acoustic part, whole record).
    Valid to first order (the pump at r excites the response at r), i.e. for spots wider than the features.
    spot < 0: no spot, each position's own column signal (x N, so a uniform structure reads like the whole cell).
    Also the echo maps: the time of that maximum at each position (TA, TB, TD, ps) - an arrival-time (TOF) image."""
    def load(n):
        base = _find(root, n)
        C = np.load(base + '.cols.npy').astype(np.float64)
        T = np.load(base + '.colt.npy').astype(np.float64)
        with open(base + '.cols.json') as f:
            return C, T, json.load(f)
    CA, T, m = load(a)
    CB = load(b)[0] if b else None
    dt = float(T[1] - T[0]) if len(T) > 1 else 1.0
    hA = _hp(CA, dt)
    hB = _hp(CB[:len(T)], dt) if CB is not None else None
    pk = float(np.abs(hA.sum(axis=(1, 2))).max()) or 1.0
    nt, ny, nx = CA.shape
    x = np.arange(nx) * m['hx']
    y = np.arange(ny) * m['hy']
    x = np.minimum(x, nx * m['hx'] - x)
    y = np.minimum(y, ny * m['hy'] - y)
    r2 = y[:, None] ** 2 + x[None, :] ** 2
    if spot is not None and spot < 0:
        K = np.zeros((ny, nx)); K[0, 0] = nx * ny
    elif spot and spot > 0:
        w = spot / 2.0
        Iq = np.exp(-2 * r2 / w ** 2)
        K = np.exp(-4 * r2 / w ** 2) / Iq.mean()
    else:
        K = np.ones((ny, nx))
    FK = np.conj(np.fft.fft2(K))
    t0 = T[0] if t0 is None else t0
    t1 = T[-1] if t1 is None else t1
    sel = (T >= t0) & (T <= t1)
    if not sel.any():
        sel = np.ones(len(T), bool)
    scan = lambda C: np.real(np.fft.ifft2(np.fft.fft2(C[sel], axes=(1, 2)) * FK[None], axes=(1, 2)))
    SA = scan(hA)
    Ts = T[sel]
    tof = lambda S_: b64f(Ts[np.argmax(np.abs(S_), axis=0)])
    out = {'shape': [ny, nx], 'hx': m['hx'], 'hy': m['hy'], 'gate': [float(Ts[0]), float(Ts[-1])], 'pk': pk,
           'A': b64f(np.abs(SA).max(axis=0) / pk * 100), 'TA': tof(SA)}
    if hB is not None:
        SB = scan(hB)
        D = np.abs(SB - SA).max(axis=0) / pk * 100
        out.update(B=b64f(np.abs(SB).max(axis=0) / pk * 100), D=b64f(D), Dmax=float(D.max()), TB=tof(SB), TD=tof(SB - SA),
                   Dat=[int(v) for v in np.unravel_index(int(np.argmax(D)), D.shape)])
    return out


class FrameStore:
    """Full 3D frames (eta_zz, down part, up part) at every snapshot, int8 with a scale per frame and component,
    laterally decimated to at most ~64 x 64. Saved as <path>.npy (nf, 3, nz, ny', nx') int8 + <path>.json.
    Encoding 'sqrt' (meta enc): q = 127 sign(a) sqrt(|a| / scale), clipped, with scale = 4 x the 99.95th percentile of
    |a| (the frame maximum is often a few hot voxels, e.g. surface heating at hole edges, hundreds of times the moving
    wave: scaling by it left the wave on the levels 0 / +-1, which looked binarised). Hot voxels beyond the scale
    saturate (as they do on screen anyway); the square root keeps ~60 levels for the wave."""

    def __init__(self, path, sim):
        self.path, self.sim = path, sim
        self.s = max(1, int(np.ceil(np.sqrt(sim.nx * sim.ny / 4096))))
        self.q, self.sc, self.t, self.surf = [], [], [], []

    def add(self, t, view):
        """on_snap of a single run: the view's own fields."""
        parts, surf = frame_parts(view, self.s)
        self.add_parts(t, parts, surf)

    def add_parts(self, t, parts, surf=None):
        """parts: (eta_zz, down, up) already decimated by self.s; surf: surface u_z (pm) for the top view."""
        fr, sc = [], []
        for a in parts:
            a = np.asarray(a, np.float32)
            aa = np.abs(a)
            sub = aa.ravel()[::7]
            p = float(np.partition(sub, int(0.9995 * (sub.size - 1)))[int(0.9995 * (sub.size - 1))]) if sub.size else 0.0
            m = min(float(aa.max()), 4 * p) if p > 0 else float(aa.max())
            m = m or 1.0
            fr.append(np.clip(np.round(127 * np.sign(a) * np.sqrt(np.minimum(aa / m, 1.0))), -127, 127).astype(np.int8))
            sc.append(m)
        self.q.append(np.stack(fr))
        self.sc.append(sc)
        self.t.append(float(t))
        if surf is not None:                                  # surface displacement u_z (pm), for the top view
            self.surf.append(np.asarray(surf, np.float32))

    def save(self):
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        arr = np.stack(self.q)
        np.save(self.path + '.npy', arr)
        if self.surf:
            np.save(self.path + '.surf.npy', np.stack(self.surf))
        sim = self.sim
        meta = {'t': self.t, 'scale': self.sc, 'enc': 'sqrt', 'shape': list(arr.shape), 'stride': self.s, 'kSurf': int(sim.k_surf),
                'hx': float(sim.dx * 1e9 * self.s), 'hy': float(sim.dy * 1e9 * self.s), 'hz': float(sim.dz * 1e9)}
        with open(self.path + '.json', 'w') as f:
            json.dump(meta, f)
        return {'id': os.path.basename(self.path), **{k: meta[k] for k in ('shape', 'stride', 'hx', 'hy', 'hz')}}


def read_slice(root, sid, plane, pos, comp, enc='lin'):
    """One plane of every frame of a store as int8. enc 'lin': linear, scale = 99.7th percentile over all frames
    (values beyond saturate). enc 'sqrt': q = 127 sign sqrt(|v| / scale) with scale = the 99.99th percentile, so the
    page can stretch the contrast (gain, per-frame range) without running out of levels; p997 (common 99.7th
    percentile) and fp997 (per frame) come along for the page's colour ranges."""
    base = os.path.join(root, os.path.basename(sid))
    if not os.path.exists(base + '.json'):                       # kept results live in root/keep
        base = os.path.join(root, 'keep', os.path.basename(sid))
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
    sc = np.array([s[ci] for s in meta['scale']], np.float32)
    if meta.get('enc') == 'sqrt':
        sl = np.sign(sl) * (sl / 127) ** 2 * sc[:, None, None]
    else:                                                            # older stores: linear, scale = frame maximum
        sl *= (sc / 127)[:, None, None]
    av = np.abs(sl)
    m = float(np.percentile(av, 99.7)) or 1.0
    extra = {}
    if enc == 'sqrt':
        hi = float(np.percentile(av, 99.99)) or m
        q = np.clip(np.round(127 * np.sign(sl) * np.sqrt(np.minimum(av / hi, 1.0))), -127, 127).astype(np.int8)
        extra = {'enc': 'sqrt', 'p997': m, 'fp997': [float(np.percentile(a, 99.7)) for a in av]}
        m = hi
    else:
        q = np.clip(np.round(sl / m * 127), -127, 127).astype(np.int8)
    return {**extra, 't': meta['t'], 'shape': list(q.shape), 'scale': m, 'pos': pos, 'plane': plane, 'comp': comp,
            'frames': base64.b64encode(q.tobytes()).decode(), 'kSurf': meta['kSurf'],
            'hx': meta['hx'], 'hy': meta['hy'], 'hz': meta['hz'], 'dims': [nz, ny, nx]}


class Jobs:
    """Calculation processes and the 3D frame stores (animations). Storage policy: only the latest finished 3D result
    of every slot (stage 3 'calc', stage 4 'super') is kept; the previous one of the slot is deleted when a new one
    finishes, and every store not kept explicitly (store_root/keep, via keep()) and older than 30 minutes is deleted when the
    server starts."""

    def __init__(self, store_root=None):
        self.store_root = store_root
        self.jobs = {}
        self.slots = {}
        self.ctx = mp.get_context('spawn')
        self.lock = threading.Lock()
        if store_root:
            os.makedirs(os.path.join(store_root, 'keep'), exist_ok=True)
            now = time.time()
            for f in os.listdir(store_root):                      # not kept, from earlier sessions (older than 30 min,
                p = os.path.join(store_root, f)                    # so another server running on the same folder keeps its own)
                if os.path.isfile(p) and now - os.path.getmtime(p) > 1800:
                    try:
                        os.remove(p)
                    except OSError:
                        pass

    # ---- frame stores: groups 'f<job id>' (+ '_A', '_B') ----
    def _group(self, base, where=None):
        d = where or self.store_root
        try:
            return [os.path.join(d, f) for f in os.listdir(d) if f.startswith(base + '.') or f.startswith(base + '_')]
        except OSError:
            return []

    def _drop(self, base):
        for p in self._group(base):
            try:
                os.remove(p)
            except OSError:
                pass

    def keep(self, base, label=''):
        """Move a result's stores to keep/ (not deleted automatically)."""
        base = os.path.basename(base)
        kd = os.path.join(self.store_root, 'keep')
        files = self._group(base)
        if not files:
            return os.path.exists(os.path.join(kd, base + '.json'))
        size = 0
        for p in files:
            size += os.path.getsize(p)
            os.replace(p, os.path.join(kd, os.path.basename(p)))
        with open(os.path.join(kd, base + '.label.json'), 'w', encoding='utf-8') as f:
            json.dump({'label': label, 't': time.time(), 'size': size}, f, ensure_ascii=False)
        for s, b in list(self.slots.items()):
            if b == base:
                self.slots.pop(s)
        return True

    def unkeep(self, base):
        """Delete a kept result (and anything of it still outside keep/)."""
        base = os.path.basename(base)
        for p in self._group(base, os.path.join(self.store_root, 'keep')) + self._group(base):
            try:
                os.remove(p)
            except OSError:
                pass
        return True

    def storage(self):
        kd = os.path.join(self.store_root, 'keep')
        used = sum(os.path.getsize(os.path.join(self.store_root, f)) for f in os.listdir(self.store_root) if os.path.isfile(os.path.join(self.store_root, f)))
        kept = []
        for f in sorted(os.listdir(kd)):
            if f.endswith('.label.json'):
                try:
                    with open(os.path.join(kd, f), encoding='utf-8') as fh:
                        d = json.load(fh)
                except (OSError, ValueError):
                    d = {}
                kept.append({'id': f[:-len('.label.json')], 'label': d.get('label', ''), 't': d.get('t'), 'size': d.get('size', 0)})
        return {'used': used, 'kept': kept, 'keptBytes': sum(k['size'] for k in kept)}

    def submit(self, req):
        jid = uuid.uuid4().hex[:12]
        store = None
        if self.store_root and (req.get('kind') == 'super' or req.get('kind') in ('run', 'pair') and (req.get('settings') or {}).get('dims') == '3d'):
            store = 'f' + jid
            req['_store'] = os.path.join(self.store_root, store)
        q = self.ctx.Queue()
        p = self.ctx.Process(target=worker, args=(req, q), daemon=True)
        job = {'status': 'running', 'progress': 0.0, 'message': '시작', 'partial': None, 'result': None, 'error': None,
               't0': time.time(), 'kind': req.get('kind'), 'meta': req.get('meta') or {}, 'store': store,
               'slot': (req.get('meta') or {}).get('slot') or ('super' if req.get('kind') == 'super' else 'calc')}
        with self.lock:
            self.jobs[jid] = (job, p, q)
        p.start()
        threading.Thread(target=self._pump, args=(jid,), daemon=True).start()
        return jid

    def _pump(self, jid):
        job, p, q = self.jobs[jid]
        _awake(True)                    # per thread: held while this job runs, released when its pump thread ends
        try:
            self._pump_loop(job, p, q)
        finally:
            _awake(False)

    def _pump_loop(self, job, p, q):
        while job['status'] == 'running':
            try:
                m = q.get(timeout=0.5)
            except Exception:
                if not p.is_alive() and job['status'] == 'running':
                    job.update(status='error', error='계산 프로세스가 끝났습니다 (메모리 부족이거나 강제 종료)')
                continue
            if m[0] == 'progress':                     # a note (e.g. optics reused) stays on the line
                job.update(progress=m[1], message=m[2] + (f" · {job['note']}" if job.get('note') else ''))
            elif m[0] == 'note':
                job['note'] = m[1]
                job['message'] = f"{job['message']} · {m[1]}"
            elif m[0] == 'partial':
                job['partial'] = m[1]
                job['seq'] = job.get('seq', 0) + 1
            elif m[0] == 'done':
                job.update(status='done', result=m[1], progress=1.0, t1=time.time())
                if job['store']:                                   # the slot's previous result goes
                    old = self.slots.get(job['slot'])
                    self.slots[job['slot']] = job['store']
                    if old and old != job['store']:
                        self._drop(old)
            elif m[0] == 'error':
                job.update(status='error', error=m[1], trace=m[2], t1=time.time())
        if job['status'] in ('error', 'cancelled') and job.get('store'):
            self._drop(job['store'])

    def status(self, jid, since=-1):
        e = self.jobs.get(jid)
        if not e:
            return None
        job = e[0]
        out = {k: job[k] for k in ('status', 'progress', 'message', 'error', 'kind', 'meta')}
        out['elapsed'] = time.time() - job['t0']
        out['seq'] = job.get('seq', 0)
        if job['status'] == 'done':
            out['result'] = job['result']
        elif out['seq'] > since:
            out['partial'] = job['partial']
        return out

    def list(self, recent=1800):
        """Running jobs and those that ended within `recent` seconds (without results): id, kind, status, progress,
        message, elapsed, meta (what the page sent: label, key, structure ...)."""
        out, now = [], time.time()
        for jid, (job, p, _) in list(self.jobs.items()):
            if job['status'] == 'running' or now - job.get('t1', now) < recent:
                out.append({'id': jid, 'elapsed': now - job['t0'], **{k: job[k] for k in ('kind', 'status', 'progress', 'message', 'error', 'meta')}})
        return out

    def cancel(self, jid):
        e = self.jobs.get(jid)
        if not e:
            return False
        job, p, _ = e
        if job['status'] == 'running':
            p.terminate()
            job['status'] = 'cancelled'
            job['t1'] = time.time()
            if job.get('store'):
                self._drop(job['store'])
        return True
