"""Likely type of a resonance found in a spectrum, with the evidence behind it. The type cannot be proven from the
spectrum; the evidence is what an optics engineer would check:

  angle    does the line move with the angle of incidence? Lines carried by waves along the surface (surface
           plasmons, guided modes, new diffraction orders) move by about the period per unit sin(theta); lines of
           light trapped vertically (thin-film interference) or in a hole / gap (local resonances) barely move
  pol      does it appear in one polarization only (a surface plasmon on a line grating needs E across the lines)
  Rayleigh is it at the wavelength where a new diffraction order starts to propagate in air or the substrate
  SPP      is it where a surface plasmon of a metal / dielectric interface present in the stack is phase matched
  guided   could a high-index layer guide light at this wavelength through a diffraction order
  FP       do the neighbouring lines repeat at the spacing of the stack's optical thickness (thin-film interference)
  k peak   does a material's own absorption (k) peak here (absorption, not a resonance)
  field    where the extra field of the resonance gathers (compared with a wavelength just off the line)

score() turns them into ranked types with a confidence.
"""
import numpy as np

from . import analysis, resonance
from .lattice import reciprocal

NAMES = {'rw': 'Rayleigh–Wood 이상 (회절 차수가 새로 생김)', 'spp': '표면 플라즈몬 공진 (SPP)', 'gmr': '도파 모드 공진 (GMR)',
         'fp': 'Fabry–Pérot (박막 간섭)', 'local': '국소 공진 (홀·기둥·틈 안에 갇힘)', 'gap': 'gap 플라즈몬 (금속 틈 안 국소 공진)',
         'material': '재료 흡수 (공진 아님)'}


def _orders(st, nmax=2):
    b1, b2 = reciprocal(st.a1, st.a2)
    out = []
    for m in range(-nmax, nmax + 1):
        for n in ([0] if st.one_d else range(-nmax, nmax + 1)):
            if m or n:
                out.append(((m, n), m * b1 + n * b2))
    return out


def phase_matched(st, theta, phi, n, nmax=2):
    """Wavelengths where |k_par + G| = n k0 for the low diffraction orders: [(lambda, (m, n))]."""
    s = np.sin(np.radians(theta))
    u = np.array([np.cos(np.radians(phi)), np.sin(np.radians(phi))])
    out = []
    for mn, G in _orders(st, nmax):
        g = G / (2 * np.pi)
        g2, ug = g @ g, u @ g
        disc = s * s * ug * ug - g2 * (s * s - n * n)
        if disc >= 0 and g2 > 0:
            lam = (-s * ug + np.sqrt(disc)) / g2
            if lam > 0:
                out.append((float(lam), mn))
    return out


def layer_table(st, lam):
    """Per layer: thickness, area-averaged permittivity, its index n + ik, and the main material."""
    rows = []
    for L in st.layers:
        cov = st.rasters[L['key']]
        w = {m: float(np.mean(c)) for m, c in cov.items()}
        tot = sum(w.values()) or 1.0
        e = sum(w[m] * st.epsmap[m] for m in w) / tot
        rows.append({'d': float(L['d']), 'eps': complex(e), 'n': complex(np.sqrt(complex(e))), 'key': L['key'], 'mats': w})
    return rows


def geometry_evidence(st, lam, theta, phi, width):
    """Rayleigh, surface plasmon and guided-mode phase matching near lam, the metals present, the stack's
    optical thickness (all of it, and down to where the light is absorbed)."""
    # an anomaly is sharp: within 2 % of lambda at most, however broad the line looks
    tol = min(max(1.5 * (width or 0), 0.006 * lam), 0.02 * lam)
    sub = st.rasters[st.substrate]
    e_sub = sum(float(np.mean(c)) * st.epsmap[m] for m, c in sub.items()) / (sum(float(np.mean(c)) for c in sub.values()) or 1)
    n_sub = float(np.real(np.sqrt(complex(e_sub))))
    # diffraction orders only couple to the incident light through a patterned layer
    ev = {'patterned': any(st.uniform_eps(L['key']) is None for L in st.layers)}
    best = None
    k_sub = float(np.imag(np.sqrt(complex(e_sub))))
    media = [('공기', float(np.sqrt(np.real(st.ambient))))] + ([('기판', n_sub)] if k_sub < 0.05 else [])   # an absorbing substrate has no sharp onset
    for med, n in media:
        for lr, mn in phase_matched(st, theta, phi, n):
            d = abs(lr - lam)
            if best is None or d < best['d']:
                best = {'lam': lr, 'order': list(mn), 'medium': med, 'd': d}
    ev['rayleigh'] = best and {**best, 'near': bool(best['d'] <= tol and ev['patterned'])}
    metals = sorted({m for m, e in st.epsmap.items() if np.real(e) < 0})
    diel = {'공기': complex(st.ambient), **{m: e for m, e in st.epsmap.items() if np.real(e) > 0}}
    spp = None
    for m in metals:
        em = st.epsmap[m]
        for dn, ed in diel.items():
            if np.real(em) >= -np.real(ed):
                continue
            ns = float(np.real(np.sqrt(em * ed / (em + ed))))
            for lr, mn in phase_matched(st, theta, phi, ns):
                rel = abs(lr - lam) / lam
                if spp is None or rel < spp['rel']:
                    spp = {'lam': lr, 'order': list(mn), 'metal': m, 'dielectric': dn, 'rel': rel}
    ev['spp'] = spp and {**spp, 'near': bool(spp['rel'] < 0.04 and ev['patterned'])}
    ev['metals'] = metals
    rows = layer_table(st, lam)
    guided = None
    for i, r in enumerate(rows):
        nc = float(np.real(r['n']))
        if float(np.imag(r['n'])) > 0.3 or r['d'] < lam / (12 * max(nc, 1)):
            continue
        up = float(np.real(rows[i - 1]['n'])) if i else float(np.sqrt(np.real(st.ambient)))
        dn = float(np.real(rows[i + 1]['n'])) if i + 1 < len(rows) else n_sub
        ncl = max(up, dn, 1.0)
        if nc <= ncl * 1.05:
            continue
        for (la, mn), (lb, _) in zip(phase_matched(st, theta, phi, ncl), phase_matched(st, theta, phi, nc)):
            if min(la, lb) <= lam <= max(la, lb):
                guided = {'layer': i, 'n_core': nc, 'n_clad': ncl, 'order': list(mn)}
                break
        if guided:
            break
    ev['guided'] = guided if ev['patterned'] else None
    H, Hr, att = 0.0, None, 0.0
    for r in rows:
        H += float(np.real(r['n'])) * r['d']
        att += 4 * np.pi * float(np.imag(r['n'])) * r['d'] / lam
        if Hr is None and att > 2:
            Hr = H
    ev['optical'] = {'H': H, 'H_reach': Hr if Hr is not None else H}
    return ev


def fp_evidence(seed_x, seed_y, lam, sign, prom):
    """Spacing in 1/lambda of the neighbouring lines of the same kind and the optical thickness it implies."""
    if seed_x is None or len(seed_x) < 7:
        return None
    pk = resonance.find_peaks(seed_x, seed_y, sign, max(0.2 * prom, 0.003), 50)
    xs = sorted(p['lam'] for p in pk)
    if len(xs) < 2:
        return None
    i = int(np.argmin([abs(x - lam) for x in xs]))
    nb = [xs[j] for j in (i - 1, i + 1) if 0 <= j < len(xs)]
    d = float(np.mean([abs(1 / xs[i] - 1 / x) for x in nb]))
    return {'spacing_inv': d, 'H_opt': 1 / (2 * d), 'neighbours': nb}


def pol_evidence(vs, vp, sign):
    """Line depth in s and p from (peak, baseline...) values: selectivity -1 (s only) .. +1 (p only)."""
    ps = sign * (vs[0] - float(np.mean(vs[1:])))
    pp = sign * (vp[0] - float(np.mean(vp[1:])))
    sel = (pp - ps) / (abs(pp) + abs(ps) or 1)
    return {'s': ps, 'p': pp, 'sel': float(sel)}


def angle_evidence(x, y, lam, sign, delta_deg, prom=0.0):
    """Position of the line at the tilted angle: the extremum of the same kind nearest lam among those at least
    a third as deep as the line; shift per unit sin(theta), relative to lambda."""
    pk = [p for p in resonance.find_peaks(x, y, sign, 0.0, 50) if p['prom'] >= prom / 3]
    if not pk:
        return None
    p = min(pk, key=lambda q: abs(q['lam'] - lam))
    shift = p['lam'] - lam
    S = abs(shift) / (lam * np.sin(np.radians(delta_deg)))
    return {'lam': p['lam'], 'shift': float(shift), 'S': float(S), 'delta': delta_deg}


def kpeak_evidence(eps_of, mats, lam):
    """Materials whose own k peaks within 3 % of lam (eps_of(l) -> {mat: eps})."""
    ls = lam * (1 + np.linspace(-0.08, 0.08, 9))
    E = [eps_of(float(l)) for l in ls]
    out = []
    for m in mats:
        k = np.array([float(np.imag(np.sqrt(complex(e[m])))) for e in E])
        i = int(np.argmax(k))
        if 1 <= i <= 7 and k[i] > 0.05 and k[i] > 1.1 * min(k[0], k[-1]):
            out.append({'mat': m, 'k': float(k[i]), 'lam': float(ls[i])})
    return out


def field_evidence(sol_peak, sol_base, rasters, pol_w, ng=16, nz=48):
    """Where the extra field of the line sits: regions (layer, material) ranked by the extra |E|^2 they hold at the
    line compared with just off it."""
    st = sol_peak.stack
    f = (np.arange(ng) + 0.5) / ng
    if st.one_d:
        u, v = np.meshgrid(np.linspace(0.5 / (2 * ng), 1 - 0.5 / (2 * ng), 2 * ng), [0.5], indexing='ij')
    else:
        u, v = np.meshgrid(f, f, indexing='ij')
    x = (u * st.a1[0] + v * st.a2[0]).ravel()
    y = (u * st.a1[1] + v * st.a2[1]).ravel()
    zs = np.linspace(0.5, sol_peak.depth - 0.5, nz) if sol_peak.depth > 1 else np.array([0.0])
    acc = {}
    mats = []
    for z in zs:
        Ep = sol_peak.fields_at(z, x, y, which=('E',))['E']
        Eb = sol_base.fields_at(z, x, y, which=('E',))['E']
        e2p = (np.sum(np.abs(Ep) ** 2, axis=1) * pol_w).sum(axis=1)
        e2b = (np.sum(np.abs(Eb) ** 2, axis=1) * pol_w).sum(axis=1)
        mi = analysis.material_index(sol_peak, rasters, z, x, y, mats)
        j, _ = sol_peak.locate(z)
        for k in np.unique(mi):
            sel = mi == k
            key = (int(j), int(k))
            a = acc.setdefault(key, [0.0, 0.0, 0, z, z])
            a[0] += float(e2p[sel].sum()); a[1] += float(e2b[sel].sum()); a[2] += int(sel.sum())
            a[3] = min(a[3], z); a[4] = max(a[4], z)
    extra_tot = sum(max(a[0] - a[1], 0) for a in acc.values()) or 1.0
    regions = []
    for (j, k), (sp, sb, n, z0, z1) in acc.items():
        if k == 0:
            continue
        m = mats[k - 1]
        cov = st.rasters[st.layers[j - 1]['key']] if 1 <= j <= len(st.layers) else {}
        frac = float(np.mean(cov[m])) if m in cov else 1.0
        metal_here = any(np.real(st.epsmap[q]) < 0 for q in cov) if cov else False
        regions.append({'layer': j, 'mat': m, 'z0': float(z0), 'z1': float(z1), 'enh': sp / sb if sb > 0 else None,
                        'share': max(sp - sb, 0) / extra_tot, 'minority': frac < 0.5, 'metal_layer': bool(metal_here),
                        'metal': bool(np.real(st.epsmap[m]) < 0)})
    regions.sort(key=lambda r: -r['share'])
    return regions[:4]


def score(ev, Q, qty, sign, oneD, theta, names=None):
    """Ranked types [{key, name, score, reasons}] and a confidence from the evidence."""
    s = {k: 0.0 for k in NAMES}
    why = {k: [] for k in NAMES}
    nm = (lambda m: (names or {}).get(m, m))

    def add(k, v, text):
        s[k] += v
        why[k].append(text)
    if not ev.get('patterned'):
        for k in ('rw', 'spp', 'gmr', 'local', 'gap'):
            s[k] -= 3
            why[k].append('패턴 층이 없어 회절 차수나 홀 공진이 생길 수 없음')
    A = ev.get('angle')
    if A:
        if A['S'] > 0.15:
            for k in ('rw', 'spp', 'gmr'):
                add(k, 1.5, f'입사각을 {A["delta"]}° 바꾸면 {A["shift"]:+.1f} nm 이동 (표면을 따라 흐르는 공진의 특징)')
        elif A['S'] < 0.04:
            for k in ('fp', 'local', 'gap'):
                add(k, 1.5, f'입사각을 {A["delta"]}° 바꿔도 거의 그대로 ({A["shift"]:+.1f} nm): 위아래나 홀 안에 갇힌 빛의 특징')
            add('material', 0.5, f'입사각을 {A["delta"]}° 바꿔도 거의 그대로 ({A["shift"]:+.1f} nm)')
    R = ev.get('rayleigh')
    if R and R['near']:
        add('rw', 3, f'{R["medium"]} 쪽 회절 차수 {tuple(R["order"])}가 생기는 파장 {R["lam"]:.1f} nm 바로 옆')
    P = ev.get('spp')
    if P and P['near']:
        add('spp', 2.5, f'{nm(P["metal"])}/{nm(P["dielectric"])} 경계의 표면 플라즈몬이 차수 {tuple(P["order"])}로 맞는 파장 {P["lam"]:.1f} nm 근처 ({100 * P["rel"]:.1f}%)')
    elif not ev.get('metals'):
        why['spp'].append('금속(유전율 실수부 < 0)이 없음')
        s['spp'] -= 3
        s['gap'] -= 3
    pol = ev.get('pol')
    if pol and (oneD or theta > 0.5):
        if pol['sel'] > 0.6:
            add('spp', 1, 'p(TM) 편광에서만 뚜렷함')
            add('gap', 0.5, 'p(TM) 편광에서만 뚜렷함')
        elif abs(pol['sel']) < 0.3:
            add('fp', 0.5, 's와 p에서 비슷함')
            add('material', 0.5, 's와 p에서 비슷함')
    G = ev.get('guided')
    if G:
        add('gmr', 2, f'{G["layer"] + 1}번째 층(n {G["n_core"]:.2f})이 주변(n {G["n_clad"]:.2f})보다 굴절률이 높아 차수 {tuple(G["order"])}로 빛을 가둘 수 있는 파장 범위')
    if Q is not None:
        if Q > 30:
            add('gmr', 1, f'Q {Q:.0f}로 날카로움')
            add('rw', 0.5, f'Q {Q:.0f}로 날카로움')
        elif Q < 12:
            add('fp', 1, f'Q {Q:.1f}로 넓음')
            add('material', 0.5, f'Q {Q:.1f}로 넓음')
            s['gmr'] -= 1
    F = ev.get('fp')
    O = ev.get('optical')
    if F and O:
        for lab, H in (('스택 전체', O['H']), ('빛이 닿는 깊이까지', O['H_reach'])):
            if H > 0 and 0.6 < F['H_opt'] / H < 1.5:
                add('fp', 2, f'이웃 봉우리·골 간격이 {lab}의 광학 두께({H:.0f} nm)와 맞음 (간격으로 구한 두께 {F["H_opt"]:.0f} nm)')
                break
    K = ev.get('kpeak') or []
    if not K:
        s['material'] -= 2
        why['material'].append('이 파장 근처에 흡수 계수 k가 봉우리인 재료가 없음')
    elif qty == 'A' and sign > 0 or qty == 'R' and sign < 0:
        add('material', 3, ', '.join(f'{nm(k["mat"])}의 흡수 계수 k가 {k["lam"]:.0f} nm에서 봉우리' for k in K))
    Fl = ev.get('field') or []
    if Fl:
        top = Fl[0]
        if top['enh'] and top['enh'] > 1.6 and top['share'] > 0.3:
            where = f'{top["layer"]}번째 층의 {nm(top["mat"])} (깊이 {top["z0"]:.0f}–{top["z1"]:.0f} nm)'
            if top['minority']:
                add('local', 2, f'공진에서 늘어난 빛의 {100 * top["share"]:.0f}%가 {where}, 즉 홀·틈 쪽에 모임 (세기 {top["enh"]:.1f}배)')
                if top['metal_layer']:
                    add('gap', 2.5, f'금속이 있는 층의 틈({where})에 빛이 모임 (세기 {top["enh"]:.1f}배)')
            elif top['metal'] or top['metal_layer']:
                add('spp', 1, f'늘어난 빛이 금속이 있는 {where}에 모임')
            else:
                add('gmr', 0.5, f'늘어난 빛이 {where}에 모임')
                add('fp', 0.5, f'늘어난 빛이 {where}에 고르게 모임')
        elif top['enh'] and top['enh'] < 1.3:
            add('material', 0.5, '특정 위치에 빛이 더 모이지 않음')
    s['gap'] = s['gap'] if ev.get('metals') else -9
    ranked = sorted(((k, v) for k, v in s.items() if v > 0), key=lambda kv: -kv[1])
    out = [{'key': k, 'name': NAMES[k], 'score': round(v, 2), 'reasons': why[k]} for k, v in ranked[:3]]
    if not out:
        return out, '보류'
    top = out[0]['score']
    gap = top - (out[1]['score'] if len(out) > 1 else 0)
    conf = '높음' if top >= 4.5 and gap >= 1.5 else '중간' if top >= 3 and gap >= 0.75 else '낮음'
    return out, conf
