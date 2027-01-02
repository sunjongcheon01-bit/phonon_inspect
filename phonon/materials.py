"""Material table for picosecond ultrasonics.

Keys follow Cell Stack Studio / optic_RCWA_inspect raster keys (si, ox, sin, poly, w, tin, ...).
Elastic values: rho [kg/m^3], vL, vT [m/s] (isotropic; Si and SiGe use the [100] values).
Crystalline Si (and epitaxial SiGe) also has CUBIC (c12 / c11): vL, vT along [001] give c11 = 165.6 and c44 = 79.5 GPa, but the isotropic
relation c12 = c11 - 2 c44 would give 6.6 GPa instead of the measured 63.9 (Hall, Phys. Rev. 161, 756 (1967)). The 3D
run uses the crystal (cubic(), fdtd.SI_CUT); waves straight down see c11 only, so 1D runs do not change.
Thermo-elastic source: gamma = 3*B*beta [Pa/K] (relative strength of the photo-thermal stress).
Optics: complex index n+ik at the pump/probe wavelength, and dn/deta (photo-elastic, complex, d(n+ik)/d strain_zz).

ELASTIC values come from handbook/thin-film literature (approximate for films).
gamma is a ROUGH PLACEHOLDER (sets relative source strengths, not absolute ΔR/R). Electronic (deformation-potential)
generation in Si-type layers: ELEC below.

Photo-elastic coefficient (detection) - pe(m, wl) = d eps / d eta_zz seen by a normal-incidence probe (in-plane field),
per wavelength (added 2026-12-17; before, one dn/deta per material for every wavelength):
  Si, poly-Si, a-Si, SiGe ('model'): strain shifts the interband transitions, d eps / d eta = -XI d eps / dE, the
      slope taken from the optical DB spectrum of that material at the probe wavelength. XI = 2.2 eV fixed by
      crystalline Si far below the gap: p12 = 0.017 (3.39 um, Biegelsen; nearly constant down to 1.5 um) ->
      d eps_xx / d eta_zz = -eps^2 p12 = -2.49 at 1550 nm, where the DB slope is 1.12 /eV (1.9 eV before
      2026-12-18 gave -2.13). Beyond the DB (> 1.7 um, where the spectrum is held constant and its slope is zero)
      the IR value -eps^2 p12 is used. Result for Si: dn/deta
      ~ -8 - 3i at 400 nm (near the E1 resonance at ~365 nm: large, and its phase turns quickly with the wavelength),
      ~ -0.7 at 800 nm (12x smaller). Uncertainty ~2x (the E1 shear splitting and its own deformation potentials are
      not modelled separately); cf. Devos & Cote, PRB 70, 125208 (2004): very strong detection in Si near 400 nm.
  poly-Si ('est', 3x): the optical DB's poly-Si is the crystalline-Si spectrum (Franta), so its E1 resonance and
      slope are those of c-Si; real poly has a broader, weaker E1 -> likely smaller |pe| near 400 nm.
  SiO2 ('lit'): -n^3 p12 / 2 with p12 = 0.270 (fused silica) -> -0.43, nearly wavelength independent (transparent).
  metals, SiN, high-k, carbon ('est'): the table value dndeta, the same at every wavelength (no measured spectra
      found; a rigid-shift model is not reliable for the free-electron part). Uncertainty ~3x.
PE_SRC gives the source and UNC its factor; the page shows them and how much each material carries of the signal.

alpha100 (AMPLITUDE attenuation at 100 GHz, scaled as f^2) - updated 2026-12-02 from picosecond-ultrasonics
measurements where they exist (a100src: 'lit' = measured value, 'est' = estimate):
  si   1.2e4 /m  lit: crystalline Si 119 /cm at 100 GHz (87 /cm at 50, 74 /cm at 20 GHz; Daly et al. PRB 80, 174112
                 (2009), as quoted by Hondongwa et al. PRB 83, 121303 (2011)); 300 K phonon lifetime 5-7 ns gives the
                 same 1e4 /m. NOTE: the measured frequency dependence is much weaker than f^2.
  asi  7.8e4 /m  lit: a-Si:H 780 +- 160 /cm at 100 GHz, 340 +- 120 /cm at 50 GHz (Hondongwa et al. 2011, amplitude,
                 interface losses removed with two thicknesses)
  poly 5e5 /m    lit (indirect): nanocrystalline Si 2600 +- 660 /cm at 50 GHz (Hondongwa et al. 2011) -> 5.2e5 (linear
                 in f) to 1.0e6 /m (f^2) at 100 GHz; grain size matters (several x between films)
  ox   2e5 /m    lit: v-SiO2 1.8 /um at 219 GHz (Devos et al. PRL 2008) -> 2e5-4e5 /m at 100 GHz (energy vs amplitude
                 reading); thin-film data were often overestimated 2-3x by interface losses
  sin  4e5 /m    est: amorphous nitride taken as ~2x silica (no GHz measurement found)
  metals 3e5 /m  est (no ~100 GHz measurement found; W plates at 2 GHz: 9.5 dB/mm longitudinal, IEEE IUS 2019, which
                 scaled by f^2 would be ~3e6 /m - grain scattering can make metal films lossy)
  sige, hk, c    est
The model's f^2 law under-damps the components below 100 GHz where the measured dependence is weaker (c-Si at
50 GHz: measured 87 /cm, model 30 /cm); for deep structures (low frequencies survive) bracket with atten 1-3.
Use the `atten` scale factor of fdtd.Sim (e.g. 0.3 / 1 / 3) to bracket the uncertainty.

Heat (phonon/heat.py): kth thermal conductivity [W/(m K)] - THIN-FILM values, often well below bulk (e.g. Si bulk
148, poly-Si films 20-50, W films 50-150, Cu films 300-390, SiO2 1.3-1.4, SiN 10-30); cv = rho c_p [J/(m^3 K)].
dndT: thermo-optic coefficient d(n+ik)/dT [1/K] for the thermoreflectance signal - ROUGH PLACEHOLDERS, wavelength
independent here (Si near 400 nm ~ 3e-4; dielectrics 1e-5 - 3e-5; metals ~ 1e-4), like gamma and dn/deta.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Mat:
    key: str
    rho: float
    vL: float
    vT: float
    gamma: float                 # 3*B*beta [Pa/K]
    nk: dict                     # wavelength nm -> complex index
    dndeta: complex              # photo-elastic d(n~)/d(eta_zz)
    alpha100: float = 0.0        # longitudinal AMPLITUDE attenuation [1/m] at 100 GHz, scaled as f^2 (Kelvin-Voigt)
    cv: float = 1.8e6            # volumetric heat capacity rho*c_p [J/(m^3 K)] (temperature rise from absorbed energy)
    kth: float = 10.0            # thermal conductivity [W/(m K)] (thin-film value)
    dndT: complex = 1e-5         # thermo-optic d(n+ik)/dT [1/K] (rough)
    a100src: str = 'est'         # 'lit' (measured, see the module notes) or 'est' (estimate)
    fam: str = ''                # base table key (kept when a Studio material id is mapped onto this entry)

    @property
    def lam(self):               # Lame lambda
        return self.rho * (self.vL ** 2 - 2 * self.vT ** 2)

    @property
    def mu(self):
        return self.rho * self.vT ** 2

    def n(self, wl):
        if wl in self.nk:
            return self.nk[wl]
        ks = sorted(self.nk)
        k = min(ks, key=lambda x: abs(x - wl))
        return self.nk[k]


_T = {}


def _add(key, rho, vL, vT, gamma, n400, n800, dn, aliases=(), a100=0.0, cv=1.8e6, kth=10.0, dndT=1e-5, src='est'):
    m = Mat(key, rho, vL, vT, gamma, {400: n400, 800: n800}, dn, a100, cv, kth, dndT, src, key)
    _T[key] = m
    for a in aliases:
        _T[a] = m


#     key     rho     vL      vT     3B*beta  n(400nm)        n(800nm)        dn/deta
_add('si',   2329, 8433, 5843, 0.76e6, 5.57 + 0.387j, 3.69 + 0.0065j, -2.0 + 1.0j, ('epi',), a100=1.2e4, cv=1.63e6, kth=148, dndT=3e-4 + 1e-4j, src='lit')
# poly: crystalline Si averaged over grain directions (Voigt-Reuss-Hill of c11 165.6, c12 63.9, c44 79.5 GPa: K 97.8,
# G 66.5 GPa, so E 163 GPa, Poisson 0.22). Until 2026-12-28 vL 8400, vT 5700 (c12 only 13 GPa, vL 6 % low). A film whose
# columns stand along <110> has vL 9130 straight down, <111> 9350, <001> 8430: edit vL for a known texture.
_add('poly', 2330, 8944, 5341, 0.76e6, 4.90 + 0.60j,  3.72 + 0.02j,   -2.0 + 1.0j, ('polysi', 'psi'), a100=5e5, cv=1.63e6, kth=30, dndT=3e-4 + 1e-4j, src='lit')
_add('ox',   2200, 5968, 3764, 0.05e6, 1.47 + 0j,     1.45 + 0j,     -0.43 + 0j, ('sio2', 'mold', 'gox', 'tox', 'box', 'ild'), a100=2e5, cv=1.6e6, kth=1.4, dndT=1e-5, src='lit')
_add('sin',  3100, 10300, 6000, 0.6e6, 2.08 + 0j,     2.00 + 0j,      0.30 + 0j, ('ctn', 'sacn', 'si3n4'), a100=4e5, cv=2.2e6, kth=15, dndT=2.5e-5)
_add('w',   19300, 5220, 2890, 4.2e6,  3.40 + 2.70j,  3.70 + 2.90j,   1.0 + 1.0j, a100=3e5, cv=2.55e6, kth=100, dndT=1e-4 + 1e-4j)
_add('tin',  5200, 9500, 5800, 8.0e6,  1.60 + 1.50j,  1.30 + 3.20j,   1.0 + 1.0j, ('be', 'te'), a100=3e5, cv=3.1e6, kth=20, dndT=1e-4 + 1e-4j)
_add('al',   2700, 6420, 3040, 5.2e6,  0.49 + 4.86j,  2.80 + 8.45j,   2.0 + 2.0j, a100=3e5, cv=2.43e6, kth=200, dndT=1e-4 + 1e-4j)
_add('cu',   8960, 4760, 2325, 6.0e6,  1.20 + 2.20j,  0.25 + 5.00j,   1.0 + 1.0j, a100=3e5, cv=3.45e6, kth=350, dndT=1e-4 + 1e-4j)
# asi: amorphous Si (a-Si:H films): rho 2280, vL 8000 (reported 7600-8400 m/s), vT 4600 (E ~ 120 GPa, Poisson ~0.25);
# optics from the optical DB (asi); kth ~1.5 W/mK (amorphous Si films 1-2); attenuation measured (see notes)
_add('asi',  2280, 8000, 4600, 0.7e6,  4.40 + 2.10j,  4.10 + 0.20j,   -2.0 + 1.0j, ('a-si', 'asih'), a100=7.8e4, cv=1.6e6, kth=1.5, dndT=3e-4 + 1e-4j, src='lit')
# sige: epitaxial, 25 % Ge, relaxed-crystal values at 300 K (Ioffe NSM fits after Schaffler 2001): rho 2329 + 3493 x -
# 499 x^2, c11 165.8 - 37.3 x, c12 63.9 - 15.6 x, c44 79.6 - 12.8 x GPa -> 156.5, 60.0, 76.4. Until 2026-12-28 rho 3200,
# vL 7600, vT 5200 (vL 8 % high)
_add('sige', 3171, 7025, 4908, 0.9e6,  4.80 + 1.50j,  3.80 + 0.05j,   -2.0 + 1.0j, a100=5e5, cv=1.7e6, kth=10, dndT=3e-4 + 1e-4j)
_add('hk',   5680, 7000, 3800, 1.0e6,  2.20 + 0j,     2.15 + 0j,      0.30 + 0j, ('zro2',), a100=4e5, cv=2.5e6, kth=1.5, dndT=1e-5)
# hfo2: rho 8550, vL 5392 measured by picosecond acoustics and X-ray reflectivity on a 20 nm ALD film, crystallized (monoclinic);
# vT from Poisson 0.29 (Fields et al., APL 118, 102901 (2021), Table I; their "elastic modulus" is rho vL^2, 248 GPa; amorphous: 211 GPa).
# ZrO2 in the same work: rho 6040, vL 6656, i.e. within 6 % of hk above. Until 2026-12-28 hfo2 was an alias of hk (1.5 times too light,
# 30 % too fast). cv = 8.55 g/cm3 x 0.285 J/gK; gamma, alpha100, dn/deta, dndT, kth: guesses like hk
_add('hfo2', 8550, 5392, 2932, 1.0e6,  2.149 + 0j,    2.074 + 0j,     0.30 + 0j, a100=4e5, cv=2.44e6, kth=1.0, dndT=1e-5)
# c: amorphous carbon hard mask (ACL, high-temperature PECVD a-C:H, sp2-rich, low H), added 2026-12-01 to match the
# SEM_Simulator / Studio material id 'c' (SEM uses rho 1.9 g/cm^3). ACL varies a lot with sp3 fraction and hydrogen:
# Young's modulus <100 to >500 GPa for amorphous carbon in general (Fraunhofer, Diamond Relat. Mater. 1996), 100-300
# GPa claimed for dense (2.0-2.4 g/cm^3) hard-mask films (US 10950429 / 11581183), measured in production by
# picosecond ultrasonics (Onto Innovation, 3D NAND ACL). Chosen: rho 1900, E 120 GPa, Poisson 0.25 ->
# vL = sqrt(E(1-v)/((1+v)(1-2v))/rho) = 8700 m/s, vT = sqrt(E/(2(1+v))/rho) = 5030 m/s. E 60 / 250 GPa -> vL 6.2 / 12.5
# km/s: edit vL, vT in the cell stage for a given process. gamma = 3 B beta with B = 80 GPa, beta ~3e-6 /K.
# n, k: ROUGH (sp2-rich ACL absorbs in the visible, n ~1.9-2.2; k ~0.4 at 400 nm, ~0.15 at 800 nm); RCWA uses the optical DB entry c (Hagemann) since 2026-12-18
# entry in optic_RCWA_inspect, so this table's n + ik is used. kth ~1 W/mK (amorphous carbon films 0.5-2),
# cv = 1.9 g/cm^3 x 0.75 J/gK. alpha100, dn/deta, dndT: guesses like the others.
_add('c',    1900, 8700, 5030, 0.7e6,  1.95 + 0.45j,  2.10 + 0.15j,   0.50 + 0.20j, ('carbon', 'acl', 'ac', 'a-c', 'amc', 'apf'),
     a100=5e5, cv=1.43e6, kth=1.0, dndT=1e-4 + 5e-5j)
# TiSiN, CoSi2, TiSi2, added 2026-12-27 (Studio ids tsn, cosi, tisi; optical DB ids tisin, cosi2, tisi2). n + ik here is the
# optical DB's at 400 / 800 nm. alpha100, dn/deta, dndT: guesses like the other metals.
# tisi2: C54 phase. rho 4094, B 149 and G 117 GPa from single-crystal constants measured by Nakamura (in Ravindran et al., J. Appl.
#   Phys. 84, 4891 (1998), Tables II, III, VI) -> vL 8630, vT 5345 m/s. A bulk polycrystal (B 126, G 103 GPa, same paper) gives
#   8040 and 5020; picosecond ultrasonics on films: 8300 +- 200 for C49 and about 5 % less for C54 (Lin et al., MRS Proc. 260, 221
#   (1992)), i.e. about 7900. The polycrystal values are used: closest to the films. beta 11.5e-6 /K at 300 K (slope of the fit in
#   NASA/TM-2014-216678, Table III). kth 38 (electrons only, from the measured resistivity) and cv 2.52e6 (calculated): Ye et al.,
#   PRB 95, 085430 (2017), Table I.
# cosi2: rho 4950 (unit cell a = 5.365 A). Films on Si: c11 277, c12 222, c44 100 GPa, beta 9.5e-6 /K (Bai, Nicolet, Vreeland,
#   J. Appl. Phys. 69, 6451 (1991)) -> average (Hill) B 240, G 60 GPa -> vL 8040, vT 3480 m/s. They note that theory gives B = 190,
#   which would mean vL 7390: the speed may be up to 8 % too high. kth 44, cv 2.74e6: Ye et al. as above.
# tisin: APPROXIMATE, no measured set found; changes with the Si content. Same mix as the optical DB: 75 % TiN (5.40 g/cm3) + 25 %
#   Si3N4 (3.0) by volume, Si/(Ti+Si) 20 % -> rho 4800. Modulus 320 GPa: middle of the 290-350 GPa stated for ALD films with
#   2.7-9 at.% Si (US 12444648), Poisson 0.21 -> vL 8660, vT 5250 m/s. gamma, cv: volume mix of tin and sin. kth 4: between 12 (TiN)
#   and 1.7 (much Si) W/mK measured on coatings (Thin Solid Films 2013, S0040609013006445).
_add('tisin', 4800, 8660, 5250, 6.1e6, 1.912 + 0.775j, 1.741 + 2.576j, 1.0 + 1.0j, ('tsn',), a100=3e5, cv=2.9e6, kth=4, dndT=1e-4 + 1e-4j)
_add('cosi2', 4950, 8040, 3480, 6.8e6, 2.507 + 2.280j, 2.338 + 1.754j, 1.0 + 1.0j, ('cosi',), a100=3e5, cv=2.74e6, kth=44, dndT=1e-4 + 1e-4j)
_add('tisi2', 4094, 8040, 5020, 4.3e6, 2.054 + 2.302j, 2.914 + 2.969j, 1.0 + 1.0j, ('tisi',), a100=3e5, cv=2.52e6, kth=38, dndT=1e-4 + 1e-4j)


# Electronic (deformation-potential) generation in the semiconductors: the absorbed photons make electron-hole pairs
# (n = absorbed energy / h nu); while they exist (ns in Si, far longer than the acoustic generation) they strain the
# lattice through the band-gap deformation potential, a stress sigma_e = n * Deh (Deh = -B dEg/dP, eV), and only the
# part of each photon above the gap heats the lattice at once (thermal stress from (1 - Eg / h nu) of the energy).
# In Si the two have OPPOSITE signs (the lattice contracts where carriers are), and at 400 nm the electronic stress is
# larger (Deh / h nu = 0.45 vs gamma (1 - Eg / h nu) / rho c = 0.30 per J/m^3). Values (rough, ~30 %):
#   Si   Eg 1.12 eV, dEg/dP = -1.41e-11 eV/Pa (indirect gap), B = 98 GPa -> Deh = 1.4 eV; ambipolar D ~ 18 cm^2/s
#   poly-Si as Si, D ~ 1 cm^2/s (grain boundaries); a-Si:H Eg ~ 1.7 eV, D ~ 0.01; SiGe (~25 % Ge) Eg ~ 0.95, D ~ 10
# Carrier diffusion during the generation (~10 ps) is taken as a depth smoothing of the carrier profile within each
# uninterrupted layer of the material over L = sqrt(D * 10 ps) (Si ~130 nm, poly ~30 nm, a-Si ~3 nm, SiGe ~100 nm); not a full
# time-dependent carrier transport.
ELEC = {'si': (1.12, 1.4, 18.0), 'poly': (1.12, 1.4, 1.0), 'asi': (1.7, 1.4, 0.01), 'sige': (0.95, 1.4, 10.0)}


# Hot electrons in metals: the absorbed energy first goes to the electrons, which carry it deeper than the optical
# absorption depth before handing it to the lattice (electron-phonon coupling, ~0.5-few ps). Taken as a depth
# smoothing of the thermal source within the metal over an effective deposition depth (nm, rough literature-based:
# noble / weakly coupled metals spread far, strongly coupled ones little): Cu ~70 (Au-like), Al ~40, W ~15, TiN ~10;
# CoSi2, TiSi2 (taken like W) and TiSiN (half of TiN) are guesses.
# The short-lived electron pressure (electronic Grueneisen) is left out (small next to the lattice stress).
HOT_NM = {'cu': 70.0, 'al': 40.0, 'w': 15.0, 'tin': 10.0, 'cosi2': 15.0, 'tisi2': 15.0, 'tisin': 5.0}


def hot(m):
    """Effective hot-electron energy-deposition depth of a metal (nm), 0 = none."""
    return HOT_NM.get(m.fam or m.key, 0.0)


def elec(m):
    """(Eg eV, Deh eV, D cm^2/s) of a material, or (0, 0, 0) (no carrier generation)."""
    return ELEC.get(m.fam or m.key, (0.0, 0.0, 0.0))


# photo-elastic detection per wavelength (see the module notes)
XI = {'si': 2.2, 'poly': 2.2, 'asi': 2.2, 'sige': 2.2}       # eV: d eps / d eta = -XI d eps / dE
PE_SRC = {'ox': 'lit', **{k: 'model' for k in XI}, 'poly': 'est'}            # others: 'est'
UNC = {'model': 2.0, 'lit': 1.3, 'est': 3.0}                  # rough factor of uncertainty


# c12 / c11 of the cubic crystals (surface (001)); the others are isotropic. Follows an edited vL.
CUBIC = {'si': 63.9 / 165.6, 'sige': 60.0 / 156.5}


def cubic(m, cut):
    """(c13, D) [Pa] of material m for the cell's x axis along <cut> of a (001) wafer: c13 couples the depth and the
    sides; D = c44 - (c11 - c12) / 2 for '110' (c11' = c11 + D, c12' = c12 - D, c66' = c44 - D), 0 for '100'.
    'iso' or an isotropic material: (lam, 0)."""
    a = CUBIC.get(m.fam or m.key)
    if a is None or cut == 'iso':
        return m.lam, 0.0
    c11 = m.rho * m.vL ** 2
    return a * c11, (m.mu - c11 * (1 - a) / 2 if cut == '110' else 0.0)


def pe_src(m):
    return PE_SRC.get(m.fam or m.key, 'est')


def pe(m, wl, eps_fn=None):
    """d eps / d eta_zz (complex) of material m at wavelength wl (nm). eps_fn(wl) -> complex permittivity of m (the
    optical DB, see optics_rcwa.eps_of); without it, or for non-model materials, 2 n dndeta of the table."""
    xi = XI.get(m.fam or m.key)
    if xi and eps_fn is not None and wl + 3.0 > 1700:            # beyond the optical DB: infrared p12 = 0.017
        return -complex(eps_fn(wl)) ** 2 * 0.017
    if xi and eps_fn is not None:
        try:
            d = 3.0
            e1, e2 = complex(eps_fn(wl - d)), complex(eps_fn(wl + d))
            dE = 1239.84193 / (wl - d) - 1239.84193 / (wl + d)
            return -xi * (e1 - e2) / dE
        except Exception:
            pass
    n = complex(np.sqrt(complex(eps_fn(wl)))) if eps_fn is not None else complex(m.n(wl))
    return 2 * n * complex(m.dndeta)


def _id(key):
    """Table key of a material id; o_: the id a material gets when it is picked from the optical list of the process screen."""
    k = key.lower()
    return k[2:] if k not in _T and k.startswith('o_') else k


def get(key):
    k = _id(key)
    if k not in _T:
        raise KeyError(f"재료 '{key}'의 물성이 없습니다. phonon/materials.py에 _add(...)로 추가하거나 화면의 재료 표에서 비슷한 재료를 고르세요.")
    return _T[k]


def has(key):
    return _id(key) in _T
