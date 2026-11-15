"""Material table for picosecond ultrasonics.

Keys follow Cell Stack Studio / optic_RCWA_inspect raster keys (si, ox, sin, poly, w, tin, ...).
Elastic values: rho [kg/m^3], vL, vT [m/s] (isotropic; Si uses an average, not [100]).
Thermo-elastic source: gamma = 3*B*beta [Pa/K] (relative strength of the photo-thermal stress).
Optics: complex index n+ik at the pump/probe wavelength, and dn/deta (photo-elastic, complex, d(n+ik)/d strain_zz).

ELASTIC values come from handbook/thin-film literature (approximate for films).
gamma and dn/deta are ROUGH PLACEHOLDERS: they set relative signal strengths, not absolute ΔR/R.
Si/poly-Si electronic deformation-potential generation (often dominant in Si) is NOT included.

alpha100 (amplitude attenuation at 100 GHz, f^2 law) - anchors and guesses, 2026-11-12:
  ox   2e5 /m  from Devos et al. PRL 2008 (v-SiO2: energy attenuation 1.8 /um at 219 GHz -> amplitude 0.9 /um,
               scaled by f^2 to 100 GHz)
  poly 5e5 /m  GUESS: nanocrystalline Si is ~10x amorphous Si (a-Si 7.8e4 /m near 100 GHz)
  sin  4e5 /m  GUESS: amorphous nitride taken as ~2x silica
  si   1e4 /m  crystalline Si, small at these depths
  metals 3e5 /m  GUESS
Use the `atten` scale factor of fdtd.Sim (e.g. 0.3 / 1 / 3) to bracket the uncertainty.
"""
from dataclasses import dataclass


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


def _add(key, rho, vL, vT, gamma, n400, n800, dn, aliases=(), a100=0.0, cv=1.8e6):
    m = Mat(key, rho, vL, vT, gamma, {400: n400, 800: n800}, dn, a100, cv)
    _T[key] = m
    for a in aliases:
        _T[a] = m


#     key     rho     vL      vT     3B*beta  n(400nm)        n(800nm)        dn/deta
_add('si',   2329, 8433, 5843, 0.76e6, 5.57 + 0.387j, 3.69 + 0.0065j, -2.0 + 1.0j, a100=1e4, cv=1.63e6)
_add('poly', 2330, 8400, 5700, 0.76e6, 4.90 + 0.60j,  3.72 + 0.02j,   -2.0 + 1.0j, ('polysi',), a100=5e5, cv=1.63e6)
_add('ox',   2200, 5968, 3764, 0.05e6, 1.47 + 0j,     1.45 + 0j,      0.20 + 0j, ('sio2', 'mold', 'gox', 'tox', 'box'), a100=2e5, cv=1.6e6)
_add('sin',  3100, 10300, 6000, 0.6e6, 2.08 + 0j,     2.00 + 0j,      0.30 + 0j, ('ctn', 'sacn', 'si3n4'), a100=4e5, cv=2.2e6)
_add('w',   19300, 5220, 2890, 4.2e6,  3.40 + 2.70j,  3.70 + 2.90j,   1.0 + 1.0j, a100=3e5, cv=2.55e6)
_add('tin',  5200, 9500, 5800, 8.0e6,  1.60 + 1.50j,  1.30 + 3.20j,   1.0 + 1.0j, ('be', 'te'), a100=3e5, cv=3.1e6)
_add('al',   2700, 6420, 3040, 5.2e6,  0.49 + 4.86j,  2.80 + 8.45j,   2.0 + 2.0j, a100=3e5, cv=2.43e6)
_add('cu',   8960, 4760, 2325, 6.0e6,  1.20 + 2.20j,  0.25 + 5.00j,   1.0 + 1.0j, a100=3e5, cv=3.45e6)
_add('sige', 3200, 7600, 5200, 0.9e6,  4.80 + 1.50j,  3.80 + 0.05j,   -2.0 + 1.0j, a100=5e5, cv=1.7e6)
_add('hk',   5680, 7000, 3800, 1.0e6,  2.20 + 0j,     2.15 + 0j,      0.30 + 0j, ('zro2', 'hfo2'), a100=4e5, cv=2.5e6)


def get(key):
    k = key.lower()
    if k not in _T:
        raise KeyError(f"재료 '{key}'가 phonon/materials.py 표에 없습니다. _add(...)로 추가하세요.")
    return _T[k]


def has(key):
    return key.lower() in _T
