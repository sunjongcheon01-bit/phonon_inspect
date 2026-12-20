"""phonon_inspect local server: serves the web page and (later stages) runs the acoustic engine.

Run:  python scripts/server.py [port]      (PHONON.bat does this)   then open http://127.0.0.1:8791/
Static:
  /            this repository (index.html, web/, studio/projects/)
  /optic/...   the optic_RCWA_inspect repository, READ ONLY (Studio geometry engine, 3D view, charts, manifold,
               three.js are imported from there so structures build exactly as in Studio and the optical app)
API (JSON):
  GET /api/info      version, acoustic material table, Studio -> optical material map, optic repo found
  POST /api/job {kind: optics | run, vox, mats, settings} -> {id}        (phonon/jobs.py)
  GET  /api/job/<id>?seq=N  -> {status, progress, message, seq, partial (if newer than N), result (when done)}
  POST /api/job/<id>/cancel
  GET  /api/jobs           running and recently ended jobs (to re-attach after a page reload)
  GET  /api/storage        animation storage: bytes in use, kept results;  POST /api/store/<id>/keep {label} | /delete
  GET  /api/slice?store=<id>&plane=xz|yz|xy&pos=<index>&comp=all|down|up   one plane of a 3D run's stored frames
"""
import functools
import http.server
import json
import os
import posixpath
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from phonon.paths import optic_repo, optic_version  # noqa: E402
OPTIC = optic_repo()
VERSION = 4
STORE = os.path.join(os.environ.get('PHONON_OUT') or os.path.join(ROOT, 'out'), 'frames')   # PHONON_OUT: the stand-alone program's folder
JOBS = None

from phonon import materials as M  # noqa: E402


def material_table():
    rows, seen = {}, {}
    for key, m in M._T.items():
        if id(m) in seen:
            rows[seen[id(m)]]['aliases'].append(key)
            continue
        seen[id(m)] = m.key
        rows[m.key] = {'key': m.key, 'rho': m.rho, 'vL': m.vL, 'vT': m.vT, 'gamma': m.gamma, 'alpha100': m.alpha100,
                       'dndeta': [m.dndeta.real, m.dndeta.imag],
                       'n': {str(k): [v.real, v.imag] for k, v in m.nk.items()}, 'aliases': [],
                       'kth': m.kth, 'cv': m.cv, 'dndT': [complex(m.dndT).real, complex(m.dndT).imag], 'a100src': m.a100src,
                       'pesrc': M.pe_src(m), 'peunc': M.UNC[M.pe_src(m)], 'dndetaWl': _dndeta_wl(m)}
    return rows


def _dndeta_wl(m):
    """dn/deta at 400 and 800 nm (materials.pe with the optical DB): {wl: [re, im]}."""
    out = {}
    for wl in (400, 800):
        try:
            from phonon import optics_rcwa as O
            pe = complex(O.pe_table([m.key], wl)[1])
            n = complex(O.eps_of(m.key, wl)) ** 0.5
        except Exception:
            pe, n = M.pe(m, wl), complex(m.n(wl))
        d = pe / (2 * n)
        out[str(wl)] = [d.real, d.imag]
    return out


def _speed():
    try:
        from phonon import cache as Ca
        return Ca.speed()
    except Exception:
        return {}


def kernels_ok():
    from phonon import kernels
    return kernels.AVAILABLE


def opt_map():
    try:
        from phonon.optics_rcwa import OPT_MAP
        return OPT_MAP
    except Exception as e:  # optic repo missing: the page still works up to the cell stage
        return {'_error': str(e)}


class Handler(http.server.SimpleHTTPRequestHandler):
    extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map, '.js': 'text/javascript',
                      '.mjs': 'text/javascript', '.wasm': 'application/wasm'}

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()

    def log_message(self, *args):
        pass

    def translate_path(self, path):
        p = urllib.parse.unquote(urllib.parse.urlsplit(path).path)
        if p.startswith('/optic/'):
            base, rest = OPTIC, p[len('/optic/'):]
        else:
            base, rest = ROOT, p.lstrip('/')
        parts = [s for s in posixpath.normpath(rest).split('/') if s not in ('', '.', '..')]
        return os.path.join(base, *parts)

    def _json(self, obj, code=200):
        body = json.dumps(obj, separators=(',', ':')).encode('utf-8')
        self.send_response(code)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path == '/api/speed':
            from phonon import cache as Ca
            return self._json(Ca.speed())
        if self.path == '/api/info':
            return self._json({'version': VERSION, 'caps': ['optics', 'run', 'slice', 'pair', 'jobs', 'light1d'] + (['numba'] if kernels_ok() else []), 'materials': material_table(), 'optMap': opt_map(),
                               'optic': os.path.isdir(os.path.join(OPTIC, 'web', 'geom')), 'opticVersion': optic_version(OPTIC), 'speed': _speed()})
        if self.path == '/api/jobs':
            return self._json({'jobs': JOBS.list()})
        if self.path == '/api/storage':
            return self._json(JOBS.storage())
        if self.path.startswith('/api/cscan?') or self.path.startswith('/api/surface?'):
            from phonon.jobs import cscan, read_surface
            qs = urllib.parse.parse_qs(urllib.parse.urlsplit(self.path).query)
            g = lambda k, d=None: qs.get(k, [d])[0]
            try:
                if self.path.startswith('/api/surface?'):
                    return self._json(read_surface(STORE, g('store')))
                f = lambda k: float(g(k)) if g(k) not in (None, '') else None
                return self._json(cscan(STORE, g('a'), g('b'), f('spot') or 0.0, f('t0'), f('t1')))
            except Exception as e:
                return self._json({'error': f'{type(e).__name__}: {e}'}, 404)
        if self.path.startswith('/api/slice?'):
            from phonon.jobs import read_slice
            qs = urllib.parse.parse_qs(urllib.parse.urlsplit(self.path).query)
            try:
                return self._json(read_slice(STORE, qs['store'][0], qs.get('plane', ['xz'])[0], int(qs.get('pos', ['0'])[0]), qs.get('comp', ['all'])[0],
                                             qs.get('enc', ['lin'])[0]))
            except Exception as e:
                return self._json({'error': f'{type(e).__name__}: {e}'}, 404)
        if self.path.startswith('/api/job/'):
            u = urllib.parse.urlsplit(self.path)
            since = int(urllib.parse.parse_qs(u.query).get('seq', ['-1'])[0])
            st = JOBS.status(u.path.split('/')[3], since)
            return self._json(st if st else {'status': 'missing'}, 200 if st else 404)
        return super().do_GET()

    def do_POST(self):
        n = int(self.headers.get('Content-Length', 0))
        raw = self.rfile.read(n)
        try:
            if self.path == '/api/job':
                return self._json({'id': JOBS.submit(json.loads(raw))})
            if self.path.startswith('/api/job/') and self.path.endswith('/cancel'):
                return self._json({'ok': JOBS.cancel(self.path.split('/')[3])})
            if self.path.startswith('/api/store/') and self.path.endswith('/keep'):
                return self._json({'ok': JOBS.keep(self.path.split('/')[3], (json.loads(raw or b'{}') or {}).get('label', ''))})
            if self.path.startswith('/api/store/') and self.path.endswith('/delete'):
                return self._json({'ok': JOBS.unkeep(self.path.split('/')[3])})
            return self._json({'error': 'unknown'}, 404)
        except Exception as e:
            return self._json({'error': f'{type(e).__name__}: {e}'}, 500)


class Server(http.server.ThreadingHTTPServer):
    # a page load asks for dozens of ES modules at once (this app's and the optic app's): the default backlog of 5
    # made Windows refuse some of them on the first load (WinError 10061 / ERR_CONNECTION_REFUSED)
    request_queue_size = 128
    daemon_threads = True
    # Windows lets a second process bind a port in use when SO_REUSEADDR is set, and requests then go to either
    # server; refuse instead so only one server runs on a port
    allow_reuse_address = os.name != 'nt'


def main():
    global JOBS
    from phonon.jobs import Jobs
    JOBS = Jobs(STORE)
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8791
    if not os.path.isdir(os.path.join(OPTIC, 'web', 'geom')):
        print(f'optic 파일을 찾지 못했습니다 (vendor/optic가 없음). 저장소를 다시 받거나 python scripts/sync_optic.py로 복사하세요. (찾아본 곳: {OPTIC})', flush=True)
    srv = Server(('127.0.0.1', port), functools.partial(Handler, directory=ROOT))
    print(f'phonon_inspect: http://127.0.0.1:{port}/   (optic: {OPTIC} — {optic_version(OPTIC)})', flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == '__main__':
    main()
