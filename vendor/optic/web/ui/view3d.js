// 3D view of a build state (three.js). Z is up, like Cell Stack Studio. Click picks a surface point.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const geoCache = new WeakMap(), cutCache = new WeakMap();
function meshGeom(m) {
  const mesh = m.getMesh(), np = mesh.numProp, vp = mesh.vertProperties, tv = mesh.triVerts;
  const pos = new Float32Array(tv.length * 3);
  for (let i = 0; i < tv.length; i++) { const v = tv[i] * np; pos[i * 3] = vp[v]; pos[i * 3 + 1] = vp[v + 1]; pos[i * 3 + 2] = vp[v + 2]; }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.computeVertexNormals();
  return g;
}
function geomOf(m) {
  let g = geoCache.get(m);
  if (!g) { g = meshGeom(m); geoCache.set(m, g); }
  return g;
}
// The solid cut by clip planes, like Cell Stack Studio: the geometry itself is trimmed, so cut faces are closed
// (filled) rather than open shells. clip: { planes: [[nx, ny, nz, c]] kept where n·p + c >= 0, intersection }.
function cutGeomOf(m, clip, key) {
  const e = cutCache.get(m);
  if (e?.key === key) return e.g;
  const pl = clip.planes.map(([x, y, z, c]) => { const L = Math.hypot(x, y, z) || 1; return [[x / L, y / L, z / L], c / L]; });
  const tmp = [];
  let r;
  if (clip.intersection) {
    // remove only the corner where every plane cuts
    let corner = m;
    for (const [n, c] of pl) { corner = corner.trimByPlane([-n[0], -n[1], -n[2]], c); tmp.push(corner); }
    r = m.subtract(corner);
  } else {
    r = m;
    for (const [n, c] of pl) { r = r.trimByPlane(n, -c); tmp.push(r); }
    tmp.pop();
  }
  const g = meshGeom(r);
  for (const t of tmp) t.delete();
  if (r !== m) r.delete();
  e?.g.dispose();
  cutCache.set(m, { key, g });
  return g;
}

// Text label sprite for the axis gizmo.
function labelSprite(text, color, bg) {
  const wide = text.length > 2;
  const c = document.createElement('canvas'); c.width = wide ? 256 : 64; c.height = 64;
  const g = c.getContext('2d');
  if (bg) { g.fillStyle = bg; g.beginPath(); g.roundRect(2, 8, c.width - 4, 48, 10); g.fill(); }
  g.font = `bold ${wide ? 36 : 44}px system-ui, sans-serif`; g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillStyle = color; g.fillText(text, c.width / 2, 34);
  const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(c), depthTest: false }));
  sp.scale.set(0.55, 0.55, 1);
  return sp;
}

// Small X / Y / Z axis triad drawn in the corner, turning with the main camera.
function makeGizmo() {
  const scene = new THREE.Scene();
  const axes = [['X', [1, 0, 0], '#d03b3b'], ['Y', [0, 1, 0], '#2f9e44'], ['Z', [0, 0, 1], '#2a78d6']];
  for (const [name, d, col] of axes) {
    const dir = new THREE.Vector3(...d);
    scene.add(new THREE.ArrowHelper(dir, new THREE.Vector3(), 1, new THREE.Color(col).getHex(), 0.28, 0.16));
    const l = labelSprite(name, col); l.position.copy(dir.multiplyScalar(1.38)); scene.add(l);
  }
  const camera = new THREE.OrthographicCamera(-1.6, 1.6, 1.6, -1.6, 0.1, 10);
  return { scene, camera };
}

export class View3D {
  constructor(el) {
    this.el = el;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    this.renderer.setPixelRatio(Math.min(2, devicePixelRatio));
    this.renderer.autoClear = false;
    this.renderer.localClippingEnabled = true;
    this.gizmo = makeGizmo();
    // CSS size follows the container; the drawing buffer is set in resize(), so it never pushes the layout
    Object.assign(this.renderer.domElement.style, { position: 'absolute', inset: '0', width: '100%', height: '100%' });
    el.append(this.renderer.domElement);
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(30, 1, 1, 1e6);
    this.camera.up.set(0, 0, 1);
    this.controls = new OrbitControls(this.camera, this.renderer.domElement);
    this.controls.enableDamping = true;
    // Middle button = zoom. Stop the browser's own middle-click action (autoscroll on a scrollable page, e.g. when the
    // page is hosted): it swallowed the button release, so the control stayed in zoom mode and every later mouse move
    // zoomed out until the model left the view.
    for (const t of ['pointerdown', 'mousedown', 'auxclick']) this.renderer.domElement.addEventListener(t, e => { if (e.button === 1) e.preventDefault(); });
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0x8090a0, 1.6));
    const dl = new THREE.DirectionalLight(0xffffff, 1.4); dl.position.set(1, -2, 3); this.scene.add(dl);
    this.group = new THREE.Group(); this.scene.add(this.group);
    this.extra = new THREE.Group(); this.scene.add(this.extra);
    this.ray = new THREE.Raycaster();
    this.meas = new THREE.Group(); this.scene.add(this.meas);
    this.measure = false; this.measPts = [];
    let down = null, hoverQ = null;
    const hitAt = e => {
      const r = this.renderer.domElement.getBoundingClientRect();
      this.ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1), this.camera);
      return this.ray.intersectObjects(this.group.children, false)[0] || null;
    };
    this.renderer.domElement.addEventListener('pointerdown', e => { down = [e.clientX, e.clientY]; });
    this.renderer.domElement.addEventListener('pointerup', e => {
      if (!down || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) { down = null; return; }
      down = null;
      const hit = hitAt(e);
      if (this.measure) { this.addMeasurePoint(hit ? hit.point.clone() : null); return; }
      if (hit && this.onPick) this.onPick(hit.point);
    });
    // hover: coordinates and material under the cursor (one ray per frame at most)
    this.renderer.domElement.addEventListener('pointermove', e => {
      if (!this.onHover || e.buttons) return;
      hoverQ = e;
      requestAnimationFrame(() => { if (!hoverQ) return; const ev = hoverQ; hoverQ = null; const hit = hitAt(ev); this.onHover(hit ? { p: hit.point, mat: hit.object.userData.mat } : null); });
    });
    this.renderer.domElement.addEventListener('pointerleave', () => { hoverQ = null; this.onHover?.(null); });
    this.ro = new ResizeObserver(() => this.resize()); this.ro.observe(el);
    this.alive = true;
    const loop = () => { if (!this.alive) return; this.controls.update(); this.draw(); requestAnimationFrame(loop); };
    loop();
  }
  // Two-point measurement (measure mode): points, line and a length label, drawn on top of the structure.
  setMeasure(on) { this.measure = on; if (!on) { this.measPts = []; this.meas.clear(); } }
  addMeasurePoint(p) {
    if (!p) return;
    if (this.measPts.length >= 2) this.measPts = [];
    this.measPts.push(p);
    this.drawMeasure();
    this.onMeasure?.(this.measPts.slice());
  }
  drawMeasure() {
    this.meas.clear();
    const d = this.dims, R = d ? Math.max(d.W, d.D, Math.min(d.top - d.bottom, 600)) : 100;
    const top = { depthTest: false, depthWrite: false, transparent: true };
    for (const p of this.measPts) {
      const s = new THREE.Mesh(new THREE.SphereGeometry(R / 140, 12, 8), new THREE.MeshBasicMaterial({ color: 0xffd400, ...top }));
      s.position.copy(p); s.renderOrder = 10; this.meas.add(s);
    }
    if (this.measPts.length === 2) {
      const [a, b] = this.measPts;
      const ln = new THREE.Line(new THREE.BufferGeometry().setFromPoints([a, b]), new THREE.LineBasicMaterial({ color: 0xffd400, ...top }));
      ln.renderOrder = 10; this.meas.add(ln);
      const lab = labelSprite(`${a.distanceTo(b).toFixed(1)} nm`, '#111', '#ffd400');
      lab.scale.set(R / 5, R / 20, 1); lab.position.copy(a.clone().add(b).multiplyScalar(0.5)); lab.renderOrder = 11; this.meas.add(lab);
    }
  }
  draw() {
    const r = this.renderer, w = this.el.clientWidth, hh = this.el.clientHeight;
    // also catch size changes the ResizeObserver missed (e.g. layout switched while the page was hidden)
    if (w && hh && (r.domElement.width !== Math.floor(w * r.getPixelRatio()) || r.domElement.height !== Math.floor(hh * r.getPixelRatio()))) this.resize();
    r.setViewport(0, 0, w, hh); r.setScissorTest(false); r.clear();
    r.render(this.scene, this.camera);
    // axis triad, bottom-right corner
    const s = Math.min(120, Math.floor(Math.min(w, hh) / 2.5)), gz = this.gizmo;
    const dir = this.camera.position.clone().sub(this.controls.target).normalize();
    gz.camera.position.copy(dir.multiplyScalar(4)); gz.camera.up.copy(this.camera.up); gz.camera.lookAt(0, 0, 0);
    r.setViewport(w - s - 4, 4, s, s); r.setScissor(w - s - 4, 4, s, s); r.setScissorTest(true);
    r.clearDepth(); r.render(gz.scene, gz.camera);
    r.setScissorTest(false); r.setViewport(0, 0, w, hh);
  }
  resize() {
    const w = this.el.clientWidth, hh = this.el.clientHeight;
    if (!w || !hh) return;
    this.renderer.setSize(w, hh, false);
    this.camera.aspect = w / hh; this.camera.updateProjectionMatrix();
  }
  dispose() { this.alive = false; this.ro.disconnect(); this.controls.dispose(); this.renderer.dispose(); this.el.replaceChildren(); }

  // state: { solids }, mats: project materials, opts: { boxes: [[x0,y0,z0,x1,y1,z1]], clip, cutPlane: { axis, pos, z0, z1 }, dim: bool }
  show(state, mats, W, D, opts = {}) {
    this.group.clear(); this.extra.clear();
    if (!state) return;
    const byId = new Map(mats.map(m => [m.id, m]));
    // opts.clip: { planes: [[nx, ny, nz, c]] (kept where n·p + c >= 0), intersection (cut only where all planes cut) }
    const clip = opts.clip?.planes?.length ? opts.clip : null, clipKey = clip && JSON.stringify(clip);
    for (const s of state.solids) {
      const m = byId.get(s.mat);
      if (m && m.visible === false) continue;
      const ghost = (m?.ghost) || opts.dim;
      const mat = new THREE.MeshStandardMaterial({ color: m?.color || '#999', roughness: 0.7, metalness: m?.metal ? 0.3 : 0.0,
        transparent: !!ghost, opacity: ghost ? 0.22 : 1, depthWrite: !ghost, side: THREE.DoubleSide, flatShading: true });
      const geo = clip ? cutGeomOf(s.m, clip, clipKey) : geomOf(s.m);
      if (!geo.attributes.position.count) continue;
      const mesh = new THREE.Mesh(geo, mat);
      mesh.userData.mat = s.mat;
      this.group.add(mesh);
    }
    for (const b of opts.boxes || []) {
      const g = new THREE.BoxGeometry(b[3] - b[0], b[4] - b[1], b[5] - b[2]);
      const e = new THREE.LineSegments(new THREE.EdgesGeometry(g), new THREE.LineBasicMaterial({ color: 0xd03b3b }));
      e.position.set((b[0] + b[3]) / 2, (b[1] + b[4]) / 2, (b[2] + b[5]) / 2);
      this.extra.add(e);
    }
    if (opts.cutPlane) {
      const { axis, pos, z0, z1 } = opts.cutPlane;
      const pl = new THREE.Mesh(axis === 'z' ? new THREE.PlaneGeometry(W, D) : new THREE.PlaneGeometry(axis === 'y' ? W : D, z1 - z0),
        new THREE.MeshBasicMaterial({ color: 0x2a78d6, transparent: true, opacity: 0.12, side: THREE.DoubleSide, depthWrite: false }));
      if (axis === 'z') pl.position.set(W / 2, D / 2, pos);
      else if (axis === 'y') { pl.rotation.x = Math.PI / 2; pl.position.set(W / 2, pos, (z0 + z1) / 2); }
      else { pl.rotation.set(Math.PI / 2, Math.PI / 2, 0); pl.position.set(pos, D / 2, (z0 + z1) / 2); }
      this.extra.add(pl);
    }
    this.dims = { W, D, top: state.top, bottom: state.bottom };
    if (!this.framed || this.framedFor !== `${W}x${D}`) this.setView(this.view || 'iso');
  }
  // Camera presets: 'iso' (3D), 'xy' (top, looking down), 'xz' (front, looking along +Y), 'yz' (side, looking along -X).
  setView(v) {
    this.view = v;
    const d = this.dims; if (!d) return;
    if (v === 'iso') return this.frame(d.W, d.D, d.top, d.bottom);
    const cz = (d.top + Math.max(d.bottom, d.top - 600)) / 2, H = Math.min(d.top - d.bottom, 600);
    const R = Math.max(d.W, d.D, H) * 2.2, t = this.controls.target;
    if (v === 'xy') { t.set(d.W / 2, d.D / 2, d.top); this.camera.position.set(d.W / 2, d.D / 2 - R * 1e-3, d.top + R); }
    else if (v === 'xz') { t.set(d.W / 2, d.D / 2, cz); this.camera.position.set(d.W / 2, d.D / 2 - R, cz); }
    else { t.set(d.W / 2, d.D / 2, cz); this.camera.position.set(d.W / 2 + R, d.D / 2, cz); }
    this.camera.near = R / 100; this.camera.far = R * 100; this.camera.updateProjectionMatrix();
    this.controls.minDistance = R / 50; this.controls.maxDistance = R * 20;   // never past the near / far planes
    this.controls.update();
    this.framed = true; this.framedFor = `${d.W}x${d.D}`;
  }
  frame(W, D, top, bottom) {
    const cz = (top + Math.max(bottom, top - 600)) / 2, R = Math.max(W, D, top - bottom) * 1.5;
    this.controls.target.set(W / 2, D / 2, cz);
    this.camera.position.set(W / 2 + R * 0.9, D / 2 - R * 1.3, cz + R * 0.8);
    this.camera.near = R / 100; this.camera.far = R * 100; this.camera.updateProjectionMatrix();
    this.controls.minDistance = R / 50; this.controls.maxDistance = R * 20;   // never past the near / far planes
    this.framed = true; this.framedFor = `${W}x${D}`;
  }
}
