// Web Worker: од функције растојања прави затворену мрежу троуглова (surface nets).
import { makeScene } from './sdf.js';

class FBuf {
  constructor(n) { this.a = new Float32Array(n); this.n = 0; }
  push3(x, y, z) {
    if (this.n + 3 > this.a.length) { const b = new Float32Array(this.a.length * 2); b.set(this.a); this.a = b; }
    this.a[this.n++] = x; this.a[this.n++] = y; this.a[this.n++] = z;
  }
  out() { return this.a.slice(0, this.n); }
}
class IBuf {
  constructor(n) { this.a = new Uint32Array(n); this.n = 0; }
  push3(x, y, z) {
    if (this.n + 3 > this.a.length) { const b = new Uint32Array(this.a.length * 2); b.set(this.a); this.a = b; }
    this.a[this.n++] = x; this.a[this.n++] = y; this.a[this.n++] = z;
  }
  out() { return this.a.slice(0, this.n); }
}

const EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
const CORNER = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]];

// fill = { bed }: попуњава препусте одозго надоле (сваки слој се ослања на слој изнад
// сужен за једну ћелију, тј. косина 45°, по дијагонали 55°), тако да се штампа без подршке.
// Тада се мрежа прави у огледаном простору (z → -z), па слојеви иду одозго надоле.
function mesh(f0, bounds0, h, progress, fill) {
  const mir = !!fill;
  const f = mir ? (x, y, z) => Math.max(f0(x, y, -z), fill.bed + z) : f0;
  const bounds = mir ? [bounds0[0], bounds0[1], -bounds0[5], bounds0[3], bounds0[4], -bounds0[2]] : bounds0;
  const pad = 2 * h;
  const x0 = bounds[0] - pad, y0 = bounds[1] - pad, z0 = bounds[2] - pad;
  const nx = Math.ceil((bounds[3] + pad - x0) / h) + 1;
  const ny = Math.ceil((bounds[4] + pad - y0) / h) + 1;
  const nz = Math.ceil((bounds[5] + pad - z0) / h) + 1;

  // грубa мрежа за прескакање празног простора
  const B = 4;
  const cnx = Math.ceil((nx - 1) / B) + 1, cny = Math.ceil((ny - 1) / B) + 1, cnz = Math.ceil((nz - 1) / B) + 1;
  const coarse = new Float32Array(cnx * cny * cnz);
  for (let k = 0; k < cnz; k++) for (let j = 0; j < cny; j++) for (let i = 0; i < cnx; i++)
    coarse[i + cnx * (j + cny * k)] = f(x0 + i * B * h, y0 + j * B * h, z0 + k * B * h);
  const L = 1.8, reach = L * B * h * Math.sqrt(3);
  const far = new Int8Array((cnx - 1) * (cny - 1) * (cnz - 1));
  for (let k = 0; k < cnz - 1; k++) for (let j = 0; j < cny - 1; j++) for (let i = 0; i < cnx - 1; i++) {
    let best = 0;
    for (let c = 0; c < 8; c++) {
      const v = coarse[(i + CORNER[c][0]) + cnx * ((j + CORNER[c][1]) + cny * (k + CORNER[c][2]))];
      if (Math.abs(v) > Math.abs(best)) best = v;
    }
    far[i + (cnx - 1) * (j + (cny - 1) * k)] = Math.abs(best) > reach ? (best > 0 ? 1 : -1) : 0;
  }
  const layer = (k, out) => {
    const ck = Math.min(Math.floor(k / B), cnz - 2);
    const z = z0 + k * h;
    for (let j = 0; j < ny; j++) {
      const cj = Math.min(Math.floor(j / B), cny - 2);
      const y = y0 + j * h;
      for (let i = 0; i < nx; i++) {
        const ci = Math.min(Math.floor(i / B), cnx - 2);
        const s = far[ci + (cnx - 1) * (cj + (cny - 1) * ck)];
        if (s === 0) { out[i + nx * j] = f(x0 + i * h, y, z); continue; }
        // далеко од површине: трилинеарно из грубе мреже (знак је сигуран)
        const fx = i / B - ci, fy = j / B - cj, fz = k / B - ck;
        const o = ci + cnx * (cj + cny * ck), sy = cnx, sz = cnx * cny;
        const c00 = coarse[o] + (coarse[o + 1] - coarse[o]) * fx, c10 = coarse[o + sy] + (coarse[o + sy + 1] - coarse[o + sy]) * fx;
        const c01 = coarse[o + sz] + (coarse[o + sz + 1] - coarse[o + sz]) * fx, c11 = coarse[o + sz + sy] + (coarse[o + sz + sy + 1] - coarse[o + sz + sy]) * fx;
        const c0 = c00 + (c10 - c00) * fy, c1 = c01 + (c11 - c01) * fy;
        const v = c0 + (c1 - c0) * fz;
        out[i + nx * j] = s > 0 ? Math.max(v, h * 2) : Math.min(v, -h * 2);
      }
    }
  };

  const pos = new FBuf(1 << 18), idx = new IBuf(1 << 19);
  let v0 = new Float32Array(nx * ny), v1 = new Float32Array(nx * ny);
  let cPrev = new Int32Array(nx * ny).fill(-1), cCur = new Int32Array(nx * ny).fill(-1);
  layer(0, v0);
  // попуна: ланац e = слој модела сужен водоравно за дозвољени препуст (ledge, квадратни max
  // филтер), који се слој по слој спушта сужавајући се за једну ћелију (max у 3×3 ≈ 45°,
  // по дијагонали 55°). Резултат: модел ∪ e, сваки слој почива на слоју испод.
  const R = mir ? Math.max(1, Math.floor((fill.ledge || 0) / h)) : 0;
  let e0 = null, e1 = null, tmp = null, er = null;
  const erode = (src) => {
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      let m = -Infinity;
      for (let d = -R; d <= R; d++) { const ii = i + d; const v = (ii < 0 || ii >= nx) ? Infinity : src[ii + nx * j]; if (v > m) m = v; }
      tmp[i + nx * j] = m;
    }
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      let m = -Infinity;
      for (let d = -R; d <= R; d++) { const jj = j + d; const v = (jj < 0 || jj >= ny) ? Infinity : tmp[i + nx * jj]; if (v > m) m = v; }
      er[i + nx * j] = m;
    }
  };
  if (mir) {
    e0 = new Float32Array(nx * ny); e1 = new Float32Array(nx * ny); tmp = new Float32Array(nx * ny); er = new Float32Array(nx * ny);
    erode(v0); e0.set(er);
  }
  const fillLayer = (k1) => {
    if (!mir) return;
    const bedV = fill.bed + (z0 + k1 * h); // испод стола нема попуне
    erode(v1);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      let g = -Infinity;
      for (let dj = -1; dj <= 1; dj++) {
        const jj = j + dj; if (jj < 0 || jj >= ny) { g = Infinity; break; }
        for (let di = -1; di <= 1; di++) {
          const ii = i + di; if (ii < 0 || ii >= nx) { g = Infinity; break; }
          const v = e0[ii + nx * jj]; if (v > g) g = v;
        }
      }
      const p = i + nx * j;
      const ev = Math.max(Math.min(er[p], g), bedV);
      e1[p] = ev;
      if (ev < v1[p]) v1[p] = ev;
    }
    const t = e0; e0 = e1; e1 = t;
  };
  const cv = new Float32Array(8);
  let nVert = 0;
  const quad = (a, b, c, d, flip) => {
    if (a < 0 || b < 0 || c < 0 || d < 0) return;
    const P = pos.a;
    const d1 = (P[a * 3] - P[c * 3]) ** 2 + (P[a * 3 + 1] - P[c * 3 + 1]) ** 2 + (P[a * 3 + 2] - P[c * 3 + 2]) ** 2;
    const d2 = (P[b * 3] - P[d * 3]) ** 2 + (P[b * 3 + 1] - P[d * 3 + 1]) ** 2 + (P[b * 3 + 2] - P[d * 3 + 2]) ** 2;
    if (flip) { const t = b; b = d; d = t; }
    if (d1 <= d2) { idx.push3(a, b, c); idx.push3(a, c, d); }
    else { idx.push3(a, b, d); idx.push3(b, c, d); }
  };

  for (let k = 0; k < nz - 1; k++) {
    layer(k + 1, v1);
    fillLayer(k + 1);
    cCur.fill(-1);
    const z = z0 + k * h;
    for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
      const b0 = i + nx * j;
      cv[0] = v0[b0]; cv[1] = v0[b0 + 1]; cv[2] = v0[b0 + nx]; cv[3] = v0[b0 + nx + 1];
      cv[4] = v1[b0]; cv[5] = v1[b0 + 1]; cv[6] = v1[b0 + nx]; cv[7] = v1[b0 + nx + 1];
      let mask = 0;
      for (let c = 0; c < 8; c++) if (cv[c] < 0) mask |= 1 << c;
      if (mask === 0 || mask === 255) continue;
      let sx = 0, sy = 0, sz = 0, n = 0;
      for (let e = 0; e < 12; e++) {
        const a = EDGES[e][0], b = EDGES[e][1];
        if ((cv[a] < 0) === (cv[b] < 0)) continue;
        const t = cv[a] / (cv[a] - cv[b]);
        sx += CORNER[a][0] + (CORNER[b][0] - CORNER[a][0]) * t;
        sy += CORNER[a][1] + (CORNER[b][1] - CORNER[a][1]) * t;
        sz += CORNER[a][2] + (CORNER[b][2] - CORNER[a][2]) * t;
        n++;
      }
      const pz = z + (sz / n) * h;
      pos.push3(x0 + (i + sx / n) * h, y0 + (j + sy / n) * h, mir ? -pz : pz);
      cCur[b0] = nVert++;
    }
    // ивице у тачкастом слоју k (x и y ивице користе ћелије k-1 и k, z ивице ћелије k)
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const p = i + nx * j;
      const a0 = v0[p] < 0;
      if (i < nx - 1 && j >= 1 && k >= 1 && a0 !== (v0[p + 1] < 0)) {
        quad(cPrev[i + nx * (j - 1)], cPrev[i + nx * j], cCur[i + nx * j], cCur[i + nx * (j - 1)], !a0);
      }
      if (j < ny - 1 && i >= 1 && k >= 1 && a0 !== (v0[p + nx] < 0)) {
        quad(cPrev[(i - 1) + nx * j], cCur[(i - 1) + nx * j], cCur[i + nx * j], cPrev[i + nx * j], !a0);
      }
      if (i >= 1 && j >= 1 && a0 !== (v1[p] < 0)) {
        quad(cCur[(i - 1) + nx * (j - 1)], cCur[i + nx * (j - 1)], cCur[i + nx * j], cCur[(i - 1) + nx * j], !a0);
      }
    }
    let t = v0; v0 = v1; v1 = t;
    let c = cPrev; cPrev = cCur; cCur = c;
    if (progress && (k & 7) === 0) progress(k / (nz - 1));
  }
  return { positions: pos.out(), indices: idx.out() };
}

function stats(m) {
  const P = m.positions, I = m.indices;
  let vol = 0;
  const mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < P.length; i += 3) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], P[i + k]); mx[k] = Math.max(mx[k], P[i + k]); }
  for (let t = 0; t < I.length; t += 3) {
    const a = I[t] * 3, b = I[t + 1] * 3, c = I[t + 2] * 3;
    vol += (P[a] * (P[b + 1] * P[c + 2] - P[b + 2] * P[c + 1]) - P[a + 1] * (P[b] * P[c + 2] - P[b + 2] * P[c]) + P[a + 2] * (P[b] * P[c + 1] - P[b + 1] * P[c])) / 6;
  }
  return { volume: vol, min: mn, max: mx, tris: I.length / 3 };
}

self.onmessage = (ev) => {
  const { id, opts, part, h } = ev.data;
  try {
    const sc = makeScene(opts);
    const t0 = performance.now();
    const prog = (p) => self.postMessage({ id, type: 'progress', part, p });
    let m;
    const fill = opts.noSupport === false ? null : { ledge: 1.2 };
    if (part === 'body') m = mesh(sc.body, sc.bodyBounds, h, prog, fill && { ...fill, bed: 0 });
    else m = mesh(sc.tool, sc.toolBounds, h, prog, fill && { ...fill, bed: sc.toolBounds[2] + 1 });
    const st = stats(m);
    if (st.volume < 0) { // обрни намотај ако треба
      for (let i = 0; i < m.indices.length; i += 3) { const t = m.indices[i + 1]; m.indices[i + 1] = m.indices[i + 2]; m.indices[i + 2] = t; }
      st.volume = -st.volume; st.flipped = true;
    }
    st.ms = performance.now() - t0;
    self.postMessage({ id, type: 'done', part, positions: m.positions, indices: m.indices, stats: st, frame: sc.frame, info: sc.info, S: sc.S },
      [m.positions.buffer, m.indices.buffer]);
  } catch (err) {
    self.postMessage({ id, type: 'error', part, message: String(err && err.stack || err) });
  }
};
