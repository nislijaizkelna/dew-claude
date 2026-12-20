// Заједничке функције за SDF моделе.

export const TAU = Math.PI * 2;
export const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);
export const hypot2 = (a, b) => Math.sqrt(a * a + b * b);
export const hypot3 = (a, b, c) => Math.sqrt(a * a + b * b + c * c);

export function smin(a, b, k) {
  const h = Math.max(k - Math.abs(a - b), 0) / k;
  return Math.min(a, b) - h * h * k * 0.25;
}
export function smax(a, b, k) { return -smin(-a, -b, k); }

export function sphere(x, y, z, cx, cy, cz, r) { return hypot3(x - cx, y - cy, z - cz) - r; }

export function ellipsoid(px, py, pz, rx, ry, rz) {
  const ax = px / rx, ay = py / ry, az = pz / rz;
  const k0 = hypot3(ax, ay, az);
  const k1 = hypot3(ax / rx, ay / ry, az / rz);
  if (k1 < 1e-9) return -Math.min(rx, ry, rz);
  return k0 * (k0 - 1) / k1;
}
export function ell(x, y, z, cx, cy, cz, rx, ry, rz) { return ellipsoid(x - cx, y - cy, z - cz, rx, ry, rz); }

// Ротирани елипсоид: оса окренута око Y (нагиб у XZ равни) и око Z.
export function makeEll(cx, cy, cz, rx, ry, rz, rotY = 0, rotZ = 0) {
  const cy_ = Math.cos(rotY * Math.PI / 180), sy = Math.sin(rotY * Math.PI / 180);
  const cz_ = Math.cos(rotZ * Math.PI / 180), sz = Math.sin(rotZ * Math.PI / 180);
  // осе: прво ротација око Y, затим око Z
  const ux = [cy_ * cz_, cy_ * sz, -sy];
  const uy = [-sz, cz_, 0];
  const uz = [sy * cz_, sy * sz, cy_];
  return (x, y, z) => {
    const dx = x - cx, dy = y - cy, dz = z - cz;
    return ellipsoid(dx * ux[0] + dy * ux[1] + dz * ux[2], dx * uy[0] + dy * uy[1] + dz * uy[2], dx * uz[0] + dy * uz[1] + dz * uz[2], rx, ry, rz);
  };
}

// Сужена капсула (r1 на a, r2 на b)
export function tcap(x, y, z, ax, ay, az, bx, by, bz, r1, r2) {
  const pax = x - ax, pay = y - ay, paz = z - az;
  const bax = bx - ax, bay = by - ay, baz = bz - az;
  const t = clamp((pax * bax + pay * bay + paz * baz) / (bax * bax + bay * bay + baz * baz), 0, 1);
  return hypot3(pax - bax * t, pay - bay * t, paz - baz * t) - (r1 + (r2 - r1) * t);
}
export function cap(x, y, z, a, b, r) { return tcap(x, y, z, a[0], a[1], a[2], b[0], b[1], b[2], r, r); }

export function torusZ(x, y, z, cx, cy, cz, R, r) {
  const q = hypot2(x - cx, y - cy) - R;
  return hypot2(q, z - cz) - r;
}

export function rbox(px, py, pz, hx, hy, hz, r) {
  const qx = Math.abs(px) - hx + r, qy = Math.abs(py) - hy + r, qz = Math.abs(pz) - hz + r;
  const o = hypot3(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0));
  return o + Math.min(Math.max(qx, Math.max(qy, qz)), 0) - r;
}
export function box2(px, py, hx, hy, r) {
  const qx = Math.abs(px) - hx + r, qy = Math.abs(py) - hy + r;
  return hypot2(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - r;
}

// троугаони жлеб: 1 у средини линије, 0 даље од w
export function groove(t, period, w, offset = 0) {
  let m = (t - offset) % period; if (m < 0) m += period;
  const d = Math.min(m, period - m);
  return d < w ? 1 - d / w : 0;
}
export const fract = (v) => v - Math.floor(v);

export const norm = (v) => { const l = hypot3(v[0], v[1], v[2]); return [v[0] / l, v[1] / l, v[2] / l]; };
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
