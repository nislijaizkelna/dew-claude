// Патуљак дрвосеча: модел као функција растојања (SDF).
// Координате: Z навише, лице гледа ка -Y, јединице модела = mm при референтној величини.
// Све што се штампа преводи се у праве милиметре: f_real(p) = S * f_model(p / S).

const TAU = Math.PI * 2;
const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);
const hypot2 = (a, b) => Math.sqrt(a * a + b * b);
const hypot3 = (a, b, c) => Math.sqrt(a * a + b * b + c * c);

function smin(a, b, k) {
  const h = Math.max(k - Math.abs(a - b), 0) / k;
  return Math.min(a, b) - h * h * k * 0.25;
}
function smax(a, b, k) { return -smin(-a, -b, k); }

function sphere(x, y, z, cx, cy, cz, r) { return hypot3(x - cx, y - cy, z - cz) - r; }

function ellipsoid(px, py, pz, rx, ry, rz) {
  const ax = px / rx, ay = py / ry, az = pz / rz;
  const k0 = hypot3(ax, ay, az);
  const k1 = hypot3(ax / rx, ay / ry, az / rz);
  if (k1 < 1e-9) return -Math.min(rx, ry, rz);
  return k0 * (k0 - 1) / k1;
}
function ell(x, y, z, cx, cy, cz, rx, ry, rz) { return ellipsoid(x - cx, y - cy, z - cz, rx, ry, rz); }

// Ротирани елипсоид: оса окренута око Y (нагиб у XZ равни) и око Z.
function makeEll(cx, cy, cz, rx, ry, rz, rotY = 0, rotZ = 0) {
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
function tcap(x, y, z, ax, ay, az, bx, by, bz, r1, r2) {
  const pax = x - ax, pay = y - ay, paz = z - az;
  const bax = bx - ax, bay = by - ay, baz = bz - az;
  const t = clamp((pax * bax + pay * bay + paz * baz) / (bax * bax + bay * bay + baz * baz), 0, 1);
  return hypot3(pax - bax * t, pay - bay * t, paz - baz * t) - (r1 + (r2 - r1) * t);
}
function cap(x, y, z, a, b, r) { return tcap(x, y, z, a[0], a[1], a[2], b[0], b[1], b[2], r, r); }

function torusZ(x, y, z, cx, cy, cz, R, r) {
  const q = hypot2(x - cx, y - cy) - R;
  return hypot2(q, z - cz) - r;
}

function rbox(px, py, pz, hx, hy, hz, r) {
  const qx = Math.abs(px) - hx + r, qy = Math.abs(py) - hy + r, qz = Math.abs(pz) - hz + r;
  const o = hypot3(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0));
  return o + Math.min(Math.max(qx, Math.max(qy, qz)), 0) - r;
}
function box2(px, py, hx, hy, r) {
  const qx = Math.abs(px) - hx + r, qy = Math.abs(py) - hy + r;
  return hypot2(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - r;
}

// троугаони жлеб: 1 у средини линије, 0 даље од w
function groove(t, period, w, offset = 0) {
  let m = (t - offset) % period; if (m < 0) m += period;
  const d = Math.min(m, period - m);
  return d < w ? 1 - d / w : 0;
}
const fract = (v) => v - Math.floor(v);

const norm = (v) => { const l = hypot3(v[0], v[1], v[2]); return [v[0] / l, v[1] / l, v[2] / l]; };
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];

export const TOOLS = {
  axe: 'Секира',
  saw: 'Тестера на мотки',
  hammer: 'Чекић',
  shovel: 'Лопата',
  pick: 'Пијук',
  lantern: 'Фењер на штапу',
};

export const POSES = {
  A: { name: 'Класични дрвосеча', natH: 118.8 },
  B: { name: 'Пауза на пању', natH: 95.1 },
  C: { name: 'У замаху', natH: 103.5 },
};

export const FITS = { tight: 0.20, normal: 0.30, loose: 0.45 }; // радијални зазор у mm

// ---------------------------------------------------------------- делови

// Пањ/плоча: врх на topZ, оборена ивица уз сто штампача.
function stump(x, y, z, cx, cy, rx, ry, topZ, T, bark = true) {
  const dx = x - cx, dy = y - cy;
  const rr = hypot2(dx / rx, dy / ry);
  const R = Math.min(rx, ry);
  let side = (rr - 1) * R;
  if (bark && z < topZ - 0.6) {
    const th = Math.atan2(dy, dx);
    const ridge = 0.5 + 0.5 * Math.sin(th * T.barkN + 1.2 * Math.sin(z * 0.32 + th * 3.0));
    side += T.bark * ridge;
  }
  let d = smax(side, z - topZ, T.round);
  d = Math.max(d, -z);
  d = Math.max(d, (side + T.chamfer - z) * 0.7071);
  if (z > topZ - 1.2 && rr < 0.97) {
    const r = rr * R;
    let g = groove(r, T.ringP, T.ringW, T.ringP * 0.5);
    const th = Math.atan2(dy, dx);
    // пукотина
    const crack = Math.abs(Math.sin(th - 0.7)) * r;
    if (r > 2 && r < R * 0.75 && Math.cos(th - 0.7) > 0 && crack < T.ringW * 1.2) g = Math.max(g, 1 - crack / (T.ringW * 1.2));
    d += T.ring * g;
  }
  return d;
}

function plate(x, y, z, cx, cy, rx, ry, topZ, T) {
  return stump(x, y, z, cx, cy, rx, ry, topZ, T, false);
}

// Кривa капа: низ сужених капсула + плетиво.
function makeCap(P, T) {
  const segs = [];
  for (let i = 0; i < P.length - 1; i++) {
    const a = P[i], b = P[i + 1];
    const ba = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    const len = hypot3(ba[0], ba[1], ba[2]);
    const u = mul(ba, 1 / len);
    let ex = sub([1, 0, 0], mul(u, u[0]));
    if (hypot3(ex[0], ex[1], ex[2]) < 0.2) ex = sub([0, 1, 0], mul(u, u[1]));
    ex = norm(ex);
    const ey = cross(u, ex);
    segs.push({ a, b, ba, len, u, ex, ey, s0: 0 });
  }
  let s = 0; for (const g of segs) { g.s0 = s; s += g.len; }
  const cx = P.reduce((m, p) => m + p[0], 0) / P.length;
  const cy = P.reduce((m, p) => m + p[1], 0) / P.length;
  const cz = P.reduce((m, p) => m + p[2], 0) / P.length;
  let bR = 0; for (const p of P) bR = Math.max(bR, hypot3(p[0] - cx, p[1] - cy, p[2] - cz) + p[3]);
  return (x, y, z) => {
    const bd = hypot3(x - cx, y - cy, z - cz) - bR;
    if (bd > 3) return bd;
    let d = 1e9, best = 1e9, bs = 0, bth = 0;
    for (const g of segs) {
      const pax = x - g.a[0], pay = y - g.a[1], paz = z - g.a[2];
      const t = clamp((pax * g.ba[0] + pay * g.ba[1] + paz * g.ba[2]) / (g.len * g.len), 0, 1);
      const qx = pax - g.ba[0] * t, qy = pay - g.ba[1] * t, qz = paz - g.ba[2] * t;
      const di = hypot3(qx, qy, qz) - (g.a[3] + (g.b[3] - g.a[3]) * t);
      if (di < best) {
        best = di; bs = g.s0 + t * g.len;
        bth = Math.atan2(qx * g.ey[0] + qy * g.ey[1] + qz * g.ey[2], qx * g.ex[0] + qy * g.ex[1] + qz * g.ex[2]);
      }
      d = d > 1e8 ? di : smin(d, di, 3.0);
    }
    // плетиво: V-бодови у колонама
    const v = (bth / TAU) * T.knitCols;
    const f = Math.abs(fract(v) - 0.5) * 2;
    const w = bs / T.knitRow + f * 0.6;
    const g = fract(w);
    const bump = 1 - Math.abs(2 * g - 1);
    const col = groove(v, 1, 0.12);
    d -= T.knit * (bump - 0.5) * 2 * 0.5;
    d += T.knit * col;
    return d;
  };
}

function pompom(x, y, z, c, r, T) {
  const d = sphere(x, y, z, c[0], c[1], c[2], r);
  if (d > 2) return d;
  const n = Math.sin(x * T.fluffF) * Math.sin(y * T.fluffF + 1.3) * Math.sin(z * T.fluffF + 2.1);
  return d + T.fluff * n;
}

// Глава са лицем (центар h)
function head(x, y, z, h, T, mood) {
  const [hx, hy, hz] = h;
  const bd = hypot3(x - hx, y - hy - 3, z - hz) - 20;
  if (bd > 4) return bd;
  let d = ell(x, y, z, hx, hy, hz, 12.5, 11.5, 11);
  d = smin(d, sphere(x, y, z, hx, hy - 12.3, hz - 2, 4.6), 1.6);
  d = smin(d, sphere(x, y, z, hx - 6.5, hy - 9.3, hz - 3, 4.2), 2.0);
  d = smin(d, sphere(x, y, z, hx + 6.5, hy - 9.3, hz - 3, 4.2), 2.0);
  d = smin(d, ell(x, y, z, hx - 12, hy + 1, hz - 1, 2.2, 3.5, 4.5), 1.2);
  d = smin(d, ell(x, y, z, hx + 12, hy + 1, hz - 1, 2.2, 3.5, 4.5), 1.2);
  if (mood === 'closed') {
    // затворене очи, насмејане
    d = smin(d, tcap(x, y, z, hx - 6.4, hy - 10.2, hz + 1.6, hx - 3.0, hy - 11.0, hz + 1.2, T.eye * 0.6, T.eye * 0.6), 0.4);
    d = smin(d, tcap(x, y, z, hx + 6.4, hy - 10.2, hz + 1.6, hx + 3.0, hy - 11.0, hz + 1.2, T.eye * 0.6, T.eye * 0.6), 0.4);
  } else {
    d = smin(d, sphere(x, y, z, hx - 4.6, hy - 10.6, hz + 1.6, T.eye), 0.3);
    d = smin(d, sphere(x, y, z, hx + 4.6, hy - 10.6, hz + 1.6, T.eye), 0.3);
  }
  // обрве
  const tilt = mood === 'angry' ? 18 : -8;
  const bl = T.browL(x, y, z, tilt), br = T.browR(x, y, z, tilt);
  let brow = Math.min(bl, br);
  if (brow < 1) brow += T.hair * 0.6 * (0.5 + 0.5 * Math.sin((z * 3.2 + Math.abs(x - hx) * 1.4)));
  d = smin(d, brow, 0.8);
  return d;
}

function makeBrows(h) {
  const [hx, hy, hz] = h;
  const cache = {};
  const get = (sgn, tilt) => {
    const k = sgn + ':' + tilt;
    if (!cache[k]) cache[k] = makeEll(hx + sgn * 5.2, hy - 10.9, hz + 4.6, 3.8, 2.0, 1.6, sgn * tilt, 0);
    return cache[k];
  };
  return {
    browL: (x, y, z, tilt) => get(-1, tilt)(x, y, z),
    browR: (x, y, z, tilt) => get(1, tilt)(x, y, z),
  };
}

function moustache(x, y, z, h, T, L, R) {
  const [hx, hy, hz] = h;
  let d = Math.min(L(x, y, z), R(x, y, z));
  if (d < 1.2) d += T.hair * 0.7 * (0.5 + 0.5 * Math.sin((z - 0.45 * Math.abs(x - hx)) * TAU / T.strandM));
  return d;
}

function beardStrands(x, y, z, cx, cy, T) {
  const u = Math.atan2(x - cx, -(y - cy)) * 11;
  return T.hair * (0.5 + 0.5 * Math.sin((u + 1.1 * Math.sin(z * 0.33)) * TAU / T.strand));
}

function plaid(x, z, T) {
  const gx = Math.max(groove(x, T.plaidP, T.plaidW), groove(x, T.plaidP, T.plaidW * 0.7, T.plaidP * 0.28));
  const gz = Math.max(groove(z, T.plaidP, T.plaidW), groove(z, T.plaidP, T.plaidW * 0.7, T.plaidP * 0.28));
  return T.plaid * Math.min(1.2, gx + gz);
}

function fist(x, y, z, F, w, r, T) {
  let d = sphere(x, y, z, F[0], F[1], F[2], r);
  if (d < 1.5) {
    const a = (x - F[0]) * w[0] + (y - F[1]) * w[1] + (z - F[2]) * w[2];
    const g = Math.max(groove(a, r * 0.42, T.fingerW, r * 0.21));
    if (Math.abs(a) < r * 0.75) d += T.finger * g;
  }
  return d;
}

// ---------------------------------------------------------------- алати
// Локалне осе: a уз дршку (глава на aMax), b = смер сечива, c = w × e.

function toolSDF(kind, a, b, c, P, T) {
  const { aMin, aMax, rh } = P;
  // дршка: капсула од aMin до aMax
  const ta = clamp(a, aMin, aMax);
  let d = hypot3(a - ta, b, c) - rh;
  // текстура дрвета (плитки уздужни жлебови)
  if (d < 0.6) d += T.wood * groove(Math.atan2(c, b) * rh, T.woodP, T.woodP * 0.3);
  const ah = a - aMax;
  if (kind === 'axe') {
    const eye = rbox(ah + 0.5, b, c, 4.0, 2.8, rh + 0.6, 0.8);
    const bb = clamp(b, 0, 11.5);
    const hgt = 3.0 + 3.6 * Math.pow(bb / 11.5, 1.6);
    const edge = 11.5 - 0.07 * ah * ah;
    let blade = Math.max(Math.abs(ah + 0.5) - hgt, Math.max(b - edge, -b - 3.5));
    const th = Math.max(T.minPlate, 1.9 - 1.5 * clamp(b / 11.5, 0, 1));
    blade = Math.max(blade, Math.abs(c) - th) - 0.2;
    d = Math.min(d, smin(eye, blade, 1.0));
  } else if (kind === 'hammer') {
    const head = Math.max(hypot2(ah + 1.0, c) - 3.0, Math.abs(b - 1.2) - 6.4);
    d = Math.min(d, smax(head, -1e3, 0.1) - 0.0);
  } else if (kind === 'pick') {
    const eye = rbox(ah + 0.5, b, c, 3.4, 2.6, rh + 0.6, 0.8);
    const s1 = tcap(ah, b, c, -0.5, 0, 0, -2.0, 8, 0, 2.3, 1.4);
    const s2 = tcap(ah, b, c, -2.0, 8, 0, -5.0, 14, 0, 1.4, T.minTip);
    const s3 = tcap(ah, b, c, -0.5, 0, 0, -2.0, -8, 0, 2.3, 1.4);
    const s4 = tcap(ah, b, c, -2.0, -8, 0, -5.0, -14, 0, 1.4, T.minTip);
    d = Math.min(d, smin(eye, Math.min(smin(s1, s2, 0.8), smin(s3, s4, 0.8)), 1.0));
  } else if (kind === 'shovel') {
    const sock = tcap(a, b, c, aMax - 2, 0, 0, aMax + 4, 0, 0, rh + 0.4, rh + 1.2);
    const la = a - (aMax + 3);
    // лопата: правоугаона са заобљеним шиљатим врхом, благо удубљена
    const hw = 5.4 - Math.max(0, la - 9) * 0.8 - Math.max(0, 1.5 - la) * 1.2;
    const cc = c - 0.04 * b * b;
    let blade = Math.max(Math.max((Math.abs(b) - hw) * 0.8, -la), la - 16);
    blade = Math.max(blade, Math.abs(cc) - T.minPlate * 1.1);
    d = Math.min(d, smin(sock, blade, 1.0));
  } else if (kind === 'saw') {
    const clampB = rbox(ah + 0.5, b, c, 3.2, 2.6, rh + 0.5, 0.8);
    const bb = b - 1.5;
    const h = 3.8 - 0.09 * clamp(bb, 0, 16);
    let blade = Math.max(Math.abs(ah + 0.5) - h, Math.max(bb - 16, -bb));
    // зубци на страни ка дршци (-a)
    if (ah + 0.5 < 0 && bb > 0 && bb < 16) {
      const tri = Math.abs(fract(bb / T.tooth) - 0.5) * 2;
      blade = Math.max(Math.abs(ah + 0.5) - (h + T.tooth * 0.6 * tri - T.tooth * 0.3), Math.max(bb - 16, -bb));
    }
    blade = Math.max(blade, Math.abs(c) - T.minPlate * 0.55);
    d = Math.min(d, smin(clampB, blade, 0.6));
  } else if (kind === 'lantern') {
    const lc = P.lanternC;
    const hook = Math.min(
      tcap(a, b, c, aMax - 1, 0, 0, aMax + 1.5, 2.5, lc * 0.5, T.minRod, T.minRod),
      tcap(a, b, c, aMax + 1.5, 2.5, lc * 0.5, aMax + 1.5, 5.0, lc, T.minRod, T.minRod));
    const la = a - (aMax + 1.5), lb = b - 11.5, lcz = c - lc;
    let body = rbox(la, lb, lcz, 3.3, 4.6, 3.3, 0.8);
    // прозорчићи (удубљени панели) на страни а и c
    const pan = Math.max(Math.abs(lb) - 3.4, Math.max(Math.abs(la) - 2.2, Math.abs(lcz) - 2.2));
    if (pan < 0) body += T.window * clamp(-pan * 3, 0, 1);
    const roof = Math.max(tcap(la, lb, lcz, 0, -4.6, 0, 0, -7.6, 0, 3.9, 1.1), -(-lb - 4.6));
    const ring = hypot2(hypot2(la, lb + 8.6) - 1.6, lcz) - T.minRod;
    const base = rbox(la, lb - 4.9, lcz, 3.9, 0.8, 3.9, 0.5);
    body = Math.min(body, roof, base, ring);
    d = Math.min(d, smin(hook, body, 0.6));
  }
  return d;
}

// ---------------------------------------------------------------- позе

function poseA(T, P) {
  const h = [0, -3, 76];
  const brows = makeBrows(h);
  T.browL = brows.browL; T.browR = brows.browR;
  const mL = makeEll(h[0] - 5.6, h[1] - 13.2, h[2] - 6.6, 6.6, 2.8, 2.5, -22, -12);
  const mR = makeEll(h[0] + 5.6, h[1] - 13.2, h[2] - 6.6, 6.6, 2.8, 2.5, 22, 12);
  const capF = makeCap([
    [0, -2, 84, 13.2], [0.5, 0, 93, 11.6], [2, 3, 101, 9.2], [5, 7, 108, 6.6],
    [9, 11, 113, 4.4], [13, 15, 115, 2.8], [16, 18, 113, 2.0]], T);
  const pom = [17.5, 19.5, 110.6];
  // закрпа на капи
  const pc = [-4.9, -6.6, 98], pn = norm([-0.6, -0.8, 0.05]);
  const pu = norm(cross([0, 0, 1], pn)), pv = cross(pn, pu);
  const SR = [-14, 1, 64], ER = [-21, -3, 54], FR = P.G, SL = [14, 1, 64], EL = [22, 2, 52], HL = [16.5, -8.5, 43.5];

  return (x, y, z) => {
    // пањ
    let d = stump(x, y, z, 0, 0, 30, 27, 14, T);
    // чизме
    let boot = Math.min(ell(x, y, z, -8.3, -3.5, 18.6, 6.3, 9, 5.2), ell(x, y, z, 8.3, -3.5, 18.6, 6.3, 9, 5.2));
    if (boot < 1) boot += T.seam * groove(z, 100, T.seamW, 15.8);
    d = smin(d, boot, 1.2);
    // ноге + подврнуте ногавице
    let legs = Math.min(cap(x, y, z, [-7.5, 0.5, 22], [-8, -0.5, 37], 6), cap(x, y, z, [7.5, 0.5, 22], [8, -0.5, 37], 6));
    legs = Math.min(legs, torusZ(x, y, z, -7.6, 0.3, 23.6, 6.0, 1.3), torusZ(x, y, z, 7.6, 0.3, 23.6, 6.0, 1.3));
    if (legs < 1) legs += T.seam * groove(Math.abs(x), 100, T.seamW, 13.5);
    d = smin(d, legs, 1.5);
    // труп
    const belly = ell(x, y, z, 0, 0, 52, 17, 14.5, 18);
    const chest = ell(x, y, z, 0, 0.5, 62, 16, 12, 9);
    let torso = smin(belly, chest, 4);
    let shirt = torso;
    if (shirt < 1.5) shirt += plaid(x, z, T);
    d = smin(d, shirt, 1.5);
    // каиш и копча
    const belt = Math.max(torso - T.layer * 1.4, Math.abs(z - 41) - 2.1);
    d = Math.min(d, belt);
    let buckle = rbox(x, y + 12.9, z - 41, 3.1, 1.0, 2.7, 0.5);
    buckle = Math.max(buckle, -rbox(x, y + 12.9, z - 41, 1.9, 3, 1.5, 0.3));
    d = Math.min(d, buckle);
    // трегери + дугмад
    const strap = Math.max(torso - T.layer, Math.max(Math.abs(Math.abs(x) - 6.6) - 1.6, Math.max(43 - z, z - 70)));
    d = Math.min(d, strap);
    d = Math.min(d, sphere(x, y, z, -6.6, -12.0, 44.2, 1.4), sphere(x, y, z, 6.6, -12.0, 44.2, 1.4));
    // руке
    let armR = Math.min(cap(x, y, z, SR, ER, 5.2), tcap(x, y, z, ER[0], ER[1], ER[2], FR[0], FR[1], FR[2], 4.8, 4.0));
    let armL = Math.min(cap(x, y, z, SL, EL, 5.2), tcap(x, y, z, EL[0], EL[1], EL[2], HL[0], HL[1], HL[2], 4.8, 4.0));
    let arms = Math.min(armR, armL);
    if (arms < 1.5) arms += plaid(x, z, T);
    d = smin(d, arms, 2.5);
    d = smin(d, fist(x, y, z, FR, P.w, P.fistR, T), 1.0);
    d = smin(d, fist(x, y, z, HL, [0, 0, 1], 4.8, T), 1.0);
    // брада + плетеница
    let beard = smin(ell(x, y, z, 0, -11, 62, 14, 9, 15), ell(x, y, z, 0, -13, 50, 10, 7, 12), 4);
    for (let i = 0; i < 4; i++) beard = smin(beard, sphere(x, y, z, (i % 2 ? 0.9 : -0.9), -15.6, 41 - i * 3.0, 2.7 - i * 0.18), 0.9);
    if (beard < 1.5) beard += beardStrands(x, y, z, 0, -2, T);
    beard = Math.min(beard, torusZ(x, y, z, 0, -15.6, 29.8, 1.9, 1.0));
    beard = smin(beard, sphere(x, y, z, 0, -15.6, 27.6, 1.8), 0.6);
    d = smin(d, beard, 1.6);
    // глава, бркови
    d = smin(d, head(x, y, z, h, T, 'open'), 1.5);
    d = smin(d, moustache(x, y, z, h, T, mL, mR), 1.0);
    // капа
    let c = capF(x, y, z);
    c = Math.max(c, 83.5 - z);
    const brim = torusZ(x, y, z, 0, -2, 85, 12.6, 2.8);
    let brimD = brim < 1 ? brim + T.rib * groove(Math.atan2(y + 2, x) * 12.6, T.ribP, T.ribP * 0.3) : brim;
    // закрпа
    const qx = x - pc[0], qy = y - pc[1], qz = z - pc[2];
    const u = qx * pu[0] + qy * pu[1] + qz * pu[2], v = qx * pv[0] + qy * pv[1] + qz * pv[2];
    const cr = Math.cos(-0.18), sr = Math.sin(-0.18);
    const ur = u * cr - v * sr, vr = u * sr + v * cr;
    const pb = box2(ur, vr, 4.2, 3.6, 0.8);
    if (pb < 1) {
      const capRaw = c;
      let patch = Math.max(capRaw - T.layer * 1.2, pb);
      const e = box2(ur, vr, 3.1, 2.5, 0.4);
      if (Math.abs(e) < T.stitchW && Math.sin((ur + vr) * TAU / T.stitchP) > 0) patch += T.stitch;
      c = Math.min(c, patch);
    }
    c = Math.min(c, brimD, pompom(x, y, z, pom, 4.2, T));
    d = smin(d, c, 1.0);
    return d;
  };
}

function poseB(T, P) {
  const h = [0, -4, 62];
  const brows = makeBrows(h);
  T.browL = brows.browL; T.browR = brows.browR;
  const mL = makeEll(h[0] - 5.8, h[1] - 13.2, h[2] - 6.6, 7.0, 2.9, 2.6, -28, -10);
  const mR = makeEll(h[0] + 5.8, h[1] - 13.2, h[2] - 6.6, 7.0, 2.9, 2.6, 28, 10);
  const capF = makeCap([
    [0, -3, 70.5, 13.2], [1, -2, 79, 11.2], [4, -3, 85, 8.6], [10, -6, 88, 6.2],
    [16, -9, 85.5, 4.4], [19, -11, 79.5, 3.0]], T);
  const pom = [20, -12, 74.6];
  const FL = P.G, FR = add(P.G, mul(P.w, P.grip2));
  const SL = [-15, 0, 54], EL = [-19.5, -10, 45], SR = [15, 0, 54], ER = [19.5, -10, 45];
  return (x, y, z) => {
    let d = plate(x, y, z, 2, -6, 37, 31, 4, T);
    d = Math.min(d, stump(x, y, z, 0, 4, 17, 16, 28, T));
    // цепанице
    const logs = [[26, 8, 9.2, 5.2], [37, 7, 8.8, 4.8], [31.5, 8.5, 17.6, 4.6]];
    for (const L of logs) {
      let lg = Math.max(hypot2(x - L[0], z - L[2]) - L[3], Math.abs(y - L[1]) - 7.5);
      lg = smax(lg, Math.abs(y - L[1]) - 7.5, 1.0);
      if (lg < 1) {
        if (Math.abs(y - L[1]) > 6.9) lg += T.ring * groove(hypot2(x - L[0], z - L[2]), T.ringP, T.ringW, 0.6);
        else lg += T.bark * 0.7 * (0.5 + 0.5 * Math.sin(Math.atan2(z - L[2], x - L[0]) * 14 + y * 0.4));
      }
      d = Math.min(d, lg);
    }
    // печурка
    d = smin(d, tcap(x, y, z, -25, -17, 3.5, -25, -17, 10.5, 2.0, 1.6), 1.0);
    let mush = Math.max(ell(x, y, z, -25, -17, 11, 5.6, 5.6, 3.2), 10.3 - z);
    mush = Math.min(mush, sphere(x, y, z, -26.5, -20.6, 12.6, 1.0), sphere(x, y, z, -22.4, -18.5, 13.0, 0.9), sphere(x, y, z, -26, -15, 14.0, 0.9));
    d = smin(d, mush, 0.4);
    // седалица, бутине, потколенице, чизме
    let body = ell(x, y, z, 0, 2, 32, 15, 13, 6.5);
    const thighs = Math.min(cap(x, y, z, [-7.5, -2, 33], [-8.5, -19, 32.5], 6.1), cap(x, y, z, [7.5, -2, 33], [8.5, -19, 32.5], 6.1));
    const shins = Math.min(cap(x, y, z, [-8.5, -19, 32.5], [-8.5, -21.5, 10], 5.4), cap(x, y, z, [8.5, -19, 32.5], [8.5, -21.5, 10], 5.4));
    let legs = smin(thighs, shins, 2.0);
    if (legs < 1) legs += T.seam * groove(Math.abs(x), 100, T.seamW, 13.9);
    body = smin(body, legs, 3);
    let boots = Math.min(ell(x, y, z, -8.6, -24, 7.6, 5.9, 8.6, 4.6), ell(x, y, z, 8.6, -24, 7.6, 5.9, 8.6, 4.6));
    if (boots < 1) boots += T.seam * groove(z, 100, T.seamW, 4.8);
    body = smin(body, boots, 1.2);
    // труп: кошуља + прслук
    const torso = smin(ell(x, y, z, 0, -3, 44, 17, 14, 16), ell(x, y, z, 0, -1, 53, 16, 11.5, 8), 4);
    body = smin(body, torso, 3);
    let vest = Math.max(torso - T.layer * 1.3, Math.max(z - 58.5, 31 - z));
    const opening = Math.abs(x + 1.5) - 2.6 - 0.18 * (z - 34);
    vest = Math.max(vest, -Math.max(opening, -y - 4) * 1);
    if (vest < 1) vest -= T.wool * (Math.sin(x * T.woolF) * Math.sin(y * T.woolF) * Math.sin(z * T.woolF) > 0.35 ? 1 : 0);
    body = Math.min(body, vest);
    for (const bz of [37.5, 42.5, 47.5]) body = Math.min(body, sphere(x, y, z, -4.6, -16.8 + (bz - 37.5) * 0.12, bz, 1.25));
    // џеп са шавом
    const pk = rbox(x - 10.5, y + 15.2, z - 39, 3.4, 1.2, 3.0, 0.6);
    let pocket = Math.max(pk, torso - T.layer * 2.0);
    if (pocket < 0.5 && Math.abs(box2(x - 10.5, z - 39, 2.6, 2.2, 0.3)) < T.stitchW && Math.sin((x + z) * TAU / T.stitchP) > 0) pocket += T.stitch;
    body = Math.min(body, pocket);
    // руке: засукани рукави, голе подлактице
    let upper = Math.min(cap(x, y, z, SL, EL, 5.2), cap(x, y, z, SR, ER, 5.2));
    upper = Math.min(upper, tcap(x, y, z, EL[0], EL[1], EL[2], EL[0] + 0.6, EL[1] - 1.8, EL[2] - 0.4, 5.6, 5.6), tcap(x, y, z, ER[0], ER[1], ER[2], ER[0] - 0.6, ER[1] - 1.8, ER[2] - 0.4, 5.6, 5.6));
    const fore = Math.min(tcap(x, y, z, EL[0], EL[1], EL[2], FL[0], FL[1], FL[2], 4.3, 3.6), tcap(x, y, z, ER[0], ER[1], ER[2], FR[0], FR[1], FR[2], 4.3, 3.6));
    body = smin(body, smin(upper, fore, 1.0), 2.5);
    body = smin(body, fist(x, y, z, FL, P.w, P.fistR, T), 1.0);
    body = smin(body, fist(x, y, z, FR, P.w, P.fistR, T), 1.0);
    // брада: широка, таласаста
    let beard = smin(ell(x, y, z, 0, -10.5, 49, 16, 8.5, 13), ell(x, y, z, 0, -12, 38.5, 13, 7, 8), 4);
    if (beard < 2) {
      if (z < 40) beard += 0.9 * Math.max(0, Math.sin(x * 0.85)) * clamp((40 - z) / 6, 0, 1) * -1 + 0.45 * clamp((40 - z) / 6, 0, 1);
      beard += beardStrands(x, y, z, 0, -3, T);
    }
    body = smin(body, beard, 1.6);
    body = smin(body, head(x, y, z, h, T, 'closed'), 1.5);
    body = smin(body, moustache(x, y, z, h, T, mL, mR), 1.0);
    // капа са крзненим рубом
    let c = Math.max(capF(x, y, z), 69.5 - z);
    let fur = torusZ(x, y, z, 0, -3, 71, 12.6, 3.5);
    if (fur < 1) fur += T.fur * (0.5 + 0.5 * Math.sin(Math.atan2(y + 3, x) * 34 + Math.sin(z * 2.0) * 1.5));
    c = Math.min(c, fur, pompom(x, y, z, pom, 4.3, T));
    body = smin(body, c, 1.0);
    return smin(body, d, 1.5);
  };
}

function poseC(T, P) {
  const h = [0, -3, 72];
  const brows = makeBrows(h);
  T.browL = brows.browL; T.browR = brows.browR;
  const mL = makeEll(h[0] - 5.6, h[1] - 13.2, h[2] - 6.6, 6.8, 2.8, 2.5, -12, -12);
  const mR = makeEll(h[0] + 5.6, h[1] - 13.2, h[2] - 6.6, 6.8, 2.8, 2.5, 12, 12);
  const capF = makeCap([
    [0, -1, 80, 13.2], [-1, 3, 87.5, 11.0], [-4, 9, 92.5, 8.6], [-9, 15, 95.5, 6.2],
    [-15, 20, 96.5, 4.4], [-21, 24, 95.5, 2.9]], T);
  const pom = [-25, 26, 94.5];
  const FR = P.G, FL = add(P.G, mul(P.w, P.grip2));
  const SR = [-13.5, 1, 64], ER = [-17.5, -4, 79], SL = [13.5, 1, 64], EL = [15, -2, 82];
  const pc = [-11.4, -6.0, 22], pn = norm([-0.25, -1, 0]);
  const pu = norm(cross([0, 0, 1], pn)), pv = cross(pn, pu);
  return (x, y, z) => {
    let d = plate(x, y, z, 4, -5, 39, 31, 4, T);
    d = Math.min(d, stump(x, y, z, 21, -16, 10.5, 10, 14, T));
    let log = stump(x, y, z, 21, -16, 5.6, 5.6, 26, T);
    d = Math.min(d, log);
    // иверје
    d = Math.min(d, rbox(x - 7, y + 26, z - 4.6, 2.4, 1.0, 0.8, 0.3), rbox(x - 34, y + 9, z - 4.6, 1.2, 2.4, 0.8, 0.3), rbox(x - 30, y + 27, z - 4.6, 2.0, 1.2, 0.8, 0.3));
    // ноге раширене
    let legs = Math.min(cap(x, y, z, [-7, 1, 36], [-12.5, 0, 10], 6), cap(x, y, z, [7, 1, 36], [12.5, 0, 10], 6));
    if (legs < 1) legs += T.seam * groove(Math.abs(x), 100, T.seamW, 2.5);
    // закрпа на колену
    {
      const qx = x - pc[0], qy = y - pc[1], qz = z - pc[2];
      const u = qx * pu[0] + qy * pu[1] + qz * pu[2], v = qx * pv[0] + qy * pv[1] + qz * pv[2];
      const pb = box2(u, v, 3.4, 3.2, 0.8);
      if (pb < 1) {
        let patch = Math.max(legs - T.layer * 1.2, pb);
        const e = box2(u, v, 2.4, 2.2, 0.3);
        if (Math.abs(e) < T.stitchW && Math.sin((u + v) * TAU / T.stitchP) > 0) patch += T.stitch;
        legs = Math.min(legs, patch);
      }
    }
    let boots = Math.min(ell(x, y, z, -13.3, -3, 7.8, 6.0, 9.0, 4.6), ell(x, y, z, 13.3, -3, 7.8, 6.0, 9.0, 4.6));
    if (boots < 1) boots += T.seam * groove(z, 100, T.seamW, 4.9);
    let body = smin(legs, boots, 1.2);
    // капут
    const belly = ell(x, y, z, 0, 1, 50, 16.5, 14, 19);
    const chest = ell(x, y, z, 0, 1, 62, 15.5, 11.5, 8);
    const skirt = Math.max(tcap(x, y, z, 0, 1, 33, 0, 1, 46, 17.5, 15.5), 31 - z);
    let coat = smin(smin(belly, chest, 4), skirt, 4);
    if (coat < 1.5) {
      coat += T.twill * groove(x + z * 0.8, T.twillP, T.twillP * 0.32);
      coat += T.seam * groove(x, 100, T.seamW, 0) * (z > 31 ? 1 : 0);
    }
    body = smin(body, coat, 2.0);
    // каиш, торбица, копче
    const torsoRef = smin(belly, chest, 4);
    body = Math.min(body, Math.max(torsoRef - T.layer * 1.4, Math.abs(z - 42) - 2.0));
    let pouch = rbox(x - 10.5, y + 13.2, z - 38.5, 3.6, 1.8, 3.8, 1.0);
    if (pouch < 0.5 && Math.abs(z - 40) < T.seamW) pouch += T.seam;
    body = Math.min(body, pouch);
    for (const tz of [36, 47.5]) body = Math.min(body, tcap(x, y, z, -1.8, -15.6 + (tz - 36) * 0.05, tz, 1.8, -15.6 + (tz - 36) * 0.05, tz, 1.0, 1.0));
    // руке подигнуте
    let arms = Math.min(cap(x, y, z, SR, ER, 5.2), tcap(x, y, z, ER[0], ER[1], ER[2], FR[0], FR[1], FR[2], 4.8, 4.0));
    arms = Math.min(arms, cap(x, y, z, SL, EL, 5.2), tcap(x, y, z, EL[0], EL[1], EL[2], FL[0], FL[1], FL[2], 4.8, 4.0));
    if (arms < 1.5) arms += T.twill * groove(x + z * 0.8, T.twillP, T.twillP * 0.32);
    body = smin(body, arms, 2.5);
    body = smin(body, fist(x, y, z, FR, P.w, P.fistR, T), 1.0);
    body = smin(body, fist(x, y, z, FL, P.w, P.fistR, T), 1.0);
    // брада у два праменa
    let beard = ell(x, y, z, 1, -9.5, 61, 13, 8, 10);
    beard = smin(beard, tcap(x, y, z, -2, -14, 57, 2.5, -15.5, 43, 4.8, 1.6), 3);
    beard = smin(beard, tcap(x, y, z, 5, -13, 57, 14, -14.5, 46, 4.8, 1.6), 3);
    if (beard < 1.5) beard += beardStrands(x, y, z, 2, -2, T);
    body = smin(body, beard, 1.6);
    body = smin(body, head(x, y, z, h, T, 'angry'), 1.5);
    body = smin(body, moustache(x, y, z, h, T, mL, mR), 1.0);
    let c = Math.max(capF(x, y, z), 79 - z);
    const brim = torusZ(x, y, z, 0, -1, 80.7, 12.6, 2.8);
    const brimD = brim < 1 ? brim + T.rib * groove(Math.atan2(y + 1, x) * 12.6, T.ribP, T.ribP * 0.3) : brim;
    c = Math.min(c, brimD, pompom(x, y, z, pom, 4.4, T));
    body = smin(body, c, 1.0);
    return smin(d, body, 1.2);
  };
}

// ---------------------------------------------------------------- сцена

const POSE_FRAMES = {
  A: { G: [-15, -12, 56], dir: [-2, 16, 15], aMin: -7, aMax: 26, grip2: 0, eDir: [-1, -0.2, 0] },
  B: { G: [-12.5, -23.5, 42], dir: [1, 0, 0], aMin: -7, aMax: 34, grip2: 25 },
  C: { G: [-5, -9, 94], dir: [9, 1, 4], aMin: -8, aMax: 30, grip2: 9.9 },
};

export const BOUNDS = {
  A: [-36, -33, -1, 36, 33, 121],
  B: [-40, -40, -1, 42, 28, 99],
  C: [-38, -36, -1, 46, 34, 108],
};

export function makeScene(opts) {
  const pose = opts.pose || 'A';
  const H = opts.height || 120;
  const S = H / POSES[pose].natH;
  const kind = opts.tool || 'axe';
  const clear = FITS[opts.fit || 'normal'];
  const fused = !!opts.fused;

  // минималне мере у правим mm → јединице модела
  const m = (ref, minReal) => Math.max(ref, minReal / S);
  const T = {
    round: 1.2, chamfer: m(0.8, 0.8),
    bark: m(0.7, 0.5), barkN: 22, ring: m(0.4, 0.35), ringP: m(2.6, 1.6), ringW: m(0.5, 0.45),
    knit: m(0.35, 0.3), knitCols: 26, knitRow: m(1.7, 1.2),
    rib: m(0.45, 0.35), ribP: m(1.5, 1.1),
    hair: m(0.5, 0.35), strand: m(1.7, 1.2), strandM: m(1.2, 0.9),
    plaid: m(0.45, 0.35), plaidP: m(5.5, 3.5), plaidW: m(0.45, 0.4),
    seam: m(0.35, 0.3), seamW: m(0.35, 0.35), layer: m(0.65, 0.5),
    stitch: m(0.4, 0.3), stitchW: m(0.35, 0.3), stitchP: m(1.3, 1.0),
    finger: m(0.5, 0.35), fingerW: m(0.4, 0.35),
    fluff: m(0.45, 0.35), fluffF: 2.2 * Math.min(1, S),
    fur: m(0.55, 0.4), wool: m(0.2, 0.18), woolF: 3.0 * Math.min(1, S),
    twill: m(0.3, 0.28), twillP: m(2.0, 1.4),
    eye: m(1.5, 1.0),
    wood: m(0.18, 0.15), woodP: m(1.4, 1.0),
    minPlate: m(1.0, 1.0) * 0.5 + 0.0, minTip: m(0.6, 0.5), minRod: m(0.8, 0.7),
    tooth: m(1.3, 0.9), window: m(0.6, 0.5),
  };
  T.minPlate = Math.max(0.6, 0.6 / S); // половина дебљине плоча (≥ 1.2 mm укупно)

  const PF = POSE_FRAMES[pose];
  const rhReal = Math.max(1.7, 0.0175 * H);
  const rh = rhReal / S;
  const holeR = (rhReal + clear) / S;
  const w = norm(PF.dir);
  const down = [0, 0, -1];
  const eRef = (PF.eDir && kind !== 'lantern') ? PF.eDir : down;
  const e = norm(sub(eRef, mul(w, dot(eRef, w))));
  const cv = cross(w, e);
  const cutReal = rhReal * 0.6;
  const P = {
    G: PF.G, w, e, c: cv, aMin: PF.aMin, aMax: PF.aMax, grip2: PF.grip2,
    rh, fistR: Math.max(5.0, holeR + 1.6 / S),
    lanternC: 3.3 + 0.6 - (cutReal / S) * 0, // фењер издигнут да буде цео изнад равни сечења
  };
  P.lanternC = 3.3 - cutReal / S + 0.2;

  const bodyM = pose === 'A' ? poseA(T, P) : pose === 'B' ? poseB(T, P) : poseC(T, P);
  const toolM = (a, b, c) => toolSDF(kind, a, b, c, P, T);
  const G = P.G;
  const tunnelA = PF.aMin - 5, tunnelB = PF.aMax - 4.5;
  const toolWorldM = (x, y, z) => {
    const dx = x - G[0], dy = y - G[1], dz = z - G[2];
    return toolM(dx * w[0] + dy * w[1] + dz * w[2], dx * e[0] + dy * e[1] + dz * e[2], dx * cv[0] + dy * cv[1] + dz * cv[2]);
  };
  const bodyFull = (x, y, z) => {
    let d = bodyM(x, y, z);
    if (fused) {
      d = Math.min(d, toolWorldM(x, y, z));
      d = Math.max(d, -z);
    } else {
      const dx = x - G[0], dy = y - G[1], dz = z - G[2];
      const a = dx * w[0] + dy * w[1] + dz * w[2];
      if (a > tunnelA - holeR && a < tunnelB + holeR) {
        const ta = clamp(a, tunnelA, tunnelB);
        const hole = hypot3(dx - w[0] * ta, dy - w[1] * ta, dz - w[2] * ta) - holeR;
        d = Math.max(d, -hole);
      }
    }
    return d;
  };

  const cut = cutReal / S;
  const toolFlatM = (a, b, c) => Math.max(toolM(a, b, c), -c - cut);

  const bb = BOUNDS[pose];
  return {
    S, pose, kind, fused,
    body: (x, y, z) => S * bodyFull(x / S, y / S, z / S),
    bodyBounds: bb.map((v) => v * S),
    tool: (a, b, c) => S * toolFlatM(a / S, b / S, c / S),
    toolPreview: (a, b, c) => S * toolFlatM(a / S, b / S, c / S),
    toolBounds: [(PF.aMin - 4) * S, -16 * S, -cut * S - 1, (PF.aMax + 24) * S, 20 * S, 8 * S],
    frame: { G: mul(G, S), w, e, c: cv },
    info: { handleD: 2 * rhReal, holeD: 2 * (rhReal + clear), cutReal },
  };
}
