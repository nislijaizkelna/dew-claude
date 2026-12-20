// Патуљак дрвосеча: модел као функција растојања (SDF).
// Координате: Z навише, лице гледа ка -Y, јединице модела = mm при референтној величини.
// Све што се штампа преводи се у праве милиметре: f_real(p) = S * f_model(p / S).

import { TAU, clamp, hypot2, hypot3, smin, smax, sphere, ellipsoid, ell, makeEll, tcap, cap, torusZ, rbox, box2, groove, fract, norm, dot, cross, sub, add, mul } from './geom.js';
import { makePortrait, placeHead } from './portrait.js';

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
  D: { name: 'Биста', natH: 200 },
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

// Капа пада низ потиљак и кићанка належе на леђа/раме (штампа без подршке).
// Тачке су у свету; w = колико тачка прати померање капе на већој (портретној) глави.
// capPart се рачуна у координатама померене капе, па се тачке враћају за (1 - w)·померај.
function drape(pts, sh) {
  return pts.map(([x, y, z, r, w]) => [x - sh[0] * (1 - w), y - sh[1] * (1 - w), z - sh[2] * (1 - w), r]);
}
const unshift = (p, sh) => [p[0] - sh[0], p[1] - sh[1], p[2] - sh[2]];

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

function toolSDF(kind, a, b, c, P, T, flat = false) {
  const { aMin, aMax, rh } = P;
  // дршка: капсула од aMin до aMax
  const ta = clamp(a, aMin, aMax);
  let d = hypot3(a - ta, b, c) - rh;
  // текстура дрвета (плитки уздужни жлебови)
  if (d < 0.6) d += T.wood * groove(Math.atan2(c, b) * rh, T.woodP, T.woodP * 0.3);
  const ah = a - aMax;
  // за штампу положеног алата: глава испод средње равни иде право доле до стола (без препуста)
  if (flat && c < 0) c = 0;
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
  const capF = makeCap(drape([
    [0, -2, 84, 13.2, 1], [0.5, 0, 93, 11.6, 1], [2, 4, 100, 9.2, 1], [4, 9, 103, 6.8, 1],
    [6, 13, 100, 5.0, 0.8], [7.5, 15, 93, 3.8, 0.5], [8.5, 15.5, 85, 3.0, 0.25], [9, 14, 74, 2.6, 0.05]], P.capShift), T);
  const pom = unshift([9, 11.5, 66.5], P.capShift);
  // закрпа на капи
  const pc = [-4.9, -6.6, 98], pn = norm([-0.6, -0.8, 0.05]);
  const pu = norm(cross([0, 0, 1], pn)), pv = cross(pn, pu);
  const SR = [-14, 1, 64], ER = [-21, -3, 54], FR = P.G, SL = [14, 1, 64], EL = [21, 1, 52], HL = [13.5, -9, 45];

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
    buckle = Math.max(buckle, -rbox(x, y + 13.9, z - 41, 1.9, 0.55, 1.5, 0.3)); // плитко удубљење, без моста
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
    if (P.portrait) {
      d = smin(d, P.portrait(x, y, z), 1.6);
    } else {
      // брада + плетеница
      let beard = smin(ell(x, y, z, 0, -11, 62, 14, 9, 15), ell(x, y, z, 0, -13, 50, 10, 7, 12), 4);
      // плетеница належе на стомак
      for (let i = 0; i < 3; i++) beard = smin(beard, sphere(x, y, z, (i % 2 ? 0.9 : -0.9), -14.6 + i * 1.7, 41.5 - i * 1.9, 2.6 - i * 0.2), 0.9);
      if (beard < 1.5) beard += beardStrands(x, y, z, 0, -2, T);
      beard = Math.min(beard, torusZ(x, y, z, 0, -10.6, 36.9, 1.7, 0.9));
      beard = smin(beard, sphere(x, y, z, 0, -9.6, 35.6, 1.5), 0.6);
      d = smin(d, beard, 1.6);
      // глава, бркови
      d = smin(d, head(x, y, z, h, T, 'open'), 1.5);
      d = smin(d, moustache(x, y, z, h, T, mL, mR), 1.0);
    }
    if (P.cap) d = smin(d, capPart(x - P.capShift[0], y - P.capShift[1], z - P.capShift[2]), 1.0);
    return d;
  };
  function capPart(x, y, z) {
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
    return Math.min(c, brimD, pompom(x, y, z, pom, 4.2, T));
  }
}

function poseB(T, P) {
  const h = [0, -4, 62];
  const brows = makeBrows(h);
  T.browL = brows.browL; T.browR = brows.browR;
  const mL = makeEll(h[0] - 5.8, h[1] - 13.2, h[2] - 6.6, 7.0, 2.9, 2.6, -28, -10);
  const mR = makeEll(h[0] + 5.8, h[1] - 13.2, h[2] - 6.6, 7.0, 2.9, 2.6, 28, 10);
  const capF = makeCap(drape([
    [0, -3, 70.5, 13.2, 1], [1, -2, 79, 11.2, 1], [4, -3, 85, 8.6, 1], [10, -6, 87, 6.2, 0.85],
    [15.5, -7, 83, 4.6, 0.6], [18, -6.5, 75, 3.6, 0.3], [18, -5, 66, 3.0, 0.05]], P.capShift), T);
  const pom = unshift([17, -3, 59.5], P.capShift);
  const FL = P.G, FR = add(P.G, mul(P.w, P.grip2));
  const SL = [-15, 0, 54], EL = [-14, -13, 42.5], SR = [15, 0, 54], ER = [14, -13, 42.5]; // лактови на бутинама
  return (x, y, z) => {
    let d = plate(x, y, z, 2, -6, 37, 31, 4, T);
    d = Math.min(d, stump(x, y, z, 0, 4, 17, 16, 28, T));
    // цепанице
    const logs = [[22, 8, 9.2, 5.2], [33, 7, 8.8, 4.8], [27.5, 8.5, 17.6, 4.6]];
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
    if (P.portrait) body = smin(body, P.portrait(x, y, z), 1.6);
    else body = gnomeHead(body, x, y, z);
    if (P.cap) body = smin(body, capPart(x - P.capShift[0], y - P.capShift[1], z - P.capShift[2]), 1.0);
    return smin(body, d, 1.5);
  };
  function gnomeHead(body, x, y, z) {
    // брада: широка, таласаста
    let beard = smin(ell(x, y, z, 0, -10.5, 49, 16, 8.5, 13), ell(x, y, z, 0, -12, 38.5, 13, 7, 8), 4);
    if (beard < 2) {
      if (z < 40) beard += 0.9 * Math.max(0, Math.sin(x * 0.85)) * clamp((40 - z) / 6, 0, 1) * -1 + 0.45 * clamp((40 - z) / 6, 0, 1);
      beard += beardStrands(x, y, z, 0, -3, T);
    }
    body = smin(body, beard, 1.6);
    body = smin(body, head(x, y, z, h, T, 'closed'), 1.5);
    return smin(body, moustache(x, y, z, h, T, mL, mR), 1.0);
  }
  function capPart(x, y, z) {
    // капа са крзненим рубом
    let c = Math.max(capF(x, y, z), 69.5 - z);
    let fur = torusZ(x, y, z, 0, -3, 71, 12.6, 3.5);
    if (fur < 1) fur += T.fur * (0.5 + 0.5 * Math.sin(Math.atan2(y + 3, x) * 34 + Math.sin(z * 2.0) * 1.5));
    return Math.min(c, fur, pompom(x, y, z, pom, 4.3, T));
  }
}

function poseC(T, P) {
  const h = [0, -3, 72];
  const brows = makeBrows(h);
  T.browL = brows.browL; T.browR = brows.browR;
  const mL = makeEll(h[0] - 5.6, h[1] - 13.2, h[2] - 6.6, 6.8, 2.8, 2.5, -12, -12);
  const mR = makeEll(h[0] + 5.6, h[1] - 13.2, h[2] - 6.6, 6.8, 2.8, 2.5, 12, 12);
  const capF = makeCap(drape([
    [0, -1, 80, 13.2, 1], [-1, 3, 87.5, 11.0, 1], [-4, 9, 92.5, 8.6, 1], [-8, 14, 93, 6.4, 0.8],
    [-11, 16.5, 87, 4.8, 0.5], [-12, 16, 79, 3.6, 0.25], [-12, 14, 72, 3.0, 0.05]], P.capShift), T);
  const pom = unshift([-11, 11, 66.5], P.capShift);
  const FR = P.G, FL = add(P.G, mul(P.w, P.grip2));
  const SR = [-13.5, 1, 64], SL = [13.5, 1, 64];
  // са портретном главом руке су подигнуте више (изнад темена)
  const ER = P.portrait ? [-18.5, -6, 89] : [-17.5, -4, 79], EL = P.portrait ? [16.5, -5, 92] : [15, -2, 82];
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
    if (P.portrait) {
      body = smin(body, P.portrait(x, y, z), 1.6);
    } else {
      // брада у два праменa
      let beard = ell(x, y, z, 1, -9.5, 61, 13, 8, 10);
      beard = smin(beard, tcap(x, y, z, -2, -14, 57, 2.5, -15.5, 43, 4.8, 1.6), 3);
      beard = smin(beard, tcap(x, y, z, 5, -13, 57, 14, -14.5, 46, 4.8, 1.6), 3);
      if (beard < 1.5) beard += beardStrands(x, y, z, 2, -2, T);
      body = smin(body, beard, 1.6);
      body = smin(body, head(x, y, z, h, T, 'angry'), 1.5);
      body = smin(body, moustache(x, y, z, h, T, mL, mR), 1.0);
    }
    if (P.cap) body = smin(body, capPart(x - P.capShift[0], y - P.capShift[1], z - P.capShift[2]), 1.0);
    return smin(d, body, 1.2);
  };
  function capPart(x, y, z) {
    const c = Math.max(capF(x, y, z), 79 - z);
    const brim = torusZ(x, y, z, 0, -1, 80.7, 12.6, 2.8);
    const brimD = brim < 1 ? brim + T.rib * groove(Math.atan2(y + 1, x) * 12.6, T.ribP, T.ribP * 0.3) : brim;
    return Math.min(c, brimD, pompom(x, y, z, pom, 4.4, T));
  }
}

// Биста: портретна глава на раменима, кошуља на коцке, трегери, пањ као постоље.
const BUST_K = 4, BUST_OZ = 144;
const bw = (lx, ly, lz) => [lx * BUST_K, ly * BUST_K, BUST_OZ + lz * BUST_K];
function poseD(T, P) {
  const capF = makeCap([
    [0, 0.6, 6.6, 7.6], [0, 1.3, 9.6, 6.9], [0.4, 2.4, 12.6, 5.4], [1.8, 4.4, 15.0, 3.8],
    [4.0, 6.8, 16.2, 2.5], [6.4, 8.6, 15.4, 1.6], [7.6, 9.4, 13.4, 1.1]].map((q) => [...bw(q[0], q[1], q[2]), q[3] * BUST_K]), T);
  const pom = bw(7.9, 9.7, 12.0);
  const brimC = bw(0, 0.6, 6.7);
  const capCY = brimC[1];
  const SQ = 0.83; // капа је издужена напред-назад као глава
  const collarF = (ax, z) => Math.max(Math.max(-(z - 62) * 0.8 - (ax - 30) * 0.6, (z - 88) * 0.97 - (ax - 4) * 0.24), ax * 0.1 - (z - 62) * 0.99 - 0.0);
  return (x, y, z) => {
    const ax = Math.abs(x);
    // пањ
    let d = stump(x, y, z, 0, 6, 48, 44, 24, T);
    // груди и рамена у купи од 45° (без подршке)
    let torso = smin(ell(x, y, z, 0, 6, 58, 62, 34, 34), tcap(ax, y, z, 12, 8, 82, 54, 10, 70, 15, 17), 10);
    const cone = (hypot2(x, (y - 6) * 1.3) - 26 - (z - 24)) * 0.7;
    torso = smax(torso, cone, 4);
    torso = smax(torso, 18 - z, 2);
    let shirt = torso;
    if (shirt < 1.5) shirt += plaid(x, z, T);
    let body = shirt;
    // крагна: прстен око врата + два шиљка напред
    const neckR = hypot2(x, (y - 7) * 1.05);
    let collar = Math.max(Math.abs(neckR - 25.5) - 2.6, Math.abs(z - 83) - 6.5);
    collar = Math.max(collar, -(y - 7) - 18 + (z - 77) * 0.2 * 0);
    body = smin(body, collar, 1.0);
    if (y < 0 && z > 56 && z < 92) {
      let flap = smax(torso - T.layer * 2.2, -torso - 1.5, 0.5);
      flap = Math.max(flap, collarF(ax, z));
      body = Math.min(body, flap);
    }
    // трегери и дугмад
    if (z < 86) {
      const strap = Math.max(torso - T.layer, Math.abs(ax - 26 + (z - 30) * 0.12) - 4.2);
      body = Math.min(body, Math.max(strap, 18 - z));
      body = Math.min(body, Math.max(ell(x, y, z, 0, -26.4, 58, 1.9, 1.1, 1.9), torso - 1.0), Math.max(ell(x, y, z, 0, -27.3, 44, 1.9, 1.1, 1.9), torso - 1.0));
    }
    d = smin(d, body, 3);
    d = smin(d, P.portrait(x, y, z), 2.5);
    if (P.cap) {
      const yq = capCY + (y - capCY) * SQ;
      let c = Math.max(capF(x, yq, z), brimC[2] - 2 - z);
      const q = hypot2(x / 30.5, (y - capCY) / 36.5);
      let brim = hypot2((q - 1) * 30.5, z - brimC[2]) - 5.6;
      if (brim < 1) brim += T.rib * 1.5 * groove(Math.atan2(y - capCY, x) * 30, T.ribP * 2, T.ribP * 0.6);
      c = Math.min(c, brim, pompom(x, y, z, pom, 6.5, T));
      d = smin(d, c, 1.5);
    }
    return d;
  };
}

// Где седи портретна глава у свакој пози: O = центар у јединицама модела, k = јединица по cm.
const PORTRAIT_PLACE = {
  A: { O: [0, -2, 86], k: 1.55, capShift: [0, 0.5, 11.85], dz: 14 },
  B: { O: [0, -3, 77], k: 1.55, capShift: [0, 0.5, 16.85], dz: 16 },
  C: { O: [0, -2, 87], k: 1.55, capShift: [0, -0.5, 17.15], dz: 34, G: [-5, -13, 108] },
  D: { O: [0, 0, BUST_OZ], k: BUST_K, capShift: [0, 0, 0], dz: 0 },
};

// ---------------------------------------------------------------- сцена

const POSE_FRAMES = {
  D: null,
  A: { G: [-15, -12, 56], dir: [-2, 16, 15], aMin: -7, aMax: 26, grip2: 0, eDir: [-1, -0.2, 0] },
  B: { G: [-12.5, -23.5, 42], dir: [1, 0, 0], aMin: -7, aMax: 34, grip2: 25 },
  C: { G: [-5, -9, 94], dir: [9, 1, 4], aMin: -8, aMax: 30, grip2: 9.9 },
};

export const BOUNDS = {
  D: [-72, -56, -1, 72, 62, 226],
  A: [-36, -33, -1, 36, 33, 121],
  B: [-40, -40, -1, 42, 28, 99],
  C: [-38, -36, -1, 46, 34, 108],
};

const natCache = new Map();
// Права висина модела (без алата): прати колоне одозго док не наиђе на површину.
function measureTop(f, bb) {
  let best = bb[2];
  for (let x = bb[0]; x <= bb[3]; x += 1.0) {
    for (let y = bb[1]; y <= bb[4]; y += 1.0) {
      let z = bb[5];
      for (let i = 0; i < 200 && z > best; i++) {
        const d = f(x, y, z);
        if (d < 0.02) { best = z; break; }
        z -= Math.max(d * 0.9, 0.05);
      }
    }
  }
  return best;
}

export function makeScene(opts) {
  const pose = opts.pose || 'A';
  const H = opts.height || 120;
  const portrait = pose === 'D' || opts.face === 'portrait';
  const PL = portrait ? PORTRAIT_PLACE[pose] : null;
  const capOn = !portrait || !!opts.cap;
  const beard = opts.beard === 'long' ? 'long' : 'short';
  const kind = opts.tool || 'axe';
  const clear = FITS[opts.fit || 'normal'];
  const fused = pose !== 'D' && !!opts.fused;
  const bb = BOUNDS[pose].slice();
  if (PL) bb[5] += PL.dz;

  const PF0 = POSE_FRAMES[pose];
  const PF = PF0 && PL && PL.G ? { ...PF0, G: PL.G } : PF0;

  function build(S) {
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
      minPlate: Math.max(0.6, 0.6 / S), minTip: m(0.6, 0.5), minRod: m(0.8, 0.7),
      tooth: m(1.3, 0.9), window: m(0.6, 0.5),
    };
    if (pose === 'D') {
      // биста је крупна: шара и плетиво сразмерно већи
      for (const key of ['plaidP', 'plaidW', 'plaid', 'knitRow', 'knit', 'ribP', 'rib', 'barkN']) T[key] *= key === 'barkN' ? 1.6 : 2.2;
      T.chamfer = Math.max(T.chamfer, 2.5);
    }
    const P = { cap: capOn, capShift: PL ? PL.capShift : [0, 0, 0], portrait: null };
    if (PL) {
      const ph = makePortrait({ mpc: PL.k * S, beard });
      P.portrait = placeHead(ph.head, PL.O, PL.k);
    }
    if (pose === 'D') return { T, P, bodyM: poseD(T, P), rhReal: 0, rh: 0, holeR: 0 };
    const rhReal = Math.max(1.7, 0.0175 * H);
    const rh = rhReal / S;
    const holeR = (rhReal + clear) / S;
    const w = norm(PF.dir);
    const down = [0, 0, -1];
    const eRef = (PF.eDir && kind !== 'lantern') ? PF.eDir : down;
    const e = norm(sub(eRef, mul(w, dot(eRef, w))));
    const cv = cross(w, e);
    const cutReal = rhReal * 0.6;
    Object.assign(P, {
      G: PF.G, w, e, c: cv, aMin: PF.aMin, aMax: PF.aMax, grip2: PF.grip2,
      rh, fistR: Math.max(5.0, holeR + 1.6 / S),
      lanternC: 3.3 - cutReal / S + 0.2, // фењер издигнут да буде цео изнад равни сечења
    });
    const bodyM = pose === 'A' ? poseA(T, P) : pose === 'B' ? poseB(T, P) : poseC(T, P);
    return { T, P, bodyM, rhReal, rh, holeR, cutReal };
  }

  // висина у јединицама модела, измерена једном по варијанти (без алата)
  let natH = POSES[pose].natH;
  {
    const key = [pose, portrait, capOn, beard].join('|');
    if (!natCache.has(key)) {
      const probe = build(H / natH);
      natCache.set(key, measureTop(probe.bodyM, bb));
    }
    natH = natCache.get(key);
  }
  const S = H / natH;
  const B = build(S);
  const { T, P, bodyM } = B;

  if (pose === 'D') {
    return {
      S, pose, kind: null, fused: false,
      body: (x, y, z) => S * bodyM(x / S, y / S, z / S),
      bodyBounds: bb.map((v) => v * S),
      tool: null, toolBounds: null, frame: null,
      info: { natH },
    };
  }

  const { rhReal, holeR, cutReal } = B;
  const toolM = (a, b, c) => toolSDF(kind, a, b, c, P, T);
  const G = P.G, w = P.w, e = P.e, cv = P.c;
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
  const toolFlatM = (a, b, c) => Math.max(toolSDF(kind, a, b, c, P, T, true), -c - cut);

  return {
    S, pose, kind, fused,
    body: (x, y, z) => S * bodyFull(x / S, y / S, z / S),
    bodyBounds: bb.map((v) => v * S),
    tool: (a, b, c) => S * toolFlatM(a / S, b / S, c / S),
    toolPreview: (a, b, c) => S * toolFlatM(a / S, b / S, c / S),
    toolBounds: [(PF.aMin - 4) * S, -16 * S, -cut * S - 1, (PF.aMax + 24) * S, 20 * S, 8 * S],
    frame: { G: mul(G, S), w, e, c: cv },
    info: { handleD: 2 * rhReal, holeD: 2 * (rhReal + clear), cutReal, natH },
  };
}
