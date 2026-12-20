// Портретна глава (по фотографијама), као функција растојања.
// Локалне јединице: cm. Лице гледа ка -Y, Z навише, X = лева страна особе (десно гледаоцу).
// Исходиште: средина главе између ушију, у висини зеница.
//
// Црте: дуже лице, високо чело са дубоким залисцима, кратка коса зачешљана напред и
// у страну, густе равне обрве, тешки обрвни лук, очи са спуштеним горњим капком и
// подочњацима, раван нос са заобљеним врхом и широким крилима, пуна доња усна,
// благо спуштени углови усана, заобљена брада, мекан подбрадак, уши мало одмакнуте.

import { TAU, clamp, hypot2, hypot3, smin, smax, sphere, ellipsoid, ell, makeEll, tcap, norm, dot, cross, sub, mul } from './geom.js';

function lerpTab(tab, v) {
  if (v <= tab[0][0]) return tab[0][1];
  for (let i = 1; i < tab.length; i++) {
    if (v <= tab[i][0]) {
      const [a, fa] = tab[i - 1], [b, fb] = tab[i];
      let t = (v - a) / (b - a); t = t * t * (3 - 2 * t);
      return fa + (fb - fa) * t;
    }
  }
  return tab[tab.length - 1][1];
}

// Линија косе: висина (z) по углу око главе (0 = напред, π = позади).
const HAIRLINE = [[0, 7.3], [0.16, 7.5], [0.3, 8.1], [0.43, 8.8], [0.56, 8.2], [0.7, 5.8], [0.84, 3.2],
  [0.98, 1.3], [1.1, -0.9], [1.24, -0.9], [1.34, 1.5], [1.8, 1.5], [1.98, -1.8], [2.3, -6.8], [3.2, -6.8]];
// Горња ивица дуге браде по удаљености од средине лица
const BEARDLINE = [[0, -7.75], [1.5, -7.55], [2.6, -6.6], [3.6, -4.6], [4.8, -2.8], [5.9, -1.3], [6.6, -0.4], [8, -0.4]];

// Q: { mpc: прави mm по cm главе, beard: 'short' | 'long' }
export function makePortrait(Q) {
  const mpc = Q.mpc;
  const atLeast = (cm, mm) => Math.max(cm, mm / mpc);
  const hairDep = atLeast(0.05, 0.2), hairPer = atLeast(0.32, 1.4);
  const browDep = atLeast(0.035, 0.15), browPer = atLeast(0.14, 0.7);
  const slitW = atLeast(0.05, 0.2);
  const crease = atLeast(0.05, 0.18);
  const beardDep = atLeast(0.1, 0.3), beardPer = atLeast(0.4, 1.3);
  const pupils = mpc > 2.0;
  const long = Q.beard === 'long';

  const eZyg = makeEll(4.8, -5.5, -0.9, 1.8, 1.5, 1.15, 0, 35);
  const eHood = makeEll(3.3, -7.6, 1.02, 1.75, 0.7, 0.38, 9, 20);
  const eAla = makeEll(1.12, -9.5, -4.42, 0.66, 0.95, 0.6, 0, -24);
  const eNos = makeEll(0.62, -9.95, -5.0, 0.3, 0.55, 0.24, 0, -16);
  const eConcha = (s, t, w, wt) => ellipsoid(s - 0.3, t + 0.5, w - wt - 0.12, 0.78, 1.15, 0.55);

  // ухо: локалне осе (s напред, t горе, w ка споља)
  const E0 = [6.55, 1.15, -2.1];
  const en = norm([1, -0.5, 0]);
  let ev = [0, 0.25, 1]; ev = norm(sub(ev, mul(en, dot(ev, en))));
  const eu = cross(en, ev);

  function face(x, y, z, ax) {
    // лобања
    let d = smin(ell(x, y, z, 0, 1.6, 3.6, 7.3, 8.6, 8.8), ell(x, y, z, 0, -2.0, 3.4, 6.9, 6.9, 7.8), 2.0);
    d = smin(d, ell(x, y, z, 0, 0.4, -3.0, 6.6, 6.0, 5.0), 2.0);
    // средина лица, доња вилица, брада, подбрадак, врат
    d = smin(d, ell(x, y, z, 0, -3.4, -2.2, 6.0, 5.3, 5.4), 2.0);
    d = smin(d, ell(x, y, z, 0, -3.4, -7.0, 5.4, 5.2, 3.7), 2.0);
    d = smin(d, tcap(ax, y, z, 5.2, -0.2, -7.4, 2.4, -7.0, -9.8, 1.3, 1.15), 1.6);
    d = smin(d, ell(x, y, z, 0, -7.9, -9.45, 2.9, 1.45, 1.6), 1.3);
    d = smin(d, ell(x, y, z, 0, -4.6, -9.6, 4.0, 3.2, 1.8), 1.5);
    d = smin(d, tcap(x, y, z, 0, 1.3, -7, 0, 1.8, -17, 5.4, 6.2), 2.0);
    // јагодице, образи, испод очију, мишићи око уста
    d = smin(d, eZyg(ax, y, z), 1.2);
    d = smin(d, ell(ax, y, z, 3.5, -6.4, -3.8, 2.4, 1.9, 2.5), 1.5);
    d = smin(d, ell(ax, y, z, 3.2, -6.6, -1.4, 2.2, 1.5, 1.1), 1.0);
    d = smin(d, ell(ax, y, z, 4.5, -4.6, -4.5, 2.1, 2.7, 2.7), 1.6);
    d = smin(d, ell(x, y, z, 0, -6.0, -6.3, 3.4, 3.3, 2.4), 1.2);
    // обрвни лук
    const ridge = Math.min(
      tcap(ax, y, z, 0, -8.25, 1.6, 2.8, -8.0, 2.0, 0.85, 0.82),
      tcap(ax, y, z, 2.8, -8.0, 2.0, 5.2, -6.3, 1.75, 0.82, 0.62));
    d = smin(d, ridge, 1.0);
    // очне дупље, јабучице, капци
    d = smax(d, -ell(ax, y, z, 3.15, -8.1, 0.1, 1.85, 1.35, 1.2), 0.6);
    d = smin(d, sphere(ax, y, z, 3.15, -6.85, 0, 1.2), 0.12);
    const ex = (ax - 3.15) / 1.2;
    const zl = 0.42 - 0.25 * ex * ex - 0.1 * ex;
    d = smin(d, smax(sphere(ax, y, z, 3.15, -6.85, 0, 1.32), zl - z, 0.1), 0.1);
    d = smin(d, eHood(ax, y, z), 0.6);
    d = smin(d, Math.min(
      tcap(ax, y, z, 1.95, -7.6, -0.35, 3.15, -7.98, -0.72, 0.12, 0.13),
      tcap(ax, y, z, 3.15, -7.98, -0.72, 4.35, -7.35, -0.32, 0.13, 0.1)), 0.25);
    d = smin(d, ell(ax, y, z, 3.25, -7.6, -1.15, 1.4, 0.55, 0.48), 0.35);
    if (pupils) d = smax(d, -sphere(ax, y, z, 3.15, -8.27, 0.02, 0.3), 0.06);
    // нос
    // уски раван хрбат, заобљен врх благо окренут надоле, крила не много широка
    let nose = ell(x, y, z, 0, -8.55, 0.4, 0.55, 0.62, 0.9);
    nose = smin(nose, tcap(x, y, z, 0, -8.45, 0.3, 0, -10.95, -3.3, 0.52, 0.6), 0.5);
    nose = smin(nose, ell(x, y, z, 0, -11.05, -4.1, 0.95, 0.92, 0.95), 0.6);
    nose = smin(nose, ell(x, y, z, 0, -10.2, -4.82, 0.45, 1.15, 0.36), 0.35);
    nose = smin(nose, tcap(ax, y, z, 0.32, -8.05, -0.2, 0.95, -9.7, -3.7, 0.5, 0.72), 0.5);
    nose = smin(nose, eAla(ax, y, z), 0.45);
    d = smin(d, nose, 0.3);
    d = smax(d, -eNos(ax, y, z), 0.12);
    // филтрум, усне
    d = smin(d, tcap(ax, y, z, 0.42, -8.95, -5.3, 0.48, -9.3, -6.05, 0.13, 0.14), 0.2);
    const ul = Math.min(
      tcap(ax, y, z, 0, -9.62, -6.36, 0.5, -9.66, -6.3, 0.4, 0.42),
      tcap(ax, y, z, 0.5, -9.66, -6.3, 1.55, -9.3, -6.5, 0.42, 0.36),
      tcap(ax, y, z, 1.55, -9.3, -6.5, 2.6, -8.5, -6.82, 0.36, 0.18));
    const ll = Math.min(
      tcap(ax, y, z, 0, -9.32, -7.22, 1.0, -9.22, -7.16, 0.62, 0.58),
      tcap(ax, y, z, 1.0, -9.22, -7.16, 1.9, -8.85, -7.0, 0.58, 0.4),
      tcap(ax, y, z, 1.9, -8.85, -6.98, 2.55, -8.45, -6.86, 0.38, 0.18));
    d = smin(d, ul, 0.25);
    d = smin(d, ll, 0.3);
    const tm = Math.min(1, ax / 2.65);
    const slit = ellipsoid(x, y - (-9.6 + 1.15 * tm * tm), z - (-6.74 - 0.12 * tm * tm), 2.72, 0.75, slitW);
    d = smax(d, -slit, slitW * 0.8);
    // бразде: носно-уснене и испод доње усне
    if (y < -6) {
      const nl = Math.min(tcap(ax, 0, z, 2.0, 0, -4.3, 2.85, 0, -6.3, 0, 0), tcap(ax, 0, z, 2.85, 0, -6.3, 3.1, 0, -7.8, 0, 0));
      if (nl < 0.45) d += crease * (1 - nl / 0.45) ** 2;
      const ml = tcap(ax, 0, z, 0, 0, -8.05, 1.4, 0, -7.9, 0, 0);
      if (ml < 0.5 && y < -7) d += crease * 1.3 * (1 - ml / 0.5) ** 2;
    }
    return d;
  }

  function hair(x, y, z, dS) {
    const phi = Math.abs(Math.atan2(x, -(y - 0.9)));
    const zh = lerpTab(HAIRLINE, phi);
    if (z < zh - 1) return 1;
    const top = clamp((z - 5.5) / 4, 0, 1);
    const th = 0.3 + 0.45 * top;
    let h = smax(dS - th, zh - z, 0.4);
    if (h < 0.4) {
      // прамење: на темену напред и у страну, са стране уназад и надоле
      const side = clamp((phi - 0.7) / 0.5, 0, 1) * (1 - top);
      const sTop = x * 0.87 + y * 0.5, aTop = -y * 0.87 + x * 0.5;
      const sSide = y * 0.87 + z * 0.5, aSide = y * 0.5 - z * 0.87;
      const s = sTop + (sSide - sTop) * side + 0.05 * Math.sin((aTop + (aSide - aTop) * side) * 1.1);
      h += hairDep * (0.5 + 0.5 * Math.cos(s * TAU / hairPer));
    }
    return h;
  }

  function brows(ax, y, z, dS) {
    if (y > -4.5 || z < 0.8 || z > 3.4) return 1;
    const f = Math.min(
      tcap(ax, 0, z, 1.0, 0, 1.82, 2.3, 0, 2.17, 0.47, 0.43),
      tcap(ax, 0, z, 2.3, 0, 2.17, 3.8, 0, 2.3, 0.43, 0.37),
      tcap(ax, 0, z, 3.8, 0, 2.3, 5.1, 0, 2.02, 0.37, 0.24),
      tcap(ax, 0, z, 5.1, 0, 2.02, 5.75, 0, 1.68, 0.24, 0.1));
    let b = smax(f, dS - 0.24, 0.16);
    if (b < 0.3) b += browDep * (0.5 + 0.5 * Math.cos((0.9 * z - 0.42 * ax) * TAU / browPer));
    return b;
  }

  function ear(ax, y, z) {
    const px = ax - E0[0], py = y - E0[1], pz = z - E0[2];
    const s = px * eu[0] + py * eu[1] + pz * eu[2];
    const t = px * ev[0] + py * ev[1] + pz * ev[2];
    const w = px * en[0] + py * en[1] + pz * en[2];
    const bd = hypot3(s, t, w) - 3.7;
    if (bd > 1) return bd;
    const rs = 1.5 + 0.22 * clamp(t / 3, -1, 1);
    const sc = s + 0.15;
    const e2 = (hypot2(sc / rs, t / 3.05) - 1) * Math.min(rs, 3.05) * 0.9;
    const wt = 0.85 + 0.55 * clamp(-sc / rs, 0, 1);
    let d = smax(e2, Math.abs(w - wt * 0.5) - wt * 0.5, 0.22);
    if (t > -1.9) d = smin(d, hypot2(e2 + 0.27, w - wt + 0.08) - 0.27, 0.12); // обод
    if (e2 > -0.85 && e2 < -0.3 && t > -1.4 && w > wt * 0.6) d += 0.12 * (1 - Math.abs(e2 + 0.57) / 0.28);
    d = smax(d, -eConcha(sc, t, w, wt), 0.15);
    d = smin(d, sphere(s, t, w, 1.2, -0.75, 0.5, 0.3), 0.15); // трагус
    return d;
  }

  function beard(x, y, z, ax, dS) {
    const zb = lerpTab(BEARDLINE, ax);
    let b = smax(dS - 0.95, z - zb, 0.35);
    b = smax(b, y - 1.6, 0.5);
    // прамен који пада на груди
    let hang = smin(ell(x, y, z, 0, -7.0, -12.4, 5.8, 3.4, 4.4), tcap(x, y, z, 0, -7.4, -14.5, 0, -6.4, -21.5, 4.2, 1.6), 2.2); // крај належе на стомак/груди
    b = smin(b, hang, 1.2);
    // бркови
    const m = Math.min(tcap(ax, y, z, 0.25, -9.95, -5.55, 1.6, -9.75, -6.1, 0.48, 0.42),
      tcap(ax, y, z, 1.6, -9.75, -6.1, 3.0, -8.9, -7.2, 0.42, 0.28));
    b = smin(b, m, 0.3);
    if (b < 0.4) {
      const u = Math.atan2(x, -(y + 2)) * 6.5;
      b += beardDep * (0.5 + 0.5 * Math.sin((u + 0.6 * Math.sin(z * 0.9)) * TAU / beardPer));
    }
    return b;
  }

  // цела глава у локалним cm
  function head(x, y, z) {
    const bd = hypot3(x, y + 1, z + 3) - 21;
    if (bd > 1) return bd;
    const ax = Math.abs(x);
    const dS = face(x, y, z, ax);
    let d = Math.min(dS, hair(x, y, z, dS), brows(ax, y, z, dS));
    d = smin(d, ear(ax, y, z), 0.45);
    if (long) d = smin(d, beard(x, y, z, ax, dS), 0.4);
    return d;
  }

  return { head, top: 13.2 };
}

// Постављање главе у свет модела: центар O, k јединица модела по cm, нагиб главе (степени, + = глава забачена уназад).
export function placeHead(fn, O, k, tilt = 0) {
  const c = Math.cos(tilt * Math.PI / 180), s = Math.sin(tilt * Math.PI / 180);
  return (x, y, z) => {
    const lx = (x - O[0]) / k, wy = (y - O[1]) / k, wz = (z - O[2]) / k;
    // ротација око X: позитиван нагиб спушта браду
    const ly = c * wy - s * wz, lz = s * wy + c * wz;
    return fn(lx, ly, lz) * k;
  };
}
