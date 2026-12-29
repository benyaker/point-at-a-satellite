"use strict";
// All the math for the camera view. Angles are degrees unless noted. Times are milliseconds (UTC).
const TAU = 2 * Math.PI, RAD = Math.PI / 180;
const MU = 398600.8, RE = 6378.135, XKE = 60 / Math.sqrt(RE ** 3 / MU);
const J2 = 0.001082616, J4 = -0.00000165597, J3OJ2 = -0.00000253881 / J2;
const mod = (a, n) => ((a % n) + n) % n;
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

// SGP4 for orbits with a period under 225 minutes. Same equations as satkit/orbit.py.
class Satellite {
  constructor(name, one, two) {
    const sum = l => [...l.slice(0, 68)].reduce((t, c) => t + (/\d/.test(c) ? +c : c === "-" ? 1 : 0), 0) % 10;
    if (one.length < 69 || two.length < 69 || sum(one) !== +one[68] || sum(two) !== +two[68] || one.slice(2, 7) !== two.slice(2, 7)) throw new Error("Bad orbit data");
    const exp = s => { s = s.trim(); if (!s) return 0; const neg = s[0] === "-" ? -1 : 1; s = s.replace(/^[+-]/, ""); return neg * Number("0." + s.slice(0, -2)) * 10 ** Number(s.slice(-2)); };
    this.id = one.slice(2, 7).trim(); this.name = name.trim().replace(/^0 /, "");
    const yy = +one.slice(18, 20);
    this.epoch = Date.UTC(yy + (yy >= 57 ? 1900 : 2000), 0, 1) + (+one.slice(20, 32) - 1) * 86400000;
    this.bstar = exp(one.slice(53, 61));
    this.i = two.slice(8, 16) * RAD; this.node = two.slice(17, 25) * RAD; this.argp = two.slice(34, 42) * RAD; this.m = two.slice(43, 51) * RAD;
    this.e = +("0." + two.slice(26, 33).trim()); const kozai = two.slice(52, 63) * TAU / 1440;
    if (![this.epoch, this.bstar, this.i, this.node, this.argp, this.m, this.e, kozai].every(Number.isFinite) || kozai <= 0) throw new Error("Bad orbit data");
    const e = this.e, b = this.bstar, ci = this.cosi = Math.cos(this.i), si = this.sini = Math.sin(this.i), c2 = ci * ci, c4 = c2 * c2, om = 1 - e * e, rt = Math.sqrt(om);
    const con41 = this.con41 = 3 * c2 - 1; this.x1mth2 = 1 - c2; this.x7thm1 = 7 * c2 - 1;
    const ak = (XKE / kozai) ** (2 / 3), d1 = 0.75 * J2 * con41 / (rt * om), d = d1 / ak ** 2, adel = ak * (1 - d * d - d * (1 / 3 + 134 * d * d / 81));
    const n = this.n = kozai / (1 + d1 / adel ** 2);
    if (TAU / n >= 225) throw new Error("High orbit");
    const ao = (XKE / n) ** (2 / 3), po = ao * om, rp = ao * (1 - e); this.simple = rp < 220 / RE + 1;
    const perigee = (rp - 1) * RE; let s = perigee < 98 ? 20 : perigee < 156 ? perigee - 78 : 78;
    const q = ((120 - s) / RE) ** 4; s = s / RE + 1;
    const tsi = 1 / (ao - s), eta = this.eta = ao * e * tsi, e2 = eta * eta, ee = e * eta, psi = Math.abs(1 - e2), coef = q * tsi ** 4, coef1 = coef / psi ** 3.5;
    const cc2 = coef1 * n * (ao * (1 + 1.5 * e2 + ee * (4 + e2)) + 0.375 * J2 * tsi / psi * con41 * (8 + 3 * e2 * (8 + e2)));
    const cc1 = this.cc1 = b * cc2, cc3 = e > 1e-4 ? -2 * coef * tsi * J3OJ2 * n * si / e : 0;
    this.cc4 = 2 * n * coef1 * ao * om * (eta * (2 + 0.5 * e2) + e * (0.5 + 2 * e2) - J2 * tsi / (ao * psi) * (-3 * con41 * (1 - 2 * ee + e2 * (1.5 - 0.5 * ee)) + 0.75 * this.x1mth2 * (2 * e2 - ee * (1 + e2)) * Math.cos(2 * this.argp)));
    this.cc5 = 2 * coef1 * ao * om * (1 + 2.75 * (e2 + ee) + ee * e2);
    const p2 = 1 / po ** 2, t1 = 1.5 * J2 * p2 * n, t2 = 0.5 * t1 * J2 * p2, t3 = -0.46875 * J4 * p2 * p2 * n;
    this.mdot = n + 0.5 * t1 * rt * con41 + 0.0625 * t2 * rt * (13 - 78 * c2 + 137 * c4);
    this.argpdot = -0.5 * t1 * (1 - 5 * c2) + 0.0625 * t2 * (7 - 114 * c2 + 395 * c4) + t3 * (3 - 36 * c2 + 49 * c4);
    const xh = -t1 * ci; this.nodedot = xh + (0.5 * t2 * (4 - 19 * c2) + 2 * t3 * (3 - 7 * c2)) * ci;
    this.omgcof = b * cc3 * Math.cos(this.argp); this.xmcof = e > 1e-4 ? -2 / 3 * coef * b / ee : 0; this.nodecf = 3.5 * om * xh * cc1; this.t2 = 1.5 * cc1;
    this.xlcof = -0.25 * J3OJ2 * si * (3 + 5 * ci) / (Math.abs(1 + ci) > 1.5e-12 ? 1 + ci : 1.5e-12); this.aycof = -0.5 * J3OJ2 * si;
    this.delmo = (1 + eta * Math.cos(this.m)) ** 3;
    const cs = cc1 * cc1; this.d2 = 4 * ao * tsi * cs; const t = this.d2 * tsi * cc1 / 3; this.d3 = (17 * ao + s) * t; this.d4 = 0.5 * t * ao * tsi * (221 * ao + 31 * s) * cc1;
    this.t3 = this.d2 + 2 * cs; this.t4 = 0.25 * (3 * this.d3 + cc1 * (12 * this.d2 + 10 * cs)); this.t5 = 0.2 * (3 * this.d4 + 12 * cc1 * this.d3 + 6 * this.d2 ** 2 + 15 * cs * (2 * this.d2 + cs));
  }
  position(ms) { // TEME, km
    const t = (ms - this.epoch) / 60000, mdf = this.m + this.mdot * t;
    let argp = this.argp + this.argpdot * t, node = this.node + this.nodedot * t + this.nodecf * t * t, m = mdf;
    let ta = 1 - this.cc1 * t, te = this.bstar * this.cc4 * t, tl = this.t2 * t * t;
    if (!this.simple) {
      const shift = this.omgcof * t + this.xmcof * ((1 + this.eta * Math.cos(mdf)) ** 3 - this.delmo); m += shift; argp -= shift;
      ta -= this.d2 * t ** 2 + this.d3 * t ** 3 + this.d4 * t ** 4; te += this.bstar * this.cc5 * (Math.sin(m) - Math.sin(this.m)); tl += this.t3 * t ** 3 + t ** 4 * (this.t4 + t * this.t5);
    }
    const a = (XKE / this.n) ** (2 / 3) * ta * ta, e = Math.max(this.e - te, 1e-6);
    if (!(e < 1 && a >= 0.95)) return null;
    m += this.n * tl;
    const axn = e * Math.cos(argp), k = 1 / (a * (1 - e * e)), ayn = e * Math.sin(argp) + k * this.aycof, u = mod(m + argp + k * this.xlcof * axn, TAU);
    let eo = u;
    for (let i = 0; i < 10; i++) { const s = Math.sin(eo), c = Math.cos(eo), step = Math.max(-0.95, Math.min(0.95, (u - ayn * c + axn * s - eo) / (1 - c * axn - s * ayn))); eo += step; if (Math.abs(step) < 1e-12) break; }
    const s = Math.sin(eo), c = Math.cos(eo), ecose = axn * c + ayn * s, esine = axn * s - ayn * c, el2 = axn ** 2 + ayn ** 2, pl = a * (1 - el2), rl = a * (1 - ecose), beta = Math.sqrt(1 - el2), kk = esine / (1 + beta);
    const su = a / rl * (s - ayn - axn * kk), cu = a / rl * (c - axn + ayn * kk), s2 = 2 * su * cu, c2 = 1 - 2 * su * su, t1 = 0.5 * J2 / pl, t2 = t1 / pl;
    const r = (rl * (1 - 1.5 * t2 * beta * this.con41) + 0.5 * t1 * this.x1mth2 * c2) * RE, ang = Math.atan2(su, cu) - 0.25 * t2 * this.x7thm1 * s2;
    node += 1.5 * t2 * this.cosi * s2; const inc = this.i + 1.5 * t2 * this.cosi * this.sini * c2;
    const sn = Math.sin(node), cn = Math.cos(node), sI = Math.sin(inc), cI = Math.cos(inc), sa = Math.sin(ang), ca = Math.cos(ang);
    return [r * (-sn * cI * sa + cn * ca), r * (cn * cI * sa + sn * ca), r * sI * sa];
  }
}

function parseTles(text) {
  const lines = text.split(/\r?\n/).filter(l => l.trim()), sats = []; let skipped = 0;
  for (let i = 0; i + 2 < lines.length; i += 3) try { sats.push(new Satellite(lines[i], lines[i + 1].trimEnd(), lines[i + 2].trimEnd())); } catch { skipped++; }
  return { sats, skipped };
}

const days2000 = ms => ms / 86400000 - 10957.5;
function gmst(ms) { // radians
  const t = days2000(ms) / 36525;
  return mod((67310.54841 + (876600 * 3600 + 8640184.812866) * t + 0.093104 * t * t - 6.2e-6 * t ** 3) / 240 * RAD, TAU);
}
// Direction from a place on the ground to a point in space: unit vector [east, north, up] and distance
function direction(pos, ms, lat, lon) {
  const g = gmst(ms), la = lat * RAD, lo = lon * RAD, e2 = 0.00669437999014, n = 6378.137 / Math.sqrt(1 - e2 * Math.sin(la) ** 2);
  const dx = pos[0] * Math.cos(g) + pos[1] * Math.sin(g) - n * Math.cos(la) * Math.cos(lo), dy = -pos[0] * Math.sin(g) + pos[1] * Math.cos(g) - n * Math.cos(la) * Math.sin(lo), dz = pos[2] - n * (1 - e2) * Math.sin(la);
  const km = Math.hypot(dx, dy, dz);
  return { km, v: [(-Math.sin(lo) * dx + Math.cos(lo) * dy) / km, (-Math.sin(la) * Math.cos(lo) * dx - Math.sin(la) * Math.sin(lo) * dy + Math.cos(la) * dz) / km, (Math.cos(la) * Math.cos(lo) * dx + Math.cos(la) * Math.sin(lo) * dy + Math.sin(la) * dz) / km] };
}
const azOf = v => mod(Math.atan2(v[0], v[1]) / RAD, 360), elOf = v => Math.asin(Math.max(-1, Math.min(1, v[2]))) / RAD;
const vecOf = (az, el) => [Math.sin(az * RAD) * Math.cos(el * RAD), Math.cos(az * RAD) * Math.cos(el * RAD), Math.sin(el * RAD)];
const angleBetween = (a, b) => Math.acos(Math.max(-1, Math.min(1, dot(a, b)))) / RAD;

function eclipticToSky(lon, lat, km, d) {
  const l = lon * RAD, b = lat * RAD, t = (23.439 - 0.00000036 * d) * RAD, x = Math.cos(b) * Math.cos(l), y = Math.cos(b) * Math.sin(l), z = Math.sin(b);
  return [km * x, km * (y * Math.cos(t) - z * Math.sin(t)), km * (y * Math.sin(t) + z * Math.cos(t))];
}
function sunPosition(ms) {
  const d = days2000(ms), g = (357.529 + 0.98560028 * d) * RAD;
  return eclipticToSky(280.459 + 0.98564736 * d + 1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g), 0, 149597870, d);
}
function moonEcliptic(ms) { // main terms, good to a few tenths of a degree
  const d = days2000(ms), s = x => Math.sin(x * RAD), c = x => Math.cos(x * RAD);
  const L = 218.3165 + 13.17639648 * d, D = 297.8502 + 12.19074912 * d, S = 357.5291 + 0.98560028 * d, M = 134.9634 + 13.06499295 * d, F = 93.2721 + 13.22935024 * d;
  return { d, lon: mod(L + 6.289 * s(M) + 1.274 * s(2 * D - M) + 0.658 * s(2 * D) + 0.214 * s(2 * M) - 0.185 * s(S) - 0.114 * s(2 * F) + 0.059 * s(2 * D - 2 * M) + 0.057 * s(2 * D - S - M) + 0.053 * s(2 * D + M), 360),
    lat: 5.128 * s(F) + 0.281 * s(M + F) + 0.278 * s(M - F) + 0.173 * s(2 * D - F), km: 385001 - 20905 * c(M) - 3699 * c(2 * D - M) - 2956 * c(2 * D) - 570 * c(2 * M) };
}
function moonPosition(ms) { const m = moonEcliptic(ms); return eclipticToSky(m.lon, m.lat, m.km, m.d); }
function isSunlit(pos, sun) {
  const u = Math.hypot(...sun), along = dot(pos, sun) / u;
  return along > 0 || Math.sqrt(Math.max(0, dot(pos, pos) - along * along)) > 6378.137;
}

// World Magnetic Model 2025, terms to degree 8: n, m, g, h, yearly change in g, yearly change in h
const WMM = `1 0 -29351.8 0 12 0|1 1 -1410.8 4545.4 9.7 -21.5|2 0 -2556.6 0 -11.6 0|2 1 2951.1 -3133.6 -5.2 -27.7|2 2 1649.3 -815.1 -8 -12.1|3 0 1361 0 -1.3 0|3 1 -2404.1 -56.6 -4.2 4|3 2 1243.8 237.5 .4 -.3|3 3 453.6 -549.5 -15.6 -4.1|4 0 895 0 -1.6 0|4 1 799.5 278.6 -2.4 -1.1|4 2 55.7 -133.9 -6 4.1|4 3 -281.1 212 5.6 1.6|4 4 12.1 -375.6 -7 -4.4|5 0 -233.2 0 .6 0|5 1 368.9 45.4 1.4 -.5|5 2 187.2 220.2 0 2.2|5 3 -138.7 -122.9 .6 .4|5 4 -142 43 2.2 1.7|5 5 20.9 106.1 .9 1.9|6 0 64.4 0 -.2 0|6 1 63.8 -18.4 -.4 .3|6 2 76.9 16.8 .9 -1.6|6 3 -115.7 48.8 1.2 -.4|6 4 -40.9 -59.8 -.9 .9|6 5 14.9 10.9 .3 .7|6 6 -60.7 72.7 .9 .9|7 0 79.5 0 0 0|7 1 -77 -48.9 -.1 .6|7 2 -8.8 -14.4 -.1 .5|7 3 59.3 -1 .5 -.8|7 4 15.8 23.4 -.1 0|7 5 2.5 -7.4 -.8 -1|7 6 -11.1 -25.1 -.8 .6|7 7 14.2 -2.3 .8 -.2|8 0 23.2 0 -.1 0|8 1 10.8 7.1 .2 -.2|8 2 -17.5 -12.6 0 .5|8 3 2 11.4 .5 -.4|8 4 -21.7 -9.7 -.1 .4|8 5 16.9 12.7 .3 -.5|8 6 15 .7 .2 -.6|8 7 -16.8 -5.2 0 .3|8 8 .9 3.9 .2 .2`.split("|").map(r => r.split(" ").map(Number));
function declination(lat, lon, year, km = 0) { // degrees that magnetic north is east of true north
  lat = Math.max(-89.99, Math.min(89.99, lat));
  const la = lat * RAD, lo = lon * RAD, e2 = 0.00669437999014, N = 6378.137 / Math.sqrt(1 - e2 * Math.sin(la) ** 2);
  const p = (N + km) * Math.cos(la), z = (N * (1 - e2) + km) * Math.sin(la), r = Math.hypot(p, z), ct = z / r, st = p / r;
  // Schmidt functions P and their slope with colatitude
  const P = [[1]], Q = [[0]];
  for (let n = 1; n <= 8; n++) { P[n] = []; Q[n] = [];
    for (let m = 0; m <= n; m++) {
      if (m === n) { const k = n === 1 ? 1 : Math.sqrt(1 - 1 / (2 * n)); P[n][n] = k * st * P[n - 1][n - 1]; Q[n][n] = k * (st * Q[n - 1][n - 1] + ct * P[n - 1][n - 1]); }
      else { const k = Math.sqrt(n * n - m * m), j = n - 1 > m ? Math.sqrt((n - 1) ** 2 - m * m) : 0, P2 = j ? P[n - 2][m] : 0, Q2 = j ? Q[n - 2][m] : 0;
        P[n][m] = ((2 * n - 1) * ct * P[n - 1][m] - j * P2) / k; Q[n][m] = ((2 * n - 1) * (ct * Q[n - 1][m] - st * P[n - 1][m]) - j * Q2) / k; }
    } }
  let X = 0, Y = 0, Z = 0; const dt = year - 2025;
  for (const [n, m, g0, h0, gd, hd] of WMM) {
    const g = g0 + gd * dt, h = h0 + hd * dt, f = (6371.2 / r) ** (n + 2), c = Math.cos(m * lo), s = Math.sin(m * lo);
    X += f * (g * c + h * s) * Q[n][m]; Y += f * m * (g * s - h * c) * P[n][m] / st; Z -= f * (n + 1) * (g * c + h * s) * P[n][m];
  }
  const tilt = Math.atan2(z, p) - la;
  return Math.atan2(Y, X * Math.cos(tilt) - Z * Math.sin(tilt)) / RAD;
}

// Where the back camera points, from the phone's own angles. Vectors are [east, north, up].
function cameraAxes(alpha, beta, gamma, screenAngle) {
  const [a, b, c, s] = [alpha, beta, gamma, screenAngle].map(x => x * RAD), sA = Math.sin(a), cA = Math.cos(a), sB = Math.sin(b), cB = Math.cos(b), sG = Math.sin(c), cG = Math.cos(c);
  const x = [cA * cG - sA * sB * sG, cG * sA + cA * sB * sG, -cB * sG], y = [-cB * sA, cA * cB, sB], z = [cA * sG + cG * sA * sB, sA * sG - cA * cG * sB, cB * cG];
  return { fwd: z.map(v => -v), right: x.map((v, i) => v * Math.cos(s) - y[i] * Math.sin(s)), up: x.map((v, i) => v * Math.sin(s) + y[i] * Math.cos(s)) };
}
function lookAxes(az, el) {
  const a = az * RAD, e = el * RAD;
  return { fwd: vecOf(az, el), right: [Math.cos(a), -Math.sin(a), 0], up: [-Math.sin(a) * Math.sin(e), -Math.cos(a) * Math.sin(e), Math.cos(e)] };
}
// Compass direction of the view. Looking steeply up or down, use the top of the phone, like a compass lying on a table.
function headingOf(ax) {
  return azOf(Math.abs(ax.fwd[2]) < 0.7 ? ax.fwd : ax.up.map(v => ax.fwd[2] > 0 ? -v : v));
}
function kindOf(name) { // which drawing suits this object
  if (/\(debris\)|\bDEB\b/.test(name)) return "debris";
  if (/rocket stage|R\/B|^ATLAS CENTAUR/.test(name)) return "rocket";
  if (/^(ISS|POISK)\b/.test(name)) return "iss";
  if (/^(CSS|TIANHE|TIANGONG)\b/.test(name)) return "tiangong";
  return /^HST\b/.test(name) ? "hubble" : "satellite";
}
// Pictures on Wikimedia Commons, each checked by eye: names it fits, file, what it is, credit
const PICTURES = [
  [/^ISS \(ZARYA\)/, "The station pictured from the SpaceX Crew Dragon 5.jpg", "Photo of the whole space station", "NASA, public domain"],
  [/^ISS \(NAUKA\)/, "Nauka Module as seen from Cupola during VKD-51 spacewalk.jpg", "Photo of this part of the space station", "NASA, public domain"],
  [/^HST$/, "Hubble 2009 close-up 2.jpg", "Photo of the Hubble Space Telescope", "NASA, public domain"],
  [/^PROGRESS/, "Progress spacecraft.jpg", "Photo of another Progress cargo ship", "NASA, public domain"],
  [/^TIANZHOU/, "Tianzhou Cargo Spaceship.jpg", "Photo of another Tianzhou cargo ship, before launch", "China News Service, CC BY 4.0"],
  [/^CSS\b/, "Chinese Tiangong Space Station.jpg", "Computer image of the whole Tiangong space station", "Shujianyang, CC BY-SA 4.0"],
  [/^ENVISAT$/, "Envisatmod.jpg", "Photo of a full-size model", "abrev, public domain"],
  [/^ERS-1$/, "ERS 2.jpg", "Photo of a full-size model of its twin, ERS-2", "Poppy, CC BY-SA 3.0"],
  [/^SAOCOM/, "SAOCOMPLO2.jpg", "Photo of a model", "Pablo de León, public domain"],
  [/^TERRA$/, "Terra spacecraft model.png", "Computer image", "NASA, public domain"],
  [/^AQUA$/, "Aqua spacecraft model.png", "Computer image", "NASA, public domain"],
  [/^SEASAT/, "Seasat.jpg", "Artist's picture", "NASA/JPL, public domain"],
  [/^NOAA 20/, "JPSS-1.jpg", "Artist's picture", "NOAA, public domain"],
  [/^NOAA 21/, "Artist's rendering of NOAA-21.png", "Artist's picture", "NOAA, public domain"],
  [/^OKEAN-O$/, "Ocean-O.jpg", "Artist's picture", "State Space Agency of Ukraine, CC BY 4.0"],
  [/^ASTRO-H/, "Astro-H schema (en).png", "Labeled diagram", "NASA, public domain"],
  [/^XRISM/, "XRISM in a nutshell (cropped).png", "Diagram", "ESA, CC BY-SA 3.0 IGO"],
  [/^HXMT/, "HXMT rendering.jpg", "Computer image", "Institute of High Energy Physics, CAS, CC BY 4.0"],
  [/^MIDORI II/, "Adeos2.jpg", "Artist's picture", "NASA/JPL, public domain"],
  [/^SENTINEL-3/, "Sentinel-3 spacecraft model.svg", "Computer image", "SkywalkerPL, CC BY 4.0"],
  [/^METOP-SGA/, "MetOp Second Generation A-type satellite ESA511182.jpg", "Computer image", "European Space Agency, CC BY-SA 3.0 IGO"],
  [/^BIOMASS$/, "ESA Biomass Satellite seeing wood through trees.png", "Artist's picture", "ESA/ATG Medialab, CC BY-SA 3.0 IGO"],
  [/^CYGFM/, "CYGNSS concept art.jpeg", "Artist's picture of this set of satellites", "NASA, public domain"],
  [/^SWISSCUBE$/, "SwissCube EPFL.jpg", "Photo", "EPFL Space Center"],
  [/^POISK/, "STS-129 ISS-21 Poisk.jpg", "Photo of this part of the space station", "NASA, public domain"],
  [/^SZ-/, "Shenzhou spacecraft ground test.png", "Photo of another Shenzhou spacecraft, before launch", "China News Service, CC BY 4.0"],
  [/^ALOS \(DAICHI\)/, "JAXA advanced land observing satelite.jpg", "Photo", "Polimerek, CC BY-SA 3.0"],
  [/^ACS3$/, "ACS3 solar sail fully unfurled.png", "Artist's picture with its sail open", "NASA, public domain"],
  [/^ORBVIEW 2/, "OrbView-2 Satellite.jpg", "Artist's picture", "NASA, public domain"],
  [/^KORONAS-FOTON/, "Coronas-photon.png", "Computer image", "Alexey Kochemasov, CC0"],
  [/^OAO 2$/, "Orbiting Astronomical Observatory 2.jpg", "Photo before launch", "NASA, public domain"],
  [/^HELIOS 1B/, "Helios-1 sat.gif", "Artist's picture of this type of satellite", "public domain"],
  [/^RESURS-DK/, "Resurs-DK.gif", "Diagram", "HyPeRzOnD, CC BY-SA 2.5"],
  [/^METEOR-M/, "Meteor-M 2.jpeg", "Computer image of this type of satellite", "El Salvador, CC0"],
  [/^FUNCUBE-1/, "FUNcube-1.jpg", "Photo before launch", "Wouter Weggelaar, CC BY 3.0"],
  [/^SPACEMOBILE-/, "BlueWalker 3 imaged from the ground (ann23034b).jpg", "Photo from the ground of BlueWalker 3, an earlier test satellite from the same company", "M. Tzukran, CC BY 4.0"],
];
// Used rocket stages: a picture of the whole rocket
const ROCKETS = [
  [/^SL-16/, "Zenit-2 rocket ready for launch.jpg", "Photo of a Zenit-2 rocket", "public domain"],
  [/^SL-14/, "Циклон-3 і 8К99.JPG", "Photo of a model Tsyklon-3 rocket, shown beside another rocket", "Pavlo1, CC BY-SA 4.0"],
  [/^SL-8/, "Cosmos3M.jpg", "Photo of a Kosmos-3M rocket on display", "Trash777, CC BY-SA 4.0"],
  [/^SL-3/, "Vostok-2M (8A292M) in Korolyov, Moscow Oblast.jpg", "Photo of a full-size model Vostok-2M rocket", "Dmitry Ivanov, CC BY-SA 4.0"],
  [/^SL-4/, "Soyuz TM-31 launch.jpg", "Photo of a Soyuz rocket", "NASA, public domain"],
  [/^SL-12/, "Mars 96 Proton.jpg", "Photo of a Proton rocket", "public domain"],
  [/^CZ-4B/, "HXMT launch 02 (cropped).jpg", "Photo of a Long March 4B rocket", "Institute of High Energy Physics, CAS, CC BY 4.0"],
  [/^CZ-4C/, "CZ-4C rendering.jpg", "Computer image of a Long March 4C rocket", "Shujianyang, CC BY-SA 4.0"],
  [/^CZ-2C/, "CZ-2C rendering (cropped).jpg", "Computer image of Long March 2C rockets", "Shujianyang, CC BY-SA 4.0"],
  [/^CZ-2D/, "CZ-2D rendering (cropped).jpg", "Computer image of a Long March 2D rocket", "Shujianyang, CC BY-SA 4.0"],
  [/^CZ-8/, "Tianjin Launch Vehicle Base Long March 8 03.png", "Photo of a Long March 8 rocket being built", "China News Service, CC BY 3.0"],
  [/^H-2A/, "H IIA No. F23 with GPM on its way to the launchpad.jpg", "Photo of an H-IIA rocket", "NASA/Bill Ingalls, public domain"],
  [/ARIANE 4/, "Ariane42P rocket.png", "Photo of an Ariane 4 rocket", "NASA, public domain"],
  [/^ARIANE 5/, "Ariane 5 with James Webb Space Telescope Prelaunch (51773093465).jpg", "Photo of an Ariane 5 rocket", "NASA/Chris Gunn, public domain"],
  [/^TITAN 4B/, "Titan4B on Launch Complex 40.jpg", "Photo of a Titan IVB rocket", "NASA, public domain"],
  [/^ATLAS CENTAUR/, "Surveyor 1 launch.jpg", "Photo of an Atlas-Centaur rocket", "NASA, public domain"],
  [/^THOR AGENA/, "Thor Agena B with Discoverer 37 on launch pad (Jan. 13 1962).jpg", "Photo of a Thor-Agena rocket, a slightly earlier version", "public domain"],
  [/^DELTA 2/, "Kepler mission Delta II liftoff.jpg", "Photo of a Delta II rocket", "NASA, public domain"],
  [/^GSLV/, "GSLV ROCKET.JPG", "Photo of a model GSLV rocket", "Kalyan Shah, CC BY-SA 3.0"],
];
function pictureOf(name) {
  if (/\(debris\)/.test(name)) return null;
  const rocket = kindOf(name) === "rocket", p = (rocket ? ROCKETS : PICTURES).find(x => x[0].test(name));
  return p ? { src: "https://commons.wikimedia.org/wiki/Special:FilePath/" + encodeURIComponent(p[1]) + "?width=500", page: "https://commons.wikimedia.org/wiki/File:" + encodeURIComponent(p[1].replace(/ /g, "_")), what: p[2] + (rocket ? ". Only a used piece of a rocket like this is up there" : ""), credit: p[3] } : null;
}
// Signal at the ground, assuming the satellite sends equally in all directions and the antenna is a perfect, matched one that receives equally from all directions.
const LIGHT = 299792.458; // km/s
function signalOf(sat, ms, lat, lon, hz, watts) {
  const at = t => { const p = sat.position(t); return p && direction(p, t, lat, lon); }, now = at(ms), a = at(ms - 500), b = at(ms + 500);
  if (!now || !a || !b) return null;
  const rate = b.km - a.km, received = watts * (LIGHT / hz / (4 * Math.PI * now.km)) ** 2; // km/s, watts
  return { km: now.km, el: elOf(now.v), rate, shift: -rate / LIGHT * hz, dbm: 10 * Math.log10(received * 1000), volts: Math.sqrt(received * 50) };
}
function strongest(sat, ms, lat, lon, hz, watts) { // best moment from now until it sets
  let best = null;
  for (let t = ms; t < ms + 7200000; t += 10000) { const s = signalOf(sat, t, lat, lon, hz, watts); if (!s || s.el <= 0) break; if (!best || s.volts > best.volts) best = { ...s, when: t }; }
  return best;
}
function voltText(v) { const [n, u] = v >= 1e-3 ? [v * 1e3, "mV"] : v >= 1e-6 ? [v * 1e6, "µV"] : [v * 1e9, "nV"]; return `${n >= 100 ? n.toFixed(0) : n >= 10 ? n.toFixed(1) : n.toFixed(2)} ${u}`; }
function roundUp(v) { const p = 10 ** Math.floor(Math.log10(v)); return [1, 2, 5, 10].map(k => k * p).find(x => x >= v * 0.999999); } // 1, 2, 5 steps, like an oscilloscope
function turnAxes(ax, clockwise) {
  const c = Math.cos(clockwise * RAD), s = Math.sin(clockwise * RAD), t = v => [v[0] * c + v[1] * s, v[1] * c - v[0] * s, v[2]];
  return { fwd: t(ax.fwd), right: t(ax.right), up: t(ax.up) };
}
