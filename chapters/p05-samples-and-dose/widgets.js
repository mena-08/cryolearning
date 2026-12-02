/* Primer P5 - Samples, ice and the dose budget: interactives.
   Each CX.widget(...) below fills the <div id="wp05-..."> of the same name in index.html.

   Colour key used throughout this chapter:
     T.ac   water and vitreous ice          T.ac2  protein, the particles
     T.ac3  the good outcome, the exposure  T.ac4  damage: crystalline ice, lost energy, the ion beam
     T.ac5  hardware: grid, support film, tools, stain
   Electrons that have lost no energy are drawn in the text colour T.tx. */
(function () {
"use strict";
const S = CXS, TAU = S.TAU;
const MFP = 350;                                   /* inelastic mean free path in vitreous ice at 300 kV, nm */
/* critical exposure at spatial frequency k (1/angstrom), in e/A^2: Grant & Grigorieff 2015, as in chapter 7 */
const NCRIT = k => 0.245 * Math.pow(k, -1.665) + 2.81;

/* deterministic pseudo-random number in [0,1) from up to three integers */
function hash(i, j, k) {
  let h = Math.imul(i | 0, 374761393) ^ Math.imul(j | 0, 668265263) ^ Math.imul((k | 0) + 11, 1274126177);
  h = Math.imul(h ^ (h >>> 13), 1103515245); h ^= h >>> 16;
  return (h >>> 0) / 4294967296;
}
function fmtTime(s) {
  const f = x => Number(x.toPrecision(2));
  if (s < 1e-6) return f(s * 1e9) + ' ns';
  if (s < 1e-3) return f(s * 1e6) + ' \u00b5s';
  if (s < 1) return f(s * 1e3) + ' ms';
  return f(s) + ' s';
}
function fmtLen(um) {                                /* a length given in micrometres */
  if (um >= 1000) return Number((um / 1000).toPrecision(2)) + ' mm';
  if (um >= 1) return Number(um.toPrecision(2)) + ' \u00b5m';
  if (um >= 0.001) return Number((um * 1000).toPrecision(2)) + ' nm';
  return Number((um * 1e4).toPrecision(2)) + ' \u00c5';
}
const pct = x => (x * 100).toFixed(x < 0.0995 ? 1 : 0) + ' %';

/* Apoferritin as a specimen (shared by the stain and the dose widgets): density above the solvent level,
   a soft envelope at the 20 A grain of a stain, and tp = angstrom of protein in each column of the projection. */
const APO_SOLV = 44;                                /* display segmentation threshold, not a physical density */
let APO = null, apoTried = false;
function apoModel() {
  if (apoTried) return APO; apoTried = true;
  const vol = CXV.map('apoferritin_overview'); if (!vol) return null;
  const n = vol.n, a = vol.apix, N3 = n * n * n, d = vol.data;
  const p = new Float32Array(N3);
  for (let i = 0; i < N3; i++) p[i] = Math.max(0, d[i] - APO_SOLV);            /* density above the solvent level */
  /* the stain cannot follow detail finer than its own grain: the envelope it sees is the 20 A shape */
  const lp = new CXV.Volume(p, n, a).lowpass(20).data;
  let lmax = 0; for (let i = 0; i < N3; i++) if (lp[i] > lmax) lmax = lp[i];
  /* soft envelope: 0 outside, 1 well inside the 20 A shape */
  const env = new Float32Array(N3); let sum = 0, cnt = 0, zs = 0;
  for (let i = 0; i < N3; i++) {
    env[i] = CX.clamp((lp[i] / lmax - 0.16) / 0.22, 0, 1);
    if (env[i] > 0.5) { sum += p[i]; cnt++; const z = (i / (n * n)) | 0; if (z + 1 > zs) zs = z + 1; }
  }
  const dref = sum / cnt, tp = new Float32Array(n * n);
  for (let z = 0; z < n; z++) for (let i = 0; i < n * n; i++) tp[i] += a * p[z * n * n + i] / dref;   /* angstrom of protein per column */
  const phase = CXV.toPhase(tp, 0.1, 0);
  /* Equivalent protein path from sigma * deltaV * t, deltaV = 3.4 V; chapter 6, example 6.1.
     The stain envelope is deliberately a coarse geometric mask, not an atomic model. */
  for (let i = 0; i < tp.length; i++) tp[i] = phase[i] / (6.53e-4 * 3.4);
  return (APO = { n: n, a: a, p: p, env: env, zs: zs, dref: dref, tp: tp, phase: phase });
}

/* ====================================================================== */
/* 1. Negative stain versus vitreous ice                                  */
/* ====================================================================== */
(function () {
  /* Chapter 12, example 12.12: aperture-loss coefficients at 300 kV, 10 mrad.
     w=1 makes expose's transfer cos(chi): the pure-amplitude, not weak-phase, limit.
     Convert the exponential intensity transmission into half its relative deficit;
     this retains its strong scattering contrast but linearises propagation. */
  const NSP = 1.308e-4, NSS = 5.93e-4, PAD = 6, XS = [];
  let cached = null, cacheKey = '';
  function images(M, v) {
    const key = [v.depth, v.ld, v.noise, v.again].join('|');
    if (key === cacheKey) return cached;
    const n = M.n, a = M.a, NN = n * n, dose = Math.pow(10, v.ld), z0 = M.zs - v.depth / a;
    const ts = new Float32Array(NN);
    ts.fill(Math.max(0, -z0) * a);                    /* stain above the finite map box */
    for (let z = Math.max(0, Math.floor(z0)); z < M.zs; z++) {
      const wgt = Math.min(1, z + 1 - z0) * a;
      for (let i = 0; i < NN; i++) ts[i] += wgt * (1 - M.env[z * NN + i]);
    }
    const absorb = new Float32Array(NN); let mean = 0;
    for (let i = 0; i < NN; i++) { absorb[i] = Math.exp(-NSS * ts[i] - NSP * M.tp[i]); mean += absorb[i]; }
    mean /= NN;
    for (let i = 0; i < NN; i++) absorb[i] = 0.5 * (1 - absorb[i] / mean);
    const so = { kv: 300, defocus: 0, cs: 2.7, w: 1 }, io = { kv: 300, defocus: 1.5, cs: 2.7, w: 0.07 };
    const Ist = CXV.expose(absorb, n, a, so), Iice = CXV.expose(M.phase, n, a, io);
    for (let i = 0; i < NN; i++) Ist[i] *= mean;
    const recordedS = v.noise ? CXV.expose(absorb, n, a, Object.assign({}, so, { dose: dose * mean, rng: CX.rng(71 + v.again * 131) })) : Ist;
    const recordedI = v.noise ? CXV.expose(M.phase, n, a, Object.assign({}, io, { dose: dose, rng: CX.rng(72 + v.again * 131) })) : Iice;
    const m = n + 2 * PAD, sideS = new Float32Array(m * m).fill(1), sideI = new Float32Array(m * m).fill(0.7), y = n >> 1;
    for (let z = Math.max(0, Math.ceil(z0)); z < M.zs; z++) for (let x = 0; x < m; x++) sideS[(z + PAD - 2) * m + x] = 0.04;
    for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
      const i = (z * n + y) * n + x, occ = Math.min(1.6, M.p[i] / M.dref), k = (z + PAD - 2) * m + x + PAD, e = M.env[i];
      sideI[k] = 0.7 - 0.14 * occ;
      sideS[k] = sideS[k] * (1 - e) + (0.86 - 0.14 * occ) * e;
    }
    for (let z = M.zs; z < M.zs + 3; z++) for (let x = 0; x < m; x++) sideS[(z + PAD - 2) * m + x] = 0.45;
    cacheKey = key;
    return (cached = { Ist, Iice, recordedS, recordedI, sideS, sideI, z0 });
  }
  CX.widget('wp05-stain', {
    primary: ['depth', 'again'],
    title: 'The same particle in stain and in ice',
    caption: 'Left: apoferritin dried in a layer of uranium salt. Middle: the same molecule in vitreous ice. Top: side views. ' +
             'Bottom: simulated recorded images. Ice uses phase contrast at 1.5 µm underfocus; stain uses aperture contrast near focus. Both receive the same incident exposure.',
    width: 880, height: 470,
    controls: [
      { id: 'depth', label: 'Stain depth', min: 20, max: 140, step: 5, value: 80, unit: '\u00c5' },
      { id: 'ld', label: 'Dose', min: 0, max: 2, step: 0.05, value: 1.3, fmt: x => { const v = Math.pow(10, x); return v < 10 ? v.toFixed(1) : v.toFixed(0); }, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'noise', type: 'check', label: 'Shot noise', value: true },
      { id: 'again', type: 'button', label: 'New noise' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), M = apoModel();
      if (!M) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const n = M.n, a = M.a, NN = n * n, dose = Math.pow(10, v.ld), m = n + 2 * PAD, y = n >> 1;
      const { Ist, Iice, recordedS, recordedI, sideS, sideI, z0 } = images(M, v);
      const bgS = Ist[0], bgI = Iice[0];
      const cA = 10, cB = 296, W = 280, px = q => 156 / m * q;
      const sa = api.image([cA + 46, 2, 160, 176], sideS, m, m, { cmap: 'gray', vmin: 0, vmax: 1, title: 'In negative stain: side view' });
      const sb = api.image([cB + 46, 2, 160, 176], sideI, m, m, { cmap: 'gray', vmin: 0, vmax: 1, title: 'In vitreous ice: side view' });
      const lab = (str, q, fx, zrow, ty, col) => S.callout(g, str, q.x + q.side * fx, q.y + px(zrow + PAD - 2), q.x + q.side + 12, q.y + ty, { size: 11, color: col });
      if (z0 > 3) lab('vacuum', sa, 0.95, z0 / 2, 14, T.tx2);
      lab('protein', sa, 0.85, n / 2, 58, T.ac2);
      lab('stain', sa, 0.95, (Math.max(z0, 0) + M.zs) / 2, 104, T.ac5);
      lab('carbon film', sa, 0.95, M.zs + 1.5, 148, T.ac5);
      lab('vitreous ice', sb, 0.95, 5, 14, T.ac);
      lab('protein', sb, 0.85, n / 2, 80, T.ac2);
      [sa, sb].forEach(q => {
        [-1, 0, 1].forEach(k => S.arrow(g, q.x - 30 + k * 9, q.y + 34, q.x - 30 + k * 9, q.y + 96, { color: T.tx, width: 1.2, head: 6, alpha: 0.8 }));
        S.text(g, 'electrons', q.x - 30, q.y + 22, { size: 11, color: T.tx2, align: 'center' });
      });
      /* what the camera records */
      const ap2 = a * a;
      const cS = 1 - bgS / Math.max.apply(null, Ist), cI = 1 - Math.min.apply(null, Iice) / bgI;
      api.image([cA, 188, W, 278], recordedS, n, n, { cmap: 'gray', title: 'Recorded: amplitude contrast', xlabel: 'envelope dominates; near focus' });
      api.image([cB, 188, W, 278], recordedI, n, n, { cmap: 'gray', title: 'Recorded: phase contrast', xlabel: '1.5 µm underfocus; 300 kV' });
      /* brightness along a line through the middle */
      if (!XS.length) for (let x = 0; x < n; x++) XS.push((x - n / 2 + 0.5) * a);
      const rowS = [], rowI = []; let top = 1.2;
      for (let x = 0; x < n; x++) { rowS.push(Ist[y * n + x] / bgS); rowI.push(Iice[y * n + x] / bgI); if (rowS[x] > top) top = rowS[x]; }
      const p = api.plot({ rect: [584, 2, 292, 300], xlim: [XS[0], XS[n - 1]], ylim: [0, Math.ceil(top * 1.12)], xlabel: 'position across the particle (\u00c5)',
        ylabel: 'brightness (background = 1)', title: 'Brightness along the middle row', margin: { l: 60, b: 42 }, nyticks: 4 });
      p.hline(1, { color: T.tx3 });
      p.line(XS, rowS, { color: T.ac5, width: 2.2, label: 'in stain' });
      p.line(XS, rowI, { color: T.ac, width: 2.2, label: 'in ice' });
      p.legend({ loc: 'bl' });
      /* how easily is the particle found? matched-filter signal-to-noise of the whole particle at this dose */
      let qS = 0, qI = 0;
      for (let i = 0; i < NN; i++) { qS += (Ist[i] - bgS) * (Ist[i] - bgS) / Ist[i]; qI += (Iice[i] - bgI) * (Iice[i] - bgI) / Iice[i]; }
      const snrS = Math.sqrt(dose * ap2 * qS), snrI = Math.sqrt(dose * ap2 * qI);
      S.text(g, 'How strongly the particle stands out', 730, 322, { align: 'center', size: 12, bold: true, color: T.tx });
      const bar = (yy, name, val, col) => {
        S.text(g, name, 596, yy, { size: 11.5, color: col });
        S.rrect(g, 596, yy + 10, 268, 14, 3, { color: T.line, fill: T.pane });
        S.rrect(g, 596, yy + 10, 268 * CX.clamp(Math.log10(Math.max(val, 1)) / 3, 0.01, 1), 14, 3, { fill: col });
        S.text(g, val.toFixed(val < 10 ? 1 : 0), 860, yy, { size: 11.5, color: T.tx, align: 'right', mono: true });
      };
      bar(346, 'stain: signal-to-noise of the whole particle', snrS, T.ac5);
      bar(392, 'ice: signal-to-noise of the whole particle', snrI, T.ac);
      S.text(g, 'bars on a logarithmic scale, 1 to 1000', 596, 440, { size: 11, color: T.tx3 });
      api.readout('<span class="k">dose</span> <b>' + (dose < 10 ? dose.toFixed(1) : dose.toFixed(0)) + ' e\u207b/\u00c5\u00b2</b> = ' + (dose * ap2).toFixed(0) +
        ' electrons per pixel \u00b7 <span class="k">contrast in stain</span> <b>' + (cS * 100).toFixed(0) + ' %</b> \u00b7 <span class="k">contrast in ice</span> <b>' + (cI * 100).toFixed(0) +
        ' %</b> (separately stretched displays)' +
        '<br>Ice: illustrative peak phase 0.1 rad, of the size of σΔVt ≈ (6.53×10⁻⁴)(3.4)(50) = 0.111 rad (chapter 6, example 6.1); CTF at 1.5 µm underfocus, Cs = 2.7 mm, amplitude fraction 0.07.' +
        '<br>Stain: exponential aperture loss, nσ = 5.93×10⁻⁴ Å⁻¹ for uranyl acetate and 1.308×10⁻⁴ Å⁻¹ for protein (chapter 12, example 12.12; 10 mrad aperture). Pure-amplitude cos(χ) transfer at zero defocus; linear propagation, no multiple scattering or stain granularity. The 20 Å envelope and its segmentation are illustrative.' +
        '<br>Poisson counting model; no detector losses or radiation damage here. Phase and amplitude images use periodic image boxes. Stain is not assumed 13× stronger than phase contrast in ice: that ratio compares aperture contrast only.' +
        '<br><span class="k">' + CXV.provenance('apoferritin_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 2. Vitrification: cooling water faster than it can crystallise         */
/* ====================================================================== */
(function () {
  /* Geometry is the oxygen-column honeycomb of ice Ih viewed along c.
     Rate functions are schematic, not measured nucleation/growth constants.
     Their temperature peaks and widths only illustrate competing mobility and ordering. */
  const BW = 400, BH = 340, OX = 34, OY = 86, BOND = 20, EXPAND = Math.pow(1 / 0.933, 1 / 3) - 1;
  const LATTICE = 4.49, PXANG = BOND * Math.sqrt(3) / LATTICE;
  const BL = BOND / (1 + EXPAND), AH = BL * Math.sqrt(3);
  const AN = 8e5, BG = 1.4e7, T0 = 293, T1 = 90, FRONT = 12;
  const NT = 407, Jc = new Float64Array(NT), Gc = new Float64Array(NT);
  const jsh = T => T >= 273 ? 0 : Math.exp(-Math.pow((T - 210) / 15, 2));
  const gsh = T => T >= 273 ? 0 : Math.exp(-Math.pow((T - 225) / 22, 2)) * (1 - Math.exp(-(273 - T) / 8));
  for (let i = 1; i < NT; i++) { const T = 293 - i * 0.5 + 0.25; Jc[i] = Jc[i - 1] + 0.5 * jsh(T); Gc[i] = Gc[i - 1] + 0.5 * gsh(T); }
  const GcAt = T => { const f = CX.clamp((293 - T) * 2, 0, NT - 1), i = Math.min(NT - 2, Math.floor(f)); return Gc[i] + (Gc[i + 1] - Gc[i]) * (f - i); };

  /* the liquid: water molecules and a few dissolved molecules, relaxed so that none overlap */
  const MOL = [], SOL = [];
  (function () {
    const r = CX.rng(2024);
    while (SOL.length < 7) {
      const x = 30 + r() * (BW - 60), y = 30 + r() * (BH - 60);
      if (SOL.every(s => Math.hypot(s.x - x, s.y - y) > 85)) SOL.push({ x: x, y: y, sol: true });
    }
    const a2y = AH * Math.sqrt(3) / 2;
    for (let j = -1; j * a2y < BH + AH; j++) for (let i = -12; i * AH < BW + AH; i++) for (let b = 0; b < 2; b++) {
      const x = i * AH + j * AH / 2 + b * AH / 2 + (r() - 0.5) * BL * 0.9, y = j * a2y + b * AH / (2 * Math.sqrt(3)) + (r() - 0.5) * BL * 0.9;
      if (x < 5 || y < 5 || x > BW - 5 || y > BH - 5) continue;
      if (SOL.some(s => Math.hypot(s.x - x, s.y - y) < 15)) continue;
      MOL.push({ x: x, y: y });
    }
    const all = MOL.concat(SOL);
    for (let it = 0; it < 60; it++) for (let p = 0; p < all.length; p++) for (let q = p + 1; q < all.length; q++) {
      const A = all[p], B = all[q], dmin = (A.sol || B.sol) ? 17 : 0.84 * BL;
      let dx = B.x - A.x, dy = B.y - A.y; const d = Math.hypot(dx, dy);
      if (d >= dmin || d < 1e-6) continue;
      const push = (dmin - d) / 2 / d; dx *= push; dy *= push;
      A.x = CX.clamp(A.x - dx, 4, BW - 4); A.y = CX.clamp(A.y - dy, 4, BH - 4); B.x = CX.clamp(B.x + dx, 4, BW - 4); B.y = CX.clamp(B.y + dy, 4, BH - 4);
    }
    all.forEach(o => { o.w1 = 1.3 + 2.4 * r(); o.w2 = 1.3 + 2.4 * r(); o.p1 = r() * TAU; o.p2 = r() * TAU; o.w3 = 7 + 9 * r(); o.p3 = r() * TAU; });
  })();
  const NW = MOL.length;

  /* everything that follows from the cooling rate */
  const solved = {};
  function solve(lr) {
    const key = lr.toFixed(2); if (solved[key]) return solved[key];
    const R = Math.pow(10, lr), r = CX.rng(12), nuc = []; let E = 0;
    for (let k = 0; k < 90; k++) {                               /* candidate nuclei of a Poisson process, the same for every rate */
      E += -Math.log(1 - r() * 0.999999); const cx = r() * BW, cy = r() * BH, th = r() * Math.PI / 3;
      const need = E * R / AN; if (need >= Jc[NT - 1]) continue;
      let lo = 0, hi = NT - 1; while (lo < hi) { const mid = (lo + hi) >> 1; if (Jc[mid] < need) lo = mid + 1; else hi = mid; }
      const gk = BG / R * Gc[lo];
      if (nuc.every(q => q.g + Math.hypot(q.x - cx, q.y - cy) > gk)) nuc.push({ x: cx, y: cy, g: gk, c: Math.cos(th), s: Math.sin(th) });
    }
    const gEnd = BG / R * Gc[NT - 1];
    const field = (x, y) => { let best = Infinity, own = -1; for (let k = 0; k < nuc.length; k++) { const f = nuc[k].g + Math.hypot(nuc[k].x - x, nuc[k].y - y); if (f < best) { best = f; own = k; } } return [best, own]; };
    /* dissolved molecules are pushed ahead of the growing crystal until two crystals meet */
    const ends = [];
    const sol = SOL.map(s => {
      const path = [[field(s.x, s.y)[0], s.x, s.y]]; let x = s.x, y = s.y, f = path[0][0];
      for (let step = 0; step < 220 && f < gEnd && nuc.length; step++) {
        let bf = f, bx = x, by = y;
        for (let q = 0; q < 16; q++) { const xx = x + 4 * Math.cos(q * TAU / 16), yy = y + 4 * Math.sin(q * TAU / 16); if (xx < 9 || yy < 9 || xx > BW - 9 || yy > BH - 9) continue; const ff = field(xx, yy)[0]; if (ff > bf) { bf = ff; bx = xx; by = yy; } }
        if (bf <= f + 0.3 || ends.some(e => Math.hypot(e[0] - bx, e[1] - by) < 17)) break;      /* the pocket is already occupied */
        f = bf; x = bx; y = by; path.push([f, x, y]);
      }
      let e = path[path.length - 1];
      for (let q = 1; q < path.length; q++) if (path[q][0] >= gEnd) { e = path[q]; break; }
      ends.push([e[1], e[2]]);
      return { path: path, ex: e[1], ey: e[2] };
    });
    /* water molecules join the lattice of the crystal that reaches them, at the nearest free site */
    const taken = {}, cellOf = {}, mol = [], bonds = [];
    const order = MOL.map((q, i) => { const f = field(q.x, q.y); return { i: i, f: f[0], k: f[1] }; }).sort((p, q) => p.f - q.f);
    const place = (o, reach, span) => {
      const q = MOL[o.i], N = nuc[o.k], dx = q.x - N.x, dy = q.y - N.y, lx = dx * N.c + dy * N.s, ly = -dx * N.s + dy * N.c;
      const vv = ly / (AH * Math.sqrt(3) / 2), uu = lx / AH - vv / 2, i0 = Math.floor(uu), j0 = Math.floor(vv);
      let best = reach, bs = null;
      for (let j = j0 - span; j <= j0 + span + 1; j++) for (let i = i0 - span; i <= i0 + span + 1; i++) for (let b = 0; b < 2; b++) {
        const key2 = o.k + ':' + i + ':' + j + ':' + b; if (taken[key2]) continue;
        const sx = i * AH + j * AH / 2 + b * AH / 2, sy = j * AH * Math.sqrt(3) / 2 + b * AH / (2 * Math.sqrt(3));
        const d = Math.hypot(sx - lx, sy - ly); if (d >= best) continue;
        const wx = N.x + sx * N.c - sy * N.s, wy = N.y + sx * N.s + sy * N.c;
        if (wx < 3 || wy < 3 || wx > BW - 3 || wy > BH - 3) continue;
        const fw = field(wx, wy); if (fw[1] !== o.k || fw[0] > gEnd) continue;
        if (sol.some(s => Math.hypot(s.ex - wx, s.ey - wy) < 15)) continue;
        const gx = Math.floor(wx / BL), gy = Math.floor(wy / BL); let clash = false;
        for (let a = -1; a <= 1 && !clash; a++) for (let c = -1; c <= 1; c++) { const lst = cellOf[(gx + a) + ',' + (gy + c)]; if (lst && lst.some(t => t.k !== o.k && Math.hypot(t.x - wx, t.y - wy) < 0.72 * BL)) { clash = true; break; } }
        if (clash) continue;
        best = d; bs = { key: key2, x: wx, y: wy, k: o.k, i: i, j: j, b: b, f: Math.max(o.f, fw[0]) };
      }
      if (!bs) return;
      taken[bs.key] = bs; mol[o.i].site = bs;
      const ck = Math.floor(bs.x / BL) + ',' + Math.floor(bs.y / BL); (cellOf[ck] || (cellOf[ck] = [])).push(bs);
    };
    order.forEach(o => { mol[o.i] = { f: o.f, site: null }; });
    const inIce = order.filter(o => o.k >= 0 && o.f <= gEnd);
    inIce.forEach(o => place(o, 1.2 * BL, 1));
    inIce.forEach(o => { if (!mol[o.i].site) place(o, 2.7 * BL, 3); });        /* fill the remaining vacancies from a little further away */
    mol.forEach(q => { if (q.site) q.f = q.site.f; });
    Object.keys(taken).forEach(key2 => {
      const s = taken[key2]; if (s.b) return;
      [[s.i, s.j], [s.i - 1, s.j], [s.i, s.j - 1]].forEach(nb => { const o = taken[s.k + ':' + nb[0] + ':' + nb[1] + ':1']; if (o) bonds.push([s, o, Math.max(s.f, o.f) + FRONT]); });
    });
    /* crystalline fraction along the temperature path */
    const fs = mol.filter(q => q.site).map(q => q.f + FRONT / 2).sort((p, q) => p - q), XT = [];
    for (let i = 0; i <= 100; i++) { const gg = BG / R * GcAt(T0 - (T0 - T1) * i / 100); let c = 0; while (c < fs.length && fs[c] <= gg) c++; XT.push(c / NW); }
    return (solved[key] = { R: R, nuc: nuc, gEnd: gEnd, sol: sol, mol: mol, bonds: bonds, XT: XT, grains: new Set(mol.filter(q => q.site).map(q => q.site.k)).size });
  }

  const HOLD0 = 1.2, COOL = 7, HOLD1 = 4.3, MOBP = 1.6, NF = 64;
  const fre = new Float64Array(NF * NF), fim = new Float64Array(NF * NF), amp = new Float32Array(NF * NF), pw = new Float32Array(NF * NF);
  const TS = CX.linspace(0, 1, 101);
  /* Powder reference: reciprocal-lattice radii, not the FFT of the 2-D drawing.
     Gaussian widths are a display convention; glass FWHM 0.082 Å^-1 is within
     Dubochet table/§3.6's 0.06–0.15 Å^-1 range. Relative ring strengths are schematic. */
  const SPAN = BW * (1 + EXPAND) + 16, SPANANG = SPAN / PXANG;
  const DHKL = [[1, 0, 0], [0, 0, 2], [1, 0, 1]].map(([h, k, l]) =>
    1 / Math.sqrt(4 * (h * h + h * k + k * k) / (3 * LATTICE * LATTICE) + l * l / (7.32 * 7.32)));
  const REF_N = 256, powderIce = new Float32Array(REF_N * REF_N), powderGlass = new Float32Array(REF_N * REF_N), powder = new Float32Array(REF_N * REF_N);
  let powderFraction = -1;
  for (let y = 0; y < REF_N; y++) for (let x = 0; x < REF_N; x++) {
    const k = Math.hypot(x - REF_N / 2, y - REF_N / 2) * NF / (REF_N * SPANANG), i = y * REF_N + x;
    powderGlass[i] = Math.exp(-0.5 * Math.pow((k - 1 / 3.70) / 0.035, 2));
    for (const d of DHKL) powderIce[i] += Math.exp(-0.5 * Math.pow((k - 1 / d) / 0.004, 2));
  }
  let lastKey = '', tStart = 0;

  CX.widget('wp05-vitrify', {
    primary: ['lr', 'again'],
    presets: [
      { label: 'Slow cooling', values: { lr: 3 } },
      { label: 'Rapid cooling', values: { lr: 6.2 } },
    ],
    title: 'Cooling water: crystal or glass?', animate: true,
    caption: 'A scaled projection of oxygen columns illustrates ordering on cooling. The kinetics and solute motion are schematic. ' +
             'Switch between the computed c-axis diffraction pattern and a calibrated 3-D powder reference; they contain different reflections.',
    width: 880, height: 470,
    controls: [
      { id: 'lr', label: 'Cooling rate', min: 3, max: 7, step: 0.1, value: 6.2, fmt: x => CX.fmtSI(Math.pow(10, x), 2), unit: 'K/s' },
      { id: 'again', type: 'button', label: 'Cool again' },
      { id: 'diffraction', type: 'select', label: 'Diffraction view', value: 'projection', options: [['projection', 'FFT of c-axis projection'], ['powder', '3-D powder reference']] },
    ],
    draw(g, v, api) {
      const T = CX.theme(), M = solve(v.lr), key = v.lr + '|' + v.again;
      if (key !== lastKey) { lastKey = key; tStart = v.t; }
      const tc = (v.t - tStart) % (HOLD0 + COOL + HOLD1), u = CX.clamp((tc - HOLD0) / COOL, 0, 1), Tk = T0 - (T0 - T1) * u;
      const gg = BG / M.R * GcAt(Tk);
      /* how far each liquid molecule has wandered: motion slows as the liquid thickens and stops at the glass transition (136 K) */
      const uG = (T0 - 136) / (T0 - T1), tauG = COOL * uG;
      const PH = Math.min(tc, HOLD0) + (tc > HOLD0 ? tauG / (MOBP + 1) * (1 - Math.pow(1 - Math.min(u, uG) / uG, MOBP + 1)) : 0);
      const vib = 0.9 * Math.sqrt(Tk / T0);
      const xi = Math.round(u * 100), Xn = M.XT[xi], sc = 1 + EXPAND * Math.max(Xn, CX.clamp((273 - Tk) / (273 - 136), 0, 1)), cx = OX + BW / 2, cy = OY + BH / 2;
      const PX = x => cx + (x - BW / 2) * sc, PY = y => cy + (y - BH / 2) * sc;
      const liquid = (o) => [o.x + 4.6 * Math.sin(o.w1 * PH + o.p1) + 2.2 * Math.sin(1.9 * o.w2 * PH + o.p2), o.y + 4.6 * Math.cos(o.w2 * PH + o.p2) + 2.2 * Math.sin(1.7 * o.w1 * PH + o.p1)];
      /* frame: the room the liquid needed (dashed) and the room the sample needs now */
      S.rrect(g, PX(0) - 6, PY(0) - 6, BW * sc + 12, BH * sc + 12, 6, { fill: T.pane, color: Xn > 0.02 ? T.ac4 : T.line, width: 1.2 });
      S.rrect(g, OX - 6, OY - 6, BW + 12, BH + 12, 6, { color: T.tx3, dash: [4, 4], width: 1 });
      /* positions */
      const pos = new Float32Array(NW * 2), isX = new Uint8Array(NW);
      for (let i = 0; i < NW; i++) {
        const o = MOL[i], q = M.mol[i], L = liquid(o); let x = L[0], y = L[1];
        if (q.site) { const e = S.ease(CX.clamp((gg - q.f) / FRONT, 0, 1)); x += (q.site.x - x) * e; y += (q.site.y - y) * e; if (e > 0.5) isX[i] = 1; }
        pos[2 * i] = PX(x) + vib * Math.sin(o.w3 * v.t + o.p3); pos[2 * i + 1] = PY(y) + vib * Math.cos(o.w3 * v.t * 1.13 + o.p3);
      }
      /* hydrogen bonds of the lattice */
      g.save(); g.strokeStyle = T.ac4; g.globalAlpha = 0.55; g.lineWidth = 1.3; g.beginPath();
      M.bonds.forEach(b => { if (gg >= b[2]) { g.moveTo(PX(b[0].x), PY(b[0].y)); g.lineTo(PX(b[1].x), PY(b[1].y)); } });
      g.stroke(); g.restore();
      for (let pass = 0; pass < 2; pass++) {
        g.fillStyle = pass ? T.ac4 : T.ac; g.beginPath();
        for (let i = 0; i < NW; i++) if (isX[i] === pass) { g.moveTo(pos[2 * i] + 4, pos[2 * i + 1]); g.arc(pos[2 * i], pos[2 * i + 1], 4, 0, TAU); }
        g.fill();
      }
      SOL.forEach((o, k) => {
        const P = M.sol[k].path; let x, y;
        if (gg <= P[0][0] || P.length < 2) { const L = liquid(o); x = L[0]; y = L[1]; }
        else { let q = 1; while (q < P.length - 1 && P[q][0] < gg) q++; const A = P[q - 1], B = P[q], f = CX.clamp((gg - A[0]) / Math.max(1e-6, B[0] - A[0]), 0, 1); x = A[1] + (B[1] - A[1]) * f; y = A[2] + (B[2] - A[2]) * f; }
        S.circle(g, PX(x), PY(y), 7.5, { fill: T.ac2, color: T.bg, width: 1.5 });
      });
      /* headline */
      const state = Tk > 273 ? 'liquid water' : (Xn > 0.9 ? 'crystalline ice' : Xn > 0.03 ? (Tk > 137 ? 'ice crystals are growing' : 'a mixture of ice crystals and glass') : (Tk > 137 ? 'supercooled water: colder than 0 \u00b0C, still liquid' : 'vitreous ice: a glass'));
      S.text(g, Tk.toFixed(0) + ' K', OX - 6, 24, { size: 24, bold: true, color: T.tx });
      S.text(g, '(' + (Tk - 273.15).toFixed(0) + ' \u00b0C)', OX + 82, 27, { size: 13, color: T.tx2 });
      S.text(g, tc < HOLD0 ? 'about to be cooled' : 'time since cooling began: ' + fmtTime((T0 - Tk) / M.R), OX + BW + 6, 26, { size: 12, color: T.tx2, align: 'right' });
      S.text(g, state, OX - 6, 56, { size: 14, bold: true, color: Xn > 0.03 ? T.ac4 : T.ac });
      S.circle(g, OX + 2, 452, 4, { fill: T.ac }); S.text(g, 'water, free to move or frozen in place', OX + 12, 452, { size: 11, color: T.tx2 });
      S.circle(g, OX + 232, 452, 4, { fill: T.ac4 }); S.text(g, 'water in a crystal', OX + 242, 452, { size: 11, color: T.tx2 });
      S.circle(g, OX + 352, 452, 5.5, { fill: T.ac2 }); S.text(g, 'solute', OX + 362, 452, { size: 11, color: T.tx2 });

      /* diffraction pattern of the water molecules shown: |Fourier transform|, through a soft window */
      fre.fill(0); fim.fill(0);
      const span = BW * (1 + EXPAND) + 16, x0 = cx - span / 2, y0 = cy - span / 2; let w2 = 0;
      for (let i = 0; i < NW; i++) {
        const fx = (pos[2 * i] - x0) / span, fy = (pos[2 * i + 1] - y0) / span; if (fx <= 0 || fy <= 0 || fx >= 1 || fy >= 1) continue;
        const wgt = Math.sin(Math.PI * fx) * Math.sin(Math.PI * fx) * Math.sin(Math.PI * fy) * Math.sin(Math.PI * fy);
        const gx = fx * NF - 0.5, gy = fy * NF - 0.5, ix = Math.floor(gx), iy = Math.floor(gy), ax = gx - ix, ay = gy - iy;
        for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++) { const xx = ix + c, yy = iy + b; if (xx >= 0 && yy >= 0 && xx < NF && yy < NF) fre[yy * NF + xx] += wgt * (c ? ax : 1 - ax) * (b ? ay : 1 - ay); }
        w2 += wgt * wgt;
      }
      CX.fft2(fre, fim, NF, false);
      /* intensity per molecule, times a form factor for the finite size of a molecule */
      for (let yy = 0; yy < NF; yy++) for (let xx = 0; xx < NF; xx++) {
        const kx = xx < NF / 2 ? xx : xx - NF, ky = yy < NF / 2 ? yy : yy - NF, k2 = kx * kx + ky * ky, i = yy * NF + xx;
        pw[((yy + NF / 2) % NF) * NF + (xx + NF / 2) % NF] = k2 < 30 ? 0 : (fre[i] * fre[i] + fim[i] * fim[i]) / w2 * Math.exp(-k2 / 500);
      }
      /* Smooth the finite, rasterised pattern for display; not a coherence calculation. */
      for (let pass = 0; pass < 2; pass++) {
        const src = pass ? amp : pw, dst = pass ? pw : amp;
        for (let yy = 0; yy < NF; yy++) for (let xx = 0; xx < NF; xx++) {
          let s = 0;
          for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) s += src[((yy + b + NF) % NF) * NF + (xx + c + NF) % NF] * (b ? 1 : 2) * (c ? 1 : 2);
          dst[yy * NF + xx] = s / 16;
        }
      }
      for (let i = 0; i < NF * NF; i++) amp[i] = Math.sqrt(pw[i]);
      const isPowder = v.diffraction === 'powder';
      if (isPowder && Xn !== powderFraction) {
        for (let i = 0; i < powder.length; i++) powder[i] = Xn * powderIce[i] + (1 - Xn) * powderGlass[i];
        powderFraction = Xn;
      }
      const imageN = isPowder ? REF_N : NF;
      const im = api.image([456, 2, 232, 236], isPowder ? powder : amp, imageN, imageN, { cmap: 'gray', vmin: 0, vmax: 1.25, title: isPowder ? 'Powder reference (calculated radii)' : 'c-axis diffraction (computed FFT)' });
      S.circle(g, im.x + im.side / 2, im.y + im.side / 2, 7, { fill: T.tx3 });
      const ring = d => im.side * SPANANG / (NF * d);
      const labels = isPowder ? [[DHKL[0], '3.9 Å', -0.7], [DHKL[1], '3.7 Å', 0], [DHKL[2], '3.4 Å', 0.7]] : [[DHKL[0], '3.9 Å (100)', 0]];
      labels.forEach(([d, label, angle]) => {
        const x = im.x + im.side / 2 + ring(d) * Math.cos(angle), y = im.y + im.side / 2 + ring(d) * Math.sin(angle);
        S.line(g, x - 3, y, x + 6, y, { color: T.ac2, width: 1.5 });
        S.text(g, label, x + 8, y, { size: 11, color: T.ac2, box: true });
      });
      S.line(g, OX + 6, OY + BH - 16, OX + 6 + 10 * PXANG, OY + BH - 16, { color: T.tx, width: 2 });
      S.text(g, '10 Å', OX + 6, OY + BH - 30, { size: 11, color: T.tx, box: true });
      S.text(g, 'c-axis projection: hk0 only\n100: 3.9 Å; 110: 2.2 Å\n\nPowder reference (3-D):\n100: 3.9 Å; 002: 3.7 Å\n101: 3.4 Å\nGlass: broad ring ≈ 3.7 Å',
        700, 24, { size: 11, color: T.tx2, baseline: 'top' });
      S.text(g, 'crystalline', 700, 150, { size: 11.5, color: T.tx3 });
      S.text(g, pct(Xn), 700, 174, { size: 22, bold: true, color: Xn > 0.03 ? T.ac4 : T.ac3 });
      if (Xn > 0.005) S.text(g, M.grains + (M.grains === 1 ? ' crystal' : ' crystals'), 700, 200, { size: 11.5, color: T.tx3 });

      /* temperature path, and the band in which ice can form */
      const total = (T0 - T1) / M.R;
      const p = api.plot({ rect: [456, 244, 420, 222], xlim: [0, 1], ylim: [80, 300], xlabel: 'time since cooling began', ylabel: 'temperature (K)',
        xticks: [0, 0.25, 0.5, 0.75, 1], xfmt: x => x ? fmtTime(x * total) : '0', yticks: [100, 136, 200, 273], margin: { l: 60, b: 42, r: 16, t: 10 } });
      p.rect(0, 160, 1, 72, { fill: T.ac4, alpha: 0.1 });
      p.ann(0.985, 262, 'fast crystallisation: 160–232 K', { align: 'right', color: T.ac4 });
      p.ann(0.985, 232, 'rate functions are schematic', { align: 'right', color: T.ac4 });
      p.ann(0.02, 108, 'below 136 K: glass arrested', { color: T.tx3 });
      p.line([0, 1], [T0, T1], { color: T.tx3, width: 1, dash: [3, 4] });
      p.line([0, u], [T0, Tk], { color: T.ac, width: 2.4 });
      let grew = false;
      for (let i = 1; i <= xi; i++) if (M.XT[i] - M.XT[i - 1] > 0.004) { grew = true; p.line([TS[i - 1], TS[i]], [T0 - (T0 - T1) * TS[i - 1], T0 - (T0 - T1) * TS[i]], { color: T.ac4, width: 5 }); }
      if (grew) p.ann(0.985, 202, 'red: crystals growing', { align: 'right', color: T.ac4 });
      p.points([u], [Tk], { color: T.ac, size: 4.5 });

      const Xf = M.XT[100];
      api.readout('<span class="k">cooling rate</span> <b>' + CX.fmtSI(M.R, 2) + ' K/s</b> \u00b7 <span class="k">time spent between 273 K and 136 K</span> <b>' + fmtTime(137 / M.R) +
        '</b> \u00b7 <span class="k">result</span> <b>' + (Xf < 0.03 ? 'vitreous ice' : Xf > 0.9 ? 'crystalline ice, ' + M.grains + (M.grains === 1 ? ' crystal' : ' crystals') : pct(Xf) + ' crystalline') + '</b>' +
        '<br>Quantitative geometry: projected oxygen columns of ice Ih, a = 4.49 Å ≈ 4.5 Å; nearest projected neighbours a/√3 = 2.59 Å. Box now ' + (BW * sc / PXANG).toFixed(1) + ' × ' + (BH * sc / PXANG).toFixed(1) + ' Å; dots are columns, not individual water molecules.' +
        '<br>The FFT is calibrated by the displayed box size. The c-axis projection cannot contain 002 or 101. The powder-reference mode instead calculates their radii from a = 4.49 Å and c = 7.32 Å: 100 = 3.89 Å, 002 = 3.66 Å, 101 = 3.43 Å. Its ring strengths and narrow crystal widths are schematic. The glass reference has a measured first maximum at 3.70 Å and a representative width; it is not computed from the disordered 2-D patch (Dubochet et al., 1988, table 2 and §3.6).' +
        '<br>Temperatures and time = ΔT/rate have physical units; nucleation/growth constants, solute motion and crystalline percentages are schematic, not predictions. Pure-water benchmark: ≈10⁶ K/s (Dubochet 1988), 6.4×10⁶ K/s measured in thin films (Mowry et al. 2025). Both glass and crystal expand on freezing; the shared final density is approximated as 0.933 g/cm³.');
    },
  });
})();

/* ====================================================================== */
/* 3. Plunge freezing, step by step                                       */
/* ====================================================================== */
(function () {
  const HOLE = 1200, SC = 250 / HOLE, PXC = 712, PYF = 196, TFILM = 60, DROP = 4.2e5;      /* nm; close-up scale in px per nm */
  /* Chapter 3's approximate two-resistance model: surface plus internal conduction. */
  const RHOCP = 4.2e6, ALPHA = 1.3e-7, HT = { ethane: 2e4, ln2: 3e2 }, TC = { ethane: 93, ln2: 77 };
  const tau = c => RHOCP * TFILM * 1e-9 / (2 * HT[c]) + Math.pow(TFILM * 1e-9, 2) / (Math.PI * Math.PI * ALPHA);
  const Tfilm = (c, t) => TC[c] + (293 - TC[c]) * Math.exp(-t / tau(c));
  const tCross = c => tau(c) * Math.log((273 - TC[c]) / (136 - TC[c]));                       /* time spent between 273 K and 136 K */
  const LT = CX.linspace(-7, -2, 120), TT = CX.map(LT, l => Math.pow(10, l));
  const rp = CX.rng(77), PART = [];
  for (let i = 0; i < 44; i++) PART.push({ x: i < 9 ? -0.84 + 1.68 * (i + 0.2 + 0.6 * rp()) / 9 : (rp() * 2 - 1) * 1.15, h: 60 + rp() * 660, u: rp(), p: rp() * TAU, w: 1.2 + 2 * rp() });
  const ri = CX.rng(5), IONS = [];
  for (let i = 0; i < 46; i++) IONS.push({ x: ri(), off: ri(), sp: 0.5 + ri() });

  function glowScene(g, T, t) {
    const cx = 268;
    S.rrect(g, cx - 140, 44, 280, 380, 30, { color: T.tx2, fill: T.pane, width: 1.5 });
    S.text(g, 'glow-discharge chamber', cx, 26, { align: 'center', size: 12.5, bold: true, color: T.tx });
    S.line(g, cx, 44, cx, 100, { color: T.ac5, width: 3 }); S.rrect(g, cx - 90, 100, 180, 9, 2, { fill: T.ac5 });
    S.line(g, cx, 365, cx, 424, { color: T.ac5, width: 3 }); S.rrect(g, cx - 90, 356, 180, 9, 2, { fill: T.ac5 });
    S.glow(g, cx, 228, 136, T.ac5, 0.4 * (0.78 + 0.22 * Math.sin(t * 9) * Math.sin(t * 5.3)));
    S.rrect(g, cx - 64, 348, 128, 8, 1, { fill: S.rgba(T.tx, 0.3) });
    [-40, 0, 40].forEach(dx => S.rrect(g, cx + dx - 14, 344, 28, 4, 1, { fill: T.ac5 }));
    IONS.forEach(e => { const u = (t * 0.45 * e.sp + e.off) % 1; S.circle(g, cx - 80 + e.x * 160 + 6 * Math.sin(u * 9 + e.off * 20), 112 + u * 228, 2, { fill: T.tx, alpha: 0.8 }); });
    S.text(g, 'high voltage between the plates', cx, 82, { align: 'center', size: 11, color: T.ac5 });
    S.callout(g, 'plasma: gas in which\nsome molecules have\nlost electrons', cx + 50, 200, cx + 150, 150, { size: 11, color: T.tx2 });
    S.callout(g, 'grids on a glass\nslide, support\nfilm facing up', cx + 40, 344, cx + 150, 300, { size: 11, color: T.ac5 });
    S.text(g, 'air at below\na thousandth\nof normal\npressure', 14, 228, { size: 11, color: T.tx2 });
    S.arrow(g, cx - 140, 392, 60, 392, { color: T.tx3, width: 1.5 }); S.text(g, 'to the pump', 14, 410, { size: 11, color: T.tx2 });
  }
  function droplet(g, T, cx, base, deg, label) {
    const th = deg * Math.PI / 180, R = Math.sqrt(2600 / (th - Math.sin(th) * Math.cos(th))), w = R * Math.sin(th);
    g.save(); g.beginPath(); g.arc(cx, base + R * Math.cos(th), R, -Math.PI / 2 - th, -Math.PI / 2 + th); g.closePath();
    g.fillStyle = S.rgba(T.ac, 0.35); g.fill(); g.strokeStyle = T.ac; g.lineWidth = 1.5; g.stroke(); g.restore();
    S.rrect(g, 572, base, 282, 5, 1, { fill: T.ac5 });
    S.text(g, 'support film', 854, base + 15, { size: 11, color: T.ac5, align: 'right' });
    S.text(g, label, cx, base + 34, { size: 11.5, color: T.tx2, align: 'center' });
    /* the contact angle, marked at the left edge of the drop */
    g.save(); g.strokeStyle = T.tx2; g.lineWidth = 1; g.beginPath(); g.arc(cx - w, base, 16, -th, 0); g.stroke(); g.restore();
  }
  /* the hole in the support film, edge-on. o.L: liquid surface above the film at the hole centre in nm (0 = dry),
     o.shape: 0 = deep drop, 1 = blotted film; o.mob: how freely the particles move; o.ice: 0 liquid, 1 glass, 2 crystalline */
  function hole(g, T, o) {
    const a = HOLE / 2, X = x => PXC + x * SC, top = 46, xl = -a - 135, xr = a + 135;
    if (o.L > 0) {
      const up = x => { const d = Math.abs(x) - a, q = Math.min(1, Math.abs(x) / a); return o.L + o.shape * (15 * q * q - (d > 0 ? 22 * S.ease(Math.min(1, d / 70)) : 0)); };
      const dn = x => { const d = Math.abs(x) - a, q = Math.abs(x) / a; if (d > 0) return 6 + 39 * o.shape * (1 - S.ease(Math.min(1, d / 70))); return S.lerp(6 + 50 * (1 - q * q), 30 + 15 * q * q, o.shape); };
      const upper = [], lower = [];
      for (let x = xl; x <= xr + 1; x += 7.5) { upper.push([X(x), Math.max(top, PYF - up(x) * SC)]); lower.push([X(x), PYF + dn(x) * SC]); }
      const col = o.ice === 2 ? T.ac4 : T.ac;
      S.path(g, upper.concat(lower.slice().reverse()), { close: true, fill: S.rgba(col, o.ice ? 0.42 : 0.3), color: null });
      if (PYF - o.L * SC > top) S.path(g, upper, { color: col, width: 1.3 });
      S.path(g, lower, { color: col, width: 1.3 });
      if (o.ice === 2) for (let k = 0; k < 15; k++) { const x = -a + 40 + k * 80 + 30 * hash(k, 3, 1), dx = 50 * (hash(k, 5, 2) - 0.5); S.line(g, X(x), PYF - up(x) * SC, X(x + dx), PYF + dn(x + dx) * SC, { color: T.ac4, width: 1.2 }); }
      if (o.gas) [-1, 1].forEach(sd => {
        const pts = [], back = [];
        for (let x = -a + 15; x <= a - 15; x += 15) { const y0 = sd < 0 ? PYF - up(x) * SC : PYF + dn(x) * SC; pts.push([X(x), y0 + sd * 2]); back.push([X(x), y0 + sd * (9 + 3 * Math.sin(x / 40 + o.t * 6 * sd))]); }
        S.path(g, pts.concat(back.reverse()), { close: true, fill: S.rgba(T.tx, 0.22 * o.gas), color: null });
      });
      PART.forEach((p, i) => {
        const x = p.x * a, keep = i < 9, r = 12.5;
        let h = keep ? S.lerp(p.h * 0.9, -dn(x) + r + 3 + p.u * Math.max(0, up(x) + dn(x) - 2 * r - 6), o.shape) : p.h, al = 1;
        if (!keep) { if (Math.abs(x) > a && h < 40) return; al = S.clamp01((up(x) - h - r) / 40); if (al <= 0) return; }
        const jx = 2.6 * o.mob * Math.sin(o.t * p.w * 2.2 + p.p), jy = 2.2 * o.mob * Math.cos(o.t * p.w * 1.7 + 2 * p.p) * (keep ? 1 - 0.7 * o.shape : 1);
        const py = PYF - h * SC + jy; if (py < top + 3) return;
        S.circle(g, X(x) + jx, py, r * SC, { fill: T.ac2, alpha: al });
      });
    }
    S.rrect(g, X(xl), PYF - 2, X(-a) - X(xl), 4, 1, { fill: T.ac5 }); S.rrect(g, X(a), PYF - 2, X(xr) - X(a), 4, 1, { fill: T.ac5 });
    S.text(g, 'support film', X(xl), PYF + 14, { size: 11, color: T.ac5 });
    S.arrow(g, X(-a), 250, X(a), 250, { color: T.tx3, width: 1, both: true, head: 6 });
    S.text(g, 'one hole: 1.2 \u00b5m', PXC, 250, { size: 11, color: T.tx2, align: 'center', box: true });
  }
  function gauge(g, T, th) {
    const x0 = 580, x1 = 846, y = 356, X = nm => x0 + (Math.log10(nm) - 1) / 5 * (x1 - x0);
    S.text(g, 'Depth of liquid on the grid', 712, 288, { align: 'center', size: 12, bold: true, color: T.tx });
    S.line(g, x0, y, x1, y, { color: T.tx3, width: 1.5 });
    [[10, '10 nm'], [100, '100 nm'], [1e3, '1 \u00b5m'], [1e4, '10 \u00b5m'], [1e5, '0.1 mm'], [1e6, '1 mm']].forEach(q => {
      S.line(g, X(q[0]), y - 4, X(q[0]), y + 4, { color: T.tx3 }); S.text(g, q[1], X(q[0]), y + 16, { align: 'center', size: 11, color: T.tx3 });
    });
    [[25, 'one particle', T.ac2, 'left'], [HOLE, 'width of a hole', T.ac5, 'center'], [DROP, 'the 3 \u00b5L drop', T.ac, 'right']].forEach(q => {
      const yl = q[3] === 'center' ? y + 72 : y + 54;
      S.line(g, X(q[0]), y + 26, X(q[0]), yl - 10, { color: q[2], width: 1 }); S.text(g, q[1], X(q[0]) + (q[3] === 'left' ? -8 : q[3] === 'right' ? 8 : 0), yl, { align: q[3], size: 11, color: q[2] });
    });
    if (th) {
      const x = X(th); S.path(g, [[x - 7, y - 16], [x + 7, y - 16], [x, y - 3]], { close: true, fill: T.ac, color: T.ac });
      S.text(g, fmtLen(th / 1000), CX.clamp(x, x0 + 20, x1 - 20), y - 30, { align: 'center', size: 13, bold: true, color: T.ac });
    } else S.text(g, 'nothing on the grid yet', 712, y - 30, { align: 'center', size: 11.5, color: T.tx3 });
  }
  function coolPlot(g, T, api, cryo, lt) {
    const p = api.plot({ rect: [556, 266, 314, 196], xlim: [1e-7, 1e-2], xlog: true, ylim: [60, 300], xlabel: 'time after entering the cryogen', ylabel: 'film temperature (K)',
      xticks: [1e-6, 1e-5, 1e-4, 1e-3, 1e-2], xfmt: fmtTime, yticks: [77, 136, 273], margin: { l: 58, r: 24, t: 8, b: 40 } });
    p.rect(1e-7, 136, 1e-2, 137, { fill: T.ac4, alpha: 0.1 });
    p.ann(1.25e-7, 160, 'ice can form', { color: T.ac4 });
    ['ln2', 'ethane'].forEach(c => p.line(TT, CX.map(TT, t => Tfilm(c, t)), { color: c === 'ethane' ? T.ac3 : T.ac4, width: c === cryo ? 3 : 1.4, alpha: c === cryo ? 1 : 0.55 }));
    p.ann(3e-5, 113, 'in ethane', { color: T.ac3 }); p.ann(1.2e-4, 205, 'in nitrogen', { color: T.ac4, align: 'right' });
    if (lt != null) p.points([Math.pow(10, lt)], [Tfilm(cryo, Math.pow(10, lt))], { color: T.tx, size: 5 });
  }
  function thermometer(g, T, Tgrid) {
    const x = 644, Y = K => 440 - (K - 60) * 1.52;
    S.rrect(g, x - 7, Y(136), 14, Y(60) - Y(136), 0, { fill: S.rgba(T.ac3, 0.3) }); S.rrect(g, x - 7, Y(300), 14, Y(136) - Y(300), 0, { fill: S.rgba(T.ac4, 0.3) });
    S.rrect(g, x - 7, Y(300), 14, Y(60) - Y(300), 4, { color: T.tx3 });
    [[293, 'room temperature (+20 \u00b0C)', T.tx2], [273, 'water melts (0 \u00b0C)', T.tx2], [184.6, 'ethane boils (\u221289 \u00b0C)', T.tx3], [136, 'glass transition:\nkeep colder (\u2212137 \u00b0C)', T.ac4],
      [93, 'ethane in the cup (\u2212180 \u00b0C)', T.ac3], [77, 'liquid nitrogen (\u2212196 \u00b0C)', T.tx2]].forEach(q => {
      S.line(g, x + 7, Y(q[0]), x + 20, Y(q[0]), { color: q[2], width: 1.2 });
      S.text(g, Math.round(q[0]) + ' K', x + 24, Y(q[0]), { size: 11.5, color: q[2], mono: true }); S.text(g, q[1], x + 66, Y(q[0]), { size: 11, color: q[2] });
    });
    S.text(g, 'never\nagain', x - 14, Y(215), { size: 11, color: T.ac4, align: 'right' }); S.text(g, 'safe', x - 14, Y(112), { size: 11, color: T.ac3, align: 'right' });
    S.path(g, [[x - 22, Y(Tgrid) - 6], [x - 22, Y(Tgrid) + 6], [x - 9, Y(Tgrid)]], { close: true, fill: T.tx, color: T.tx });
    S.text(g, 'your grid', x - 27, Y(Tgrid), { size: 11, color: T.tx, align: 'right' });
  }
  function plunger(g, T, st, t, cryo) {
    const eth = cryo === 'ethane', o = { gx: 260, gy: 150, drop: 0, wet: false, th: 0, lt: null, inCryo: false };
    S.rrect(g, 70, 22, 380, 240, 10, { color: T.line, fill: T.pane });
    S.text(g, 'chamber: cool, and close to 100 % humidity', 82, 38, { size: 11, color: T.tx2 });
    S.rrect(g, 110, 300, 300, 160, 10, { color: T.tx2, fill: T.pane, width: 1.5 });
    S.rrect(g, 116, 322, 288, 132, 6, { fill: S.rgba(T.tx2, 0.14) });
    S.text(g, 'liquid nitrogen\n77 K (\u2212196 \u00b0C)', 124, 432, { size: 11, color: T.tx2 });
    S.path(g, [[220, 326], [220, 438], [300, 438], [300, 326]], { color: T.tx2, width: 2, fill: eth ? S.rgba(T.ac3, 0.24) : S.rgba(T.tx2, 0.14) });
    S.callout(g, eth ? 'liquid ethane\n93 K (\u2212180 \u00b0C)' : 'liquid nitrogen\nin the cup too', 226, 356, 206, 344, { size: 11, color: eth ? T.ac3 : T.tx2, align: 'right' });
    if (st === 1) {
      const tm = t % 8, tip = 280 + 170 * (1 - S.ease(S.seg(tm, 0.3, 1.8))) + 170 * S.ease(S.seg(tm, 3.6, 5));
      o.drop = S.ease(S.seg(tm, 2.2, 2.9)); o.wet = o.drop > 0.5;
      S.path(g, [[tip, 150], [tip + 60, 132], [tip + 168, 120], [tip + 168, 146], [tip + 60, 152]], { close: true, fill: S.rgba(T.ac5, 0.25), color: T.ac5, width: 1.2 });
      if (tm > 0.9 && tm < 2.9) S.circle(g, tip - 5 * (1 - o.drop), 150, 7 * (1 - o.drop), { fill: S.rgba(T.ac, 0.6) });
      if (tm < 3.6) S.text(g, 'pipette: 3 \u00b5L of sample', Math.min(tip + 34, 300), 106, { size: 11, color: T.ac5 });
    } else if (st === 2) {
      const tm = t % 9, b = S.ease(S.seg(tm, 1.5, 5.5)), gap = S.lerp(118, 2.5, S.ease(S.seg(tm, 0.3, 1.5))) + 116 * S.ease(S.seg(tm, 5.6, 6.6));
      o.drop = 1 - S.seg(tm, 1.5, 2.6); o.wet = true; o.th = Math.exp(S.lerp(Math.log(DROP), Math.log(TFILM), b));
      [-1, 1].forEach(sd => {
        const x = sd < 0 ? 260 - gap - 46 : 260 + gap;
        S.rrect(g, x, 104, 46, 92, 4, { fill: S.rgba(T.tx, 0.2), color: T.tx2 });
        if (b > 0) S.rrect(g, sd < 0 ? x + 46 - 30 * b : x, 150 - 34 * b, 30 * b, 68 * b, 6, { fill: S.rgba(T.ac, 0.4) });
        if (sd < 0) S.text(g, 'filter paper', x + 46, 92, { size: 11, color: T.tx2, align: 'right', baseline: 'bottom' });
      });
    } else if (st === 3) {
      const tm = t % 8, fall = Math.pow(S.seg(tm, 1.2, 1.6), 2);
      o.gy = 150 + 228 * fall; o.wet = true; o.inCryo = tm >= 1.6;
      if (o.inCryo) o.lt = S.lerp(-7, -2, S.seg(tm, 1.6, 5.6));
      if (tm < 1.6) S.arrow(g, 300, 150, 300, 240, { color: T.tx2, width: 2 });
      if (tm < 1.6) S.text(g, 'released: about a tenth\nof a second to the cup', 310, 190, { size: 11, color: T.tx2 });
      if (o.inCryo && !eth) for (let k = 0; k < 16; k++) { const u = (tm * (0.5 + hash(k, 1, 1)) + hash(k, 2, 2)) % 1; S.circle(g, 260 + (hash(k, 3, 3) - 0.5) * 30 * (1 + u), 400 - u * 74, 2 + 3 * u, { color: T.tx, width: 1, alpha: 0.8 * (1 - u) }); }
      if (o.inCryo && !eth) S.text(g, 'the nitrogen boils\naround the warm grid', 420, 330, { size: 11, color: T.ac4 });
    } else if (st === 4) {
      const tm = t % 10, a1 = S.ease(S.seg(tm, 0.6, 1.6)), a2 = S.ease(S.seg(tm, 1.6, 2.6)), a3 = S.ease(S.seg(tm, 2.6, 3.6));
      o.gy = 378 - 74 * a1 + 76 * a3; o.gx = 260 + 96 * a2; o.wet = true; o.inCryo = true;
      S.rrect(g, 338, 362, 36, 60, 4, { color: T.ac5, fill: S.rgba(T.ac5, 0.14), width: 1.5 });
      S.text(g, 'grid box', 356, 436, { size: 11, color: T.ac5, align: 'center' });
      S.text(g, 'from here on:\nstorage dewar,\ntransfer station,\nmicroscope.\nAlways in or just\nabove liquid nitrogen', 420, 380, { size: 11, color: T.tx2 });
    }
    /* tweezers and grid */
    S.path(g, [[o.gx - 7, o.gy - 230], [o.gx - 1.5, o.gy - 30], [o.gx + 1.5, o.gy - 30], [o.gx + 7, o.gy - 230]], { close: true, fill: S.rgba(T.ac5, 0.45), color: T.ac5, width: 1 });
    if (o.drop > 0) { g.save(); g.fillStyle = S.rgba(T.ac, 0.6); g.beginPath(); g.ellipse(o.gx + 1.5, o.gy, 1.5 + 12 * o.drop, 31, 0, -Math.PI / 2, Math.PI / 2); g.fill(); g.restore(); }
    if (o.wet) [-3, 3].forEach(d => S.line(g, o.gx + d, o.gy - 32, o.gx + d, o.gy + 32, { color: T.ac, width: 1.5 }));
    S.rrect(g, o.gx - 1.5, o.gy - 34, 3, 68, 1, { fill: T.ac5 });
    if (st < 3) { S.callout(g, 'grid, edge-on\n(3 mm across)', o.gx - 2, o.gy + 26, o.gx - 62, o.gy + 62, { size: 11, color: T.ac5, align: 'right' }); S.text(g, 'tweezers', o.gx + 12, 62, { size: 11, color: T.ac5 }); }
    return o;
  }

  CX.widget('wp05-plunge', {
    primary: ['cryo'],
    title: 'Plunge freezing', animate: true,
    caption: 'Left: the apparatus from the side, with the grid seen edge-on. Right: what happens at the scale of one hole in the support film, drawn to scale. ' +
             'Step through the five stages. At step 4, switch the cryogen to liquid nitrogen and compare the two cooling curves.',
    width: 880, height: 470,
    controls: [
      { id: 'cryo', type: 'select', label: 'Cryogen in the cup', value: 'ethane', options: [['ethane', 'Liquid ethane at 93 K, cooled by nitrogen'], ['ln2', 'Liquid nitrogen at 77 K']] },
    ],
    steps: [
      { title: 'Make the grid wettable', text: 'A grid straight from the box repels water: a drop would bead up instead of spreading. In a <b>glow discharge</b>, a little gas at low pressure is turned into a plasma for about half a minute. Its charged molecules strike the support film and leave it clean and water-loving, so that the sample can spread into an even layer.' },
      { title: 'Apply the sample', text: 'The grid is held by its rim in fine tweezers, inside a chamber kept so humid that nothing evaporates. A pipette adds <b>3 \u00b5L</b> of protein solution. On a 3 mm grid that is a layer nearly half a millimetre deep: about ten thousand times too thick.' },
      { title: 'Blot', text: 'Filter paper is pressed against the grid for a few seconds and soaks up almost everything. What stays behind is a film held in each hole by surface tension, <b>a few tens of nanometres</b> thick: barely thicker than the particles. Blotting time and pressure set the thickness, and finding good values is most of the craft.' },
      { title: 'Plunge', text: 'A moment later the tweezers are shot downward into the cryogen. The film has so little heat to lose that in ethane it crosses the whole range in which ice could form in about <b>ten millionths of a second</b>. The water becomes glass, and every particle stops where it was.' },
      { title: 'Keep it cold', text: 'The grid is moved through the cold gas into a small box under liquid nitrogen. Keep it below the approximately <b>136 K (−137 °C)</b> glass transition during storage, transfer and imaging. Warming restores mobility; the crystallisation time depends on temperature and preparation, rather than one instantaneous threshold.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), st = v.step, cryo = v.cryo, eth = cryo === 'ethane', t = v.stepT;
      S.panel(g, 552, 6, 322, 458, { title: ['Before and after: a drop of water on the film', 'One hole, seen edge-on', 'One hole, seen edge-on', 'One hole, seen edge-on', 'The temperatures that matter'][st] });
      if (st === 0) {
        glowScene(g, T, t);
        const deg = S.lerp(85, 14, S.ease(S.seg(t % 9, 1.2, 5)));
        droplet(g, T, 712, 150, 85, 'before: the water beads up');
        droplet(g, T, 712, 330, deg, deg > 15 ? 'during the glow discharge' : 'after: the water spreads out');
        api.readout('<span class="k">contact angle</span> <b>' + deg.toFixed(0) + '\u00b0</b> \u00b7 below about 20\u00b0 a drop spreads into a film instead of standing as a bead' +
          '<br>The effect wears off within the hour as the film collects grease from the air again, so grids are treated just before use.');
        return;
      }
      const o = plunger(g, T, st, t, cryo);
      if (st === 1) {
        hole(g, T, { L: o.wet ? DROP : 0, shape: 0, mob: 1, t: v.t, ice: 0 }); gauge(g, T, o.wet ? DROP : 0);
        api.readout('<span class="k">applied</span> <b>3 \u00b5L</b> = 3 mm\u00b3 on a disc of 7 mm\u00b2 \u00b7 <span class="k">depth of liquid</span> <b>about 0.4 mm</b> \u00b7 <span class="k">wanted</span> <b>about 50 nm</b>' +
          '<br>The close-up shows 1.5 \u00b5m of a layer that is three hundred times deeper. The dots are particles 25 nm across, jostled by the water.');
      } else if (st === 2) {
        const L = o.th / 2;
        hole(g, T, { L: L, shape: S.clamp01(1 - (L - TFILM / 2) / 250), mob: 1, t: v.t, ice: 0 }); gauge(g, T, o.th);
        api.readout('<span class="k">depth of liquid</span> <b>' + fmtLen(o.th / 1000) + '</b> \u00b7 <span class="k">removed by the paper</span> <b>' + (100 * (1 - o.th / DROP)).toFixed(o.th < 4200 ? 2 : 0) + ' %</b>' +
          '<br>All but about one part in seven thousand of the drop goes into the paper. The film that is left is thinner in the middle of each hole than at the rim.');
      } else if (st === 3) {
        const tr = o.lt == null ? 0 : Math.pow(10, o.lt), Tk = o.inCryo ? Tfilm(cryo, tr) : 293, cold = Tk < 137;
        hole(g, T, { L: TFILM / 2, shape: 1, mob: S.clamp01((Tk - 136) / 150), t: v.t, ice: cold ? (eth ? 1 : 2) : 0, gas: o.inCryo && !eth ? 1 : 0 });
        S.text(g, o.inCryo ? Tk.toFixed(0) + ' K' : '293 K', PXC, 96, { size: 20, bold: true, color: cold ? (eth ? T.ac3 : T.ac4) : T.tx, align: 'center' });
        S.text(g, !o.inCryo ? 'liquid film, about to be plunged' : cold ? (eth ? 'vitreous ice: no crystals' : 'too slow: ice crystals likely') : 'cooling\u2026 ' + fmtTime(tr) + ' after entry',
          PXC, 122, { size: 11.5, color: cold ? (eth ? T.ac3 : T.ac4) : T.tx2, align: 'center' });
        if (o.inCryo && !eth) S.text(g, 'nitrogen gas: an insulating jacket', PXC, 160, { size: 11, color: T.tx2, align: 'center' });
        coolPlot(g, T, api, cryo, o.lt);
        const rate = 137 / tCross(cryo);
        api.readout('<span class="k">cryogen</span> <b>' + (eth ? 'liquid ethane, 93 K' : 'liquid nitrogen, 77 K') + '</b> \u00b7 <span class="k">time between 273 K and 136 K</span> <b>' + fmtTime(tCross(cryo)) +
          '</b> · <span class="k">mean cooling rate there</span> <b>' + CX.fmtSI(rate, 2) + ' K/s</b>' +
          '<br>Chapter 3’s two-resistance estimate: T = Tc + (293 − Tc) exp(−t/τ), τ = ρcp d/(2h) + d²/(π²α). Here d = 60 nm, ρcp = 4.2×10⁶ J m⁻³ K⁻¹, α = 1.3×10⁻⁷ m²/s; h = 2×10⁴ (ethane) or 300 (nitrogen) W m⁻² K⁻¹. The conduction term is only 2.8 ns. These representative coefficients do not predict every grid.' +
          '<br>Compare the full temperature path, not just its mean rate, with the pure-water benchmark of 6.4×10⁶ K/s (Mowry et al. 2025). ' +
          (eth ? 'Deeply subcooled ethane maintains much better thermal contact; the model neglects any transient boiling.' : 'Nitrogen is at its boiling point; the low heat-transfer coefficient represents the insulating vapour layer.'));
      } else {
        thermometer(g, T, 80);
        api.readout('<span class="k">vitreous ice is safe below</span> <b>136 K</b> \u00b7 <span class="k">liquid nitrogen</span> <b>77 K</b> \u00b7 <span class="k">margin</span> <b>59 K</b>' +
          '<br>Keep a safety margin below the glass transition. Warming during transfer risks irreversible crystallisation; the time required depends strongly on temperature (Dubochet et al., 1988, §3.6).');
      }
    },
  });
})();

/* ====================================================================== */
/* 4. The grid at every scale                                             */
/* ====================================================================== */
(function () {
  /* everything in micrometres: a 3.05 mm grid, 300 mesh, R1.2/1.3 support film, apoferritin */
  const RG = 1525, RIM = 230, PITCH = 25400 / 300, BAR = 25, OPEN = PITCH - BAR, HP = 2.5, HD = 1.2, PD = 0.012, NPART = 130;
  const SQI = 2, SQJ = -1, TX = SQI * PITCH + 3 * HP + 0.15, TY = SQJ * PITCH + 2 * HP + 0.07;      /* the point we zoom towards */
  const F0 = 3500, F1 = 0.1, VX = 12, VY = 12, VS = 440;
  /* ice thickness of a square in nm: a gradient across the grid, as blotting leaves it; 0 = film broken */
  function iceOf(i, j) {
    if (i === SQI && j === SQJ) return 40;
    if (hash(i, j, 7) < 0.06) return 0;
    return Math.max(8, 10 + 170 * Math.pow((i + 0.6 * j + 26) / 52, 1.5) + 50 * (hash(i, j, 3) - 0.5));
  }
  const LADDER = [[3050, 'the grid: 3 mm', 'a sesame seed across'], [PITCH, 'mesh pitch: 85 \u00b5m', 'the width of a hair'], [HP, 'hole to hole: 2.5 \u00b5m', ''], [HD, 'one hole: 1.2 \u00b5m', 'the size of a bacterium'],
    [0.04, 'ice: about 40 nm thick', ''], [PD, 'apoferritin: 12 nm', '']];
  const MODES = [[2800, 'Atlas', '\u00d7150'], [35, 'Square', '\u00d72 000'], [10, 'Hole', '\u00d78 000'], [0.4, 'Exposure', '\u00d7100 000']];
  const BARS = [1000, 500, 200, 100, 50, 20, 10, 5, 2, 1, 0.5, 0.2, 0.1, 0.05, 0.02];

  CX.widget('wp05-zoom', {
    primary: ['z', 'go'],
    title: 'From the whole grid to one protein',
    caption: 'One continuous zoom over a factor of 35 000, with every part at its real size. The dashed outline marks what the next stage of the zoom will show. ' +
             'Drag the slider, or let it run. Paler squares have thinner ice; empty ones have lost their film.',
    width: 880, height: 464,
    controls: [
      { id: 'z', label: 'Width of the view', min: 0, max: 1, step: 0.004, value: 0, fmt: x => fmtLen(F0 * Math.pow(F1 / F0, x)) },
      { id: 'go', type: 'play', label: 'Zoom in and out' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), z = CXV.timeline(v, api, { play: 'go', pos: 'z', max: 1, period: 24, pingpong: true, integer: false });
      const F = F0 * Math.pow(F1 / F0, z), s = VS / F, cx = VX + VS / 2, cy = VY + VS / 2;
      /* centre of the view glides from the middle of the grid to the target */
      const k = S.ease(S.clamp01(z / 0.22)), wx0 = TX * k, wy0 = TY * k;
      const X = x => cx + (x - wx0) * s, Y = y => cy + (y - wy0) * s;
      const xa = wx0 - F / 2, xb = wx0 + F / 2, ya = wy0 - F / 2, yb = wy0 + F / 2;
      const barCol = S.mix(T.pane, T.ac5, 0.75), foilCol = S.mix(T.pane, T.ac5, 0.28), iceCol = t => S.mix(T.pane, T.ac, CX.clamp(t / 230, 0.05, 0.9));
      g.save(); g.beginPath(); g.rect(VX, VY, VS, VS); g.clip();
      g.fillStyle = T.pane; g.fillRect(VX, VY, VS, VS);
      S.circle(g, X(0), Y(0), RG * s, { fill: barCol });
      const showHoles = HP * s >= 5, showPart = PD * s >= 0.8;
      let nHoles = 0, nPart = 0; const small = [];
      for (let j = Math.floor(ya / PITCH); j <= Math.ceil(yb / PITCH); j++) for (let i = Math.floor(xa / PITCH); i <= Math.ceil(xb / PITCH); i++) {
        const sx = i * PITCH, sy = j * PITCH;
        if (Math.hypot(Math.abs(sx) + OPEN / 2, Math.abs(sy) + OPEN / 2) > RG - RIM) continue;
        const ice = iceOf(i, j);
        g.fillStyle = !ice ? T.pane : showHoles ? foilCol : S.mix(foilCol, iceCol(ice), 0.55);
        g.fillRect(X(sx - OPEN / 2), Y(sy - OPEN / 2), OPEN * s, OPEN * s);
        if (!showHoles || !ice) continue;
        const na = Math.floor((OPEN / 2 - HD / 2) / HP);
        for (let b = Math.max(-na, Math.floor((ya - sy) / HP)); b <= Math.min(na, Math.ceil((yb - sy) / HP)); b++)
          for (let a = Math.max(-na, Math.floor((xa - sx) / HP)); a <= Math.min(na, Math.ceil((xb - sx) / HP)); a++) {
            const hx = sx + a * HP, hy = sy + b * HP, r = HD / 2 * s, ht = ice * (0.75 + 0.5 * hash(a + 40 * i, b + 40 * j, 5));
            g.fillStyle = iceCol(ht); nHoles++;
            if (r < 1.6) { g.fillRect(X(hx) - r, Y(hy) - r, 2 * r, 2 * r); continue; }
            g.beginPath(); g.arc(X(hx), Y(hy), r, 0, TAU); g.fill();
            if (r > 30) S.circle(g, X(hx), Y(hy), r, { color: S.mix(T.pane, T.ac5, 0.6), width: Math.min(6, 0.012 * s + 1) });
            if (!showPart) continue;
            const hs = (a + 40 * i) * 131 + (b + 40 * j) * 7919;
            for (let q = -1; q < NPART; q++) {
              const rr = q < 0 ? 0 : Math.sqrt(hash(hs, q, 1)) * (HD / 2 - PD), an = hash(hs, q, 2) * TAU;
              const px = q < 0 ? TX : hx + rr * Math.cos(an), py = q < 0 ? TY : hy + rr * Math.sin(an);
              if (q < 0 && (hx !== SQI * PITCH + 3 * HP || hy !== SQJ * PITCH + 2 * HP)) continue;
              if (px < xa - PD || px > xb + PD || py < ya - PD || py > yb + PD) continue;
              const d = PD * s; nPart++;
              if (d < 5) small.push(X(px), Y(py), Math.max(0.8, d / 2));
              else S.circle(g, X(px), Y(py), d * 0.42, { color: T.ac2, width: d * 0.17 });        /* a hollow shell: 12 nm outside, 8 nm cavity */
            }
          }
      }
      g.fillStyle = T.ac2; g.beginPath();
      for (let q = 0; q < small.length; q += 3) { g.moveTo(small[q] + small[q + 2], small[q + 1]); g.arc(small[q], small[q + 1], small[q + 2], 0, TAU); }
      g.fill();
      S.circle(g, X(0), Y(0), RG * s, { color: barCol, width: Math.max(1.5, 2 * s) });
      /* what the next stage shows */
      const next = [[OPEN, 'next: one grid square', 'sq'], [HD, 'next: one hole', 'ho'], [PD * 1.6, 'next: one protein', 'pa']];
      next.forEach(q => {
        const w = q[0] * s; if (w < 3 || w > (q[2] === 'pa' ? 40 : q[2] === 'sq' ? 120 : 190)) return;
        const px = q[2] === 'sq' ? X(SQI * PITCH) : q[2] === 'ho' ? X(SQI * PITCH + 3 * HP) : X(TX), py = q[2] === 'sq' ? Y(SQJ * PITCH) : q[2] === 'ho' ? Y(SQJ * PITCH + 2 * HP) : Y(TY);
        if (q[2] === 'sq') S.rrect(g, px - w / 2 - 3, py - w / 2 - 3, w + 6, w + 6, 2, { color: T.tx, dash: [4, 3], width: 1.5 });
        else S.circle(g, px, py, w / 2 + 4, { color: T.tx, dash: [4, 3], width: 1.5 });
        S.text(g, q[1], px, py - w / 2 - 16, { size: 11.5, color: T.tx, align: 'center', box: true });
      });
      /* name what is in view */
      const tag = (str, wx, wy, col, lo, hi) => { if (F > lo && F < hi) S.text(g, str, X(wx), Y(wy), { size: 11.5, color: col, align: 'center', box: true }); };
      tag('solid rim, for the tweezers', 0, 1410, T.ac5, 1500, 1e9);
      tag('each small square is one opening in the mesh', 0, -1410, T.tx2, 1500, 1e9);
      tag('grid bar (copper or gold)', SQI * PITCH + PITCH / 2, SQJ * PITCH + 0.3 * F, T.ac5, 60, 420);
      tag('support film', SQI * PITCH + 3 * HP + 1.25, SQJ * PITCH + 2 * HP + 1.25, T.ac5, 2.5, 22);
      tag('ice spanning the hole', TX + 0.02 * F, TY + 0.3 * F, T.ac, 0.5, 2.5);
      tag('vitreous ice, about 40 nm thick: you are looking down through it', TX, TY + 0.36 * F, T.ac, 0, 0.5);
      /* scale bar */
      let sb = BARS[BARS.length - 1]; for (let q = 0; q < BARS.length; q++) if (BARS[q] <= F / 3.4) { sb = BARS[q]; break; }
      S.rrect(g, VX + 10, VY + VS - 40, sb * s + 16, 32, 4, { fill: S.rgba(T.bg, 0.85) });
      S.line(g, VX + 18, VY + VS - 16, VX + 18 + sb * s, VY + VS - 16, { color: T.tx, width: 3, cap: 'butt' });
      S.text(g, fmtLen(sb), VX + 18 + sb * s / 2, VY + VS - 28, { size: 11.5, color: T.tx, align: 'center' });
      g.restore();
      S.rrect(g, VX, VY, VS, VS, 0, { color: T.line });

      /* the ladder of sizes */
      const ax = 644, yTop = 40, yBot = 440, LY = um => yTop + (Math.log10(3500) - Math.log10(um)) / (Math.log10(3500) - Math.log10(0.008)) * (yBot - yTop);
      S.text(g, 'VIEWS AT THE MICROSCOPE', ax - 14, 14, { size: 11, color: T.tx3, align: 'right' }); S.text(g, 'REAL SIZES', ax + 14, 14, { size: 11, color: T.tx3 });
      S.line(g, ax, yTop, ax, yBot, { color: T.tx3, width: 1.5 });
      [1000, 100, 10, 1, 0.1, 0.01].forEach(um => S.line(g, ax - 4, LY(um), ax + 4, LY(um), { color: T.tx3 }));
      LADDER.forEach(q => {
        const y = LY(q[0]), on = Math.abs(Math.log10(F / q[0])) < 0.75;
        S.circle(g, ax, y, 3.5, { fill: on ? T.tx : T.tx3 });
        S.text(g, q[1], ax + 14, y - (q[2] ? 7 : 0), { size: 12, color: on ? T.tx : T.tx2, bold: on });
        if (q[2]) S.text(g, q[2], ax + 14, y + 8, { size: 11, color: T.tx3 });
      });
      let best = 0; MODES.forEach((q, i) => { if (Math.abs(Math.log(F / q[0])) < Math.abs(Math.log(F / MODES[best][0]))) best = i; });
      MODES.forEach((q, i) => {
        const y = LY(q[0]), on = i === best;
        S.rrect(g, ax - 164, y - 17, 144, 34, 6, { color: on ? T.ac3 : T.line, fill: on ? S.rgba(T.ac3, 0.14) : T.pane, width: on ? 1.6 : 1 });
        S.text(g, q[1], ax - 92, y - 7, { size: 12, bold: true, color: on ? T.ac3 : T.tx2, align: 'center' });
        S.text(g, q[2] + ', ' + fmtLen(q[0]) + ' wide', ax - 92, y + 8, { size: 11, color: T.tx3, align: 'center' });
        S.line(g, ax - 20, y, ax - 6, y, { color: on ? T.ac3 : T.line });
      });
      const fy = CX.clamp(LY(F), yTop, yBot);
      S.path(g, [[ax - 5, fy], [ax + 5, fy]], { color: T.ac3, width: 4 });
      S.path(g, [[ax + 6, fy], [ax + 13, fy - 5], [ax + 13, fy + 5]], { close: true, fill: T.ac3, color: T.ac3 });
      S.text(g, 'this view: ' + fmtLen(F) + ' wide', VX + 10, VY + 16, { size: 12, bold: true, color: T.ac3, box: true });
      const sqIce = iceOf(SQI, SQJ);
      api.readout('<span class="k">width of the view</span> <b>' + fmtLen(F) + '</b> \u00b7 <span class="k">on a 4096-pixel camera</span> <b>' + fmtLen(F / 4096) + ' per pixel</b>' +
        (showPart ? ' \u00b7 <span class="k">proteins in view</span> <b>' + nPart + '</b>' : showHoles ? ' \u00b7 <span class="k">holes in view</span> <b>' + nHoles + '</b>' : '') +
        '<br>A 300-mesh grid with an R1.2/1.3 film has about 500 holes in each square and several hundred usable squares: a few hundred thousand holes in all. The outlined square has ice ' + sqIce + ' nm thick.');
    },
  });
})();

/* ====================================================================== */
/* 5. Ice thickness and the air-water interface                           */
/* ====================================================================== */
(function () {
  /* side view of one hole, drawn to scale; lengths in nm */
  const HOLE = 1200, A = HOLE / 2, VIEW = 1500, X0 = 20, SCL = 840 / VIEW, YM = 164, FILM = 20, SLAB = 100, YS = 330;
  let RIMF = 0.4;
  const X = x => X0 + (x + VIEW / 2) * SCL;
  const thick = (t, x) => t * (1 + RIMF * Math.min(1, (x / A) * (x / A)));
  const r = CX.rng(404), CAND = [];
  for (let i = 0; i < 520; i++) CAND.push({ x: (r() * 2 - 1) * A, h: r() * 520, u: r(), s: r(), side: r() < 0.5 ? -1 : 1, y: r() * SLAB });
  const re = CX.rng(9), EL = [];
  for (let i = 0; i < 70; i++) EL.push({ x: (re() * 2 - 1) * (A - 10), off: (i + re()) / 70, s: -MFP * Math.log(1 - re() * 0.999999) });   /* distance to the first energy loss */
  const cache = {};
  function scene(t, d, stick) {
    const key = t + '|' + d + '|' + stick + '|' + RIMF; if (cache[key]) return cache[key];
    const dens = Math.min(1.6, Math.pow(12 / d, 1.5)), list = [];           /* illustrative particle concentration, not constant protein mass */
    CAND.forEach(c => {
      const th = thick(t, c.x), room = th - d;
      if (c.h >= th * dens || Math.abs(c.x) > A - d / 2) return;            /* the number of particles follows the volume of water */
      if (room < 0) return;                                                 /* does not fit: excluded */
      list.push({ x: c.x, y: d / 2 + c.y * (SLAB - d) / SLAB, z: stick && c.s < 0.9 ? c.side * room / 2 : (2 * c.u - 1) * room / 2, ov: false });
    });
    list.sort((p, q) => p.x - q.x);
    for (let i = 0; i < list.length; i++) for (let j = i + 1; j < list.length && list[j].x - list[i].x < d; j++)
      if (Math.hypot(list[j].x - list[i].x, list[j].y - list[i].y) < d) { list[i].ov = true; list[j].ov = true; }
    return (cache[key] = { list: list, nov: list.filter(p => p.ov).length, xex: d > t ? A * Math.sqrt(Math.min(1, (d / t - 1) / RIMF)) : 0 });
  }

  CX.widget('wp05-ice', {
    primary: ['th'],
    presets: [
      { label: 'Thinner than the particle', values: { th: 10, d: 12, stick: true, rim: 40 } },
      { label: 'Room for the particle', values: { th: 40, d: 12, stick: true, rim: 40 } },
      { label: 'Much thicker ice', values: { th: 200, d: 12, stick: true, rim: 40 } },
    ],
    title: 'How thick should the ice be?', animate: true,
    caption: 'One hole seen from the side, drawn to scale, with electrons coming down through it. An electron turns red where it loses energy. ' +
             'Below: the same particles seen from above, as the camera sees them. Make the ice thinner than the particle, then several times thicker, and watch both pictures.',
    width: 880, height: 452,
    controls: [
      { id: 'th', label: 'Ice thickness at the centre of the hole', min: 10, max: 250, step: 5, value: 40, unit: 'nm' },
      { id: 'd', label: 'Particle diameter', min: 6, max: 40, step: 1, value: 12, unit: 'nm' },
      { id: 'stick', type: 'check', label: 'Particles stick to the two surfaces', value: true },
      { id: 'rim', label: 'Assumed extra thickness at rim', min: 0, max: 100, step: 5, value: 40, unit: '%' },
    ],
    draw(g, v, api) {
      RIMF = v.rim / 100;
      const T = CX.theme(), t = v.th, d = v.d, sc = scene(t, d, v.stick);
      const iceFill = S.rgba(T.ac, 0.3), foil = S.mix(T.pane, T.ac5, 0.8);
      /* the film of ice: a lens thinner in the middle, and a thin skin over the support film */
      const up = [], dn = [];
      for (let x = -VIEW / 2; x <= VIEW / 2; x += 10) {
        const out = Math.abs(x) - A, th = out > 0 ? S.lerp(thick(t, A), FILM + 16, S.ease(Math.min(1, out / 60))) : thick(t, x);
        up.push([X(x), YM - th / 2 * SCL]); dn.push([X(x), YM + th / 2 * SCL]);
      }
      S.path(g, up.concat(dn.slice().reverse()), { close: true, fill: iceFill, color: null });
      S.path(g, up, { color: T.ac, width: 1.3 }); S.path(g, dn, { color: T.ac, width: 1.3 });
      S.rrect(g, X(-VIEW / 2), YM - FILM / 2 * SCL, X(-A) - X(-VIEW / 2), FILM * SCL, 2, { fill: foil });
      S.rrect(g, X(A), YM - FILM / 2 * SCL, X(VIEW / 2) - X(A), FILM * SCL, 2, { fill: foil });
      /* where the ice is thinner than the particle */
      if (sc.xex > 0) {
        const yt = YM - thick(t, 0) / 2 * SCL - 26;
        S.line(g, X(-sc.xex), yt + 10, X(sc.xex), yt + 10, { color: T.ac4, width: 2 });
        S.line(g, X(-sc.xex), yt + 5, X(-sc.xex), yt + 15, { color: T.ac4, width: 2 }); S.line(g, X(sc.xex), yt + 5, X(sc.xex), yt + 15, { color: T.ac4, width: 2 });
        S.text(g, sc.xex >= A - 1 ? 'thinner than the particle everywhere: nothing fits' : 'thinner than the particle here: none fit', X(0), yt - 4, { size: 11.5, color: T.ac4, align: 'center', box: true });
      }
      /* particles */
      sc.list.forEach(p => S.circle(g, X(p.x), YM + p.z * SCL, d / 2 * SCL, { fill: T.ac2 }));
      /* electrons */
      const yA = 22, yB = 296;
      EL.forEach(e => {
        const th = thick(t, e.x), hit = e.s < th, yEvt = YM - th / 2 * SCL + e.s * SCL;
        const y = yA + ((v.t * 0.22 + e.off) % 1) * (yB - yA), red = hit && y > yEvt;
        if (hit && Math.abs(y - yEvt) < 7) S.glow(g, X(e.x), yEvt, 10, T.ac4, 0.9);
        S.glow(g, X(e.x), y, 4.5, red ? T.ac4 : T.tx, 0.95);
      });
      /* labels */
      S.text(g, 'electrons, 300 keV', X0, 14, { size: 11.5, color: T.tx2 }); S.arrow(g, X0 + 108, 8, X0 + 108, 24, { color: T.tx2, width: 1.3, head: 6 });
      S.text(g, 'support film', X0 + 2, YM + 22, { size: 11, color: T.ac5 });
      S.text(g, 'centre: ' + t + ' nm', X(0), YM + thick(t, 0) / 2 * SCL + 18, { size: 11.5, color: T.ac, align: 'center', box: true });
      S.text(g, 'rim: ' + Math.round(thick(t, A)) + ' nm', X(A) - 8, YM + thick(t, A) / 2 * SCL + 18, { size: 11.5, color: T.ac, align: 'right', box: true });
      S.callout(g, 'both surfaces met the air\nuntil the moment of freezing', X(-A * 0.72), YM - thick(t, -A * 0.72) / 2 * SCL, X(-A) - 30, Math.max(50, Math.min(YM - 46, YM - thick(t, A) / 2 * SCL - 30)), { size: 11, color: T.tx2 });
      S.line(g, X(VIEW / 2) - 66, 300, X(VIEW / 2) - 66 + 100 * SCL, 300, { color: T.tx, width: 3, cap: 'butt' });
      S.text(g, '100 nm', X(VIEW / 2) - 66 + 50 * SCL, 288, { size: 11, color: T.tx, align: 'center' });
      /* verdict */
      const good = t >= d && t <= d + 40;
      const verdict = t < d ? 'Too thin' : good ? 'About right' : t <= 100 ? 'Thicker than it needs to be' : 'Too thick';
      S.text(g, verdict, 870, 14, { size: 14, bold: true, color: t < d ? T.ac4 : good ? T.ac3 : t <= 100 ? T.ac2 : T.ac4, align: 'right' });
      /* seen from above */
      S.text(g, 'Seen from above, as the camera sees it (a strip of the hole 100 nm wide)', X(-A), YS - 12, { size: 11.5, color: T.tx2 });
      S.rrect(g, X(-A), YS, HOLE * SCL, SLAB * SCL, 0, { fill: iceFill, color: T.ac, width: 1 });
      S.rrect(g, X(-VIEW / 2), YS, X(-A) - X(-VIEW / 2), SLAB * SCL, 0, { fill: foil }); S.rrect(g, X(A), YS, X(VIEW / 2) - X(A), SLAB * SCL, 0, { fill: foil });
      g.save(); g.beginPath(); g.rect(X(-A), YS, HOLE * SCL, SLAB * SCL); g.clip();
      sc.list.forEach(p => S.circle(g, X(p.x), YS + p.y * SCL, d / 2 * SCL, { fill: p.ov ? T.ac4 : T.ac2, alpha: 0.75 }));
      g.restore();
      if (sc.nov) S.text(g, 'red: overlapping another particle', X(A), YS - 12, { size: 11, color: T.ac4, align: 'right' });
      /* what happens to 100 electrons */
      const fC = 1 - Math.exp(-t / MFP), bx = X(-A), bw = HOLE * SCL, by = 414;
      S.text(g, 'Of 100 electrons through the centre of the hole:', bx, by - 12, { size: 11.5, color: T.tx2 });
      S.rrect(g, bx, by, bw, 16, 3, { fill: T.pane, color: T.line });
      S.rrect(g, bx, by, bw * (1 - fC), 16, 3, { fill: S.rgba(T.tx, 0.75) }); S.rrect(g, bx + bw * (1 - fC), by, bw * fC, 16, 3, { fill: T.ac4 });
      S.text(g, Math.round(100 * (1 - fC)) + ' keep all their energy', bx, by + 28, { size: 11, color: T.tx });
      S.text(g, Math.round(100 * fC) + ' lose energy: fog in the image', bx + bw, by + 28, { size: 11, color: T.ac4, align: 'right' });
      const n = sc.list.length;
      api.readout('<span class="k">ice</span> <b>' + t + ' nm</b> at the centre, <b>' + Math.round(thick(t, A)) + ' nm</b> at the rim \u00b7 <span class="k">electrons that lose energy</span> <b>' + pct(fC) +
        '</b> at the centre, <b>' + pct(1 - Math.exp(-thick(t, A) / MFP)) + '</b> at the rim \u00b7 rule: 1 \u2212 exp(\u2212thickness / ' + MFP + ' nm)' +
        '<br><span class="k">particles in this strip</span> <b>' + n + '</b> \u00b7 <span class="k">overlapping in the picture</span> <b>' + (n ? Math.round(100 * sc.nov / n) : 0) + ' %</b> \u00b7 ' +
        (t < d ? 'The film is thinner than the particle in the middle of the hole, so particles are found only near the rim, if anywhere.'
          : good ? 'A single layer: every particle at nearly the same height, little water above and below it.'
          : 'Aim for ice about 20 to 40 nm thicker than the particle: here ' + (d + 20) + ' to ' + (d + 40) + ' nm.') +
        '<br>Adjustable assumption: rim ' + v.rim + '% thicker than centre, with a parabolic profile. The particle concentration is illustrative. When sticking is on, 90% of candidate particles are assigned to surfaces, motivated by the approximately 90% observed across Noble et al.’s (2018) preparations, not a universal fraction.');
    },
  });
})();

/* ====================================================================== */
/* 6. Cryo-FIB milling                                                    */
/* ====================================================================== */
(function () {
  /* side view; lengths in micrometres above the support film, x from the centre of the cell */
  const PXU = 30, CX0 = 440, YF = 350, HALF = 8, HC = 5, LCY = 2.25, LB = 9.6, ROUGH = 1.0;
  const dome = x => { const q = Math.abs(x) / HALF; return q >= 1 ? 0 : HC * Math.pow(1 - q * q * q, 0.6); };
  const OUT = []; for (let i = 0; i <= 80; i++) { const x = -HALF + 2 * HALF * i / 80; OUT.push([x, dome(x)]); }
  const ORG = [[-4.6, 1.2, 0.9, 0.38, 0.3], [4.9, 1.5, 0.85, 0.36, -0.4], [-3.4, 3.3, 0.8, 0.34, 0.5], [4.3, 3.2, 0.7, 0.3, 0.2], [-5.9, 2.3, 0.6, 0.3, 1.2]];   /* mitochondria: x, y, a, b, angle */
  const rv = CX.rng(31), VES = [];
  for (let i = 0; i < 26; i++) { const x = (rv() * 2 - 1) * 7, y = 0.4 + rv() * 4; if (y < dome(x) - 0.4 && Math.hypot((x - 0.5) / 3.6, (y - 2.4) / 1.6) > 1.1) VES.push([x, y, 0.1 + 0.16 * rv()]); }
  const re = CX.rng(53), EL = [];
  for (let i = 0; i < 46; i++) EL.push({ x: re() * 2 - 1, off: (i + re()) / 46, s: -Math.log(1 - re() * 0.999999), u: re() });
  const PX = x => CX0 + x * PXU, PY = y => YF - y * PXU;

  function cell(g, T, alpha, pt) {
    g.save(); g.globalAlpha *= alpha;
    S.path(g, OUT.map(p => [PX(p[0]), PY(p[1])]), { close: true, fill: S.rgba(T.ac, 0.2), color: T.ac, width: 1.5 });
    g.fillStyle = S.rgba(T.ac2, 0.2); g.strokeStyle = T.ac2; g.lineWidth = 1.3;
    g.beginPath(); g.ellipse(PX(0.5), PY(2.4), 3.4 * PXU, 1.45 * PXU, 0, 0, TAU); g.fill(); g.stroke();
    g.beginPath(); g.ellipse(PX(1.3), PY(2.6), 0.8 * PXU, 0.5 * PXU, 0, 0, TAU); g.fill();
    ORG.forEach(o => { g.beginPath(); g.ellipse(PX(o[0]), PY(o[1]), o[2] * PXU, o[3] * PXU, o[4], 0, TAU); g.fill(); g.stroke(); });
    VES.forEach(o => { g.beginPath(); g.arc(PX(o[0]), PY(o[1]), o[2] * PXU, 0, TAU); g.stroke(); });
    if (pt > 0) { const m = Math.max(2, Math.round(pt * OUT.length)); S.path(g, OUT.slice(0, m).map(p => [PX(p[0]), PY(p[1]) - 2]), { color: T.ac5, width: 4 }); }
    S.line(g, 0, YF + 1, 880, YF + 1, { color: T.ac5, width: 2.5, cap: 'butt' });
    g.restore();
  }
  /* the specimen with the trenches cut: up and lo are the distances (micrometres) from the mid-plane of the lamella at which
     material survives; f is how far along the beam direction the cut has advanced (0..1) */
  function milled(g, T, al, up, lo, f) {
    cell(g, T, 1, 1);
    const xf = (-LB + 2 * LB * f) * PXU;
    const local = fn => { g.save(); g.translate(PX(0), PY(LCY)); g.rotate(al); fn(); g.restore(); };
    const bands = () => { g.beginPath(); g.rect(-LB * PXU, -8 * PXU, xf + LB * PXU, (8 - up) * PXU); g.rect(-LB * PXU, lo * PXU, xf + LB * PXU, (8 - lo) * PXU); };
    local(() => { bands(); g.fillStyle = T.bg; g.fill(); });
    /* what is left standing in front of and behind this cross-section holds the lamella */
    g.save(); g.translate(PX(0), PY(LCY)); g.rotate(al); bands(); g.rotate(-al); g.translate(-PX(0), -PY(LCY)); g.clip(); cell(g, T, 0.16, 0); g.restore();
    return local;
  }

  CX.widget('wp05-fib', {
    primary: ['th'],
    title: 'Cutting a window into a frozen cell', animate: true,
    caption: 'A vitrified cell on its support film, seen from the side and drawn to scale. Step through the milling. Then change the milling angle and the thickness of the lamella, ' +
             'and see in the last step how many electrons pass through it as it tilts.',
    width: 880, height: 440,
    controls: [
      { id: 'ang', label: 'Milling angle', min: 8, max: 20, step: 1, value: 10, unit: '\u00b0' },
      { id: 'th', label: 'Final lamella thickness', min: 80, max: 400, step: 10, value: 150, unit: 'nm' },
    ],
    steps: [
      { title: 'Too thick to see through', text: 'A cell grown on the grid and plunge-frozen is several micrometres thick, more than ten times the distance an electron travels before it loses energy. Every electron that enters is scattered many times. In the electron microscope this cell is just a black shape.' },
      { title: 'Protect and aim', text: 'The grid goes, still frozen, into a second machine with an ion gun. A layer of <b>platinum</b> is first deposited over everything (usually a sputtered metal coat plus a thicker layer from an organometallic platinum gas): it shields the top of the cell and gives the beam a smooth, hard edge to cut against. The stage is then tilted until the ion beam skims the grid at a shallow angle.' },
      { title: 'Rough milling', text: 'A beam of <b>gallium ions</b> at 30 keV is scanned over two rectangles, one above and one below the slice to be kept. Each ion knocks atoms out of the frozen cell, and the vacuum carries them away. A strong beam (about 0.3 to 1 nanoampere) clears most of the material in roughly half an hour and leaves a slab about a micrometre thick.' },
      { title: 'Polishing', text: 'The current is turned down in stages to a few tens of picoamperes. A weaker beam is finer and gentler, and it shaves the slab from both faces until a <b>lamella</b> 100 to 200 nm thick remains, held between the uncut parts of the cell on either side. The whole job takes roughly an hour per lamella.' },
      { title: 'Into the electron microscope', text: 'The grid is transferred, always cold, to the TEM. Now most electrons cross the lamella without losing energy. The stage is tilted in steps and a picture is taken at each angle: the raw data for a <b>tomogram</b>. The lamella lies at the milling angle to the grid, so the tilt it feels is the stage tilt plus or minus that angle, depending on how the grid is loaded. The widget shows the case where the two add.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), st = v.step, al = v.ang * Math.PI / 180, th = v.th / 1000, tm = v.stepT % 11;
      /* length of the lamella: where its mid-plane lies inside the cell */
      let x0 = null, x1 = null;
      for (let s = -LB; s <= LB; s += 0.05) { const x = s * Math.cos(al), y = LCY - s * Math.sin(al); if (y > 0 && y < dome(x)) { if (x0 === null) x0 = s; x1 = s; } }
      const len = x1 - x0;
      const head = (str, col) => S.text(g, str, 20, 24, { size: 14, bold: true, color: col || T.tx });
      const scaleBar = () => { S.line(g, 760, 416, 760 + 3 * PXU, 416, { color: T.tx, width: 3, cap: 'butt' }); S.text(g, '3 \u00b5m', 760 + 1.5 * PXU, 404, { size: 11, color: T.tx, align: 'center' }); };

      if (st === 0) {
        cell(g, T, 1, 0);
        EL.forEach(e => {
          const x = e.x * 9.8, top = PY(dome(x)), inCell = Math.abs(x) < HALF, yEvt = top + e.s * MFP / 1000 * PXU;
          const y = 16 + ((v.t * 0.2 + e.off) % 1) * 420;
          if (inCell && y > yEvt + 46) return;                                   /* scattered again and again: lost */
          const red = inCell && y > yEvt;
          S.glow(g, PX(x) + (red ? (e.u - 0.5) * (y - yEvt) * 0.9 : 0), y, 4.5, red ? T.ac4 : T.tx, red ? 0.95 * (1 - (y - yEvt) / 46) : 0.95);
        });
        head('A frozen cell on the grid');
        S.text(g, 'electron beam of the TEM', 20, 46, { size: 11.5, color: T.tx2 });
        S.callout(g, 'nucleus', PX(-1.6), PY(2.6), PX(-2.6), PY(5.9), { size: 11, color: T.ac2 });
        S.callout(g, 'mitochondrion', PX(4.9), PY(1.5), PX(8.6), PY(2.4), { size: 11, color: T.ac2 });
        S.callout(g, 'the cell: mostly vitreous ice,\n5 \u00b5m thick in the middle', PX(5.2), PY(3.6), PX(7.6), PY(5.2), { size: 11, color: T.ac });
        S.text(g, 'support film (the grid bars are far away on either side)', 20, YF + 18, { size: 11, color: T.ac5 });
        scaleBar();
        api.readout('<span class="k">thickness of the cell</span> <b>5 \u00b5m</b> = 14 times the ' + MFP + ' nm an electron travels, on average, before losing energy \u00b7 <span class="k">electrons that cross it untouched</span> <b>fewer than 1 in a million</b>' +
          '<br>exp(\u22125000 / ' + MFP + ') \u2248 6 \u00d7 10\u207b\u2077. Only the thin edge of a cell like this one, where it is no more than a few hundred nanometres thick, can be imaged directly.');
        return;
      }
      if (st === 4) {
        const rock = 40 * Math.sin(v.stepT * 0.55), eff = rock + v.ang, er = eff * Math.PI / 180, lost = 1 - Math.exp(-v.th / Math.cos(er) / MFP);
        g.save(); g.translate(PX(0), PY(LCY)); g.scale(0.72, 0.72); g.rotate(rock * Math.PI / 180); g.translate(-PX(0), -PY(LCY));
        milled(g, T, al, th / 2, th / 2, 1);
        g.restore();
        const hw = Math.min(100, 0.72 * Math.min(-x0, x1) * PXU * Math.cos(er) - 8);
        S.rrect(g, PX(0) - hw, 10, 2 * hw, 420, 0, { fill: S.rgba(T.tx, 0.05) });
        EL.forEach(e => {
          const x = PX(0) + e.x * hw, yL = PY(LCY) + (x - PX(0)) * Math.tan(er), y = 30 + ((v.t * 0.22 + e.off) % 1) * 400, red = e.u < lost && y > yL;
          S.glow(g, x, y, 4.5, red ? T.ac4 : T.tx, 0.95);
        });
        head('In the TEM: tilt and record');
        S.text(g, 'electron beam', PX(0), 18, { size: 11.5, color: T.tx2, align: 'center', box: true });
        S.text(g, 'stage tilt ' + (rock >= 0 ? '+' : '\u2212') + Math.abs(rock).toFixed(0) + '\u00b0', 860, 24, { size: 14, bold: true, color: T.tx, align: 'right' });
        S.text(g, 'path through the lamella: ' + (v.th / Math.cos(er)).toFixed(0) + ' nm', 860, 46, { size: 11.5, color: T.tx2, align: 'right' });
        S.glow(g, 26, 396, 4.5, T.tx, 0.95); S.text(g, 'kept all its energy', 36, 396, { size: 11, color: T.tx2 });
        S.glow(g, 26, 414, 4.5, T.ac4, 0.95); S.text(g, 'lost energy in the lamella', 36, 414, { size: 11, color: T.tx2 });
        S.callout(g, 'lamella', PX(0) + 60 * Math.cos(er), PY(LCY) + 60 * Math.sin(er), PX(0) + 170, PY(LCY) - 70, { size: 11, color: T.ac3 });
        S.text(g, 'faint: the uncut cell on either side', 860, 404, { size: 11, color: T.tx2, align: 'right' });
        api.readout('<span class="k">lamella</span> <b>' + v.th + ' nm</b> thick, <b>' + len.toFixed(1) + ' \u00b5m</b> long \u00b7 <span class="k">tilt of the lamella to the beam</span> stage ' + rock.toFixed(0) + '\u00b0 + milling angle ' + v.ang + '\u00b0 = <b>' + eff.toFixed(0) +
          '\u00b0</b> \u00b7 <span class="k">path</span> <b>' + (v.th / Math.cos(er)).toFixed(0) + ' nm</b> \u00b7 <span class="k">electrons that lose energy</span> <b>' + pct(lost) + '</b>' +
          '<br>At 0\u00b0 a ' + v.th + ' nm lamella costs ' + pct(1 - Math.exp(-v.th / MFP)) + ' of the electrons; at 60\u00b0 the path doubles and it costs ' + pct(1 - Math.exp(-2 * v.th / MFP)) + '. This is why lamellae are milled to 100 to 200 nm.');
        return;
      }
      /* steps 1 to 3: in the ion-beam machine */
      const prog = S.ease(S.seg(tm, 0.8, 8));
      let up = th / 2, lo = th / 2, f = 1, active = null;
      if (st === 1) { cell(g, T, 1, S.seg(tm, 0.5, 3.5)); }
      else {
        if (st === 2) { up = lo = ROUGH / 2; f = prog; }
        const big = Math.max(th / 2, ROUGH / 2);
        const local = milled(g, T, al, st === 2 ? up : big, st === 2 ? lo : big, st === 2 ? f : 1);
        if (st === 3 && th / 2 < big) {                                           /* the polishing cut, on top of the rough one */
          local(() => { g.beginPath(); g.rect(-LB * PXU, -big * PXU - 1, 2 * LB * PXU * prog, (big - th / 2) * PXU + 1); g.rect(-LB * PXU, th / 2 * PXU, 2 * LB * PXU * prog, (big - th / 2) * PXU + 1); g.fillStyle = T.bg; g.fill(); });
          g.save(); g.translate(PX(0), PY(LCY)); g.rotate(al); g.beginPath(); g.rect(-LB * PXU, -big * PXU - 1, 2 * LB * PXU * prog, (big - th / 2) * PXU + 1); g.rect(-LB * PXU, th / 2 * PXU, 2 * LB * PXU * prog, (big - th / 2) * PXU + 1);
          g.rotate(-al); g.translate(-PX(0), -PY(LCY)); g.clip(); cell(g, T, 0.16, 0); g.restore();
        }
        active = { prog: prog, done: prog >= 1 };
      }
      /* the ion beam, in the frame of the lamella: x along the beam, y across it. The gun is centimetres away, off to the left. */
      g.save(); g.translate(PX(0), PY(LCY)); g.rotate(al);
      const xs = -14.6 * PXU, PW = LB * PXU * 0.8, aim = S.seg(tm, 4, 5.5);
      if (st === 1) {
        S.line(g, xs, 0, PW, 0, { color: T.ac4, width: 1.3, dash: [6, 5], alpha: aim });
        S.rrect(g, -PW, -3.4 * PXU, 2 * PW, 3.4 * PXU - 15, 0, { color: T.ac4, dash: [5, 4], alpha: aim });
        S.rrect(g, -PW, 15, 2 * PW, 3.4 * PXU - 15, 0, { color: T.ac4, dash: [5, 4], alpha: aim });
        S.text(g, 'to be removed', -PW + 8, -3.4 * PXU + 12, { size: 11, color: T.ac4, alpha: aim }); S.text(g, 'to be removed', PW - 8, 3.4 * PXU - 12, { size: 11, color: T.ac4, alpha: aim, align: 'right' });
        S.text(g, 'keep', PW * 0.55, 0, { size: 11, color: T.ac3, alpha: aim, box: true });
      } else if (!active.done) {
        const xfront = (-LB + 2 * LB * active.prog) * PXU, big = Math.max(th / 2, ROUGH / 2);
        const span = st === 2 ? [ROUGH / 2 * PXU + 2, 3.4 * PXU] : [th / 2 * PXU, big * PXU + 2];
        [-1, 1].forEach(sd => {
          const yb = sd * (span[0] + (span[1] - span[0]) * (0.5 + 0.5 * Math.sin(v.t * (st === 2 ? 5 : 9) + sd)));
          S.line(g, xs, yb, xfront, yb, { color: T.ac4, width: st === 2 ? 3 : 1.5, alpha: 0.7 });
          for (let k = 0; k < 5; k++) { const u = (v.t * 1.6 + k / 5) % 1; S.glow(g, xs + (xfront - xs) * u, yb, st === 2 ? 5 : 3.5, T.ac4, 0.9); }
          for (let k = 0; k < 6; k++) { const u = (v.t * 1.1 + hash(k, sd + 2, 4)) % 1, an = 2.2 + 1.6 * hash(k, sd + 2, 9); S.circle(g, xfront + Math.cos(an) * u * 50, yb - sd * Math.sin(an) * u * 50, 1.8, { fill: T.ac, alpha: 0.9 * (1 - u) }); }
        });
      }
      g.restore();
      /* fixed labels */
      const names = ['', 'Protect the cell and aim the ion beam', 'Rough milling', 'Polishing'];
      head(names[st]);
      if (st === 1) {
        S.callout(g, 'platinum coat', PX(-1.5), PY(dome(-1.5)) - 3, PX(-1.2), PY(6.3), { size: 11, color: T.ac5 });
        const qx = PX(0) - 12 * PXU * Math.cos(al), qy = PY(LCY) - 12 * PXU * Math.sin(al);
        g.save(); g.globalAlpha = aim;
        S.line(g, qx, qy, qx + 74, qy, { color: T.tx2, width: 1, dash: [3, 3] });
        g.strokeStyle = T.tx2; g.lineWidth = 1; g.beginPath(); g.arc(qx, qy, 60, 0, al); g.stroke();
        S.text(g, 'ion beam: ' + v.ang + '\u00b0 to the grid', qx - 60, qy - 14, { size: 11.5, color: T.ac4 });
        g.restore();
      } else {
        const now = st === 2 ? S.lerp(5000, ROUGH * 1000, active.prog) : S.lerp(Math.max(ROUGH * 1000, v.th), v.th, active.prog);
        S.text(g, (st === 2 ? 'beam current about 0.5 nA' : 'beam current 10 to 50 pA') + '\nslab now ' + (now >= 1000 ? (now / 1000).toFixed(1) + ' \u00b5m' : now.toFixed(0) + ' nm') + ' thick', 860, 30, { size: 11.5, color: T.tx2, align: 'right' });
        S.text(g, 'gallium ions, 30 keV, from the ion gun far off to the left', 20, 46, { size: 11.5, color: T.ac4 });
        S.callout(g, st === 2 ? 'slab left by rough milling' : 'the lamella', PX(-2.5 * Math.cos(al)), PY(LCY + 2.5 * Math.sin(al)), PX(4.4), PY(6.6), { size: 11, color: T.ac3 });
        S.text(g, 'faint: the uncut cell in front of and behind this section', 20, YF + 18, { size: 11, color: T.tx2 });
      }
      scaleBar();
      api.readout('<span class="k">milling angle</span> <b>' + v.ang + '\u00b0</b> to the grid \u00b7 <span class="k">lamella</span> <b>' + v.th + ' nm</b> thick and <b>' + len.toFixed(1) + ' \u00b5m</b> long: ' + (len * 1000 / v.th).toFixed(0) + ' times longer than thick' +
        '<br>' + (st === 1 ? 'A shallower angle gives a longer lamella, with more of the cell in it. Below about 8\u00b0 the rim of the grid and its bars get in the way of the beam.'
          : st === 2 ? 'Gallium ions of 30 keV knock atoms out of the surface they strike. They penetrate only a few tens of nanometres, so their damage is confined to thin layers at the cut faces.'
          : 'A ' + v.th + ' nm lamella lets ' + pct(Math.exp(-v.th / MFP)) + ' of the electrons through without energy loss. Thinner is cleaner, but holds less of the cell and bends more easily.'));
    },
  });
})();

/* ====================================================================== */
/* 7. The dose budget                                                     */
/* ====================================================================== */
(function () {
  /* A movie of NFR frames, DF e/A^2 each. In frame j the molecule has already received N_j, and the signal at spatial
     frequency k has faded to q = exp(-N_j / 2 Ncrit(k)) of its original amplitude (chapter 7). Every frame adds its own
     shot noise. The frames are added in Fourier space, either as they are or weighted by q (dose weighting). */
  const DF = 2, NFR = 60, FINE = 5, COARSE = 20, PEAK = 0.9025;
  let D = null, tried = false, movieKey = '';
  function prep() {
    if (tried) return D; tried = true;
    const M = apoModel(); if (!M) return null;
    const n = M.n, NN = n * n, re = Float64Array.from(M.phase), im = new Float64Array(NN);
    const mm = CX.minmax(re);
    CX.fft2(re, im, n, false);
    const ne = new Float32Array(NN), Q = new Float32Array(NFR * NN);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const kx = x < n / 2 ? x : x - n, ky = y < n / 2 ? y : y - n, k = Math.hypot(kx, ky) / (n * M.a), i = y * n + x;
      ne[i] = k > 0 ? NCRIT(k) : 1e9;
      for (let j = 0; j < NFR; j++) Q[j * NN + i] = Math.exp(-(j + 0.5) * DF / (2 * ne[i]));
    }
    return (D = { n, a: M.a, NN, sre: re, sim: im, ne, Q, lim: mm,
      frames: new Float32Array(NFR * NN), states: new Float32Array(NFR * NN) });
  }
  function movie(particles, weighted, seed) {
    const key = [particles, weighted, seed].join('|');
    if (key === movieKey) return;
    const { n, NN } = D, re = new Float64Array(NN), im = new Float64Array(NN);
    const sumR = new Float64Array(NN), sumI = new Float64Array(NN), w2 = new Float64Array(NN), r = CX.rng(900 + seed * 37);
    const per = DF * particles * D.a * D.a;
    for (let j = 0; j < NFR; j++) {
      const o = j * NN;
      for (let i = 0; i < NN; i++) { re[i] = D.sre[i] * D.Q[o + i]; im[i] = D.sim[i] * D.Q[o + i]; }
      CX.fft2(re, im, n, true);
      const counts = CXV.expose(re, n, D.a, { defocus: 1.5, kv: 300, cs: 2.7, w: 0.07, dose: DF * particles, rng: r });
      for (let i = 0; i < NN; i++) { re[i] = counts[i] / per - 1; im[i] = 0; }
      CX.fft2(re, im, n, false);
      for (let i = 0; i < NN; i++) {
        const w = weighted ? D.Q[o + i] : 1;
        sumR[i] += w * re[i]; sumI[i] += w * im[i]; w2[i] += w * w;
        re[i] = sumR[i] / Math.sqrt(w2[i]); im[i] = sumI[i] / Math.sqrt(w2[i]);
      }
      CX.fft2(re, im, n, true); D.frames.set(re, o);
      for (let i = 0; i < NN; i++) {
        const q = Math.exp(-(j + 1) * DF / (2 * D.ne[i]));
        re[i] = D.sre[i] * q; im[i] = D.sim[i] * q;
      }
      CX.fft2(re, im, n, true); D.states.set(re, o);
    }
    movieKey = key;
  }
  const snrU = (ne, d) => 2 * ne * (1 - Math.exp(-d / (2 * ne))) / Math.sqrt(d) / (PEAK * Math.sqrt(ne));   /* frames simply added; 1 = its own best */
  const snrW = (ne, d) => Math.sqrt(ne * (1 - Math.exp(-d / ne))) / (PEAK * Math.sqrt(ne));                  /* frames weighted by q */
  const DS = CX.linspace(0.5, 120, 160), NF = NCRIT(1 / FINE), NC = NCRIT(1 / COARSE);

  CX.widget('wp05-dose', {
    primary: ['dose', 'go', 'again'],
    title: 'Spending the dose budget',
    caption: 'Left: the molecule itself, fading as the dose builds up. Middle: the picture recorded so far, all frames added. Right: how well fine and coarse detail are recorded. ' +
             'Press play, or drag the dose. Then average more particles to see through the noise, and switch on dose weighting.',
    width: 880, height: 350,
    controls: [
      { id: 'dose', label: 'Dose so far', min: 2, max: 120, step: 2, value: 16, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'lm', label: 'Particles averaged', min: 0, max: 4, step: 0.5, value: 2, fmt: x => Math.round(Math.pow(10, x)).toLocaleString('en-US') },
      { id: 'go', type: 'play', label: 'Run the exposure' },
      { id: 'dw', type: 'check', label: 'Dose weighting', value: false },
      { id: 'again', type: 'button', label: 'New noise' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!prep()) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const dose = Math.max(DF, CXV.timeline(v, api, { play: 'go', pos: 'dose', max: 120, period: 14 })), f = CX.clamp(Math.round(dose / DF), 1, NFR);
      const n = D.n, M = Math.pow(10, v.lm), off = (f - 1) * D.NN;
      movie(M, v.dw, v.again);
      api.image([8, 4, 256, 300], D.states.subarray(off, off + D.NN), n, n, { cmap: 'gray', vmin: D.lim[0], vmax: D.lim[1], title: 'Phase object after ' + dose + ' e\u207b/\u00c5\u00b2', xlabel: 'not a microscope image: peak phase 0.1 rad' });
      api.image([270, 4, 256, 300], D.frames.subarray(off, off + D.NN), n, n, { cmap: 'gray', percentile: 0.005, title: 'Recorded: ' + f + ' frames added' + (v.dw ? ', weighted' : ''),
        xlabel: M > 1 ? 'average of ' + Math.round(M).toLocaleString('en-US') + ' such particles' : 'one particle: almost all noise' });
      /* signal-to-noise against dose */
      const p = api.plot({ rect: [530, 0, 348, 304], xlim: [0, 120], ylim: [0, 1.25], xlabel: 'dose so far (e\u207b/\u00c5\u00b2)', ylabel: 'signal-to-noise (best = 1)',
        title: 'How well detail is recorded', xticks: [0, 20, 40, 60, 80, 100, 120], yticks: [0, 0.5, 1], margin: { l: 54, r: 12, b: 42 } });
      p.rect(40, 0, 20, 1.25, { fill: T.ac3, alpha: 0.12 });
      p.ann(50, 0.07, 'typical', { align: 'center', color: T.ac3 });
      [[NF, T.ac2], [NC, T.ac]].forEach(q => {
        p.line(DS, CX.map(DS, d => snrU(q[0], d)), { color: q[1], width: v.dw ? 1.3 : 2.4, dash: v.dw ? [4, 4] : null, alpha: v.dw ? 0.6 : 1 });
        if (v.dw) p.line(DS, CX.map(DS, d => snrW(q[0], d)), { color: q[1], width: 2.4 });
        p.points([dose], [(v.dw ? snrW : snrU)(q[0], dose)], { color: q[1], size: 5 });
      });
      p.vline(dose, { color: T.tx3 });
      p.ann(2.5 * NF + 5, v.dw ? 1.19 : 1.08, FINE + ' \u00c5 detail (helix turns)', { color: T.ac2 });
      p.ann(118, v.dw ? 0.86 : 0.82, COARSE + ' \u00c5 detail (overall shape)', { color: T.ac, align: 'right' });
      if (!v.dw) { p.points([2.513 * NF], [1], { color: T.tx, size: 3 }); p.points([2.513 * NC], [1], { color: T.tx, size: 3 }); }
      S.text(g, v.dw ? 'dashed: frames simply added \u00b7 solid: weighted' : 'small dots: the best dose for each, if the frames are simply added', 704, 322, { size: 11, color: T.tx2, align: 'center' });
      S.text(g, v.dw ? 'Weighted, extra dose no longer harms the fine detail.' : 'Past its best dose, each curve falls: only noise is being added.', 704, 338, { size: 11, color: T.tx2, align: 'center' });
      const qF = Math.exp(-dose / (2 * NF)), qC = Math.exp(-dose / (2 * NC));
      api.readout('<span class="k">dose</span> <b>' + dose + ' e\u207b/\u00c5\u00b2</b> \u00b7 <span class="k">signal left in the molecule</span> at ' + FINE + ' \u00c5 <b>' + pct(qF) + '</b>, at ' + COARSE + ' \u00c5 <b>' + pct(qC) +
        '</b> \u00b7 <span class="k">best dose if frames are simply added</span> ' + FINE + ' \u00c5: <b>' + (2.513 * NF).toFixed(0) + '</b>, ' + COARSE + ' \u00c5: <b>' + (2.513 * NC).toFixed(0) + ' e\u207b/\u00c5\u00b2</b>' +
        '<br>Grant &amp; Grigorieff (2015): N(k) = 0.245k⁻¹·⁶⁶⁵ + 2.81 e⁻/Å², k in Å⁻¹; amplitudes fade as exp(−dose/2N). Every 2 e⁻/Å² frame uses the midpoint dose, CTF at 1.5 µm underfocus (300 kV, Cs 2.7 mm, amplitude fraction 0.07), then Poisson counting noise. Particle averaging is modelled by the equivalent summed electron counts of perfectly aligned identical particles. The curves are normalised per frequency, so a fixed nonzero CTF cancels from their shape. No motion, detector losses, or bubbling; periodic image box.' +
        '<br><span class="k">' + CXV.provenance('apoferritin_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 8. Low-dose practice: search, focus, expose                            */
/* ====================================================================== */
(function () {
  /* top view of an R1.2/1.3 support film; lengths in micrometres from the centre of the target hole */
  const PXU = 78, OX = 300, OY = 226, VW = 600, VH = 452, HD = 1.2, HP = 2.5, RB = 0.55, FW = 0.48, FH = 0.34, SEARCH = 0.3, NE5 = NCRIT(0.2);
  const HOME = [1.25, -1.25];
  let FX = HOME[0], FY = HOME[1], resetSeen = 0;
  const rp = CX.rng(61), DOTS = [];
  for (let j = -1; j <= 1; j++) for (let i = -2; i <= 2; i++) for (let k = 0; k < 60; k++) { const a = rp() * TAU, d = Math.sqrt(rp()) * (HD / 2 - 0.02); DOTS.push([i * HP + d * Math.cos(a), j * HP + d * Math.sin(a)]); }
  const PX = x => OX + x * PXU, PY = y => OY + y * PXU;
  const CYCLE = 12, PH = [[0, 3, 'Search'], [3, 6.5, 'Focus'], [6.5, 10.5, 'Expose']];

  CX.widget('wp05-lowdose', {
    primary: ['fd', 'home'],
    title: 'Search, focus, expose', animate: true, drag: true, hint: 'drag the focus area',
    caption: 'A patch of support film with its holes, seen from above. The cycle repeats: a faint look at the whole field, focusing on a sacrificed spot, then one exposure of the target. ' +
             'Drag the focus circle onto the target hole, or onto a neighbour, and read what it costs.',
    width: 880, height: 452,
    controls: [
      { id: 'fd', label: 'Dose spent on focusing', min: 0.1, max: 30, step: 0.1, value: 0.3, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'ed', label: 'Dose of the exposure', min: 20, max: 80, step: 5, value: 50, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'home', type: 'button', label: 'Put the focus area back' },
    ],
    onmouse(x, y, v, api, kind) {
      if ((kind === 'down' || kind === 'drag') && x < VW) { FX = CX.clamp((x - OX) / PXU, -3.3, 3.3); FY = CX.clamp((y - OY) / PXU, -2.3, 2.3); return true; }
      return false;
    },
    draw(g, v, api) {
      const T = CX.theme(), tc = v.t % CYCLE, ph = tc < 3 ? 0 : tc < 6.5 ? 1 : tc < 10.5 ? 2 : 3;
      if (v.home !== resetSeen) { resetSeen = v.home; FX = HOME[0]; FY = HOME[1]; }
      const foil = S.mix(T.pane, T.ac5, 0.3), ice = S.mix(T.pane, T.ac, 0.3), burn = d => 0.55 * (1 - Math.exp(-d / 25));
      /* how much of the picture the focus beam touches, and which other holes it touches */
      let hitN = 0; const NSX = 24, NSY = 17;
      for (let b = 0; b < NSY; b++) for (let a = 0; a < NSX; a++) if (Math.hypot((a + 0.5) / NSX * FW - FW / 2 - FX, (b + 0.5) / NSY * FH - FH / 2 - FY) < RB) hitN++;
      const frac = hitN / (NSX * NSY), dist = Math.hypot(FX, FY);
      let neigh = false, onIce = false;
      for (let j = -1; j <= 1; j++) for (let i = -2; i <= 2; i++) { const dd = Math.hypot(FX - i * HP, FY - j * HP); if (dd < HD / 2 + RB - 0.02) { if (i || j) neigh = true; else onIce = true; } }
      const focused = ph >= 2 || (ph === 1 && tc > 3.4);
      const eDose = ph === 2 ? v.ed * S.seg(tc, 6.9, 10.3) : ph === 3 ? v.ed : 0, fDose = ph === 1 ? v.fd * S.seg(tc, 3.4, 6.3) : focused ? v.fd : 0;

      g.save(); g.beginPath(); g.rect(0, 0, VW, VH); g.clip();
      g.fillStyle = foil; g.fillRect(0, 0, VW, VH);
      for (let j = -1; j <= 1; j++) for (let i = -2; i <= 2; i++) S.circle(g, PX(i * HP), PY(j * HP), HD / 2 * PXU, { fill: ice, color: S.mix(T.pane, T.ac5, 0.6), width: 2 });
      g.fillStyle = T.ac2; g.beginPath(); DOTS.forEach(d => { g.moveTo(PX(d[0]) + 1.4, PY(d[1])); g.arc(PX(d[0]), PY(d[1]), 1.4, 0, TAU); }); g.fill();
      /* damage already done in this cycle */
      if (fDose > 0) S.circle(g, PX(FX), PY(FY), RB * PXU, { fill: T.ac4, alpha: burn(fDose) });
      if (eDose > 0) S.circle(g, PX(0), PY(0), RB * PXU, { fill: T.ac4, alpha: burn(eDose) });
      /* the beam now */
      if (ph === 0) { g.fillStyle = S.rgba(T.tx, 0.07 + 0.05 * Math.sin(v.t * 6)); g.fillRect(0, 0, VW, VH); }
      if (ph === 1) S.glow(g, PX(FX), PY(FY), RB * PXU * 1.5, T.tx, 0.5 + 0.2 * Math.sin(v.t * 14));
      if (ph === 2) S.glow(g, PX(0), PY(0), RB * PXU * 1.5, T.tx, 0.6);
      /* the three areas */
      S.circle(g, PX(0), PY(0), RB * PXU, { color: T.ac3, width: ph === 2 ? 3 : 1.6 });
      S.rrect(g, PX(-FW / 2), PY(-FH / 2), FW * PXU, FH * PXU, 0, { color: T.ac3, width: 1.5, fill: S.rgba(T.ac3, 0.12) });
      S.circle(g, PX(FX), PY(FY), RB * PXU, { color: T.ac5, width: ph === 1 ? 3 : 1.8, dash: [6, 4] });
      S.line(g, PX(FX) - 7, PY(FY), PX(FX) + 7, PY(FY), { color: T.ac5, width: 1.5 }); S.line(g, PX(FX), PY(FY) - 7, PX(FX), PY(FY) + 7, { color: T.ac5, width: 1.5 });
      S.text(g, 'FOCUS  ' + v.fd + ' e\u207b/\u00c5\u00b2', PX(FX), PY(FY) + (FY < -1.5 ? 1 : -1) * (RB * PXU + 13), { size: 11.5, bold: true, color: T.ac5, align: 'center', box: true });
      S.text(g, 'EXPOSURE  ' + v.ed + ' e\u207b/\u00c5\u00b2', PX(0), PY(0) + RB * PXU + 14, { size: 11.5, bold: true, color: T.ac3, align: 'center', box: true });
      S.callout(g, 'what the camera records', PX(-FW / 2), PY(0), PX(-0.85), PY(0.62) + 30, { size: 11, color: T.ac3, align: 'right' });
      S.text(g, 'SEARCH  ' + SEARCH + ' e\u207b/\u00c5\u00b2 over the whole field', 12, VH - 16, { size: 11.5, bold: true, color: T.tx, box: true });
      S.line(g, VW - 96, VH - 14, VW - 96 + PXU, VH - 14, { color: T.tx, width: 3, cap: 'butt' }); S.text(g, '1 \u00b5m', VW - 96 + PXU / 2, VH - 26, { size: 11, color: T.tx, align: 'center', box: true });
      g.restore();
      S.rrect(g, 0.5, 0.5, VW - 1, VH - 1, 0, { color: T.line });
      /* the cycle */
      PH.forEach((q, i) => {
        const on = ph === i, x = 14 + i * 104;
        S.rrect(g, x, 12, 96, 26, 5, { fill: T.bg, color: on ? T.tx : T.line, width: on ? 1.8 : 1 });
        S.text(g, (i + 1) + '. ' + q[2], x + 48, 25, { size: 12, bold: on, color: on ? T.tx : T.tx2, align: 'center' });
        if (on) S.rrect(g, x + 4, 33, 88 * S.seg(tc, q[0], q[1]), 2.5, 1, { fill: T.tx });
      });
      if (ph === 3) S.text(g, 'move to the next hole \u2192', 14 + 3 * 104, 25, { size: 12, color: T.tx, box: true });

      /* the bill */
      const px0 = 616, pre = SEARCH + frac * v.fd, lx = d => px0 + 4 + 244 * CX.clamp((Math.log10(d) + 2) / 4, 0, 1);
      S.text(g, 'What the target has received', px0, 20, { size: 12.5, bold: true, color: T.tx });
      S.text(g, 'before its picture is taken', px0, 36, { size: 12.5, bold: true, color: T.tx });
      const row = (y, name, d, col) => {
        S.text(g, name, px0, y, { size: 11.5, color: T.tx2 });
        S.rrect(g, px0 + 4, y + 10, 244, 12, 3, { fill: T.pane, color: T.line });
        if (d > 0.01) S.rrect(g, px0 + 4, y + 10, lx(d) - px0 - 4, 12, 3, { fill: col });
        S.text(g, d < 0.1 ? d.toFixed(2) : d.toFixed(1), px0 + 252, y, { size: 11.5, color: T.tx, align: 'right', mono: true });
      };
      row(66, 'from searching', SEARCH, T.tx2);
      row(110, 'from focusing (average over the picture)', frac * v.fd, T.ac4);
      row(154, 'total before the exposure', pre, frac > 0 ? T.ac4 : T.ac3);
      row(198, 'the exposure itself', v.ed, T.ac3);
      [0.01, 0.1, 1, 10, 100].forEach(d => S.text(g, String(d), lx(d), 232, { size: 11, color: T.tx3, align: d === 0.01 ? 'left' : d === 100 ? 'right' : 'center' }));
      S.text(g, 'e\u207b/\u00c5\u00b2, logarithmic scale', px0 + 126, 248, { size: 11, color: T.tx3, align: 'center' });
      const keep = Math.exp(-(SEARCH + v.fd) / (2 * NE5)), ok = frac === 0;
      S.text(g, ok ? '\u2713 The target is fresh' : '\u2717 The target is pre-exposed', px0, 284, { size: 14, bold: true, color: ok ? T.ac3 : T.ac4 });
      S.text(g, ok ? 'Its first electrons, the ones that carry\nthe fine detail, all go into the picture.'
        : Math.round(frac * 100) + ' % of the picture was hit by the focus\nbeam first. There, only ' + Math.round(keep * 100) + ' % of the 5 \u00c5\nsignal is left when the exposure starts.', px0, 304, { size: 11.5, color: T.tx2, baseline: 'top' });
      const warn = neigh ? 'The focus beam also burns part of a\nneighbouring hole: its turn is spoiled.' : dist > 3 ? 'Far from the target: the film may sit at\na different height there, so the focus\nfound here may not hold at the target.'
        : onIce && ok ? 'On the ice of the target hole, next to\nthe camera field: allowed, but close.' : ok ? 'On the support film, close to the target:\nwhere a focus area belongs.' : '';
      S.text(g, warn, px0, 372, { size: 11.5, color: neigh || dist > 3 ? T.ac2 : T.tx2, baseline: 'top' });
      api.readout('<span class="k">focus area</span> <b>' + dist.toFixed(1) + ' \u00b5m</b> from the target \u00b7 <span class="k">dose on the target before its exposure</span> <b>' + (pre < 0.1 ? pre.toFixed(2) : pre.toFixed(1)) +
        ' e\u207b/\u00c5\u00b2</b> \u00b7 <span class="k">dose on the focus area</span> <b>' + (SEARCH + v.fd).toFixed(1) + ' e\u207b/\u00c5\u00b2</b> per cycle, and nobody minds' +
        '<br>Searching costs ' + SEARCH + ' e\u207b/\u00c5\u00b2: it removes ' + (100 * (1 - Math.exp(-SEARCH / (2 * NE5)))).toFixed(1) + ' % of the 5 \u00c5 signal. Focusing with ' + v.fd + ' e\u207b/\u00c5\u00b2 on the target itself would remove ' +
        Math.round(100 * (1 - Math.exp(-v.fd / (2 * NE5)))) + ' %. Search and default focus are 0.3 e⁻/Å², inside chapter 14’s 0.1–0.5 range for hole/template imaging and autofocus. Example geometry: beams 1.1 µm across, holes 1.2 µm; camera field 0.48 × 0.34 µm.');
    },
  });
})();

})();
