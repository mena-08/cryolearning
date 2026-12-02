/* Chapter 11 widgets - subtomogram averaging and in-situ structural biology */
(function () {
"use strict";
const ANG = '\u00c5';
const DEG = '\u00b0';
const D2R = Math.PI / 180;
const SQ2PI = Math.sqrt(2 * Math.PI);

/* ---- normal tail, Numerical-Recipes erfcc (fractional error < 1.2e-7) ---- */
function erfc(x) {
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const ans = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 +
    t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 +
    t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? ans : 2 - ans;
}
const sf = x => 0.5 * erfc(x / Math.SQRT2);          /* P(Z > x) */
/* plain-ASCII tick labels: CX.fmtSI uses superscript glyphs that canvas fonts may lack */
function logFmt(v) {
  if (!(v > 0)) return '0';
  const e = Math.round(Math.log10(v));
  if (e >= 0 && e <= 3) return String(Math.round(v));
  if (e < 0 && e >= -3) return v.toFixed(-e);
  return '1e' + e;
}
const pdf = x => Math.exp(-0.5 * x * x) / SQ2PI;

/* ================================================================== */
/*  1. template-matching score distribution                            */
/* ================================================================== */
CX.widget('w11-tm', {
  title: 'Template-matching scores: where the threshold has to go',
  caption: 'Left: the expected number of peaks per unit score. The broad curve is pure noise - ' +
           'a single noise trial rarely scores above 3 sigma, but there are 10^10 trials, so the ' +
           'noise tail reaches about 7 sigma on its own. The narrow curve is the real particles. ' +
           'Right: the precision-recall trade-off as the threshold sweeps. Drag the separation ' +
           'down to 5 sigma and watch high precision become available only at a small recall - ' +
           'most true particles are lost - which is the regime a small complex in a cell is in.',
  width: 920, height: 386,
  controls: [
    { id: 'logm', label: 'log\u2081\u2080 (number of trials)', min: 6, max: 12, step: 0.2, value: 10.6, unit: '' },
    { id: 'ntrue', label: 'True particles present', min: 50, max: 5000, step: 50, value: 800, unit: '' },
    { id: 'dp', label: 'Separation of the true peak', min: 3, max: 14, step: 0.25, value: 6.5, unit: '\u03c3' },
    { id: 'thr', label: 'Threshold', min: 3, max: 12, step: 0.1, value: 6.3, unit: '\u03c3' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const M = Math.pow(10, v.logm);
    const emax = Math.sqrt(2 * Math.log(M));
    const fp = M * sf(v.thr), tp = v.ntrue * sf(v.thr - v.dp);
    const prec = (tp + fp) > 0 ? tp / (tp + fp) : 0;
    const rec = sf(v.thr - v.dp);

    /* ---------------- left: expected count density ---------------- */
    const xs = CX.linspace(0, 16, 500);
    const yn = CX.map(xs, x => Math.max(1e-3, M * pdf(x)));
    const yt = CX.map(xs, x => Math.max(1e-3, v.ntrue * pdf(x - v.dp)));
    const top = Math.pow(10, Math.ceil(Math.log10(M)) + 0.3);
    const p = ctx.plot({
      rect: [0, 6, 470, 380],
      xlim: [0, 16], ylim: [1e-3, top], ylog: true,
      xlabel: 'score  (units of the null standard deviation \u03c3)',
      ylabel: 'expected peaks per unit \u03c3',
      title: 'what the score histogram is made of',
      margin: { l: 72, r: 14, t: 26, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: logFmt,
    });
    const above = [], an = [], at = [], lo = [];
    for (let i = 0; i < xs.length; i++) if (xs[i] >= v.thr) {
      above.push(xs[i]); an.push(yn[i]); at.push(yt[i]); lo.push(1e-3);
    }
    if (above.length > 1) {
      p.fill(above, lo, an, { color: T.ac4, alpha: 0.26 });
      p.fill(above, lo, at, { color: T.ac3, alpha: 0.30 });
    }
    p.line(xs, yn, { color: T.ac4, width: 2, label: 'noise (10^' + v.logm.toFixed(1) + ' trials)' });
    p.line(xs, yt, { color: T.ac3, width: 2, label: 'true particles' });
    p.vline(v.thr, { color: T.ac, dash: null, width: 2 });
    p.vline(emax, { color: T.ac2, dash: [5, 4], width: 1.6 });
    p.ann(v.thr, top * 0.30, ' threshold', { color: T.ac, align: 'left', box: true });
    p.ann(emax, top * 0.0025, ' E[max] of noise', { color: T.ac2, align: 'left', box: true });
    p.hline(1, { color: T.tx3, dash: [2, 4] });
    p.ann(0.25, 2.3, 'one peak', { color: T.tx3, align: 'left' });
    p.ann(v.thr + 0.25, top * 0.0025, '', { color: T.ac2, align: 'left' });
    p.legend({ loc: 'br' });

    /* ---------------- right: precision-recall ---------------- */
    const zz = CX.linspace(2, 15, 300);
    const rr = CX.map(zz, z => sf(z - v.dp));
    const pp = CX.map(zz, z => {
      const f = M * sf(z), t2 = v.ntrue * sf(z - v.dp);
      return (t2 + f) > 0 ? t2 / (t2 + f) : 0;
    });
    const q = ctx.plot({
      rect: [478, 6, 442, 380],
      xlim: [0, 1], ylim: [0, 1.04],
      xlabel: 'recall  =  fraction of true particles kept',
      ylabel: 'precision  =  TP / (TP + FP)',
      title: 'the trade-off as the threshold sweeps',
      margin: { l: 62, r: 16, t: 26, b: 46 },
      xfmt: x => x.toFixed(1), yfmt: y => y.toFixed(1),
    });
    q.line(rr, pp, { color: T.ac5, width: 2.2 });
    q.points([rec], [prec], { color: T.ac, size: 5.5 });
    q.ann(CX.clamp(rec, 0.02, 0.72), CX.clamp(prec, 0.06, 0.94),
          '  \u03c3 = ' + v.thr.toFixed(1), { color: T.ac, align: 'left', box: true });
    q.hline(0.9, { color: T.tx3, dash: [3, 4] });
    q.ann(0.02, 0.935, '90 % pure', { color: T.tx3, align: 'left' });

    ctx.readout(
      'trials <b>' + CX.fmtSI(M, 3) + '</b> &nbsp;\u00b7&nbsp; expected maximum of pure noise ' +
      '\u221a(2 ln M) = <b>' + emax.toFixed(2) + '\u03c3</b> (leading order) &nbsp;\u00b7&nbsp; threshold <b>' +
      v.thr.toFixed(1) + '\u03c3</b>' +
      '<br>expected false positives <b>' + CX.fmtSI(fp, 3) + '</b> &nbsp;\u00b7&nbsp; ' +
      'true positives kept <b>' + tp.toFixed(0) + '</b> of ' + v.ntrue +
      ' &nbsp;\u00b7&nbsp; precision <b>' + (100 * prec).toFixed(1) + ' %</b>' +
      ' &nbsp;\u00b7&nbsp; recall <b>' + (100 * rec).toFixed(1) + ' %</b>' +
      '<br><span class="k">A threshold below E[max] will almost certainly admit noise peaks. Because ' +
      'the null tail is so steep, moving the threshold by one \u03c3 changes the false-positive ' +
      'count by two to three orders of magnitude - which is why the threshold must be set from ' +
      'the null statistics, not by eye.</span>'
    );
  }
});

/* ================================================================== */
/*  2. filling the missing wedge by averaging over orientations        */
/* ================================================================== */
const NG = 128, KBAND = 0.44, K0F = 0.050, NB = 720, NMAX = 200;

const GEO = (function () {
  const ang = new Int32Array(NG * NG), kr2 = new Float64Array(NG * NG);
  const band = new Uint8Array(NG * NG);
  for (let iz = 0; iz < NG; iz++) {
    const kz = (iz - NG / 2) / NG;
    for (let ix = 0; ix < NG; ix++) {
      const kx = (ix - NG / 2) / NG, i = iz * NG + ix;
      let a = Math.atan2(kz, kx) / D2R; if (a < 0) a += 360;
      ang[i] = Math.min(NB - 1, Math.floor(a * NB / 360));
      kr2[i] = kx * kx + kz * kz;
      band[i] = kr2[i] <= KBAND * KBAND ? 1 : 0;
    }
  }
  return { ang: ang, kr2: kr2, band: band };
})();

/* particle in-plane orientations: golden-ratio sequence inside +/- spread/2 */
function theta(p, spread) {
  const u = ((p + 0.5) * 0.6180339887498949) % 1;
  return spread * (u - 0.5);
}

/* coverage count per angular bin after n particles */
function coverage(n, amax, spread) {
  const cov = new Int32Array(NB);
  for (let p = 0; p < n; p++) {
    const th = theta(p, spread);
    for (let b = 0; b < NB; b++) {
      let psi = b * 360 / NB - th;
      psi = ((psi % 180) + 180) % 180;        /* into [0,180) */
      if (psi > 90) psi -= 180;               /* into [-90,90) */
      if (Math.abs(psi) <= amax) cov[b]++;
    }
  }
  return cov;
}

let FCACHE = { key: null };
function curves(amax, spread) {
  const key = amax + '|' + spread;
  if (FCACHE.key === key) return FCACHE.val;
  const cov = new Int32Array(NB);
  const frac = new Float64Array(NMAX + 1), iso = new Float64Array(NMAX + 1);
  const uni = new Float64Array(NMAX + 1);
  const c2 = new Float64Array(NB), s2 = new Float64Array(NB);
  for (let b = 0; b < NB; b++) {
    const ph = b * 360 / NB * D2R;
    c2[b] = Math.cos(ph) * Math.cos(ph); s2[b] = Math.sin(ph) * Math.sin(ph);
  }
  for (let p = 1; p <= NMAX; p++) {
    const th = theta(p - 1, spread);
    for (let b = 0; b < NB; b++) {
      let psi = b * 360 / NB - th;
      psi = ((psi % 180) + 180) % 180;
      if (psi > 90) psi -= 180;
      if (Math.abs(psi) <= amax) cov[b]++;
    }
    let nz = 0, sx = 0, sz = 0, tot = 0, mn = 1e9;
    for (let b = 0; b < NB; b++) {
      if (cov[b] > 0) nz++;
      if (cov[b] < mn) mn = cov[b];
      tot += cov[b];
      sx += cov[b] * c2[b]; sz += cov[b] * s2[b];
    }
    frac[p] = nz / NB;
    iso[p] = sx > 0 ? Math.min(1, Math.sqrt(sz / sx)) : 0;   /* 1/e_xz */
    uni[p] = tot > 0 ? mn / (tot / NB) : 0;                  /* min / mean coverage */
  }
  const val = { frac: frac, iso: iso, uni: uni };
  FCACHE = { key: key, val: val };
  return val;
}

CX.widget('w11-fill', {
  title: 'Filling the missing wedge by averaging particles at different orientations',
  caption: 'Each particle contributes its own wedge, rotated into the reference frame by its own ' +
           'orientation. Left: how many particles have measured each Fourier voxel. Middle: the ' +
           'point spread function of the average, which becomes round as the coverage becomes ' +
           'uniform. Right: coverage and isotropy against particle number. This is a 2D teaching ' +
           'model: particles rotate about the tilt axis only, at evenly spaced (golden-ratio) ' +
           'angles, so it fills faster than random orientations in 3D would. Press play to add ' +
           'the particles one at a time, each bringing its own wedge in at its own in-plane angle ' +
           '(dashed lines): with the full spread the holes close after two particles; by ten ' +
           'particles the least-covered direction has 90 % of the mean coverage, and by 13 particles ' +
           'every direction is within 10 % of the mean. Now set the orientation ' +
           'spread to 20 deg - a narrow range of orientations, as for a complex locked into a flat ' +
           'membrane - and watch both curves flatten out at a value no number of particles can improve.',
  width: 920, height: 372,
  controls: [
    { id: 'go', label: 'Average the particles in', type: 'play', value: false },
    { id: 'n', label: 'Particles averaged', min: 0, max: NMAX, step: 1, value: 6, unit: '' },
    { id: 'amax', label: 'Tilt range \u00b1', min: 30, max: 75, step: 5, value: 60, unit: DEG },
    { id: 'spread', label: 'Orientation spread', min: 10, max: 180, step: 10, value: 180, unit: DEG },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const n = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'n', max: NMAX, period: 14, ease: true,
    })), 1, NMAX);
    const cov = coverage(n, v.amax, v.spread);
    const cu = curves(v.amax, v.spread);

    let cmax = 0, cmin = 1e9, nz = 0;
    for (let b = 0; b < NB; b++) {
      if (cov[b] > cmax) cmax = cov[b];
      if (cov[b] < cmin) cmin = cov[b];
      if (cov[b] > 0) nz++;
    }

    /* ---- coverage image ---- */
    const img = new Float64Array(NG * NG);
    for (let i = 0; i < NG * NG; i++) img[i] = GEO.band[i] ? cov[GEO.ang[i]] : 0;
    const cpane = ctx.image([6, 8, 264, 356], img, NG, NG, {
      cmap: 'viridis', vmin: 0, vmax: Math.max(1, cmax), smooth: false,
      title: 'coverage: particles per voxel',
      xlabel: 'dark = no particle measured it',
    });
    /* the wedge the particle just added brought with it */
    const thN = theta(n - 1, v.spread);
    g.save();
    g.beginPath(); g.rect(cpane.x, cpane.y, cpane.side, cpane.side); g.clip();
    const ccx = cpane.x + cpane.side / 2, ccy = cpane.y + cpane.side / 2, LL = cpane.side;
    g.strokeStyle = T.ac4; g.lineWidth = 1.2; g.setLineDash([4, 4]);
    [thN + v.amax, thN - v.amax].forEach(function (ad) {
      const r = ad * D2R;
      g.beginPath();
      g.moveTo(ccx - LL * Math.cos(r), ccy - LL * Math.sin(r));
      g.lineTo(ccx + LL * Math.cos(r), ccy + LL * Math.sin(r));
      g.stroke();
    });
    g.setLineDash([]);
    g.fillStyle = T.ac4;
    g.font = '11px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillText('dashed: wedge of particle ' + n + ' (in-plane ' + thN.toFixed(0) + DEG + ')',
               cpane.x + 5, cpane.y + 5);
    g.restore();

    /* ---- point spread function of the average ---- */
    const re = new Float64Array(NG * NG), im = new Float64Array(NG * NG);
    for (let i = 0; i < NG * NG; i++) {
      re[i] = GEO.band[i]
        ? Math.sqrt(cov[GEO.ang[i]] / Math.max(1, cmax)) * Math.exp(-GEO.kr2[i] / (K0F * K0F))
        : 0;
    }
    const ru = CX.fftshift2(re, NG);
    CX.fft2(ru, im, NG, true);
    const ps = CX.fftshift2(ru, NG);
    const CR = 64, off = (NG - CR) >> 1;
    const psf = new Float64Array(CR * CR);
    let pm = 0;
    for (let j = 0; j < CR; j++) for (let i = 0; i < CR; i++) {
      const vv = Math.abs(ps[(j + off) * NG + (i + off)]);
      psf[j * CR + i] = vv; if (vv > pm) pm = vv;
    }
    for (let i = 0; i < psf.length; i++) psf[i] = Math.sqrt(psf[i] / (pm || 1));
    ctx.image([278, 8, 264, 356], psf, CR, CR, {
      cmap: 'inferno', vmin: 0, vmax: 1, smooth: true,
      title: 'point spread function of the average',
      xlabel: 'round = isotropic resolution',
    });

    /* ---- curves ---- */
    const xs = CX.linspace(1, NMAX, NMAX);
    const yf = new Float64Array(NMAX), yi = new Float64Array(NMAX), yu = new Float64Array(NMAX);
    for (let i = 0; i < NMAX; i++) { yf[i] = cu.frac[i + 1]; yi[i] = cu.iso[i + 1]; yu[i] = cu.uni[i + 1]; }
    const p = ctx.plot({
      rect: [552, 8, 368, 356],
      xlim: [1, NMAX], xlog: true, ylim: [0, 1.06],
      xlabel: 'number of particles averaged  (log scale)',
      ylabel: 'fraction',
      title: 'coverage and isotropy versus N',
      margin: { l: 56, r: 16, t: 26, b: 46 },
      xfmt: logFmt, yfmt: y => y.toFixed(1),
    });
    p.line(xs, yf, { color: T.ac3, width: 2, label: 'Fourier space covered' });
    p.line(xs, yi, { color: T.ac2, width: 2, label: 'isotropy  1 / e_xz' });
    p.line(xs, yu, { color: T.ac5, width: 2, label: 'uniformity  min/mean' });
    p.hline(1, { color: T.tx3, dash: [2, 4] });
    p.vline(n, { color: T.ac, dash: null, width: 1.6 });
    p.points([n, n, n], [cu.frac[n], cu.iso[n], cu.uni[n]], { color: T.ac, size: 4 });
    p.legend({ loc: 'br' });

    const exz = cu.iso[n] > 0 ? 1 / cu.iso[n] : Infinity;
    ctx.readout(
      '<b>' + n + '</b> particles, orientations spread over ' + v.spread + DEG +
      ' &nbsp;\u00b7&nbsp; Fourier space covered <b>' + (100 * nz / NB).toFixed(1) + ' %</b>' +
      ' &nbsp;\u00b7&nbsp; coverage count min / max <b>' + cmin + ' / ' + cmax + '</b>' +
      ' &nbsp;\u00b7&nbsp; uniformity <b>' + cu.uni[n].toFixed(2) + '</b>' +
      ' &nbsp;\u00b7&nbsp; e<sub>xz</sub> = <b>' +
      (Number.isFinite(exz) ? exz.toFixed(2) : '\u221e') + '</b>' +
      '<br><span class="k">A single particle covers \u03b1/90' + DEG + ' = ' +
      (v.amax / 90).toFixed(3) + ' of Fourier space, so with independent, uniformly random ' +
      'orientations the chance that a voxel is still empty after N particles is (1 \u2212 \u03b1/90)^N = </span><b>' +
      CX.fmtSI(Math.pow(1 - v.amax / 90, n), 2) + '</b>' +
      '<span class="k"> (this widget\'s evenly spaced angles do better than random ones). Covering ' +
      'every voxel is easy; for random orientations covering them <i>evenly</i>, which is what ' +
      'isotropic resolution requires, takes about ten times more (Example 11.5).</span>'
    );
  }
});

/* ================================================================== */
/*  3. resolution budget for a lamella                                 */
/* ================================================================== */
const LMFP = 350;                         /* apparent mean free path, nm, 300 kV */
const N0REF = 66;                         /* empirical anchor, see the text       */
const TILTS = (function () { const a = []; for (let x = -60; x <= 60; x += 3) a.push(x); return a; })();

function Tbar(t) {
  let s = 0;
  for (let i = 0; i < TILTS.length; i++) s += Math.exp(-t / (LMFP * Math.cos(TILTS[i] * D2R)));
  return s / TILTS.length;
}
const TREF = Tbar(150);

function dres(B, Neff) {
  const l = Math.log(Neff / N0REF);
  if (!(l > 0.02)) return 999;
  return Math.sqrt(B / (2 * l));
}

CX.widget('w11-budget', {
  title: 'Resolution budget: particles, alignment residual and lamella thickness',
  caption: 'The Rosenthal-Henderson relation with the two cryo-ET terms added. Left: resolution ' +
           'against particle number for the current B-factor, with two reference curves. Right: ' +
           'the transmitted fraction through the lamella at each tilt, whose series average scales ' +
           'the effective particle number. Try halving the alignment residual and then try ten ' +
           'times more particles - at the default settings the first wins, because d goes as ' +
           'sqrt(B) but only as 1/sqrt(ln N); once the alignment term is small, more particles ' +
           'become the better buy.',
  width: 920, height: 394,
  controls: [
    { id: 'logn', label: 'log\u2081\u2080 (particles)', min: 2, max: 6, step: 0.05, value: 4.3, unit: '' },
    { id: 'b0', label: 'Intrinsic B\u2080', min: 50, max: 600, step: 10, value: 150, unit: ANG + '\u00b2' },
    { id: 'sig', label: 'Alignment residual \u03c3', min: 0.2, max: 3.0, step: 0.1, value: 1.5, unit: ANG },
    { id: 't', label: 'Lamella thickness', min: 80, max: 350, step: 10, value: 200, unit: 'nm' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const Nn = Math.pow(10, v.logn);
    const Bal = 8 * Math.PI * Math.PI * v.sig * v.sig;
    const Btot = v.b0 + Bal;
    const tb = Tbar(v.t), ratio = tb / TREF;
    const Neff = Nn * ratio;
    const d = dres(Btot, Neff);

    /* ---------------- left: resolution vs particle number -------------- */
    const ns = CX.linspace(2, 6, 260);
    const xs = CX.map(ns, u => Math.pow(10, u));
    const mk = B => CX.map(xs, x => Math.min(40, dres(B, x * ratio)));
    const p = ctx.plot({
      rect: [0, 6, 466, 388],
      xlim: [1e2, 1e6], xlog: true, ylim: [0, 26],
      xlabel: 'number of particles  N',
      ylabel: 'resolution d (' + ANG + ')',
      title: 'resolution against particle number',
      margin: { l: 62, r: 16, t: 26, b: 46 },
      xfmt: logFmt, yfmt: y => y.toFixed(0),
    });
    p.line(xs, mk(100), { color: T.tx3, width: 1.4, dash: [5, 4], label: 'B = 100 ' + ANG + '\u00b2' });
    p.line(xs, mk(600), { color: T.tx3, width: 1.4, dash: [2, 3], label: 'B = 600 ' + ANG + '\u00b2' });
    p.line(xs, mk(Btot), { color: T.ac, width: 2.4, label: 'B = ' + Btot.toFixed(0) + ' ' + ANG + '\u00b2' });
    if (d < 26) {
      p.points([Nn], [d], { color: T.ac2, size: 5.5 });
      p.ann(Nn, d, '  ' + d.toFixed(2) + ' ' + ANG, { color: T.ac2, align: 'left', box: true });
    }
    [4, 8, 20].forEach(dd => p.hline(dd, { color: T.line, dash: [2, 4] }));
    p.legend({ loc: 'tr' });

    /* ---------------- right: transmission across the series ------------ */
    const al = CX.linspace(-70, 70, 200);
    const tr = t0 => CX.map(al, a => Math.exp(-t0 / (LMFP * Math.cos(a * D2R))));
    const q = ctx.plot({
      rect: [474, 6, 446, 388],
      xlim: [-70, 70], ylim: [0, 1],
      xlabel: 'tilt angle \u03b1 (' + DEG + ')',
      ylabel: 'transmitted useful fraction',
      title: 'what survives the specimen, tilt by tilt',
      margin: { l: 66, r: 16, t: 26, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(1),
    });
    q.line(al, tr(100), { color: T.tx3, width: 1.4, dash: [5, 4], label: '100 nm' });
    q.line(al, tr(300), { color: T.tx3, width: 1.4, dash: [2, 3], label: '300 nm' });
    q.line(al, tr(v.t), { color: T.ac3, width: 2.4, label: v.t + ' nm' });
    q.hline(tb, { color: T.ac2, dash: [4, 4], width: 1.6 });
    q.ann(-68, tb + 0.035, 'series average  ' + tb.toFixed(3), { color: T.ac2, align: 'left' });
    [-60, 60].forEach(a => q.vline(a, { color: T.line, dash: [2, 3] }));
    q.legend({ loc: 'br' });

    /* ---------------- numbers ---------------- */
    const dHalf = dres(v.b0 + 8 * Math.PI * Math.PI * (v.sig / 2) * (v.sig / 2), Neff);
    const dTenX = dres(Btot, Neff * 10);
    ctx.readout(
      'B<sub>align</sub> = 8\u03c0\u00b2\u03c3\u00b2 = <b>' + Bal.toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      ' &nbsp;\u00b7&nbsp; B<sub>tot</sub> = <b>' + Btot.toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      ' &nbsp;\u00b7&nbsp; T\u0304(' + v.t + ' nm) = <b>' + tb.toFixed(3) + '</b>' +
      ' (relative to 150 nm: ' + ratio.toFixed(3) + ')' +
      ' &nbsp;\u00b7&nbsp; N = ' + CX.fmtSI(Nn, 3) + ' \u2192 N<sub>eff</sub> = <b>' +
      CX.fmtSI(Neff, 3) + '</b>' +
      '<br>predicted resolution <b>' + (d < 999 ? d.toFixed(2) + ' ' + ANG : 'no convergence') + '</b>' +
      ' &nbsp;\u00b7&nbsp; halving the alignment residual to ' + (v.sig / 2).toFixed(2) + ' ' + ANG +
      ' gives <b>' + (dHalf < 999 ? dHalf.toFixed(2) + ' ' + ANG : '-') + '</b>' +
      ' &nbsp;\u00b7&nbsp; ten times more particles gives <b>' +
      (dTenX < 999 ? dTenX.toFixed(2) + ' ' + ANG : '-') + '</b>' +
      '<br><span class="k">Also read the right-hand panel as a thickness budget: the ' +
      '\u00b160' + DEG + ' images of a ' + v.t + ' nm lamella transmit ' +
      (100 * Math.exp(-v.t / (LMFP * 0.5))).toFixed(0) + ' % against ' +
      (100 * Math.exp(-v.t / LMFP)).toFixed(0) + ' % at zero tilt, so in a dose-symmetric series ' +
      'the extreme tilts are both the noisiest and the most radiation-damaged images.</span>'
    );
  }
});
})();
