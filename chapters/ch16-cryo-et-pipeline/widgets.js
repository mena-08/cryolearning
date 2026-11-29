/* Chapter 16 widgets - running the cryo-ET pipeline */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const DEG = '\u00b0';
const MAP = 'ribosome_insitu';
const LAM_IN = 350;            /* inelastic mean free path, vitreous ice, 300 kV, nm */

/* ---------------------------------------------------------------- utils */
function erf(x) {
  const s = x < 0 ? -1 : 1; x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
               - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
}
/* Grant & Grigorieff critical exposure, e-/A^2, k in 1/A */
function critExp(k) { return 0.245 * Math.pow(Math.max(k, 1e-6), -1.665) + 2.81; }
function doseWeight(k, D) { return D <= 0 ? 1 : Math.exp(-D / (2 * critExp(k))); }
/* resolution at which the dose weight has fallen to 1/2 */
function dHalf(D, floorA) {
  if (D <= 0) return floorA;
  const Ne = D / (2 * Math.LN2);
  if (Ne <= 2.82) return floorA;
  const k = Math.pow((Ne - 2.81) / 0.245, -1 / 1.665);
  return CX.clamp(1 / k, floorA, 60);
}
/* tilt-averaged zero-loss transmitted fraction of a slab of thickness t (nm) */
function tbar(t_nm, amaxDeg, stepDeg) {
  let s = 0, m = 0;
  for (let a = -amaxDeg; a <= amaxDeg + 1e-6; a += stepDeg) {
    s += Math.exp(-t_nm / (LAM_IN * Math.cos(a * Math.PI / 180))); m++;
  }
  return s / m;
}
function missing(ctx, msg) {
  const T = CX.theme(), g = ctx.canvas.getContext('2d');
  g.fillStyle = T.tx2; g.font = '13px ui-sans-serif,system-ui,sans-serif';
  g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillText(msg, ctx.W / 2, ctx.H / 2);
}
/* bilinear-ish box resample of an n x n image into m x m */
function resample(src, n, m) {
  const out = new Float32Array(m * m), f = n / m;
  for (let j = 0; j < m; j++) for (let i = 0; i < m; i++) {
    let s = 0, c = 0;
    const y0 = Math.floor(j * f), y1 = Math.min(n, Math.floor((j + 1) * f) + 1);
    const x0 = Math.floor(i * f), x1 = Math.min(n, Math.floor((i + 1) * f) + 1);
    for (let y = y0; y < y1; y++) for (let x = x0; x < x1; x++) { s += src[y * n + x]; c++; }
    out[j * m + i] = c ? s / c : 0;
  }
  return out;
}
function norm01(a) {
  const mm = CX.minmax(a), lo = mm[0], sp = (mm[1] - mm[0]) || 1;
  const o = new Float32Array(a.length);
  for (let i = 0; i < a.length; i++) o[i] = (a[i] - lo) / sp;
  return o;
}

/* ====================================================================== */
/* 1.  CLEM targeting-error explorer                                       */
/* ====================================================================== */
let CLEM_MC = null;
function clemCloud() {
  if (CLEM_MC) return CLEM_MC;
  const r = CX.rng(4242), N = 420, xs = new Float64Array(N), zs = new Float64Array(N);
  for (let i = 0; i < N; i++) { xs[i] = CX.gaussian(r); zs[i] = CX.gaussian(r); }
  CLEM_MC = { xs: xs, zs: zs, N: N };
  return CLEM_MC;
}

CX.widget('w16-clem', {
  title: 'CLEM targeting error: how many lamellae per hit?',
  caption: 'The cloud is 420 Monte-Carlo draws of where the target really is, given the ' +
           'registration error you dial in; the grey band is the finished lamella. Green ' +
           'points are inside it. Push the lateral error to its maximum and watch almost ' +
           'nothing change, then move the axial error by a hundred nanometres and watch the ' +
           'hit rate fall by about a fifth - from 0.159 to 0.130 at the default 180 nm ' +
           'lamella. Halving the hit rate takes roughly a doubling of the axial error, ' +
           'to the slider maximum. Then add a systematic z-bias, which is the error you ' +
           'will actually have and will not notice.',
  hint: 'drag the sliders',
  width: 920, height: 408,
  controls: [
    { id: 'sxy',  label: 'Lateral error \u03c3xy', min: 20, max: 500, step: 10, value: 150, unit: 'nm' },
    { id: 'sz',   label: 'Axial error \u03c3z',    min: 50, max: 900, step: 10, value: 450, unit: 'nm' },
    { id: 'bias', label: 'Systematic z-bias',      min: 0,  max: 400, step: 10, value: 0,   unit: 'nm' },
    { id: 't',    label: 'Lamella thickness',      min: 80, max: 320, step: 10, value: 180, unit: 'nm' },
    { id: 'w',    label: 'Lamella width',          min: 3,  max: 20,  step: 0.5, value: 12, unit: '\u00b5m' },
    { id: 'tm',   label: 'FIB time per lamella',   min: 15, max: 150, step: 5,  value: 45,  unit: 'min' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), mc = clemCloud();
    const half = v.t / 2;
    const Pz = 0.5 * (erf((half - v.bias) / (v.sz * Math.SQRT2)) +
                      erf((half + v.bias) / (v.sz * Math.SQRT2)));
    const wn = v.w * 1000, ln = 0.8 * v.w * 1000;
    const Pxy = erf((wn / 2) / (v.sxy * Math.SQRT2)) * erf((ln / 2) / (v.sxy * Math.SQRT2));
    const Ph = Math.max(Pz * Pxy, 1e-6);

    /* ---------- left: cross-section through the cell ---------- */
    const zlim = Math.max(700, 2.6 * v.sz, v.bias + 2.2 * v.sz);
    const xlim = Math.max(600, 2.6 * v.sxy);
    const p = ctx.plot({
      rect: [0, 0, 436, 408], xlim: [-xlim, xlim], ylim: [-zlim, zlim],
      xlabel: 'lateral offset from predicted position (nm)',
      ylabel: 'depth z below predicted plane (nm)',
      title: 'Where the target really is',
      margin: { l: 62, r: 14, t: 28, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    /* lamella slab */
    p.rect(-xlim, -half, 2 * xlim, v.t, { fill: T.ac, alpha: 0.14 });
    p.hline(half, { color: T.ac, dash: null, width: 1.6 });
    p.hline(-half, { color: T.ac, dash: null, width: 1.6 });
    p.ann(-xlim * 0.96, half, ' lamella, ' + v.t.toFixed(0) + ' nm thick',
          { color: T.ac, align: 'left', baseline: 'bottom' });
    /* milled-away material */
    p.ann(-xlim * 0.96, zlim * 0.88, ' milled away', { color: T.tx3, align: 'left' });
    p.ann(-xlim * 0.96, -zlim * 0.9, ' milled away', { color: T.tx3, align: 'left' });

    const hx = [], hy = [], mx = [], my = [];
    for (let i = 0; i < mc.N; i++) {
      const x = mc.xs[i] * v.sxy, z = mc.zs[i] * v.sz + v.bias;
      if (Math.abs(z) <= half && Math.abs(x) <= wn / 2) { hx.push(x); hy.push(z); }
      else { mx.push(x); my.push(z); }
    }
    p.points(mx, my, { color: T.ac4, size: 2.0, alpha: 0.55 });
    p.points(hx, hy, { color: T.ac3, size: 2.6, alpha: 0.95 });
    p.points([0], [v.bias], { color: T.ac2, size: 5 });
    if (v.bias > 0) {
      p.arrow(xlim * 0.55, 0, xlim * 0.55, v.bias, { color: T.ac2, width: 1.4, head: 6 });
      p.ann(xlim * 0.55, v.bias, '  bias ' + v.bias.toFixed(0) + ' nm',
            { color: T.ac2, align: 'left' });
    }
    p.ann(xlim * 0.94, -zlim * 0.9,
          (100 * hx.length / mc.N).toFixed(1) + ' % of draws inside',
          { color: T.tx2, align: 'right', box: true });

    /* ---------- right: hit probability vs axial error ---------- */
    const sz = CX.linspace(40, 950, 220);
    const q = ctx.plot({
      rect: [446, 0, 474, 408], xlim: [40, 950], ylim: [0, 1],
      xlabel: 'axial registration error \u03c3z (nm)', ylabel: 'P(target inside lamella)',
      title: 'The depth term is the whole problem',
      margin: { l: 62, r: 16, t: 28, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(1),
    });
    const THK = [120, 180, 250];
    THK.forEach((tt, i) => {
      const y = CX.map(sz, s => 0.5 * (erf((tt / 2 - v.bias) / (s * Math.SQRT2)) +
                                       erf((tt / 2 + v.bias) / (s * Math.SQRT2))));
      q.line(sz, y, { color: [T.ac4, T.ac, T.ac3][i], width: 1.7, label: tt + ' nm lamella' });
    });
    const ycur = CX.map(sz, s => 0.5 * (erf((half - v.bias) / (s * Math.SQRT2)) +
                                        erf((half + v.bias) / (s * Math.SQRT2))));
    q.line(sz, ycur, { color: T.ac2, width: 1.2, dash: [4, 3], label: 'your thickness' });
    q.vline(v.sz, { color: T.tx2, dash: [3, 3] });
    q.points([v.sz], [Pz], { color: T.ac2, size: 5 });
    q.ann(v.sz, Pz, '  ' + (100 * Pz).toFixed(0) + ' %', { color: T.ac2, align: 'left', box: true });
    q.legend({ loc: 'tr' });

    const perHit = 1 / Ph, hours = perHit * v.tm / 60;
    const better = 0.5 * (erf((half - v.bias) / (0.6 * v.sz * Math.SQRT2)) +
                          erf((half + v.bias) / (0.6 * v.sz * Math.SQRT2))) * Pxy;
    ctx.readout(
      'depth term <b>' + (100 * Pz).toFixed(1) + ' %</b> &nbsp;\u00b7&nbsp; in-plane term <b>' +
      (100 * Pxy).toFixed(1) + ' %</b> &nbsp;\u00b7&nbsp; <b>P<sub>hit</sub> = ' +
      (100 * Ph).toFixed(1) + ' %</b><br>' +
      '<b>' + perHit.toFixed(1) + '</b> lamellae and <b>' + hours.toFixed(1) +
      ' h</b> of ion-beam time per target that actually contains your protein' +
      '<br><span class="k">improving \u03c3z by 40 % (to ' + (0.6 * v.sz).toFixed(0) +
      ' nm) would give ' + (100 * better).toFixed(1) + ' % and ' +
      (v.tm / 60 / Math.max(better, 1e-6)).toFixed(1) + ' h \u2014 ' +
      (better > Ph ? 'a saving of ' + (hours - v.tm / 60 / Math.max(better, 1e-6)).toFixed(1) +
       ' h per hit' : 'no change') + '</span>'
    );
  }
});

/* ====================================================================== */
/* 2.  Lamella triage                                                      */
/* ====================================================================== */
const NOV = 128;
let OVR = null, TOMO = null;
function overviewBase() {
  if (OVR) return OVR;
  const n = NOV, img = new Float32Array(n * n), r = CX.rng(97);
  for (let i = 0; i < n * n; i++) img[i] = 0.5 + 0.045 * CX.gaussian(r);
  /* organelles / vesicles */
  for (let b = 0; b < 30; b++) {
    const cx = r() * n, cy = r() * n, rad = 2.5 + r() * 9, amp = (r() < 0.45 ? -1 : 1) * (0.10 + 0.22 * r());
    const R = Math.ceil(rad * 2.5);
    for (let y = Math.max(0, Math.floor(cy - R)); y < Math.min(n, cy + R); y++)
      for (let x = Math.max(0, Math.floor(cx - R)); x < Math.min(n, cx + R); x++) {
        const dx = x - cx, dy = y - cy;
        img[y * n + x] += amp * Math.exp(-(dx * dx + dy * dy) / (2 * rad * rad));
      }
  }
  /* two membrane-like sheets */
  for (let m = 0; m < 2; m++) {
    const y0 = 30 + 60 * m, A = 10 + 8 * m, ph = 1.3 * m;
    for (let x = 0; x < n; x++) {
      const yy = y0 + A * Math.sin(2 * Math.PI * x / (70 + 30 * m) + ph);
      for (let d = -2; d <= 2; d++) {
        const y = Math.round(yy) + d;
        if (y >= 0 && y < n) img[y * n + x] -= 0.22 * Math.exp(-d * d / 1.6);
      }
    }
  }
  OVR = img; return OVR;
}
function tomoBase() {
  if (TOMO !== null) return TOMO;
  const v = CXV.map(MAP);
  if (!v) { TOMO = false; return false; }
  const n = NOV, APIX = 15.625;                     /* 2000 A field over 128 px */
  const out = new Float32Array(n * n), r = CX.rng(2024);
  for (let i = 0; i < n * n; i++) out[i] = 0.06 * CX.gaussian(r);
  const EUL = [[0, 0, 0], [40, 55, 0], [90, 90, 25], [150, 35, 60], [220, 70, 10], [300, 50, 80]];
  const boxPx = Math.max(6, Math.round(v.n * v.apix / APIX));   /* 381 A -> 24 px */
  const pats = EUL.map(e => norm01(resample(v.rotproj(e[0], e[1], e[2]), v.n, boxPx)));
  const POS = [[16, 20], [52, 14], [92, 26], [26, 58], [66, 52], [102, 66],
               [14, 94], [50, 90], [88, 100]];
  POS.forEach((pos, i) => {
    const pat = pats[i % pats.length];
    for (let y = 0; y < boxPx; y++) for (let x = 0; x < boxPx; x++) {
      const Y = pos[1] + y, X = pos[0] + x;
      if (Y < 0 || X < 0 || Y >= n || X >= n) continue;
      out[Y * n + X] += 0.85 * pat[y * boxPx + x];
    }
  });
  TOMO = out; return TOMO;
}

/* count-and-contrast + depth-of-field resolution model (see the chapter) */
const B_INSITU = 400, D_REF = 9.0, T_REF = 150, N_TOMO_REF = 100, RHO_REF = 5000, LFOV = 1.4;
function nPart(t_nm, A, ntomo, rho) { return rho * LFOV * LFOV * (t_nm / 1000) * A * ntomo; }
function dCount(t_nm, A, ntomo, rho) {
  const N = nPart(t_nm, A, ntomo, rho), Tt = tbar(t_nm, 60, 3);
  const N0 = nPart(T_REF, 1, N_TOMO_REF, RHO_REF), T0 = tbar(T_REF, 60, 3);
  const inv = 1 / (D_REF * D_REF) + (2 / B_INSITU) * Math.log(Math.max(N * Tt, 1e-12) / (N0 * T0));
  return inv > 1e-6 ? 1 / Math.sqrt(inv) : 999;
}
function dDOF(t_nm) { return Math.sqrt(0.5 * P.lambda(300e3) * t_nm * 10); }

CX.widget('w16-lamella', {
  title: 'Lamella triage: thickness, curtaining and contamination',
  caption: 'Decide whether this lamella is worth twenty minutes of tilt series. The overview ' +
           'panel is a simulated 3 um lamella view carrying the defects you dial in; the ' +
           'tomogram panel shows REAL deposited density (EMD-57666, the in-situ yeast 80S ' +
           'ribosome) pasted into a simulated cytoplasm, with contrast and noise scaled to ' +
           'the lamella you dial in. Note that ' +
           'the counting model alone wants a 290 nm lamella - and that nobody mills one.',
  hint: 'drag the sliders',
  width: 920, height: 436,
  controls: [
    { id: 't',    label: 'Thickness',        min: 80, max: 400, step: 5, value: 160, unit: 'nm' },
    { id: 'curt', label: 'Curtaining',       min: 0, max: 100, step: 5, value: 20, unit: '%' },
    { id: 'ice',  label: 'Surface ice',      min: 0, max: 4, step: 0.25, value: 0.5, unit: '/\u00b5m\u00b2' },
    { id: 'nt',   label: 'Tomograms in project', min: 10, max: 400, step: 10, value: 100 },
    { id: 'rho',  label: 'Target abundance', min: 200, max: 10000, step: 200, value: 5000, unit: '/\u00b5m\u00b3' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const base = overviewBase(), tb = tomoBase();
    const c = v.curt / 100;
    const cov = 1 - Math.exp(-v.ice * 0.196);            /* fraction spoiled by ice */
    const A = Math.max(0.02, (1 - 0.5 * c) * (1 - cov));
    const Tb = tbar(v.t, 60, 3), T0deg = Math.exp(-v.t / LAM_IN);
    const T60 = Math.exp(-v.t / (LAM_IN * Math.cos(Math.PI / 3)));

    /* ---------- overview with defects ---------- */
    const n = NOV, ov = Float32Array.from(base);
    const per = 6.4 + 10 * (1 - c);                        /* stripe period, px */
    const th = 28 * Math.PI / 180;
    if (c > 0) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++)
      ov[y * n + x] += 0.33 * c * Math.cos(2 * Math.PI * (x * Math.cos(th) + y * Math.sin(th)) / per);
    const ri = CX.rng(555), nIce = Math.round(v.ice * 9);
    for (let b = 0; b < nIce; b++) {
      const cx = ri() * n, cy = ri() * n, rad = 4 + ri() * 8;
      for (let y = Math.max(0, Math.floor(cy - rad - 2)); y < Math.min(n, cy + rad + 2); y++)
        for (let x = Math.max(0, Math.floor(cx - rad - 2)); x < Math.min(n, cx + rad + 2); x++) {
          const dx = x - cx, dy = y - cy, d = Math.sqrt(dx * dx + dy * dy);
          if (d < rad) ov[y * n + x] += 0.55 + 0.25 * Math.cos(5 * Math.atan2(dy, dx));
          else if (d < rad + 2) ov[y * n + x] -= 0.25;
        }
    }
    ctx.image([4, 2, 222, 212], ov, n, n,
      { cmap: 'emgray', percentile: 0.01, title: 'lamella overview (simulated)',
        xlabel: '3 \u00b5m field', scalebar: { frac: 0.33, label: '1 \u00b5m' } });

    /* ---------- tomogram slice with real density ---------- */
    if (tb) {
      const tm = Float32Array.from(tb);
      const sig = Math.sqrt(v.t / T_REF) / Math.sqrt(Tb / tbar(T_REF, 60, 3));
      const rn = CX.rng(31);
      const perT = 160 / 15.625 * (1 + 1.2 * (1 - c));
      for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
        let val = tm[y * n + x];
        if (c > 0) val += 0.20 * c * Math.cos(2 * Math.PI * (x * Math.cos(th) + y * Math.sin(th)) / perT);
        tm[y * n + x] = val + 0.42 * sig * CX.gaussian(rn);
      }
      ctx.image([230, 2, 222, 212], tm, n, n,
        { cmap: 'emgray', percentile: 0.015, title: 'tomogram slice (EMD-57666)',
          xlabel: '200 nm field \u00b7 real density', scalebar: { frac: 0.25, label: '50 nm' } });
    } else {
      const T2 = CX.theme();
      g.fillStyle = T2.tx3; g.font = '12px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText('deposited density not available', 341, 108);
    }

    /* ---------- transmitted fraction vs tilt ---------- */
    const al = CX.linspace(-70, 70, 141);
    const q = ctx.plot({
      rect: [458, 0, 462, 214], xlim: [-70, 70], ylim: [0, 1],
      xlabel: 'stage tilt \u03b1 (' + DEG + ')', ylabel: 'zero-loss transmitted fraction',
      title: 'Electrons that survive the slab', grid: true,
      margin: { l: 58, r: 14, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(1),
    });
    [[100, T.ac3], [200, T.ac], [300, T.ac4]].forEach(pair => {
      q.line(al, CX.map(al, a => Math.exp(-pair[0] / (LAM_IN * Math.cos(a * Math.PI / 180)))),
             { color: pair[1], width: 1.2, dash: [4, 3] });
      q.ann(68, Math.exp(-pair[0] / (LAM_IN * Math.cos(62 * Math.PI / 180))),
            pair[0] + ' nm ', { color: pair[1], align: 'right' });
    });
    q.line(al, CX.map(al, a => Math.exp(-v.t / (LAM_IN * Math.cos(a * Math.PI / 180)))),
           { color: T.ac2, width: 2.2 });
    q.ann(-30, Math.exp(-v.t / (LAM_IN * Math.cos(30 * Math.PI / 180))) + 0.07,
          'this lamella', { color: T.ac2, align: 'center' });
    q.ann(0, 0.055, 'mean over the series = ' + Tb.toFixed(3),
          { color: T.ac2, align: 'center', box: true });

    /* ---------- resolution vs thickness ---------- */
    const ts = CX.linspace(70, 400, 180);
    const dc = CX.map(ts, t => dCount(t, A, v.nt, v.rho));
    const dd = CX.map(ts, t => dDOF(t));
    const dach = CX.map(ts, (t, i) => Math.max(dc[i], dd[i]));
    const finite = Array.prototype.slice.call(dach).filter(x => Number.isFinite(x) && x < 900);
    const hi = Math.min(80, Math.max(16, 1.5 * (finite.length ? Math.max.apply(null, finite) : 14)));
    const ystep = hi > 60 ? 20 : hi > 30 ? 10 : hi > 16 ? 5 : 2;
    const yt = [];
    for (let y = ystep; y <= hi - 0.5 * ystep; y += ystep) yt.push(y);
    const r2 = ctx.plot({
      rect: [0, 216, 920, 220], xlim: [70, 400], ylim: [hi, 3],
      xlabel: 'lamella thickness t (nm)', ylabel: 'achievable resolution (' + ANG + ')',
      title: 'Count-and-contrast limit against the depth-of-field limit',
      margin: { l: 62, r: 18, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0), yticks: yt,
    });
    r2.rect(120, 3, 80, hi - 3, { fill: T.ac3, alpha: 0.10 });
    r2.ann(160, hi - 0.055 * (hi - 3), 'what the field actually mills',
           { color: T.ac3, align: 'center' });
    r2.line(ts, dc, { color: T.ac, width: 1.5, dash: [5, 4], label: 'count-and-contrast limit' });
    r2.line(ts, dd, { color: T.ac5, width: 1.5, dash: [2, 3], label: 'depth-of-field limit' });
    r2.line(ts, dach, { color: T.ac2, width: 2.4, label: 'achievable = worse of the two' });
    const dnow = Math.max(dCount(v.t, A, v.nt, v.rho), dDOF(v.t));
    r2.vline(v.t, { color: T.tx2, dash: [3, 3] });
    if (dnow < 900) {
      r2.points([v.t], [dnow], { color: T.ac2, size: 5 });
      r2.ann(v.t, dnow, '  ' + dnow.toFixed(1) + ' ' + ANG, { color: T.ac2, align: 'left', box: true });
    }
    r2.legend({ loc: 'br' });

    /* ---------- verdict ---------- */
    let verdict, vcol;
    if (v.t > 280 || v.t < 85 || A < 0.30 || cov > 0.55) { verdict = 'REJECT'; vcol = T.ac4; }
    else if (v.t > 230 || A < 0.62 || c > 0.6) { verdict = 'MARGINAL'; vcol = T.ac2; }
    else { verdict = 'ACCEPT'; vcol = T.ac3; }
    const Np = nPart(v.t, A, v.nt, v.rho);
    ctx.readout(
      '<b style="color:' + vcol + '">' + verdict + '</b> &nbsp;\u00b7&nbsp; t/\u039b = ' +
      (v.t / LAM_IN).toFixed(2) + ' &nbsp;\u00b7&nbsp; transmitted ' +
      (100 * T0deg).toFixed(0) + ' % at 0' + DEG + ', ' + (100 * T60).toFixed(0) + ' % at 60' +
      DEG + ', ' + (100 * Tb).toFixed(0) + ' % averaged over the series<br>' +
      'usable area A = <b>' + (100 * A).toFixed(0) + ' %</b> (curtaining ' +
      (100 * 0.5 * c).toFixed(0) + ' %, ice ' + (100 * cov).toFixed(0) + ' %) ' +
      '&nbsp;\u00b7&nbsp; <b>' + nPart(v.t, A, 1, v.rho).toFixed(0) + '</b> particles per tomogram, <b>' +
      CX.fmtSI(Np, 3) + '</b> in the project<br>' +
      'count-and-contrast limit <b>' + (dCount(v.t, A, v.nt, v.rho) < 900 ?
        dCount(v.t, A, v.nt, v.rho).toFixed(1) + ' ' + ANG : 'no usable signal') +
      '</b>, depth-of-field limit <b>' + dDOF(v.t).toFixed(1) + ' ' + ANG +
      '</b> &nbsp;\u00b7&nbsp; B = ' + B_INSITU + ' ' + ANG + '\u00b2 assumed' +
      '<br><span class="k">' + CXV.provenance(MAP) +
      ' \u2014 shown for shape and contrast only, not as a resolution claim</span>'
    );
  }
});

/* ====================================================================== */
/* 3.  Animated tilt-series acquisition and reconstruction                 */
/* ====================================================================== */
const TSTEP = 3;                                  /* degrees between tilts */
let OBJ2D = null, OBJN = 0, OBJAPIX = 1;
function object2d() {
  if (OBJ2D !== null) return OBJ2D;
  const v = CXV.map(MAP);
  if (!v) { OBJ2D = false; return false; }
  OBJN = v.n; OBJAPIX = v.apix;
  const p = v.project(1);                          /* y-integrated real density, x-z plane */
  let m = 0; for (let i = 0; i < p.length; i++) m += p[i]; m /= p.length;
  let s = 0; for (let i = 0; i < p.length; i++) s += (p[i] - m) * (p[i] - m);
  s = Math.sqrt(s / p.length) || 1;
  const o = new Float64Array(p.length);
  for (let i = 0; i < p.length; i++) o[i] = (p[i] - m) / s;
  OBJ2D = o; return OBJ2D;
}
function radon1(obj, n, alphaDeg) {
  const h = (n - 1) / 2, a = alphaDeg * Math.PI / 180;
  const ca = Math.cos(a), sa = Math.sin(a), out = new Float64Array(n);
  const R = Math.ceil(n * 0.72);
  for (let si = 0; si < n; si++) {
    const s = si - h; let acc = 0;
    for (let t = -R; t <= R; t++) {
      const x = h + s * ca + t * sa, z = h - s * sa + t * ca;
      if (x < 0 || z < 0 || x > n - 1.001 || z > n - 1.001) continue;
      const x0 = x | 0, z0 = z | 0, fx = x - x0, fz = z - z0, i0 = z0 * n + x0;
      acc += (1 - fz) * ((1 - fx) * obj[i0] + fx * obj[i0 + 1]) +
             fz * ((1 - fx) * obj[i0 + n] + fx * obj[i0 + n + 1]);
    }
    out[si] = acc;
  }
  return out;
}
function rampDose(p, n, apix, Dacc) {
  const N = 128, off = (N - n) >> 1;
  const re = new Float64Array(N), im = new Float64Array(N);
  for (let i = 0; i < n; i++) re[i + off] = p[i];
  CX.fft1(re, im, false);
  const dk = 1 / (N * apix);
  for (let i = 0; i < N; i++) {
    const f = (i > N / 2 ? i - N : i), af = Math.abs(f);
    let w = (af / (N / 2)) * (0.54 + 0.46 * Math.cos(Math.PI * f / (N / 2)));
    if (af > 0) w *= doseWeight(af * dk, Dacc);
    re[i] *= w; im[i] *= w;
  }
  CX.fft1(re, im, true);
  const out = new Float64Array(n);
  for (let i = 0; i < n; i++) out[i] = re[i + off];
  return out;
}
function backproject(acc, filt, n, alphaDeg) {
  const h = (n - 1) / 2, a = alphaDeg * Math.PI / 180;
  const ca = Math.cos(a), sa = Math.sin(a);
  for (let z = 0; z < n; z++) {
    const Z = z - h;
    for (let x = 0; x < n; x++) {
      const s = (x - h) * ca - Z * sa + h;
      if (s < 0 || s > n - 1.001) continue;
      const s0 = s | 0, f = s - s0;
      acc[z * n + x] += filt[s0] * (1 - f) + filt[s0 + 1] * f;
    }
  }
}
function schedule(nstep, scheme) {
  const idx = [];
  if (scheme === 'uni') { for (let j = -nstep; j <= nstep; j++) idx.push(j); }
  else if (scheme === 'bi') {
    for (let j = 0; j <= nstep; j++) idx.push(j);
    for (let j = -1; j >= -nstep; j--) idx.push(j);
  } else {
    idx.push(0);
    let j = 1;
    while (j <= nstep) {
      const g1 = Math.min(nstep, j + 1);
      for (let m = j; m <= g1; m++) idx.push(m);
      for (let m = j; m <= g1; m++) idx.push(-m);
      j = g1 + 1;
    }
  }
  return idx;
}
let ACQ = { key: '' };
function buildSeries(nstep, scheme, thick, dose) {
  const key = [nstep, scheme, thick, dose].join('|');
  if (ACQ.key === key) return ACQ;
  const obj = object2d();
  if (!obj) return null;
  const n = OBJN, apix = OBJAPIX;
  const order = schedule(nstep, scheme), M = order.length;
  const dpt = dose / M;
  const rnd = CX.rng(1234);
  const recon = [], angles = [], Dacc = [];
  const acc = new Float64Array(n * n);
  for (let i = 0; i < M; i++) {
    const a = order[i] * TSTEP;
    const Tr = Math.exp(-thick / (LAM_IN * Math.cos(a * Math.PI / 180)));
    const ne = Math.max(dpt * apix * apix * Tr, 1e-3);
    const p = radon1(obj, n, a);
    const sig = 6.0 / Math.sqrt(ne);
    for (let s = 0; s < n; s++) p[s] += sig * n * 0.12 * CX.gaussian(rnd);
    const f = rampDose(p, n, apix, dpt * i);
    backproject(acc, f, n, a);
    recon.push(Float32Array.from(acc));
    angles.push(a); Dacc.push(dpt * (i + 1));
  }
  ACQ = { key: key, order: order, M: M, recon: recon, angles: angles,
          Dacc: Dacc, dpt: dpt, n: n, apix: apix };
  return ACQ;
}
function powerSpec(img, n) {
  const re = Float64Array.from(img), im = new Float64Array(n * n);
  CX.fft2(re, im, n, false);
  const out = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) out[i] = Math.log(1 + Math.sqrt(re[i] * re[i] + im[i] * im[i]));
  return CX.fftshift2(out, n);
}

CX.widget('w16-acquire', {
  title: 'A dose-symmetric tilt series, acquired and reconstructed',
  caption: 'Press play: the stage steps through the acquisition order, each projection is ' +
           'dose-weighted and back-projected, and the tomogram appears one tilt at a time. ' +
           'Pause and drag "acquisition number" to step through it yourself. The object is ' +
           'REAL deposited density - the in-situ yeast 80S ribosome EMD-57666, integrated ' +
           'along y to give a two-dimensional x-z section. Watch the power spectrum: the ' +
           'missing wedge is the dark bowtie that never fills. Then switch to the ' +
           'unidirectional scheme and look at the right-hand plot.',
  hint: 'press play, then scrub',
  width: 920, height: 468,
  controls: [
    { id: 'go',   label: 'Play', type: 'play', value: false },
    { id: 'step', label: 'Acquisition number', min: 0, max: 47, step: 1, value: 10 },
    { id: 'amax', label: 'Tilt range \u00b1',  min: 30, max: 70, step: 5, value: 60, unit: DEG },
    { id: 'sch',  label: 'Scheme', type: 'select', value: 'sym',
      options: [['sym', 'Dose-symmetric'], ['bi', 'Bidirectional'], ['uni', 'Unidirectional']] },
    { id: 'thk',  label: 'Lamella thickness', min: 80, max: 300, step: 10, value: 160, unit: 'nm' },
    { id: 'dose', label: 'Total dose', min: 60, max: 180, step: 10, value: 120, unit: 'e/' + ANG + '\u00b2' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const vol = CXV.map(MAP);
    if (!vol) { missing(ctx, 'EMD-57666 density not available in this build'); return; }
    const nstep = Math.round(v.amax / TSTEP);
    const S = buildSeries(nstep, v.sch, v.thk, v.dose);
    if (!S) { missing(ctx, 'EMD-57666 density not available in this build'); return; }
    const i = CX.clamp(Math.round(CXV.timeline(v, ctx, { play: 'go', pos: 'step', max: S.M - 1, period: 6 })),
                       0, S.M - 1);
    const a = S.angles[i], n = S.n, apix = S.apix;
    const teff = v.thk / Math.cos(a * Math.PI / 180);
    const Tr = Math.exp(-teff / LAM_IN);

    /* ---------- panel 1: tilt geometry ---------- */
    const RX = 4, RY = 4, RW = 228, RH = 214;
    g.save();
    g.fillStyle = T.pane; g.fillRect(RX, RY, RW, RH);
    g.strokeStyle = T.line; g.lineWidth = 1; g.strokeRect(RX + .5, RY + .5, RW, RH);
    g.fillStyle = T.tx2; g.font = '12.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('stage tilt ' + (a >= 0 ? '+' : '') + a.toFixed(0) + DEG, RX + RW / 2, RY + 4);
    /* numbers, top-left, clear of the drawing */
    g.font = '10.5px ui-sans-serif,system-ui,sans-serif'; g.textAlign = 'left';
    g.fillStyle = T.ac2;
    g.fillText('t = ' + v.thk.toFixed(0) + ' nm', RX + 8, RY + 24);
    g.fillText('t/cos\u03b1 = ' + teff.toFixed(0) + ' nm', RX + 8, RY + 38);
    g.fillStyle = T.tx2;
    g.fillText('zero-loss transmission ' + (100 * Tr).toFixed(0) + ' %', RX + 8, RY + 52);
    /* beam */
    const cx = RX + RW / 2, cy = RY + 138;
    g.strokeStyle = T.ac; g.fillStyle = T.ac; g.globalAlpha = 0.55; g.lineWidth = 1.2;
    for (let b = -4; b <= 4; b++) {
      const bx = cx + b * 16;
      g.beginPath(); g.moveTo(bx, RY + 70); g.lineTo(bx, RY + RH - 22); g.stroke();
      g.beginPath(); g.moveTo(bx, RY + RH - 16); g.lineTo(bx - 3.5, RY + RH - 24);
      g.lineTo(bx + 3.5, RY + RH - 24); g.closePath(); g.fill();
    }
    g.globalAlpha = 1;
    g.fillStyle = T.ac; g.fillText('beam', RX + 8, RY + 70);
    /* lamella slab, rotated */
    const halfW = 68, halfT = Math.max(3, v.thk * 0.072);
    g.save(); g.translate(cx, cy); g.rotate(-a * Math.PI / 180);
    g.fillStyle = T.ac2; g.globalAlpha = 0.30;
    g.fillRect(-halfW, -halfT, 2 * halfW, 2 * halfT);
    g.globalAlpha = 1; g.strokeStyle = T.ac2; g.lineWidth = 1.4;
    g.strokeRect(-halfW, -halfT, 2 * halfW, 2 * halfT);
    g.restore();
    g.restore();

    /* ---------- panel 2: this tilt image ---------- */
    const pr = vol.rotproj(0, Math.round(a), 0);
    const ne = Math.max((v.dose / S.M) * apix * apix * Tr, 1e-3);
    const snr = 0.12 * Math.sqrt(ne);
    const base0 = norm01(pr);
    const noisy = new Float64Array(n * n), rn = CX.rng(77 + i);
    for (let q2 = 0; q2 < n * n; q2++)
      noisy[q2] = base0[q2] + (0.28 / Math.max(snr, 0.05)) * CX.gaussian(rn);
    const shown = CXV.lowpass2(noisy, n, apix, 20, { soft: 2 });
    ctx.image([236, 2, 222, 214], shown, n, n,
      { cmap: 'emgray', percentile: 0.01, title: 'tilt image ' + (i + 1) + ' of ' + S.M,
        xlabel: (v.dose / S.M).toFixed(1) + ' e/' + ANG + '\u00b2 \u00b7 EMD-57666' });

    /* ---------- panel 3: reconstruction so far ---------- */
    ctx.image([462, 2, 222, 214], S.recon[i], n, n,
      { cmap: 'emgray', percentile: 0.02,
        title: 'tomogram, ' + (i + 1) + (i ? ' tilts' : ' tilt') + ' back-projected',
        xlabel: 'x\u2013z section \u00b7 ' + apix.toFixed(1) + ' ' + ANG + '/voxel' });

    /* ---------- panel 4: power spectrum of the reconstruction ---------- */
    ctx.image([688, 2, 228, 214], powerSpec(S.recon[i], n), n, n,
      { cmap: 'inferno', percentile: 0.01, title: 'Fourier coverage |F| (log)',
        xlabel: 'the dark bowtie is the missing wedge' });

    /* ---------- panel 5: acquisition order ---------- */
    const p1 = ctx.plot({
      rect: [0, 222, 462, 246], xlim: [-0.5, S.M - 0.5], ylim: [-74, 74],
      xlabel: 'acquisition number', ylabel: 'stage tilt (' + DEG + ')',
      title: 'Order of acquisition', margin: { l: 56, r: 14, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    const ix = [], iy = [];
    for (let j = 0; j < S.M; j++) { ix.push(j); iy.push(S.angles[j]); }
    p1.line(ix, iy, { color: T.tx3, width: 1, dash: [3, 3] });
    p1.points(ix.slice(i + 1), iy.slice(i + 1), { color: T.tx3, size: 2.4, alpha: 0.6 });
    p1.points(ix.slice(0, i + 1), iy.slice(0, i + 1), { color: T.ac3, size: 3.2 });
    p1.points([i], [a], { color: T.ac2, size: 6 });
    p1.hline(0, { color: T.line, dash: null });

    /* ---------- panel 6: information limit at each tilt ---------- */
    const floorA = vol.nyquist();
    const p2 = ctx.plot({
      rect: [462, 222, 458, 246], xlim: [-74, 74], ylim: [62, 4],
      xlabel: 'stage tilt (' + DEG + ')', ylabel: 'resolution at half dose-weight (' + ANG + ')',
      title: 'What each tilt still carries when it is taken',
      margin: { l: 62, r: 16, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
      yticks: [10, 20, 30, 40, 50, 60],
    });
    const ax = [], ay = [], bx = [], by = [];
    for (let j = 0; j < S.M; j++) {
      const d = dHalf(S.dpt * j, floorA);
      if (j <= i) { ax.push(S.angles[j]); ay.push(d); } else { bx.push(S.angles[j]); by.push(d); }
    }
    p2.points(bx, by, { color: T.tx3, size: 2.4, alpha: 0.6 });
    p2.points(ax, ay, { color: T.ac3, size: 3.4 });
    p2.points([a], [dHalf(S.dpt * i, floorA)], { color: T.ac2, size: 6 });
    p2.hline(floorA, { color: T.ac5, dash: [4, 3] });
    p2.ann(-70, floorA, 'Nyquist of this map, ' + floorA.toFixed(1) + ' ' + ANG,
           { color: T.ac5, align: 'left', baseline: 'bottom' });

    ctx.readout(
      'tilt <b>' + (a >= 0 ? '+' : '') + a.toFixed(0) + DEG + '</b> (' + (i + 1) + ' of ' + S.M +
      ') &nbsp;\u00b7&nbsp; path length <b>' + teff.toFixed(0) + ' nm</b>, zero-loss transmission <b>' +
      (100 * Tr).toFixed(0) + ' %</b> &nbsp;\u00b7&nbsp; dose this image <b>' +
      S.dpt.toFixed(2) + ' e/' + ANG + '\u00b2</b>, accumulated <b>' + S.Dacc[i].toFixed(0) +
      ' e/' + ANG + '\u00b2</b><br>' +
      'missing wedge half-angle <b>' + (90 - nstep * TSTEP) + DEG +
      '</b> &nbsp;\u00b7&nbsp; z-elongation factor e<sub>xz</sub> = \u221a[(\u03b1+sin\u03b1cos\u03b1)/(\u03b1\u2212sin\u03b1cos\u03b1)] = <b>' +
      elong(nstep * TSTEP).toFixed(2) + '</b>' +
      '<br><span class="k">' + CXV.provenance(MAP) +
      ' \u2014 used for geometry and shape; no resolution is claimed beyond its ' +
      vol.nyquist().toFixed(1) + ' ' + ANG + ' display Nyquist. Noise and dose weighting are simulated.</span>'
    );
  }
});
function elong(amaxDeg) {
  const a = amaxDeg * Math.PI / 180, s = Math.sin(a) * Math.cos(a);
  return Math.sqrt((a + s) / Math.max(a - s, 1e-6));
}

/* ====================================================================== */
/* 4.  Animated subtomogram averaging                                      */
/* ====================================================================== */
const NP_MAX = 48;
let FOBJ = null, NOISEF = null, STAN = 0, STAPIX = 1;
function staPrep() {
  if (FOBJ !== null) return FOBJ;
  const obj = object2d();
  if (!obj) { FOBJ = false; return false; }
  const n = OBJN; STAN = n; STAPIX = OBJAPIX;
  const re = Float64Array.from(obj), im = new Float64Array(n * n);
  CX.fft2(re, im, n, false);
  FOBJ = { re: re, im: im };
  const r = CX.rng(8080);
  NOISEF = [];
  for (let p = 0; p < NP_MAX; p++) {
    const nr = new Float64Array(n * n), ni = new Float64Array(n * n);
    for (let q = 0; q < n * n; q++) { nr[q] = CX.gaussian(r); ni[q] = CX.gaussian(r); }
    NOISEF.push([nr, ni]);
  }
  return FOBJ;
}
function staAngles(dist) {
  const r = CX.rng(515), out = [];
  for (let p = 0; p < NP_MAX; p++)
    out.push(dist === 'rand' ? r() * 180 : 20 * CX.gaussian(r));
  return out;
}
/* wrapped angular distance to the nearest of phi, phi+180, in degrees */
function angDist(phi, th) {
  let d = (phi - th) % 180;
  if (d < -90) d += 180;
  if (d > 90) d -= 180;
  return Math.abs(d);
}
function wedgeW(phi, th, amax) {
  const d = angDist(phi, th), soft = 3;
  if (d <= amax - soft) return 1;
  if (d >= amax + soft) return 0;
  return 0.5 * (1 + Math.cos(Math.PI * (d - amax + soft) / (2 * soft)));
}

CX.widget('w16-sta', {
  title: 'Subtomogram averaging: the missing wedge closing',
  caption: 'Press play and particles are averaged in one at a time. This is the x-z plane of ' +
           'the real three-dimensional problem, computed on REAL deposited density ' +
           '(EMD-57666, in-situ yeast 80S ribosome, integrated along y). Each particle is the ' +
           'same object seen with the missing wedge of a tilt series in a different ' +
           'orientation; the coverage panel is the literal sum of their measured regions. ' +
           'Switch the orientation distribution to "restricted" - a membrane-bound complex - ' +
           'and watch the wedge refuse to close no matter how many particles you add.',
  hint: 'press play, then scrub',
  width: 920, height: 468,
  controls: [
    { id: 'go',   label: 'Play', type: 'play', value: false },
    { id: 'np',   label: 'Particles averaged', min: 1, max: NP_MAX, step: 1, value: 8 },
    { id: 'amax', label: 'Tilt range \u00b1', min: 30, max: 70, step: 5, value: 60, unit: DEG },
    { id: 'snr',  label: 'Per-particle SSNR at low k', min: 0.04, max: 0.6, step: 0.02, value: 0.20 },
    { id: 'dist', label: 'Orientations', type: 'select', value: 'rand',
      options: [['rand', 'Random (soluble)'], ['pref', 'Restricted (membrane-bound)']] },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const F = staPrep();
    if (!F) { missing(ctx, 'EMD-57666 density not available in this build'); return; }
    const n = STAN, apix = STAPIX, dk = 1 / (n * apix), kNyq = 1 / (2 * apix);
    const np = CX.clamp(Math.round(CXV.timeline(v, ctx, { play: 'go', pos: 'np', max: NP_MAX, period: 12 })),
                        1, NP_MAX);
    const th = staAngles(v.dist);
    const sig = 1 / Math.sqrt(Math.max(v.snr, 1e-3));   /* per-particle noise amplitude */

    /* --- accumulate in Fourier space --- */
    const sR = new Float64Array(n * n), sI = new Float64Array(n * n), sW = new Float64Array(n * n);
    const pR = new Float64Array(n * n), pI = new Float64Array(n * n);
    const cur = np - 1;
    for (let y = 0; y < n; y++) {
      const fy = (y > n / 2 ? y - n : y);
      for (let x = 0; x < n; x++) {
        const fx = (x > n / 2 ? x - n : x), q = y * n + x;
        const phi = (fx === 0 && fy === 0) ? 0 : Math.atan2(fy, fx) * 180 / Math.PI;
        const dc = (fx === 0 && fy === 0);
        let aR = 0, aI = 0, aW = 0;
        for (let p = 0; p < np; p++) {
          const w = dc ? 1 : wedgeW(phi, th[p], v.amax);
          if (w <= 0) continue;
          aW += w;
          aR += w * (F.re[q] + sig * NOISEF[p][0][q]);
          aI += w * (F.im[q] + sig * NOISEF[p][1][q]);
        }
        sR[q] = aR; sI[q] = aI; sW[q] = aW;
        const wc = dc ? 1 : wedgeW(phi, th[cur], v.amax);
        pR[q] = wc * (F.re[q] + sig * NOISEF[cur][0][q]);
        pI[q] = wc * (F.im[q] + sig * NOISEF[cur][1][q]);
      }
    }
    const lam = 1 / Math.max(v.snr, 1e-3);
    const aR2 = new Float64Array(n * n), aI2 = new Float64Array(n * n);
    for (let q = 0; q < n * n; q++) {
      const d = sW[q] + lam;
      aR2[q] = sR[q] / d; aI2[q] = sI[q] / d;
    }
    CX.fft2(aR2, aI2, n, true);
    CX.fft2(pR, pI, n, true);

    /* --- panels --- */
    ctx.image([4, 2, 300, 214], pR, n, n,
      { cmap: 'emgray', percentile: 0.01, title: 'subtomogram ' + np + ', aligned',
        xlabel: 'its wedge sits at ' + th[cur].toFixed(0) + DEG });
    ctx.image([310, 2, 300, 214], aR2, n, n,
      { cmap: 'emgray', percentile: 0.01, title: 'running average of ' + np,
        xlabel: 'real EMD-57666 density, x\u2013z section' });
    ctx.image([616, 2, 300, 214], CX.fftshift2(sW, n), n, n,
      { cmap: 'viridis', vmin: 0, vmax: Math.max(np, 1),
        title: 'Fourier coverage \u03a3 wedges', xlabel: '0 (black) to ' + np + ' observations' });

    /* --- directional SSNR / FSC --- */
    const nK = 90, ks = CX.linspace(dk, kNyq, nK);
    let cntX = 0, cntZ = 0;
    for (let p = 0; p < np; p++) {
      cntX += wedgeW(0, th[p], v.amax);
      cntZ += wedgeW(90, th[p], v.amax);
    }
    const Benv = 2000;                      /* per-particle envelope, A^2, display sampling */
    const ssnr1 = k => v.snr * Math.exp(-Benv * k * k / 4);
    const fscX = CX.map(ks, k => { const s = cntX * ssnr1(k); return s / (1 + s); });
    const fscZ = CX.map(ks, k => { const s = cntZ * ssnr1(k); return s / (1 + s); });
    const q1 = ctx.plot({
      rect: [0, 222, 462, 246], xlim: [0, kNyq], ylim: [0, 1],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'FSC = SSNR/(1+SSNR)',
      title: 'Resolution along x (measured) and z (into the wedge)',
      margin: { l: 62, r: 16, t: 26, b: 42 },
      xfmt: x => x.toFixed(3), yfmt: y => y.toFixed(1),
    });
    q1.hline(0.143, { color: T.tx3, dash: [4, 3] });
    q1.ann(kNyq * 0.02, 0.143, ' FSC = 0.143', { color: T.tx3, align: 'left', baseline: 'bottom' });
    q1.line(ks, fscX, { color: T.ac3, width: 2.0, label: 'along x (in plane)' });
    q1.line(ks, fscZ, { color: T.ac4, width: 2.0, label: 'along z (beam)' });
    q1.legend({ loc: 'tr' });

    function resOf(cnt) {
      let kk = 0;
      for (let j = 0; j < nK; j++) {
        const s = cnt * ssnr1(ks[j]);
        if (s / (1 + s) >= 0.143) kk = ks[j];
      }
      return kk > 0 ? 1 / kk : Infinity;
    }
    /* --- resolution versus particle number --- */
    const ns = [], dx = [], dz = [];
    let cx2 = 0, cz2 = 0;
    for (let p = 0; p < NP_MAX; p++) {
      cx2 += wedgeW(0, th[p], v.amax);
      cz2 += wedgeW(90, th[p], v.amax);
      ns.push(p + 1);
      const a1 = resOf(cx2), b1 = resOf(cz2);
      dx.push(Number.isFinite(a1) ? a1 : 120);
      dz.push(Number.isFinite(b1) ? b1 : 120);
    }
    const q2 = ctx.plot({
      rect: [462, 222, 458, 246], xlim: [1, NP_MAX], ylim: [115, 2 * apix * 0.86],
      xlabel: 'particles averaged', ylabel: 'resolution (' + ANG + ')', ylog: true,
      title: 'Resolution and anisotropy against particle number',
      margin: { l: 62, r: 16, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
      yticks: [12, 15, 20, 30, 45, 70, 110],
    });
    q2.line(ns, dx, { color: T.ac3, width: 2.0, label: 'along x' });
    q2.line(ns, dz, { color: T.ac4, width: 2.0, label: 'along z' });
    q2.hline(2 * apix, { color: T.ac5, dash: [4, 3] });
    q2.ann(1.6, 2 * apix, 'display Nyquist ' + (2 * apix).toFixed(1) + ' ' + ANG,
           { color: T.ac5, align: 'left', baseline: 'bottom' });
    q2.vline(np, { color: T.tx2, dash: [3, 3] });
    q2.points([np], [dx[np - 1]], { color: T.ac3, size: 5 });
    q2.points([np], [dz[np - 1]], { color: T.ac4, size: 5 });
    q2.legend({ loc: 'br' });

    const rx = dx[np - 1], rz = dz[np - 1];
    const covered = (() => { let c = 0; for (let q = 0; q < n * n; q++) if (sW[q] > 0.5) c++; return c / (n * n); })();
    ctx.readout(
      '<b>' + np + '</b> particles &nbsp;\u00b7&nbsp; wedge half-angle <b>' + (90 - v.amax) + DEG +
      '</b> &nbsp;\u00b7&nbsp; Fourier plane covered <b>' + (100 * covered).toFixed(0) + ' %</b>' +
      ' &nbsp;\u00b7&nbsp; observations along x <b>' + cntX.toFixed(1) +
      '</b>, along z <b>' + cntZ.toFixed(1) + '</b><br>' +
      'resolution of this 2-D demonstration: <b>' + (rx < 110 ? rx.toFixed(1) + ' ' + ANG : '&gt; 110 ' + ANG) +
      '</b> along x, <b>' + (rz < 110 ? rz.toFixed(1) + ' ' + ANG : '&gt; 110 ' + ANG) +
      '</b> along z &nbsp;\u00b7&nbsp; anisotropy <b>' +
      (rx > 0 && Number.isFinite(rz / rx) ? (rz / rx).toFixed(2) : '\u221e') + '\u00d7</b>' +
      (v.dist === 'pref' ? ' <span class="k">\u2014 restricted orientations never fill the wedge, so the ' +
        'anisotropy stops falling however many particles you add</span>' : '') +
      '<br><span class="k">' + CXV.provenance(MAP) +
      ' \u2014 the density is real; the wedge geometry, noise and resolution numbers are a ' +
      'simulation at this display sampling and are not a claim about the deposited map.</span>'
    );
  }
});
})();
