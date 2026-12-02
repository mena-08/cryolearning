/* Chapter 09 widgets - resolution, noise and validation */
(function () {
"use strict";
const ANG = '\u00c5';
const A2 = '\u00c5\u00b2';

/* ASCII-safe big-number label (CX.fmtSI uses superscript glyphs that some fonts lack) */
function nfmt(n) {
  if (!Number.isFinite(n)) return '-';
  if (n >= 1e6) return (n / 1e6).toFixed(n >= 1e7 ? 0 : 1) + 'M';
  if (n >= 1e3) return (n / 1e3).toFixed(n >= 1e4 ? 0 : 1) + 'k';
  return n.toFixed(0);
}
/* critical exposure, Grant & Grigorieff (2015); k in 1/A, result in e-/A^2 */
function Ncrit(k) { return 0.245 * Math.pow(Math.max(k, 1e-4), -1.665) + 2.81; }
/* half-bit threshold (van Heel & Schatz 2005) for n independent samples (n_eff, about half the shell's voxels) */
function halfBit(n) {
  const s = Math.sqrt(Math.max(n, 4));
  return (0.2071 + 1.9102 / s) / (1.2071 + 0.9102 / s);
}
/* first crossing of a falling curve through a threshold, linearly interpolated */
function crossing(xs, ys, thr) {
  for (let i = 1; i < xs.length; i++) {
    const a = ys[i - 1], b = ys[i];
    const ta = (typeof thr === 'function') ? thr(i - 1) : thr;
    const tb = (typeof thr === 'function') ? thr(i) : thr;
    if (a >= ta && b < tb) {
      const f = (a - ta) / ((a - ta) - (b - tb));
      return xs[i - 1] + f * (xs[i] - xs[i - 1]);
    }
  }
  return NaN;
}

/* ================================================================== */
/* 1. FSC from synthetic half-maps                                     */
/* ================================================================== */
const NBOX = 48, RMAXS = 24, APIX = 1.0;
/* SHN[i] = independent complex samples in shell i: the Friedel-independent half of the
   ~4 pi r^2 voxels, so the simulated FSC noise sigma is 1/sqrt(voxels in the shell), as in section 4 */
const SHN = [], SHOFF = [];
let TOT = 0;
for (let r = 1; r <= RMAXS; r++) {
  const n = Math.max(4, Math.round(2 * Math.PI * r * r));
  SHOFF.push(TOT); SHN.push(n); TOT += n;
}
let _noiseSeed = -1, _S = null, _N1 = null, _N2 = null;
function drawNoise(seed) {
  if (seed === _noiseSeed) return;
  const r = CX.rng(2027 + seed * 7717);
  const mk = () => { const a = new Float64Array(2 * TOT); for (let i = 0; i < 2 * TOT; i++) a[i] = CX.gaussian(r) * Math.SQRT1_2; return a; };
  _S = mk(); _N1 = mk(); _N2 = mk();
  _noiseSeed = seed;
}
const KAPPA = 1.985e-4;   /* fixes the absolute scale: N=1e5, B=100, D=40 -> ~3 A */

CX.widget('w09-fsc', {
  title: 'Fourier shell correlation from synthetic half-maps',
  caption: 'Two half-maps are generated voxel by voxel as a common random signal plus ' +
           'independent noise, with the signal power in each shell set by a simple teaching ' +
           'model: the number of particles, a Gaussian power envelope exp(-Bk\u00b2/2), and the ' +
           'dose-weighted information N_e(k)[1-exp(-D/N_e(k))] from the critical-exposure curve of ' +
           'Chapter 7, with an overall scale chosen so that N = 10\u2075, B = 100 ' + A2 + ' and ' +
           '40 e/' + A2 + ' give about 3 ' + ANG + '. ' +
           'The FSC is then computed from equation (9.2) on the actual samples, so the curve ' +
           'wobbles as a real one does - and wobbles more in the small low-resolution ' +
           'shells, where there are fewer voxels. Read the 0.143 crossing off the left panel; ' +
           'the right panel shows the same information as a spectral SNR.',
  width: 920, height: 420,
  controls: [
    { id: 'logN', label: 'Particles N', min: 3.0, max: 6.5, step: 0.05, value: 5.0,
      fmt: x => CX.fmtSI(Math.pow(10, x), 2) },
    { id: 'B', label: 'B-factor', min: 20, max: 300, step: 5, value: 100, unit: A2 },
    { id: 'D', label: 'Total dose', min: 4, max: 120, step: 2, value: 40, unit: 'e/' + A2 },
    { id: 'thr', label: 'Show 0.5 and half-bit thresholds', type: 'check', value: true },
    { id: 'exp', label: 'Show noise-free expectation', type: 'check', value: true },
    { id: 'seed', label: 'New noise', type: 'button' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    drawNoise(v.seed | 0);
    const N = Math.pow(10, v.logN);

    const ks = new Float64Array(RMAXS), fsc = new Float64Array(RMAXS),
          exp_ = new Float64Array(RMAXS), ssnr = new Float64Array(RMAXS),
          hb = new Float64Array(RMAXS);
    for (let i = 0; i < RMAXS; i++) {
      const r = i + 1, k = r / (NBOX * APIX);
      ks[i] = k;
      const Nc = Ncrit(k);
      const S = (N / 2) * KAPPA * Math.exp(-v.B * k * k / 2) * Nc * (1 - Math.exp(-v.D / Nc));
      ssnr[i] = S;
      exp_[i] = S / (1 + S);
      hb[i] = halfBit(SHN[i]);   /* SHN is already n_eff, the independent (Friedel-unique) count */
      const amp = Math.sqrt(S);
      let num = 0, d1 = 0, d2 = 0;
      const o = SHOFF[i], n = SHN[i];
      for (let j = 0; j < n; j++) {
        const sr = amp * _S[2 * (o + j)], si = amp * _S[2 * (o + j) + 1];
        const ar = sr + _N1[2 * (o + j)], ai = si + _N1[2 * (o + j) + 1];
        const br = sr + _N2[2 * (o + j)], bi = si + _N2[2 * (o + j) + 1];
        num += ar * br + ai * bi;
        d1 += ar * ar + ai * ai;
        d2 += br * br + bi * bi;
      }
      const den = Math.sqrt(d1 * d2);
      fsc[i] = den > 0 ? num / den : 0;
    }

    const p = ctx.plot({
      rect: [2, 2, 578, 416], xlim: [0, 0.5], ylim: [-0.12, 1.06],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'FSC between half-maps',
      margin: { l: 64, r: 16, t: 28, b: 44 },
      title: 'Fourier shell correlation', xfmt: x => x.toFixed(2),
    });
    p.hline(0, { dash: null, color: T.line });
    if (v.exp) p.line(ks, exp_, { color: T.tx3, width: 1.4, dash: [5, 4], label: 'expected SSNR/(1+SSNR)' });
    p.line(ks, fsc, { color: T.ac, width: 2.4, label: 'measured FSC' });
    p.points(ks, fsc, { color: T.ac, size: 2.2 });
    p.hline(0.143, { color: T.ac4, dash: [6, 4], width: 1.5 });
    p.ann(0.012, 0.143, '0.143', { color: T.ac4, baseline: 'bottom' });
    const d143 = 1 / crossing(ks, fsc, 0.143);
    let d50 = NaN, dhb = NaN;
    if (v.thr) {
      p.hline(0.5, { color: T.ac5, dash: [3, 4] });
      p.ann(0.012, 0.5, '0.5', { color: T.ac5, baseline: 'bottom' });
      p.line(ks, hb, { color: T.ac2, width: 1.3, dash: [2, 3], label: 'half-bit' });
      d50 = 1 / crossing(ks, fsc, 0.5);
      dhb = 1 / crossing(ks, fsc, i => hb[i]);
    }
    if (Number.isFinite(d143)) {
      p.vline(1 / d143, { color: T.ac4, dash: [2, 3] });
      p.points([1 / d143], [0.143], { color: T.ac4, size: 4.5 });
      p.ann(1 / d143, 0.30, ' ' + d143.toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });
    }
    p.legend({ loc: 'tr' });

    /* right: spectral SNR */
    const q = ctx.plot({
      rect: [588, 2, 330, 416], xlim: [0, 0.5], ylim: [1e-3, 1e4], ylog: true,
      xlabel: 'k (1/' + ANG + ')', ylabel: 'SSNR of one half-map',
      margin: { l: 62, r: 16, t: 28, b: 44 },
      title: 'spectral SNR', xfmt: x => x.toFixed(2),
    });
    q.line(ks, CX.map(ssnr, s => Math.min(Math.max(s, 1e-3), 1e4)), { color: T.ac3, width: 2.2 });
    q.hline(1 / 6, { color: T.ac4, dash: [5, 4] });
    q.ann(0.012, 1 / 6, 'SSNR = 1/6  (FSC 0.143)', { color: T.ac4, baseline: 'bottom' });

    ctx.readout(
      'N = <b>' + CX.fmtSI(N, 3) + '</b> particles, B = <b>' + v.B + ' ' + A2 +
      '</b>, dose <b>' + v.D + ' e/' + A2 + '</b>' +
      '<br>FSC = 0.143 at <b>' + (Number.isFinite(d143) ? d143.toFixed(2) + ' ' + ANG : 'beyond Nyquist') + '</b>' +
      (v.thr ? ' &nbsp;\u00b7&nbsp; FSC = 0.5 at <b>' + (Number.isFinite(d50) ? d50.toFixed(2) + ' ' + ANG : 'n/a') +
               '</b> &nbsp;\u00b7&nbsp; half-bit at <b>' + (Number.isFinite(dhb) ? dhb.toFixed(2) + ' ' + ANG : 'n/a') + '</b>' : '') +
      '<br><span class="k">At the 0.143 crossing the half-map SSNR is 1/6 and the full map ' +
      'correlates with the truth at 0.5. Raising N ten-fold moves the crossing by roughly ' +
      '\u0394(1/d\u00b2) \u2248 2 ln(10)/B, which at B = ' + v.B + ' ' + A2 + ' is ' +
      (2 * Math.LN10 / v.B).toFixed(4) + ' ' + ANG + '\u207b\u00b2 (only roughly, because the dose ' +
      'term also varies with k) - the logarithm in the ' +
      'Rosenthal-Henderson relation, seen directly.</span>'
    );
  }
});

/* ================================================================== */
/* 2. Rosenthal-Henderson plot                                         */
/* ================================================================== */
let _rhKey = '', _rh = null;
function rhData(Btrue, scat, npts, seed) {
  const key = [Btrue, scat, npts, seed].join('|');
  if (key === _rhKey) return _rh;
  const r = CX.rng(5501 + seed * 919);
  const c = Math.log(2000) - Btrue / 50;        /* anchor: 2000 particles -> 5 A */
  const xs = [], ys = [], Ns = [];
  for (let i = 0; i < npts; i++) {
    const lnN = Math.log(2000) + i * (Math.log(5e5) - Math.log(2000)) / (npts - 1);
    let x = (lnN - c) * 2 / Btrue + scat * CX.gaussian(r);
    x = CX.clamp(x, 0.012, 0.30);
    xs.push(x); ys.push(lnN); Ns.push(Math.exp(lnN));
  }
  /* ordinary least squares of lnN on 1/d^2 */
  let sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (let i = 0; i < npts; i++) { sx += xs[i]; sy += ys[i]; sxx += xs[i] * xs[i]; sxy += xs[i] * ys[i]; }
  const dd = npts * sxx - sx * sx;
  const slope = Math.abs(dd) > 1e-12 ? (npts * sxy - sx * sy) / dd : 0;
  const inter = (sy - slope * sx) / npts;
  _rh = { xs: xs, ys: ys, Ns: Ns, slope: slope, inter: inter, xbar: sx / npts, ybar: sy / npts };
  _rhKey = key;
  return _rh;
}

CX.widget('w09-rh', {
  title: 'Rosenthal-Henderson plot: fit the B-factor yourself',
  caption: 'Each point is one refinement of a random subset: the number of particles against ' +
           'the resolution it reached. Equation (9.5) says ln N is linear in 1/d\u00b2 with ' +
           'slope B/2, so drag the "your fit" slider until the orange line lies along the ' +
           'points, then compare your B with the least-squares value and with the B that ' +
           'actually generated the data. The readout converts your fit into the number of ' +
           'particles needed for the target resolution - which is the only reason anyone ever ' +
           'draws this plot.',
  width: 920, height: 420,
  controls: [
    { id: 'Bt', label: 'True B of the data', min: 40, max: 250, step: 5, value: 100, unit: A2 },
    { id: 'sc', label: 'Scatter in 1/d\u00b2', min: 0, max: 0.012, step: 0.001, value: 0.004, unit: '1/' + A2 },
    { id: 'np', label: 'Number of subsets', min: 4, max: 10, step: 1, value: 6 },
    { id: 'Bf', label: 'Your fit: B', min: 20, max: 320, step: 2, value: 160, unit: A2 },
    { id: 'dt', label: 'Target resolution', min: 2.0, max: 4.0, step: 0.05, value: 2.5, unit: ANG },
    { id: 'seed', label: 'New subsets', type: 'button' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const npts = Math.round(v.np);
    const d = rhData(v.Bt, v.sc, npts, v.seed | 0);
    const xlo = 0, xhi = 0.22;
    const p = ctx.plot({
      rect: [2, 2, 916, 416], xlim: [xlo, xhi], ylim: [6.2, 14.8],
      xlabel: '1/d\u00b2  (1/' + A2 + ')', ylabel: 'number of particles N  (log scale)',
      margin: { l: 86, r: 24, t: 44, b: 46 },
      title: 'ln N  versus  1/d\u00b2 :  the slope is B/2',
      xfmt: x => x.toFixed(2), yfmt: y => nfmt(Math.exp(y)),
    });
    /* resolution ruler along the top */
    const yTop = p.invY(p.y1 - 13);
    [6, 5, 4, 3.5, 3, 2.75, 2.5, 2.3].forEach(dd => {
      const x = 1 / (dd * dd);
      if (x < xlo || x > xhi) return;
      p.vline(x, { color: T.line, dash: [2, 4] });
      p.ann(x, yTop, String(dd) + ' ' + ANG, { color: T.tx3, align: 'center' });
    });

    const lx = [xlo, xhi];
    /* least-squares line */
    p.line(lx, [d.inter + d.slope * xlo, d.inter + d.slope * xhi],
           { color: T.ac, width: 1.6, dash: [6, 4], label: 'least squares: B = ' + (2 * d.slope).toFixed(0) + ' ' + A2 });
    /* user's line, anchored on the data centroid */
    const us = v.Bf / 2;
    p.line(lx, [d.ybar + us * (xlo - d.xbar), d.ybar + us * (xhi - d.xbar)],
           { color: T.ac2, width: 2.2, label: 'your fit: B = ' + v.Bf + ' ' + A2 });
    p.points(d.xs, d.ys, { color: T.ac3, size: 5, label: 'refined subsets' });

    /* target */
    const xt = 1 / (v.dt * v.dt);
    const lnNuser = d.ybar + us * (xt - d.xbar);
    const lnNls = d.inter + d.slope * xt;
    p.vline(xt, { color: T.ac4, dash: [4, 4], width: 1.6 });
    p.ann(xt, 6.6, ' target ' + v.dt.toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });
    if (lnNuser > 6.3 && lnNuser < 14.6) {
      p.points([xt], [lnNuser], { color: T.ac2, size: 5.5 });
      p.ann(xt, lnNuser, '  ' + CX.fmtSI(Math.exp(lnNuser), 2), { color: T.ac2, align: 'left', box: true });
    }
    p.legend({ loc: 'tl' });

    ctx.readout(
      'your slope <b>' + (v.Bf / 2).toFixed(0) + '</b> \u21d2 B = <b>' + v.Bf + ' ' + A2 + '</b>' +
      ' &nbsp;\u00b7&nbsp; least squares B = <b>' + (2 * d.slope).toFixed(0) + ' ' + A2 + '</b>' +
      ' &nbsp;\u00b7&nbsp; truth B = <b>' + v.Bt + ' ' + A2 + '</b>' +
      '<br>To reach <b>' + v.dt.toFixed(2) + ' ' + ANG + '</b> your fit predicts <b>' +
      CX.fmtSI(Math.exp(lnNuser), 3) + '</b> particles; the least-squares fit predicts <b>' +
      CX.fmtSI(Math.exp(lnNls), 3) + '</b>.' +
      '<br><span class="k">Note how violently the prediction depends on the slope: this is an ' +
      'extrapolation of an exponential, so a 20% error in B can become a factor of two or more ' +
      'in N. That is why B-factor extrapolations should be treated as order-of-magnitude ' +
      'estimates, not budget figures.</span>'
    );
  }
});

/* ================================================================== */
/* 3. Rose criterion visibility demo                                   */
/* ================================================================== */
const RN = 160;
function boxFilter(img, n, half) {
  const w = n + 1, sat = new Float64Array(w * w);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++)
    sat[(y + 1) * w + x + 1] = img[y * n + x] + sat[y * w + x + 1] + sat[(y + 1) * w + x] - sat[y * w + x];
  const out = new Float64Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const y0 = Math.max(0, y - half), y1 = Math.min(n - 1, y + half);
    const x0 = Math.max(0, x - half), x1 = Math.min(n - 1, x + half);
    const s = sat[(y1 + 1) * w + x1 + 1] - sat[y0 * w + x1 + 1] - sat[(y1 + 1) * w + x0] + sat[y0 * w + x0];
    out[y * n + x] = s / ((y1 - y0 + 1) * (x1 - x0 + 1));
  }
  return out;
}

CX.widget('w09-rose', {
  title: 'The Rose criterion: can you see the disc?',
  caption: 'A uniform disc of the stated diameter and contrast is imaged at the stated dose on ' +
           'a perfect counting detector; the counts are genuine Poisson draws. The left panel ' +
           'is the raw image, the middle panel the same data after the matched filter the Rose ' +
           'criterion assumes - a box average of the feature\u0027s own area - with the true ' +
           'outline marked. The right panel plots SNR = C\u221a(DA) against dose. Find the dose ' +
           'at which the disc becomes visible in the left panel and check it against the ' +
           'SNR = 5 line; then shrink the diameter and watch the required dose climb as 1/d\u00b2.',
  width: 920, height: 420,
  controls: [
    { id: 'D', label: 'Dose', min: 0.2, max: 60, step: 0.2, value: 12, unit: 'e/' + A2 },
    { id: 'C', label: 'Contrast C', min: 0.005, max: 0.3, step: 0.005, value: 0.05 },
    { id: 'd', label: 'Feature diameter', min: 10, max: 160, step: 2, value: 70, unit: ANG },
    { id: 'mf', label: 'Apply the matched filter', type: 'check', value: true },
    { id: 'seed', label: 'New exposure', type: 'button' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const FOV = 2.6 * v.d;                 /* field of view, A */
    const apx = FOV / RN;                  /* A per pixel */
    const Rpx = (v.d / 2) / apx;
    const lamBg = v.D * apx * apx;
    const lamIn = lamBg * (1 - v.C);
    const r = CX.rng(4231 + (v.seed | 0) * 613);

    const img = new Float64Array(RN * RN);
    const cx = RN / 2 - 0.5, cy = RN / 2 - 0.5;
    let nIn = 0, sumIn = 0, nOut = 0, sumOut = 0;
    for (let y = 0; y < RN; y++) for (let x = 0; x < RN; x++) {
      const rr = Math.hypot(x - cx, y - cy);
      const inside = rr <= Rpx;
      const c = CX.poisson(r, inside ? lamIn : lamBg);
      img[y * RN + x] = c;
      if (inside) { nIn++; sumIn += c; }
      else if (rr > 1.25 * Rpx) { nOut++; sumOut += c; }
    }
    const muOut = nOut > 0 ? sumOut / nOut : lamBg;
    const signal = nIn * muOut - sumIn;
    const noise = Math.sqrt(Math.max(nIn * muOut, 1e-9));
    const snrMeas = signal / noise;

    const A = Math.PI * v.d * v.d / 4;
    const snrTh = v.C * Math.sqrt(v.D * A);
    const Dmin = 25 / (v.C * v.C * A);

    const halfBox = Math.max(1, Math.round(0.886 * Rpx));   /* equal-area box */
    const filt = v.mf ? boxFilter(img, RN, halfBox) : img;

    const pa = ctx.image([4, 4, 288, 412], img, RN, RN,
      { cmap: 'emgray', percentile: 0.003, title: 'raw counts',
        xlabel: FOV.toFixed(0) + ' ' + ANG + ' field, ' + apx.toFixed(2) + ' ' + ANG + '/px',
        scalebar: { frac: 0.25, label: (0.25 * FOV).toFixed(0) + ' ' + ANG } });
    const pb = ctx.image([296, 4, 288, 412], filt, RN, RN,
      { cmap: 'emgray', percentile: 0.003,
        title: v.mf ? 'matched-filtered' : 'no filter applied',
        xlabel: v.mf ? 'box average of the feature area' : 'tick the box to filter' });
    /* true outline on the filtered panel */
    g.save();
    g.strokeStyle = T.ac2; g.lineWidth = 1.4; g.setLineDash([4, 4]);
    g.beginPath();
    g.arc(pb.x + pb.side / 2, pb.y + pb.side / 2, pb.side * Rpx / RN, 0, 6.2832);
    g.stroke(); g.restore();

    const ds = CX.linspace(Math.log10(0.05), Math.log10(300), 160);
    const dv = CX.map(ds, u => Math.pow(10, u));
    const sv = CX.map(dv, DD => Math.max(v.C * Math.sqrt(DD * A), 1e-3));
    const pc = ctx.plot({
      rect: [592, 4, 326, 412], xlim: [0.05, 300], ylim: [0.05, 300], xlog: true, ylog: true,
      xlabel: 'dose D (e/' + A2 + ')', ylabel: 'detection SNR',
      margin: { l: 62, r: 18, t: 28, b: 46 },
      title: 'SNR = C\u221a(D A)',
    });
    pc.line(dv, sv, { color: T.ac, width: 2.2, label: 'theory' });
    pc.hline(5, { color: T.ac4, dash: [5, 4] });
    pc.ann(0.07, 5, 'Rose: SNR = 5', { color: T.ac4, baseline: 'bottom' });
    if (Dmin > 0.05 && Dmin < 300) {
      pc.vline(Dmin, { color: T.ac4, dash: [3, 3] });
      pc.ann(Dmin, 0.1, ' ' + CX.fmtSI(Dmin, 2) + ' e/' + A2, { color: T.ac4, align: 'left', box: true });
    }
    pc.points([v.D], [Math.max(snrTh, 0.05)], { color: T.ac2, size: 5.5, label: 'you are here' });
    if (snrMeas > 0.05 && snrMeas < 300)
      pc.points([v.D], [snrMeas], { color: T.ac3, size: 4, label: 'measured on this image' });
    pc.legend({ loc: 'tl' });

    ctx.readout(
      'disc ' + v.d + ' ' + ANG + ' (area ' + CX.fmtSI(A, 3) + ' ' + A2 + '), contrast ' +
      v.C.toFixed(3) + ', dose ' + v.D.toFixed(1) + ' e/' + A2 +
      ' &nbsp;\u00b7&nbsp; background <b>' + lamBg.toFixed(2) + '</b> counts/px' +
      '<br>predicted SNR = C\u221a(DA) = <b>' + snrTh.toFixed(2) + '</b>, measured on this ' +
      'realisation <b>' + snrMeas.toFixed(2) + '</b>' +
      ' &nbsp;\u00b7&nbsp; Rose dose k\u00b2/(C\u00b2A) = <b>' + CX.fmtSI(Dmin, 3) + ' e/' + A2 + '</b>' +
      '<br><span class="k">The measured value scatters about the prediction by roughly \u00b11 ' +
      'because it is a single realisation - press "New exposure" a few times to see the spread. ' +
      'Note that the pixel size does not appear in the Rose formula: once you match-filter, only ' +
      'the total number of electrons over the feature matters.</span>'
    );
  }
});

/* ================================================================== */
/* 4. The FSC growing with particle number, and the map with it        */
/* ================================================================== */
const GMAP = 'trpv1_detail';
const GLO = 2.5, GHI = 6.0;                    /* log10 N at the two ends */
function gLogN(np) { return GLO + (GHI - GLO) * CX.clamp(np, 0, 100) / 100; }

/* expected and measured FSC for one parameter set, on the shells above */
function fscOf(N, B, D) {
  const ks = new Float64Array(RMAXS), fsc = new Float64Array(RMAXS),
        exp_ = new Float64Array(RMAXS);
  for (let i = 0; i < RMAXS; i++) {
    const r = i + 1, k = r / (NBOX * APIX);
    ks[i] = k;
    const Nc = Ncrit(k);
    const S = (N / 2) * KAPPA * Math.exp(-B * k * k / 2) * Nc * (1 - Math.exp(-D / Nc));
    exp_[i] = S / (1 + S);
    const amp = Math.sqrt(S);
    let num = 0, d1 = 0, d2 = 0;
    const o = SHOFF[i], n = SHN[i];
    for (let j = 0; j < n; j++) {
      const sr = amp * _S[2 * (o + j)], si = amp * _S[2 * (o + j) + 1];
      const ar = sr + _N1[2 * (o + j)], ai = si + _N1[2 * (o + j) + 1];
      const br = sr + _N2[2 * (o + j)], bi = si + _N2[2 * (o + j) + 1];
      num += ar * br + ai * bi;
      d1 += ar * ar + ai * ai;
      d2 += br * br + bi * bi;
    }
    const den = Math.sqrt(d1 * d2);
    fsc[i] = den > 0 ? num / den : 0;
  }
  return { ks: ks, fsc: fsc, exp: exp_ };
}

CX.widget('w09-grow', {
  title: 'More particles: the FSC crossing walks out, the map follows',
  caption: 'The half-maps are generated exactly as in the previous widget, but now the particle ' +
           'number is swept. Press play and watch the two things that have to move together: the ' +
           'measured FSC lifts bodily, so its 0.143 crossing slides out towards Nyquist, and the ' +
           'real density on the right - the deposited TRPV1 map EMD-65644, band-limited to ' +
           'the resolution the crossing has just reached (never finer than the entry\u2019s own ' +
           'deposited resolution) - sharpens in step. Watch how ' +
           'slow the second half is: at the default B-factor the whole sweep runs from 10.0 ' +
           ANG + ' at 316 particles to 2.54 ' + ANG + ' at a million, and it does not run ' +
           'evenly. The first factor of ten takes the crossing from 10.0 to 4.3 ' + ANG + ', the ' +
           'next from 4.3 to 3.3 ' + ANG + ', and the last from 3.0 to 2.5 ' + ANG + ', because ' +
           'the crossing moves by roughly \u0394(1/d\u00b2) \u2248 2 ln(10)/B per decade and the map is paying for every ' +
           '\u00e5ngstr\u00f6m in exponentially more data. Pause anywhere and drag the particle ' +
           'slider by hand, then ' +
           'change B and run it again - a smaller B-factor moves the whole sweep outwards.',
  hint: 'press play',
  width: 920, height: 420,
  controls: [
    { id: 'go', label: 'Sweep the particle number', type: 'play', value: false },
    { id: 'np', label: 'Particles N', min: 0, max: 100, step: 1, value: 60,
      fmt: x => nfmt(Math.pow(10, gLogN(x))) },
    { id: 'B', label: 'B-factor', min: 20, max: 300, step: 5, value: 100, unit: A2 },
    { id: 'D', label: 'Total dose', min: 4, max: 120, step: 2, value: 40, unit: 'e/' + A2 },
    { id: 'ghost', label: 'Show the reference curves', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    drawNoise(0);
    const np = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'np', max: 100, period: 14, pingpong: true,
    })), 0, 100);
    const N = Math.pow(10, gLogN(np));
    const cur = fscOf(N, v.B, v.D);

    const p = ctx.plot({
      rect: [2, 2, 556, 416], xlim: [0, 0.5], ylim: [-0.1, 1.06],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'FSC between half-maps',
      margin: { l: 64, r: 16, t: 28, b: 46 },
      title: 'N = ' + nfmt(N) + ' particles', xfmt: x => x.toFixed(2),
    });
    p.hline(0, { dash: null, color: T.line });
    if (v.ghost) {
      [3, 4, 5, 6].forEach(function (le) {
        const r = fscOf(Math.pow(10, le), v.B, v.D);
        p.line(r.ks, r.exp, { color: T.tx3, width: 1.1, dash: [4, 4] });
        const kc = crossing(r.ks, r.exp, 0.143);
        if (Number.isFinite(kc)) {
          p.ann(kc, 0.05, nfmt(Math.pow(10, le)), { color: T.tx3, align: 'center' });
        }
      });
      p._series.push({ label: 'expectation at fixed N', color: T.tx3, dash: [4, 4] });
    }
    p.line(cur.ks, cur.exp, { color: T.ac5, width: 1.4, dash: [5, 4], label: 'expected' });
    p.line(cur.ks, cur.fsc, { color: T.ac, width: 2.6, label: 'measured FSC' });
    p.points(cur.ks, cur.fsc, { color: T.ac, size: 2.4 });
    p.hline(0.143, { color: T.ac4, dash: [6, 4], width: 1.5 });
    p.ann(0.012, 0.143, '0.143', { color: T.ac4, baseline: 'bottom' });

    const k143 = crossing(cur.ks, cur.fsc, 0.143);
    const d143 = Number.isFinite(k143) ? 1 / k143 : NaN;
    if (Number.isFinite(k143)) {
      p.vline(k143, { color: T.ac4, dash: [2, 3], width: 1.6 });
      p.points([k143], [0.143], { color: T.ac4, size: 5 });
      p.ann(k143, 0.34, ' ' + d143.toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });
    }
    p.legend({ loc: 'tr' });

    /* ---- the real map, band-limited to that resolution ---- */
    const vol = CXV.map(GMAP);
    if (!vol) {
      g.fillStyle = T.tx2;
      g.font = '13px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText('density map asset not available in this build', 740, 210);
      ctx.readout('FSC = 0.143 at <b>' +
        (Number.isFinite(d143) ? d143.toFixed(2) + ' ' + ANG : 'beyond Nyquist') + '</b>');
      return;
    }
    const dep = vol.meta.deposited_res || 2.87;
    const dShow = Math.max(Number.isFinite(d143) ? d143 : vol.nyquist(), dep);
    const proj = vol.project(2);
    const filt = CXV.lowpass2(proj, vol.n, vol.apix, dShow, { soft: 1.5 });
    ctx.image([566, 2, 352, 416], filt, vol.n, vol.n, {
      cmap: 'emgray', percentile: 0.004, smooth: true,
      title: 'EMD-65644 projected, band-limited to ' + dShow.toFixed(2) + ' ' + ANG,
      xlabel: (vol.n * vol.apix).toFixed(0) + ' ' + ANG + ' box at ' + vol.apix.toFixed(2) +
              ' ' + ANG + '/voxel',
      scalebar: { frac: 0.25, label: (0.25 * vol.n * vol.apix).toFixed(0) + ' ' + ANG },
    });

    const clamped = Number.isFinite(d143) && d143 < dep;
    ctx.readout(
      'N = <b>' + nfmt(N) + '</b> particles, B = ' + v.B + ' ' + A2 + ', dose ' + v.D + ' e/' + A2 +
      ' &nbsp;\u00b7&nbsp; FSC = 0.143 at <b>' +
      (Number.isFinite(d143) ? d143.toFixed(2) + ' ' + ANG : 'beyond the last shell') + '</b>' +
      ' &nbsp;\u00b7&nbsp; ten times more particles would move it to <b>' +
      (function () {
        const r = fscOf(N * 10, v.B, v.D), kk = crossing(r.ks, r.fsc, 0.143);
        return Number.isFinite(kk) ? (1 / kk).toFixed(2) + ' ' + ANG : 'past the last shell';
      })() + '</b>' +
      '<br><span class="k">Density panel: ' + CXV.provenance(GMAP) + '. It is the real deposited ' +
      'map, projected and then band-limited to the resolution the FSC has reached' +
      (clamped ? ', held at the deposited ' + dep.toFixed(2) + ' ' + ANG +
                 ' because the sweep has run past what this entry contains' : '') +
      '. No noise has been added to it, so what changes between frames is band limit alone.</span>'
    );
  }
});

})();
