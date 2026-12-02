/* Chapter 07 widgets - beam-induced motion and dose weighting */
(function () {
"use strict";
const ANG = '\u00c5';
const IK  = '1/' + ANG;

/* ================================================================== */
/* Shared: a synthetic micrograph and its spectrum                     */
/* ================================================================== */
const NM = 128, PXM = 2.0, FMAX = 24;          /* 128 px at 2 A/px = 256 A field */
const MIC = new Float64Array(NM * NM);
const MRE = new Float64Array(NM * NM), MIM = new Float64Array(NM * NM);
const FXI = new Int32Array(NM * NM), FYI = new Int32Array(NM * NM);
const BPW = new Float64Array(NM * NM);
const JITX = new Float64Array(FMAX), JITY = new Float64Array(FMAX);
let MIC_STD = 1;

(function build() {
  const r = CX.rng(913377);
  for (let b = 0; b < 26; b++) {                 /* particles */
    const x0 = 8 + r() * (NM - 16), y0 = 8 + r() * (NM - 16);
    const R = (14 + 8 * r()) / PXM, amp = 0.7 + 0.6 * r();
    for (let s = 0; s < 14; s++) {               /* internal density */
      const a = r() * 6.2832, rr = R * Math.sqrt(r());
      const cx = x0 + rr * Math.cos(a), cy = y0 + rr * Math.sin(a), sg = (2.5 + 2 * r()) / PXM;
      const i0 = Math.max(0, Math.floor(cx - 4 * sg)), i1 = Math.min(NM - 1, Math.ceil(cx + 4 * sg));
      const j0 = Math.max(0, Math.floor(cy - 4 * sg)), j1 = Math.min(NM - 1, Math.ceil(cy + 4 * sg));
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
        const u = (i - cx) / sg, w = (j - cy) / sg;
        MIC[j * NM + i] += amp * Math.exp(-0.5 * (u * u + w * w));
      }
    }
  }
  let m = 0;
  for (let i = 0; i < NM * NM; i++) m += MIC[i];
  m /= NM * NM;
  let s2 = 0;
  for (let i = 0; i < NM * NM; i++) { MIC[i] -= m; s2 += MIC[i] * MIC[i]; }
  MIC_STD = Math.sqrt(s2 / (NM * NM));
  MRE.set(MIC); CX.fft2(MRE, MIM, NM, false);
  for (let j = 0; j < NM; j++) for (let i = 0; i < NM; i++) {
    const fx = i < NM / 2 ? i : i - NM, fy = j < NM / 2 ? j : j - NM;
    const id = j * NM + i;
    FXI[id] = fx; FYI[id] = fy;
    const kr = Math.sqrt(fx * fx + fy * fy) / NM;            /* cycles / pixel */
    const hi = 1 / (1 + Math.pow(kr / 0.20, 8));
    const lo = 1 - 1 / (1 + Math.pow(kr / 0.025, 4));
    BPW[id] = hi * lo;
  }
  for (let f = 0; f < FMAX; f++) { JITX[f] = CX.gaussian(r); JITY[f] = CX.gaussian(r); }
})();

/* per-frame white noise in Fourier space, generated once */
const NZR = [], NZI = [];
(function () {
  const r = CX.rng(5150219);
  for (let f = 0; f < FMAX; f++) {
    const a = new Float64Array(NM * NM), b = new Float64Array(NM * NM);
    for (let i = 0; i < NM * NM; i++) { a[i] = CX.gaussian(r); b[i] = CX.gaussian(r); }
    NZR.push(a); NZI.push(b);
  }
})();

/* index map: central ML x ML block of the NM x NM spectrum, in FFT order */
const ML = 64, LMAP = new Int32Array(ML * ML);
(function () {
  for (let jy = 0; jy < ML; jy++) for (let jx = 0; jx < ML; jx++) {
    const fx = jx < ML / 2 ? jx : jx - ML, fy = jy < ML / 2 ? jy : jy - ML;
    LMAP[jy * ML + jx] = ((fy + NM) % NM) * NM + ((fx + NM) % NM);
  }
})();

/* scratch buffers */
const FR = [], FI = [], LR = [], LI = [];
for (let f = 0; f < FMAX; f++) {
  FR.push(new Float64Array(NM * NM)); FI.push(new Float64Array(NM * NM));
  LR.push(new Float64Array(ML * ML)); LI.push(new Float64Array(ML * ML));
}
const CR = new Float64Array(ML * ML), CI = new Float64Array(ML * ML);
const SR = new Float64Array(NM * NM), SI = new Float64Array(NM * NM);
const UR = new Float64Array(NM * NM), UI = new Float64Array(NM * NM);

function parab(cm, c0, cp) {
  const den = cm - 2 * c0 + cp;
  if (!Number.isFinite(den) || Math.abs(den) < 1e-12) return 0;
  const d = 0.5 * (cm - cp) / den;
  return Math.abs(d) < 1 ? d : 0;
}
/* dense solve A x = b, n <= 32, partial pivoting */
function solveSym(A, b, n) {
  const M = [];
  for (let i = 0; i < n; i++) { const row = new Float64Array(n + 1); for (let j = 0; j < n; j++) row[j] = A[i * n + j]; row[n] = b[i]; M.push(row); }
  for (let c = 0; c < n; c++) {
    let piv = c;
    for (let r2 = c + 1; r2 < n; r2++) if (Math.abs(M[r2][c]) > Math.abs(M[piv][c])) piv = r2;
    const t = M[c]; M[c] = M[piv]; M[piv] = t;
    if (Math.abs(M[c][c]) < 1e-12) { M[c][c] = 1e-12; }
    for (let r2 = c + 1; r2 < n; r2++) {
      const fct = M[r2][c] / M[c][c];
      if (fct === 0) continue;
      for (let cc = c; cc <= n; cc++) M[r2][cc] -= fct * M[c][cc];
    }
  }
  const x = new Float64Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = M[i][n];
    for (let j = i + 1; j < n; j++) s -= M[i][j] * x[j];
    x[i] = s / M[i][i];
  }
  return x;
}

CX.widget('w07-movie', {
  title: 'A dose-fractionated movie, aligned for real',
  caption: 'A 256 ' + ANG + ' synthetic field recorded as a movie with a drift you control. ' +
           'The alignment is not faked: every pair of frames up to three apart is cross-correlated ' +
           'in Fourier space through a bandpass of roughly 80-10 ' + ANG + ', the peak is located to sub-pixel ' +
           'precision with a parabolic fit, and the resulting overdetermined system is solved by ' +
           'regularised least squares. Raise the drift and watch the unaligned sum smear while the ' +
           'aligned sum stays sharp. Then take the smoothing weight to zero and add jitter: the ' +
           'recovered trajectory starts chasing noise. Take it to the maximum and the trajectory ' +
           'straightens into a line that cannot follow the real early-dose excursion. That is the ' +
           'bias-variance trade-off every motion-correction program has to make.',
  width: 920, height: 345,
  controls: [
    { id: 'dose', label: 'Total dose',        min: 5,  max: 60, step: 5,   value: 40, unit: 'e\u2212/' + ANG + '\u00b2' },
    { id: 'nf',   label: 'Frames',            min: 4,  max: 24, step: 4,   value: 16 },
    { id: 'amp',  label: 'Drift amplitude',   min: 0,  max: 40, step: 1,   value: 30, unit: ANG },
    { id: 'tau',  label: 'Relaxation dose',   min: 0.5, max: 20, step: 0.5, value: 4, unit: 'e\u2212/' + ANG + '\u00b2' },
    { id: 'jit',  label: 'Random jitter (rms)', min: 0, max: 3, step: 0.1, value: 0.6, unit: ANG },
    { id: 'mu',   label: 'Smoothing weight \u03bc', min: 0, max: 30, step: 0.5, value: 3 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), F = Math.round(v.nf), N2 = NM * NM;
    const dpf = v.dose / F;
    const s1 = MIC_STD * Math.sqrt(40) / 1.5;      /* noise rms at 1 e-/A^2 */
    const dirx = Math.cos(0.61), diry = Math.sin(0.61);

    /* ---- true trajectory (pixels), gauge-centred ---- */
    const tx = new Float64Array(F), ty = new Float64Array(F), Nacc = new Float64Array(F);
    for (let f = 0; f < F; f++) {
      Nacc[f] = (f + 0.5) * dpf;
      const mag = v.amp * (1 - Math.exp(-Nacc[f] / v.tau));
      tx[f] = (mag * dirx + v.jit * JITX[f]) / PXM;
      ty[f] = (mag * diry + v.jit * JITY[f]) / PXM;
    }
    let mx = 0, my = 0;
    for (let f = 0; f < F; f++) { mx += tx[f]; my += ty[f]; }
    mx /= F; my /= F;
    for (let f = 0; f < F; f++) { tx[f] -= mx; ty[f] -= my; }

    /* ---- synthesise the frames in Fourier space ---- */
    const nAmp = NM * s1 / Math.sqrt(Math.max(dpf, 1e-6));
    for (let f = 0; f < F; f++) {
      const fr = FR[f], fi = FI[f], nr = NZR[f], ni = NZI[f];
      for (let i = 0; i < N2; i++) {
        const th = -6.283185307 * (FXI[i] * tx[f] + FYI[i] * ty[f]) / NM;
        const c = Math.cos(th), s = Math.sin(th);
        fr[i] = MRE[i] * c - MIM[i] * s + nAmp * nr[i];
        fi[i] = MRE[i] * s + MIM[i] * c + nAmp * ni[i];
      }
      fr[0] = 0; fi[0] = 0;
      const lr = LR[f], li = LI[f];
      for (let i = 0; i < ML * ML; i++) {
        const src = LMAP[i], w = BPW[src];
        lr[i] = fr[src] * w; li[i] = fi[src] * w;
      }
    }

    /* ---- pairwise cross-correlations, |i-j| <= 3 ---- */
    const A = new Float64Array(F * F), bx = new Float64Array(F), by = new Float64Array(F);
    let npairs = 0;
    for (let i = 0; i < F; i++) for (let j = i + 1; j <= Math.min(i + 3, F - 1); j++) {
      const ar = LR[i], ai = LI[i], br = LR[j], bi = LI[j];
      for (let p = 0; p < ML * ML; p++) {
        CR[p] = ar[p] * br[p] + ai[p] * bi[p];
        CI[p] = ai[p] * br[p] - ar[p] * bi[p];
      }
      CX.fft2(CR, CI, ML, true);
      let best = -Infinity, bj = 0;
      for (let p = 0; p < ML * ML; p++) if (CR[p] > best) { best = CR[p]; bj = p; }
      const py = (bj / ML) | 0, px = bj % ML;
      const at = (yy, xx) => CR[(((yy % ML) + ML) % ML) * ML + (((xx % ML) + ML) % ML)];
      const ddx = px + parab(at(py, px - 1), best, at(py, px + 1));
      const ddy = py + parab(at(py - 1, px), best, at(py + 1, px));
      let sx = ddx > ML / 2 ? ddx - ML : ddx, sy = ddy > ML / 2 ? ddy - ML : ddy;
      sx *= NM / ML; sy *= NM / ML;                      /* back to full-size pixels */
      A[i * F + i] += 1; A[j * F + j] += 1; A[i * F + j] -= 1; A[j * F + i] -= 1;
      bx[i] += sx; bx[j] -= sx; by[i] += sy; by[j] -= sy;
      npairs++;
    }
    /* curvature penalty + gauge */
    const cfs = [1, -2, 1];
    for (let r0 = 1; r0 < F - 1; r0++)
      for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++)
        A[(r0 - 1 + a) * F + (r0 - 1 + b)] += v.mu * cfs[a] * cfs[b];
    for (let i = 0; i < F; i++) for (let j = 0; j < F; j++) A[i * F + j] += 1;
    const ex = solveSym(A, bx, F), ey = solveSym(A, by, F);

    /* ---- sums ---- */
    UR.fill(0); UI.fill(0); SR.fill(0); SI.fill(0);
    for (let f = 0; f < F; f++) {
      const fr = FR[f], fi = FI[f];
      for (let i = 0; i < N2; i++) {
        UR[i] += fr[i]; UI[i] += fi[i];
        const th = 6.283185307 * (FXI[i] * ex[f] + FYI[i] * ey[f]) / NM;
        const c = Math.cos(th), s = Math.sin(th);
        SR[i] += fr[i] * c - fi[i] * s;
        SI[i] += fr[i] * s + fi[i] * c;
      }
    }
    CX.fft2(UR, UI, NM, true);
    CX.fft2(SR, SI, NM, true);

    ctx.image([0, 0, 230, 345], UR, NM, NM, { cmap: 'emgray', percentile: 0.01, smooth: true,
      title: 'unaligned sum', xlabel: '256 ' + ANG + ' field, 2 ' + ANG + '/px' });
    ctx.image([230, 0, 230, 345], SR, NM, NM, { cmap: 'emgray', percentile: 0.01, smooth: true,
      title: 'aligned sum', xlabel: F + ' frames, ' + dpf.toFixed(2) + ' e\u2212/' + ANG + '\u00b2 each' });

    /* ---- trajectory panel ---- */
    const txA = CX.map(tx, x => x * PXM), tyA = CX.map(ty, x => x * PXM);
    const exA = CX.map(ex, x => x * PXM), eyA = CX.map(ey, x => x * PXM);
    let lo = Infinity, hi = -Infinity;
    [txA, tyA, exA, eyA].forEach(arr => { const m2 = CX.minmax(arr); if (m2[0] < lo) lo = m2[0]; if (m2[1] > hi) hi = m2[1]; });
    if (!Number.isFinite(lo) || hi - lo < 2) { lo = -1; hi = 1; }
    const pad = 0.18 * (hi - lo) + 1;
    const q = ctx.plot({
      rect: [466, 0, 454, 345], xlim: [lo - pad, hi + pad], ylim: [lo - pad, hi + pad],
      xlabel: 'x shift (' + ANG + ')', ylabel: 'y shift (' + ANG + ')',
      margin: { l: 60, r: 16, t: 28, b: 44 }, title: 'trajectory: truth vs measurement',
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    q.line(txA, tyA, { color: T.ac3, width: 2, label: 'true trajectory' });
    q.points(txA, tyA, { color: T.ac3, size: 2.6 });
    q.line(exA, eyA, { color: T.ac2, width: 1.6, dash: [5, 3], label: 'recovered' });
    q.points(exA, eyA, { color: T.ac2, size: 3.2 });
    q.ann(txA[0], tyA[0], ' frame 1', { color: T.ac3, align: 'left', dy: 12 });
    q.ann(txA[F - 1], tyA[F - 1], 'frame ' + F + ' ', { color: T.ac3, align: 'right', dy: -13 });
    q.legend({ loc: 'bl' });

    /* ---- numbers ---- */
    let se = 0;
    for (let f = 0; f < F; f++) se += (exA[f] - txA[f]) * (exA[f] - txA[f]) + (eyA[f] - tyA[f]) * (eyA[f] - tyA[f]);
    const rms = Math.sqrt(se / (2 * F));
    const total = Math.sqrt((txA[F - 1] - txA[0]) * (txA[F - 1] - txA[0]) + (tyA[F - 1] - tyA[0]) * (tyA[F - 1] - tyA[0]));
    ctx.readout(
      'true motion from first to last frame: <b>' + total.toFixed(1) + ' ' + ANG + '</b>' +
      ' &nbsp;\u00b7&nbsp; ' + npairs + ' frame pairs correlated for ' + (F - 1) + ' free shifts' +
      ' &nbsp;\u00b7&nbsp; residual r.m.s. error <b>' + rms.toFixed(2) + ' ' + ANG + '</b>' +
      '<br><span class="k">that residual costs an envelope B-factor of about </span><b>' +
      (79 * rms * rms).toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      '<span class="k">, and an unaligned sum would cost roughly </span><b>' +
      (79 * (total / Math.sqrt(12)) * (total / Math.sqrt(12))).toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      '<span class="k"> for the same data (treating the drift as uniform along a line).</span>'
    );
  }
});

/* ================================================================== */
/* 2. The dose-weighting filter                                        */
/* ================================================================== */
function critExp(k, kv) {
  /* Grant & Grigorieff (2015): critical exposure at 200 kV expected to be about 25% lower */
  const s = kv >= 250 ? 1.0 : 0.75;
  return s * (0.245 * Math.pow(Math.max(k, 1e-3), -1.665) + 2.81);
}

CX.widget('w07-dose', {
  title: 'The exposure filter: weight versus frame and spatial frequency',
  caption: 'The left panel is the whole filter at once - the optimal weight w = q / sqrt(sum q^2) ' +
           'as a function of accumulated exposure (vertical) and spatial frequency (horizontal). ' +
           'The bright wedge in the lower right is the only part of a long exposure that carries ' +
           'high-resolution signal. Top right: the same filter cut at four exposures. Bottom ' +
           'right: the SNR gain over an unweighted sum, which is 1.0 wherever nothing is damaged ' +
           'and rises steeply past 5 ' + ANG + '. Increase the total dose and watch the gain grow ' +
           'at high resolution while nothing changes at low resolution - extra dose beyond about ' +
           '20 e-/A^2 buys almost nothing at 3 ' + ANG + ', because the filter gives those late ' +
           'frames almost no weight there. At 200 kV the critical exposure is scaled by 0.75, ' +
           'the approximate correction suggested by Grant and Grigorieff.',
  width: 920, height: 410,
  controls: [
    { id: 'dose', label: 'Total dose', min: 10, max: 80, step: 5, value: 40, unit: 'e\u2212/' + ANG + '\u00b2' },
    { id: 'nf',   label: 'Frames',     min: 5,  max: 60, step: 5, value: 40 },
    { id: 'kv',   label: 'Voltage', type: 'select', value: 300, options: [[200, '200 kV'], [300, '300 kV']] },
    { id: 'norm', label: 'normalise to unit noise', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), F = Math.round(v.nf), dpf = v.dose / F;
    const NK = 140, kmin = 0.01, kmax = 0.55;
    const ks = CX.linspace(kmin, kmax, NK);
    const Ne = CX.map(ks, k => critExp(k, v.kv));
    const W = new Float64Array(NK * F);
    const gain = new Float64Array(NK), eff = new Float64Array(NK);
    for (let c = 0; c < NK; c++) {
      let s1 = 0, s2 = 0;
      const q = new Float64Array(F);
      for (let f = 0; f < F; f++) {
        q[f] = Math.exp(-((f + 0.5) * dpf) / (2 * Ne[c]));
        s1 += q[f]; s2 += q[f] * q[f];
      }
      const nrm = v.norm ? Math.sqrt(s2) : 1;
      for (let f = 0; f < F; f++) W[f * NK + c] = q[f] / nrm;
      gain[c] = Math.sqrt(F * s2) / s1;
      eff[c] = s2 * dpf;
    }

    /* ---- left: the filter as an image ---- */
    const p = ctx.plot({
      rect: [0, 0, 470, 410], xlim: [kmin, kmax], ylim: [0, v.dose],
      xlabel: 'spatial frequency k (' + IK + ')', ylabel: 'accumulated exposure (e\u2212/' + ANG + '\u00b2)',
      margin: { l: 66, r: 58, t: 28, b: 46 }, title: 'optimal weight w(frame, k)',
      xfmt: x => x.toFixed(2), grid: false,
    });
    p.imshow(W, NK, F, { cmap: 'inferno', vmin: 0, smooth: true });
    p.colorbar({ cmap: 'inferno' });
    /* the critical-exposure contour */
    p.line(ks, Ne, { color: T.ac3, width: 1.8, dash: [6, 4] });
    const kmid = 0.22, nmid = critExp(kmid, v.kv);
    if (nmid < v.dose * 0.92) p.ann(kmid, nmid, ' critical exposure N_e(k)', { color: T.ac3, align: 'left', box: true });
    [[0.333, '3 ' + ANG], [0.2, '5 ' + ANG], [0.1, '10 ' + ANG]].forEach(m => {
      p.vline(m[0], { color: T.tx2, dash: [2, 3] });
      p.ann(m[0], v.dose * 0.955, ' ' + m[1], { color: T.tx, align: 'left' });
    });

    /* ---- right top: cuts through the filter ---- */
    const r1 = ctx.plot({
      rect: [470, 0, 450, 212], xlim: [kmin, kmax], ylim: [0, 1.05],
      ylabel: 'weight', margin: { l: 58, r: 16, t: 26, b: 28 },
      title: 'the filter at four exposures (e−/' + ANG + '²)',
      xfmt: x => x.toFixed(2), yticks: [0, 0.5, 1],
    });
    const cols = [T.ac3, T.ac, T.ac5, T.ac4];
    [0.05, 0.25, 0.5, 1.0].forEach((frac, idx) => {
      const f = Math.min(F - 1, Math.max(0, Math.round(frac * F) - 1));
      const yy = CX.map(ks, (k, c) => W[f * NK + c] / (v.norm ? Math.max(1e-9, W[0 * NK + c]) : 1));
      r1.line(ks, yy, { color: cols[idx], width: 1.6, label: ((f + 0.5) * dpf).toFixed(1) });
    });
    r1.legend({ loc: 'tr' });

    /* ---- right bottom: SNR gain ---- */
    const r2 = ctx.plot({
      rect: [470, 212, 450, 198], xlim: [kmin, kmax], ylim: [0.95, Math.max(1.3, CX.minmax(gain)[1] * 1.12)],
      xlabel: 'spatial frequency k (' + IK + ')', ylabel: 'SNR gain',
      margin: { l: 58, r: 16, t: 24, b: 44 }, title: 'gain over an unweighted sum',
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(2),
    });
    r2.hline(1, { color: T.line, dash: null });
    r2.line(ks, gain, { color: T.ac2, width: 2 });
    [[0.333, '3 ' + ANG], [0.5, '2 ' + ANG]].forEach(m => {
      const c = Math.round((m[0] - kmin) / (kmax - kmin) * (NK - 1));
      if (c >= 0 && c < NK) {
        r2.points([m[0]], [gain[c]], { color: T.ac4, size: 3.4 });
        r2.ann(m[0], gain[c], m[0] > 0.42 ? m[1] + ': ' + gain[c].toFixed(2) + '\u00d7  ' : ' ' + m[1] + ': ' + gain[c].toFixed(2) + '\u00d7',
          { color: T.ac4, align: m[0] > 0.42 ? 'right' : 'left', dy: m[0] > 0.42 ? -12 : 0 });
      }
    });

    const c3 = Math.round((1 / 3 - kmin) / (kmax - kmin) * (NK - 1));
    const c10 = Math.round((0.1 - kmin) / (kmax - kmin) * (NK - 1));
    ctx.readout(
      'critical exposure at 3 ' + ANG + ': <b>' + critExp(1 / 3, v.kv).toFixed(2) + ' e\u2212/' + ANG + '\u00b2</b>' +
      ' &nbsp;\u00b7&nbsp; at 10 ' + ANG + ': <b>' + critExp(0.1, v.kv).toFixed(1) + '</b>' +
      ' &nbsp;\u00b7&nbsp; at 20 ' + ANG + ': <b>' + critExp(0.05, v.kv).toFixed(1) + '</b>' +
      '<br>of the ' + v.dose.toFixed(0) + ' e\u2212/' + ANG + '\u00b2 you spend, the 3 ' + ANG +
      ' information is that of an effective <b>' + eff[c3].toFixed(1) + ' e\u2212/' + ANG + '\u00b2</b>' +
      ' exposure (at 10 ' + ANG + ': <b>' + eff[c10].toFixed(1) + '</b>)' +
      ' &nbsp;\u00b7&nbsp; dose weighting gains <b>' + gain[c3].toFixed(2) + '\u00d7</b> at 3 ' + ANG +
      ', equivalent to \u0394B = <b>' + (4 * Math.log(gain[c3]) * 9).toFixed(0) + ' ' + ANG + '\u00b2</b>'
    );
  }
});

/* ================================================================== */
/* 3. The movie actually playing, aligned frame by frame               */
/* ================================================================== */
const MF = 12;                                   /* frames in the movie  */

function cropBP(fr, fi) {
  const lr = new Float64Array(ML * ML), li = new Float64Array(ML * ML);
  for (let i = 0; i < ML * ML; i++) {
    const s = LMAP[i], w = BPW[s];
    lr[i] = fr[s] * w; li[i] = fi[s] * w;
  }
  return [lr, li];
}
function climOf(a, nsig) {
  let m = 0;
  for (let i = 0; i < a.length; i++) m += a[i];
  m /= a.length;
  let q = 0;
  for (let i = 0; i < a.length; i++) q += (a[i] - m) * (a[i] - m);
  const s = Math.sqrt(q / a.length) * nsig;
  return [m - s, m + s];
}

let _movKey = '', _mov = null;
function movie(dose, amp, tau, jit) {
  const key = [dose, amp, tau, jit].join('|');
  if (key === _movKey) return _mov;
  const N2 = NM * NM, dpf = dose / MF;
  const s1 = MIC_STD * Math.sqrt(40) / 1.5;            /* noise rms at 1 e-/A^2 */
  const dirx = Math.cos(0.61), diry = Math.sin(0.61);

  /* ---- the true trajectory, in pixels, gauge-centred ---- */
  const tx = new Float64Array(MF), ty = new Float64Array(MF), Nacc = new Float64Array(MF);
  for (let f = 0; f < MF; f++) {
    Nacc[f] = (f + 0.5) * dpf;
    const mag = amp * (1 - Math.exp(-Nacc[f] / tau));
    tx[f] = (mag * dirx + jit * JITX[f]) / PXM;
    ty[f] = (mag * diry + jit * JITY[f]) / PXM;
  }
  let mx = 0, my = 0;
  for (let f = 0; f < MF; f++) { mx += tx[f]; my += ty[f]; }
  mx /= MF; my /= MF;

  /* ---- synthesise each frame in Fourier space ---- */
  const nAmp = NM * s1 / Math.sqrt(Math.max(dpf, 1e-6));
  const fR = [], fI = [];
  for (let f = 0; f < MF; f++) {
    const a = new Float64Array(N2), b = new Float64Array(N2);
    const nr = NZR[f], ni = NZI[f];
    for (let i = 0; i < N2; i++) {
      const th = -6.283185307 * (FXI[i] * tx[f] + FYI[i] * ty[f]) / NM;
      const c = Math.cos(th), s = Math.sin(th);
      a[i] = MRE[i] * c - MIM[i] * s + nAmp * nr[i];
      b[i] = MRE[i] * s + MIM[i] * c + nAmp * ni[i];
    }
    a[0] = 0; b[0] = 0;
    fR.push(a); fI.push(b);
  }

  /* ---- sequential alignment: each new frame against the running aligned sum,
         which is what the animation is literally showing being built ---- */
  const ex = new Float64Array(MF), ey = new Float64Array(MF);
  const accR = new Float64Array(N2), accI = new Float64Array(N2);
  const uncR = new Float64Array(N2), uncI = new Float64Array(N2);
  const frames = [], cumU = [], cumA = [];
  const CRl = new Float64Array(ML * ML), CIl = new Float64Array(ML * ML);

  for (let f = 0; f < MF; f++) {
    if (f > 0) {
      const ref = cropBP(accR, accI), cur = cropBP(fR[f], fI[f]);
      for (let p = 0; p < ML * ML; p++) {
        CRl[p] = cur[0][p] * ref[0][p] + cur[1][p] * ref[1][p];
        CIl[p] = cur[1][p] * ref[0][p] - cur[0][p] * ref[1][p];
      }
      CX.fft2(CRl, CIl, ML, true);
      let best = -Infinity, bj = 0;
      for (let p = 0; p < ML * ML; p++) if (CRl[p] > best) { best = CRl[p]; bj = p; }
      const py = (bj / ML) | 0, px = bj % ML;
      const at = (yy, xx) => CRl[(((yy % ML) + ML) % ML) * ML + (((xx % ML) + ML) % ML)];
      const ddx = px + parab(at(py, px - 1), best, at(py, px + 1));
      const ddy = py + parab(at(py - 1, px), best, at(py + 1, px));
      let sx = ddx > ML / 2 ? ddx - ML : ddx, sy = ddy > ML / 2 ? ddy - ML : ddy;
      ex[f] = sx * NM / ML; ey[f] = sy * NM / ML;
    }
    const a = fR[f], b = fI[f];
    for (let i = 0; i < N2; i++) {
      uncR[i] += a[i]; uncI[i] += b[i];
      const th = 6.283185307 * (FXI[i] * ex[f] + FYI[i] * ey[f]) / NM;
      const c = Math.cos(th), s = Math.sin(th);
      accR[i] += a[i] * c - b[i] * s;
      accI[i] += a[i] * s + b[i] * c;
    }
    /* snapshots in real space */
    const q1 = Float64Array.from(a), q2 = Float64Array.from(b);
    CX.fft2(q1, q2, NM, true); frames.push(q1);
    const u1 = Float64Array.from(uncR), u2 = Float64Array.from(uncI);
    CX.fft2(u1, u2, NM, true); cumU.push(u1);
    const v1 = Float64Array.from(accR), v2 = Float64Array.from(accI);
    CX.fft2(v1, v2, NM, true); cumA.push(v1);
  }

  /* gauge: compare the two trajectories on a common origin */
  let gx = 0, gy = 0;
  for (let f = 0; f < MF; f++) { gx += ex[f]; gy += ey[f]; }
  gx /= MF; gy /= MF;
  const trueX = new Float64Array(MF), trueY = new Float64Array(MF);
  const measX = new Float64Array(MF), measY = new Float64Array(MF);
  for (let f = 0; f < MF; f++) {
    trueX[f] = (tx[f] - mx) * PXM; trueY[f] = (ty[f] - my) * PXM;
    measX[f] = (ex[f] - gx) * PXM; measY[f] = (ey[f] - gy) * PXM;
  }
  const cF = frames.map(a => climOf(a, 2.6));
  const cU = cumU.map(a => climOf(a, 2.6));
  const cA = cumA.map(a => climOf(a, 2.6));
  _mov = { frames: frames, cumU: cumU, cumA: cumA, cF: cF, cU: cU, cA: cA,
           trueX: trueX, trueY: trueY, measX: measX, measY: measY, Nacc: Nacc, dpf: dpf };
  _movKey = key;
  return _mov;
}

CX.widget('w07-play', {
  title: 'Press play: the movie, the drifting sum and the trajectory being recovered',
  caption: 'Twelve dose-fractionated frames of the same 256 ' + ANG + ' field, each one carrying ' +
           'the specimen where the beam-induced motion has taken it by that point in the ' +
           'exposure. Press play and watch three things in parallel. The left panel is the raw ' +
           'frame now being read out - almost nothing but noise, which is the whole problem. The ' +
           'second panel is the running sum with no correction: it is sharp for the first two or ' +
           'three frames and then smears as the early fast drift carries the specimen across ' +
           'several pixels. The third panel is the running sum after each new frame has been ' +
           'cross-correlated against it and shifted back, and it stays sharp to the last frame. ' +
           'The right panel draws the trajectory as it is recovered, one point per frame, against ' +
           'the truth. Pause anywhere and step through with the frame slider. Note that the ' +
           'recovery is sequential here - each frame against the running sum - which is the ' +
           'simplest honest aligner; the pairwise least-squares solve of the previous widget ' +
           'uses redundant pair measurements to make the trajectory more robust.',
  hint: 'press play',
  width: 920, height: 356,
  controls: [
    { id: 'go',    label: 'Play the exposure', type: 'play', value: false },
    { id: 'frame', label: 'Frame',             min: 0, max: MF - 1, step: 1, value: 0 },
    { id: 'dose',  label: 'Total dose',        min: 10, max: 60, step: 5, value: 40,
      unit: 'e\u2212/' + ANG + '\u00b2' },
    { id: 'amp',   label: 'Drift amplitude',   min: 0, max: 40, step: 1, value: 26, unit: ANG },
    { id: 'tau',   label: 'Relaxation dose',   min: 0.5, max: 20, step: 0.5, value: 4,
      unit: 'e\u2212/' + ANG + '\u00b2' },
    { id: 'jit',   label: 'Random jitter (rms)', min: 0, max: 3, step: 0.1, value: 0.5, unit: ANG },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const f = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'frame', max: MF - 1, period: 7,
    })), 0, MF - 1);
    const M = movie(v.dose, v.amp, v.tau, v.jit);

    ctx.image([2, 0, 210, 356], M.frames[f], NM, NM, {
      cmap: 'emgray', vmin: M.cF[f][0], vmax: M.cF[f][1], smooth: true,
      title: 'frame ' + (f + 1) + ' of ' + MF,
      xlabel: M.dpf.toFixed(2) + ' e\u2212/' + ANG + '\u00b2 in this frame',
    });
    ctx.image([214, 0, 210, 356], M.cumU[f], NM, NM, {
      cmap: 'emgray', vmin: M.cU[f][0], vmax: M.cU[f][1], smooth: true,
      title: 'running sum, no alignment',
      xlabel: 'frames 1\u2013' + (f + 1) + ' added as recorded',
    });
    ctx.image([426, 0, 210, 356], M.cumA[f], NM, NM, {
      cmap: 'emgray', vmin: M.cA[f][0], vmax: M.cA[f][1], smooth: true,
      title: 'running sum, aligned',
      xlabel: 'each frame shifted back first',
    });

    /* ---- trajectory, drawn as it is recovered ---- */
    let lo = Infinity, hi = -Infinity;
    [M.trueX, M.trueY, M.measX, M.measY].forEach(arr => {
      const mm = CX.minmax(arr);
      if (mm[0] < lo) lo = mm[0];
      if (mm[1] > hi) hi = mm[1];
    });
    if (!Number.isFinite(lo) || hi - lo < 2) { lo = -1; hi = 1; }
    const pad = 0.20 * (hi - lo) + 1;
    const q = ctx.plot({
      rect: [640, 0, 280, 356], xlim: [lo - pad, hi + pad], ylim: [lo - pad, hi + pad],
      xlabel: 'x shift (' + ANG + ')', ylabel: 'y shift (' + ANG + ')',
      margin: { l: 54, r: 14, t: 28, b: 44 }, title: 'trajectory, recovered so far',
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    q.line(M.trueX, M.trueY, { color: T.ac3, width: 1.8, alpha: 0.55, label: 'truth (all frames)' });
    const sx = [], sy = [];
    for (let i = 0; i <= f; i++) { sx.push(M.measX[i]); sy.push(M.measY[i]); }
    if (sx.length > 1) q.line(sx, sy, { color: T.ac2, width: 1.8, label: 'recovered so far' });
    q.points(sx, sy, { color: T.ac2, size: 3.2 });
    q.points([M.measX[f]], [M.measY[f]], { color: T.ac4, size: 5.2 });
    q.legend({ loc: 'bl' });

    /* ---- numbers ---- */
    let se = 0;
    for (let i = 0; i <= f; i++) {
      se += (M.measX[i] - M.trueX[i]) * (M.measX[i] - M.trueX[i]) +
            (M.measY[i] - M.trueY[i]) * (M.measY[i] - M.trueY[i]);
    }
    const rms = Math.sqrt(se / (2 * (f + 1)));
    let path = 0;
    for (let i = 1; i <= f; i++) {
      path += Math.sqrt((M.trueX[i] - M.trueX[i - 1]) * (M.trueX[i] - M.trueX[i - 1]) +
                        (M.trueY[i] - M.trueY[i - 1]) * (M.trueY[i] - M.trueY[i - 1]));
    }
    ctx.readout(
      'frame <b>' + (f + 1) + '</b> of ' + MF + ' &nbsp;\u00b7&nbsp; accumulated exposure <b>' +
      M.Nacc[f].toFixed(1) + ' e\u2212/' + ANG + '\u00b2</b>' +
      ' &nbsp;\u00b7&nbsp; distance travelled so far <b>' + path.toFixed(1) + ' ' + ANG + '</b>' +
      ' &nbsp;\u00b7&nbsp; alignment residual so far <b>' + rms.toFixed(2) + ' ' + ANG + '</b>' +
      '<br><span class="k">That residual is worth an envelope B-factor of 79\u03c3\u00b2 = </span><b>' +
      (79 * rms * rms).toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      '<span class="k">, against roughly </span><b>' +
      (79 * Math.pow(path / Math.sqrt(12), 2)).toFixed(0) + ' ' + ANG + '\u00b2</b>' +
      '<span class="k"> for the unaligned sum in the second panel (treating the drift as uniform). Most of the drift happens in ' +
      'the first two or three frames, which is why they are the ones the aligner has to get right ' +
      'and the ones dose weighting will shortly tell you to trust most.</span>'
    );
  }
});

})();
