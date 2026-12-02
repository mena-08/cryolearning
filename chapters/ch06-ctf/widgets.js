/* Chapter 06 widgets - the contrast transfer function */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const IK  = '1/' + ANG;

/* ---------------------------------------------------------------- utils */
function chiOf(k, lam, csMM, dfA) {
  const Cs = csMM * 1e7;
  return Math.PI * lam * k * k * (0.5 * Cs * lam * lam * k * k - dfA);
}
function ctfOf(k, lam, csMM, dfA, w, ph) {
  return -Math.sin(chiOf(k, lam, csMM, dfA) - Math.asin(CX.clamp(w, 0, 0.999)) - (ph || 0));
}
/* all zeros of CTF below kmax, ascending */
function zerosOf(lam, csMM, dfA, w, ph, kmax) {
  const Cs = csMM * 1e7, out = [];
  const off = -Math.asin(CX.clamp(w, 0, 0.999)) - (ph || 0);
  const A = 0.5 * Cs * lam * lam * lam, B = -lam * dfA;
  const umax = kmax * kmax, q0 = off / Math.PI;
  const qend = A * umax * umax + B * umax + q0;
  const vertex = A > 0 ? CX.clamp(-B / (2 * A), 0, umax) : 0;
  const qmin = Math.min(q0, qend, A * vertex * vertex + B * vertex + q0);
  const qmax = Math.max(q0, qend);
  for (let n = Math.ceil(-qmax); n <= Math.floor(-qmin); n++) {
    const C = n + off / Math.PI;
    let roots = [];
    if (Math.abs(A) < 1e-30) {
      if (Math.abs(B) > 1e-30) { const u = -C / B; if (u > 0) roots = [u]; }
    } else {
      const d = B * B - 4 * A * C;
      if (d >= 0) {
        const s = Math.sqrt(d);
        roots = [(-B - s) / (2 * A), (-B + s) / (2 * A)];
      }
    }
    for (let i = 0; i < roots.length; i++) {
      const u = roots[i];
      if (u > 0) { const kk = Math.sqrt(u); if (kk > 1e-6 && kk <= kmax) out.push(kk); }
    }
  }
  out.sort((a, b) => a - b);
  const uniq = [];
  for (let i = 0; i < out.length; i++) if (!uniq.length || out[i] - uniq[uniq.length - 1] > 1e-6) uniq.push(out[i]);
  return uniq;
}
function envTemporal(k, lam, delta) { const x = Math.PI * lam * delta * k * k; return Math.exp(-0.5 * x * x); }
function envSpatial(k, lam, csMM, dfA, alpha) {
  const Cs = csMM * 1e7, b = Cs * lam * lam * k * k * k - dfA * k;
  return Math.exp(-2 * Math.PI * Math.PI * alpha * alpha * b * b);
}
function envMotion(k, sm) { return Math.exp(-2 * Math.PI * Math.PI * sm * sm * k * k); }
function envMTF(k, kN) { const x = CX.clamp(k / kN, 0, 3); return Math.exp(-0.9163 * Math.pow(x, 3.12)); }

/* ================================================================== */
/* 1. Live CTF with individually toggleable envelopes                  */
/* ================================================================== */
CX.widget('w06-ctf', {
  title: 'Live contrast transfer function and its envelopes',
  caption: 'The working tool for this chapter. Start with every envelope off and check the zero ' +
           'positions against k_n = sqrt(n / lambda df). Then switch the envelopes on one at a ' +
           'time: temporal coherence is a k^4 cliff that bites mainly near and beyond 2 A, spatial coherence ' +
           'scales as (defocus x k)^2 and is a major reason high-defocus data is low-resolution data, ' +
           'and 1 A of residual specimen motion cuts the signal at 3 A to about 11% on its own. The ' +
           'lower panel shows each envelope separately so you can see which one is doing the ' +
           'damage. Set the phase shift to 1.57 rad and the defocus to zero for a Volta phase plate.',
  width: 920, height: 470,
  controls: [
    { id: 'df',    label: 'Defocus \u0394f',       min: 0,   max: 4.0,  step: 0.02, value: 1.20, unit: '\u00b5m' },
    { id: 'cs',    label: 'Cs',                    min: 0,   max: 4.8,  step: 0.1,  value: 2.7,  unit: 'mm' },
    { id: 'kv',    label: 'Voltage', type: 'select', value: 300,
      options: [[100, '100 kV'], [200, '200 kV'], [300, '300 kV']] },
    { id: 'w',     label: 'Amplitude contrast w',  min: 0,   max: 0.20, step: 0.01, value: 0.10 },
    { id: 'ph',    label: 'Phase shift \u0394\u03c6', min: 0, max: 3.14, step: 0.02, value: 0, unit: 'rad' },
    { id: 'delta', label: 'Focus spread \u03b4 (rms)', min: 10,  max: 250,  step: 5,    value: 66,   unit: ANG },
    { id: 'alpha', label: 'Convergence \u03b1',    min: 0.01, max: 0.40, step: 0.01, value: 0.05, unit: 'mrad' },
    { id: 'sm',    label: 'Residual motion (rms)', min: 0,   max: 2.0,  step: 0.05, value: 0.50, unit: ANG },
    { id: 'eT',    label: 'temporal',  type: 'check', value: true },
    { id: 'eS',    label: 'spatial',   type: 'check', value: true },
    { id: 'eM',    label: 'motion',    type: 'check', value: true },
    { id: 'eD',    label: 'detector MTF', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3), dfA = v.df * 1e4, kN = 0.5;
    const alpha = v.alpha * 1e-3;
    const k = CX.linspace(1e-4, kN, 1100);
    const env = new Float64Array(k.length);
    const eT = new Float64Array(k.length), eS = new Float64Array(k.length);
    const eM = new Float64Array(k.length), eD = new Float64Array(k.length);
    for (let i = 0; i < k.length; i++) {
      eT[i] = envTemporal(k[i], lam, v.delta);
      eS[i] = envSpatial(k[i], lam, v.cs, dfA, alpha);
      eM[i] = envMotion(k[i], v.sm);
      eD[i] = envMTF(k[i], kN);
      env[i] = (v.eT ? eT[i] : 1) * (v.eS ? eS[i] : 1) * (v.eM ? eM[i] : 1) * (v.eD ? eD[i] : 1);
    }
    const y = CX.map(k, (kk, i) => ctfOf(kk, lam, v.cs, dfA, v.w, v.ph) * env[i]);

    /* ---- top panel ---- */
    const p = ctx.plot({
      rect: [0, 0, 920, 272], xlim: [0, kN], ylim: [-1.3, 1.3],
      ylabel: 'CTF \u00d7 envelope', margin: { l: 62, r: 18, t: 26, b: 26 },
      title: 'CTF \u00d7 total envelope (solid); \u00b1 envelope (dashed)',
      xfmt: x => x.toFixed(2), yticks: [-1, -0.5, 0, 0.5, 1],
    });
    p.hline(0, { dash: null, color: T.line });
    const zs = zerosOf(lam, v.cs, dfA, v.w, v.ph, kN);
    for (let i = 0; i < Math.min(zs.length, 9); i++) p.vline(zs[i], { color: T.tx3, dash: [2, 3] });
    p.line(k, CX.map(env, e => e), { color: T.ac2, dash: [6, 4], width: 1.4, label: 'envelope E(k)' });
    p.line(k, CX.map(env, e => -e), { color: T.ac2, dash: [6, 4], width: 1.4 });
    p.line(k, y, { color: T.ac, width: 1.7, label: 'CTF \u00d7 E' });

    /* information limit: E falls to exp(-2) */
    let kinf = NaN;
    for (let i = 0; i < k.length; i++) if (env[i] < Math.exp(-2)) { kinf = k[i]; break; }
    if (Number.isFinite(kinf)) {
      p.vline(kinf, { color: T.ac4, dash: [5, 4], width: 1.6 });
      p.ann(kinf, 1.13, ' E = e^-2 at ' + (1 / kinf).toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });
    }
    if (zs.length && zs[0] < kN * 0.92) {
      p.ann(zs[0], -1.16, ' 1st zero ' + (1 / zs[0]).toFixed(1) + ' ' + ANG, { color: T.tx2, align: 'left' });
    }
    p.legend({ loc: 'br' });

    /* ---- bottom panel: individual envelopes ---- */
    const q = ctx.plot({
      rect: [0, 272, 920, 198], xlim: [0, kN], ylim: [0, 1.05],
      xlabel: 'spatial frequency k (' + IK + ')', ylabel: 'attenuation',
      margin: { l: 62, r: 18, t: 22, b: 44 },
      title: 'Each envelope on its own', xfmt: x => x.toFixed(2),
      yticks: [0, 0.25, 0.5, 0.75, 1],
    });
    q.line(k, eT, { color: T.ac,  width: 1.5, label: 'temporal (\u03b4 = ' + v.delta.toFixed(0) + ' ' + ANG + ')' });
    q.line(k, eS, { color: T.ac3, width: 1.5, label: 'spatial (\u03b1 = ' + v.alpha.toFixed(2) + ' mrad)' });
    q.line(k, eM, { color: T.ac4, width: 1.5, label: 'motion (' + v.sm.toFixed(2) + ' ' + ANG + ' rms)' });
    q.line(k, eD, { color: T.ac5, width: 1.5, label: 'detector MTF (illustrative model)' });
    q.line(k, env, { color: T.ac2, width: 2.0, dash: [6, 4], label: 'product' });
    q.legend({ loc: 'bl' });

    /* ---- readout ---- */
    const sch = 1.2 * Math.sqrt(v.cs * 1e7 * lam);
    const dsch = Math.pow(v.cs * 1e7 * lam * lam * lam, 0.25) / Math.sqrt(2.4);
    const k3 = 1 / 3, e3 = (v.eT ? envTemporal(k3, lam, v.delta) : 1) *
                            (v.eS ? envSpatial(k3, lam, v.cs, dfA, alpha) : 1) *
                            (v.eM ? envMotion(k3, v.sm) : 1) * (v.eD ? envMTF(k3, kN) : 1);
    const Beq = -4 * Math.log(Math.max(e3, 1e-12)) / (k3 * k3);
    const nz = zs.length;
    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' ' + ANG + '</b> at ' + v.kv + ' kV &nbsp;\u00b7&nbsp; ' +
      'first zero <b>' + (zs.length ? (1 / zs[0]).toFixed(2) + ' ' + ANG : 'none below Nyquist') + '</b>' +
      ' &nbsp;\u00b7&nbsp; <b>' + nz + '</b> zeros below k = 0.5 ' + IK +
      ' &nbsp;\u00b7&nbsp; total envelope falls to e^-2 at <b>' +
      (Number.isFinite(kinf) ? (1 / kinf).toFixed(2) + ' ' + ANG : '&gt; 2 ' + ANG) + '</b>' +
      '<br><span class="k">extended Scherzer 1.2\u221a(Cs\u03bb) = </span><b>' + (sch / 1e4).toFixed(3) +
      ' \u00b5m</b><span class="k">, Scherzer point resolution (Cs\u03bb\u00b3)^\u00bc / \u221a2.4 = </span><b>' +
      dsch.toFixed(2) + ' ' + ANG + '</b>' +
      ' &nbsp;\u00b7&nbsp; <span class="k">envelope at 3 ' + ANG + ' = </span><b>' + e3.toFixed(3) +
      '</b><span class="k">, equivalent B = </span><b>' + Beq.toFixed(0) + ' ' + ANG + '\u00b2</b>'
    );
  }
});

/* ================================================================== */
/* 2. Thon rings with astigmatism - fit it yourself                    */
/* ================================================================== */
const NT = 256, PXT = 1.0;                 /* 256x256 spectrum, 1 A/px -> kNyq 0.5 */
const TRUE_DFU = 14500, TRUE_DFV = 11800, TRUE_ANG = 37 * Math.PI / 180;
const KT = new Float64Array(NT * NT), PHT = new Float64Array(NT * NT);
(function () {
  const kN = 1 / (2 * PXT), d = 2 * kN / NT;
  for (let j = 0; j < NT; j++) for (let i = 0; i < NT; i++) {
    const kx = (i - NT / 2) * d, ky = (j - NT / 2) * d;
    KT[j * NT + i] = Math.sqrt(kx * kx + ky * ky);
    PHT[j * NT + i] = Math.atan2(ky, kx);
  }
})();
function astigDf(dfm, A, ang, phi) { return dfm + 0.5 * A * Math.cos(2 * (phi - ang)); }
function thonModel(dfm, A, ang, lam, cs, w) {
  const out = new Float64Array(NT * NT);
  for (let i = 0; i < NT * NT; i++) {
    const kk = KT[i];
    const c = ctfOf(kk, lam, cs, astigDf(dfm, A, ang, PHT[i]), w, 0);
    const sig = Math.exp(-22 * kk * kk);
    out[i] = (sig * c * c + 0.04) / (sig + 0.04);
  }
  return out;
}
let _thonCache = null;
function thonData(M) {
  if (_thonCache && _thonCache.M === M) return _thonCache.img;
  const lam = P.lambda(3e5), r = CX.rng(81731);
  const clean = thonModel(0.5 * (TRUE_DFU + TRUE_DFV), TRUE_DFU - TRUE_DFV, TRUE_ANG, lam, 2.7, 0.10);
  const img = new Float64Array(NT * NT);
  const rel = 1 / Math.sqrt(M);
  for (let i = 0; i < NT * NT; i++) img[i] = Math.max(0, clean[i] * (1 + rel * CX.gaussian(r)));
  _thonCache = { M: M, img: img };
  return img;
}
/* equiphase-style wedge average: mean of the data over +/-14 deg about `ang`
   and about ang+pi, at radius r (pixels). This is what gCTF does to keep ring
   contrast in the presence of astigmatism. */
function wedgeMean(img, ang, r) {
  let s = 0, n = 0;
  for (let j = -4; j <= 4; j++) {
    const a = ang + j * 0.0611;
    for (let f = 0; f < 2; f++) {
      const b = a + f * Math.PI;
      const x = Math.round(NT / 2 + r * Math.cos(b)), y = Math.round(NT / 2 + r * Math.sin(b));
      if (x < 0 || x >= NT || y < 0 || y >= NT) continue;
      s += img[y * NT + x]; n++;
    }
  }
  return n ? s / n : NaN;
}

CX.widget('w06-thon', {
  title: 'Fit the Thon rings: astigmatism by eye',
  caption: 'The left half of the square panel is a simulated power spectrum with a hidden true ' +
           'defocus and astigmatism; the right half is your current model, displayed the same way ' +
           '(similar to the split diagnostic image CTFFIND4 writes out). Match the ring ' +
           'radii first with the defocus slider, then make the ellipse the right shape with ' +
           'astigmatism and the right orientation with the azimuth. The curves on the right are ' +
           'the data sampled along your model\u2019s two principal axes against the model itself - ' +
           'if the azimuth is wrong the two will not separate correctly. Watch the ' +
           'cross-correlation score, then tick reveal. Lowering the number of averaged periodograms ' +
           'shows why Welch averaging is not optional.',
  hint: 'match the rings',
  width: 920, height: 440,
  controls: [
    { id: 'df',  label: 'Model defocus',  min: 0.6, max: 2.4, step: 0.005, value: 1.00, unit: '\u00b5m' },
    { id: 'ast', label: 'Astigmatism',    min: 0,   max: 5000, step: 25,   value: 0,    unit: ANG },
    { id: 'ang', label: 'Azimuth',        min: 0,   max: 179,  step: 1,    value: 0,    unit: '\u00b0' },
    { id: 'M',   label: 'Periodograms averaged', min: 1, max: 100, step: 1, value: 25 },
    { id: 'rev', label: 'Reveal the truth', type: 'check', value: false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), lam = P.lambda(3e5);
    const data = thonData(v.M);
    const ang = v.ang * Math.PI / 180;
    const model = thonModel(v.df * 1e4, v.ast, ang, lam, 2.7, 0.10);

    /* composite: left half data, right half model */
    const comp = new Float64Array(NT * NT);
    for (let j = 0; j < NT; j++) for (let i = 0; i < NT; i++)
      comp[j * NT + i] = (i < NT / 2) ? data[j * NT + i] : model[j * NT + i];

    const pane = ctx.image([4, 4, 418, 420], comp, NT, NT,
      { cmap: 'gray', vmin: 0, vmax: 1.35, smooth: false,
        title: 'power spectrum   |   data (left)  \u00b7  model (right)',
        xlabel: 'Nyquist = 0.5 ' + IK + ' at the edge' });
    g.save();
    g.strokeStyle = T.ac2; g.lineWidth = 1; g.setLineDash([4, 4]);
    g.beginPath(); g.moveTo(pane.x + pane.side / 2, pane.y); g.lineTo(pane.x + pane.side / 2, pane.y + pane.side); g.stroke();
    g.setLineDash([]);
    /* mark the model's principal axes */
    const cxp = pane.x + pane.side / 2, cyp = pane.y + pane.side / 2, Rr = pane.side / 2 - 2;
    [[ang, T.ac3, 'u'], [ang + Math.PI / 2, T.ac5, 'v']].forEach(a => {
      g.strokeStyle = a[1]; g.globalAlpha = 0.85; g.lineWidth = 1.2;
      g.beginPath();
      g.moveTo(cxp - Rr * Math.cos(a[0]), cyp + Rr * Math.sin(a[0]));
      g.lineTo(cxp + Rr * Math.cos(a[0]), cyp - Rr * Math.sin(a[0]));
      g.stroke();
      g.globalAlpha = 1; g.fillStyle = a[1]; g.font = '11px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText(a[2], cxp + (Rr - 9) * Math.cos(a[0]), cyp - (Rr - 9) * Math.sin(a[0]));
    });
    g.restore();

    /* ---- right: profiles along the model's principal axes ---- */
    const nR = 120, rad = CX.zeros(nR), du = CX.zeros(nR), dv = CX.zeros(nR),
          mu = CX.zeros(nR), mv = CX.zeros(nR);
    const kN = 0.5;
    for (let i = 0; i < nR; i++) {
      const rr = 2 + i * (NT / 2 - 3) / (nR - 1);
      rad[i] = rr / (NT / 2) * kN;
      du[i] = wedgeMean(data, ang, rr);
      dv[i] = wedgeMean(data, ang + Math.PI / 2, rr);
      const sig = Math.exp(-22 * rad[i] * rad[i]);
      const cu = ctfOf(rad[i], lam, 2.7, v.df * 1e4 + 0.5 * v.ast, 0.10, 0);
      const cv = ctfOf(rad[i], lam, 2.7, v.df * 1e4 - 0.5 * v.ast, 0.10, 0);
      mu[i] = (sig * cu * cu + 0.04) / (sig + 0.04);
      mv[i] = (sig * cv * cv + 0.04) / (sig + 0.04);
    }
    const q = ctx.plot({
      rect: [428, 0, 492, 440], xlim: [0, 0.26], ylim: [-0.05, 1.45],
      xlabel: 'k (' + IK + ')', ylabel: 'flattened power',
      margin: { l: 56, r: 14, t: 26, b: 46 }, title: 'profiles along the model axes',
      xfmt: x => x.toFixed(2), yticks: [0, 0.5, 1],
    });
    q.line(rad, du, { color: T.ac3, width: 1.3, alpha: 0.7, label: 'data along u' });
    q.line(rad, dv, { color: T.ac5, width: 1.3, alpha: 0.7, label: 'data along v' });
    q.line(rad, mu, { color: T.ac3, width: 1.8, dash: [5, 3], label: 'model u' });
    q.line(rad, mv, { color: T.ac5, width: 1.8, dash: [5, 3], label: 'model v' });
    q.legend({ loc: 'tr' });

    /* ---- score over the fitting annulus ---- */
    let sxy = 0, sxx = 0, syy = 0;
    const kmin = 1 / 30, kmax = 1 / 4;
    for (let i = 0; i < NT * NT; i++) {
      const kk = KT[i];
      if (kk < kmin || kk > kmax) continue;
      const a = data[i] - 0.5, b = model[i] - 0.5;
      sxy += a * b; sxx += a * a; syy += b * b;
    }
    const cc = (sxx > 0 && syy > 0) ? sxy / Math.sqrt(sxx * syy) : 0;
    const dfu = v.df * 1e4 + 0.5 * v.ast, dfv = v.df * 1e4 - 0.5 * v.ast;
    let txt = 'model: DF1 = <b>' + dfu.toFixed(0) + ' ' + ANG + '</b>, DF2 = <b>' + dfv.toFixed(0) +
      ' ' + ANG + '</b>, azimuth <b>' + v.ang.toFixed(0) + '\u00b0</b> &nbsp;\u00b7&nbsp; ' +
      'fit score over 30\u20134 ' + ANG + ': <b>' + cc.toFixed(3) + '</b>';
    if (v.rev) {
      const dAng = Math.abs(((v.ang - 37) % 180 + 270) % 180 - 90);
      txt += '<br><span class="k">truth: DF1 = 14500 ' + ANG + ', DF2 = 11800 ' + ANG +
        ', azimuth 37\u00b0 (mean 1.315 \u00b5m, astigmatism 2700 ' + ANG + ').</span> ' +
        'your errors: <b>' + (dfu - TRUE_DFU).toFixed(0) + ' ' + ANG + '</b>, <b>' +
        (dfv - TRUE_DFV).toFixed(0) + ' ' + ANG + '</b>, <b>' + dAng.toFixed(0) + '\u00b0</b>';
    } else {
      txt += '<br><span class="k">A score above 0.9 is a good fit. Tick \u201creveal\u201d when you ' +
        'are happy with it. Note that the azimuth is undefined once the astigmatism is zero.</span>';
    }
    ctx.readout(txt);
  }
});

/* ================================================================== */
/* 3. CTF degradation and correction                                   */
/* ================================================================== */
const NC = 128, PXC = 1.5;                        /* 128 px at 1.5 A/px -> 192 A field */
const PH_RE = new Float64Array(NC * NC), PH_IM = new Float64Array(NC * NC);
const PHANTOM = new Float64Array(NC * NC);
const NZ_RE = new Float64Array(NC * NC), NZ_IM = new Float64Array(NC * NC);
const KC = new Float64Array(NC * NC);
(function () {
  /* a compact globular "molecule" of overlapping Gaussian blobs */
  const r = CX.rng(20240611), R = 38 / PXC;
  for (let b = 0; b < 170; b++) {
    let dx, dy;
    do { dx = (r() * 2 - 1) * R; dy = (r() * 2 - 1) * R; } while (dx * dx + dy * dy > R * R);
    const x0 = NC / 2 + dx, y0 = NC / 2 + dy, s = (1.7 + 1.3 * r()) / PXC, amp = 0.5 + r();
    const i0 = Math.max(0, Math.floor(x0 - 4 * s)), i1 = Math.min(NC - 1, Math.ceil(x0 + 4 * s));
    const j0 = Math.max(0, Math.floor(y0 - 4 * s)), j1 = Math.min(NC - 1, Math.ceil(y0 + 4 * s));
    for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
      const u = (i - x0) / s, w2 = (j - y0) / s;
      PHANTOM[j * NC + i] += amp * Math.exp(-0.5 * (u * u + w2 * w2));
    }
  }
  let mean = 0;
  for (let i = 0; i < NC * NC; i++) mean += PHANTOM[i];
  mean /= NC * NC;
  for (let i = 0; i < NC * NC; i++) { PH_RE[i] = PHANTOM[i] - mean; PH_IM[i] = 0; }
  CX.fft2(PH_RE, PH_IM, NC, false);
  const kN = 1 / (2 * PXC), d = 2 * kN / NC;
  for (let j = 0; j < NC; j++) for (let i = 0; i < NC; i++) {
    const kx = ((i + NC / 2) % NC - NC / 2) * d, ky = ((j + NC / 2) % NC - NC / 2) * d;
    KC[j * NC + i] = Math.sqrt(kx * kx + ky * ky);
    NZ_RE[j * NC + i] = CX.gaussian(r); NZ_IM[j * NC + i] = CX.gaussian(r);
  }
})();

CX.widget('w06-correct', {
  title: 'Degrade, then correct: phase flipping versus Wiener filtering',
  caption: 'A synthetic 192 ' + ANG + ' globular particle at 1.5 ' + ANG + '/px, pushed through the ' +
           'real image formula and then corrected. Panel 2 is what the detector sees: the dark halo ' +
           'and the fringes are the contrast reversals of the higher passbands, not noise. Phase ' +
           'flipping (panel 3) fixes every reversal and cannot create artefacts, but leaves the ' +
           'amplitudes wrong and the frequencies at the zeros still missing. Wiener (panel 4) is ' +
           'optimal for the assumed SSNR - push the assumed SSNR up and watch it start amplifying ' +
           'noise near the zeros, push it down and watch it turn into a low-pass filter. Neither ' +
           'can invent the information lost at a zero; only averaging images of different defocus ' +
           'can, which is why correction is done at the reconstruction step.',
  width: 920, height: 300,
  controls: [
    { id: 'df',   label: 'Defocus \u0394f', min: 0.2, max: 3.0, step: 0.05, value: 1.50, unit: '\u00b5m' },
    { id: 'snr',  label: 'Image SNR',       min: 0.05, max: 3.0, step: 0.05, value: 0.60 },
    { id: 'ssnr', label: 'SSNR assumed by Wiener', min: 0.02, max: 20, step: 0.02, value: 1.0 },
    { id: 'bf',   label: 'Envelope B-factor', min: 0, max: 300, step: 10, value: 80, unit: ANG + '\u00b2' },
  ],
  draw(g, v, ctx) {
    const lam = P.lambda(3e5), dfA = v.df * 1e4, N2 = NC * NC;
    const C = new Float64Array(N2);
    let sig2 = 0;
    for (let i = 0; i < N2; i++) {
      const kk = KC[i];
      C[i] = -ctfOf(kk, lam, 2.7, dfA, 0.10, 0) * Math.exp(-v.bf * kk * kk / 4);
      const a = PH_RE[i] * C[i], b = PH_IM[i] * C[i];
      sig2 += a * a + b * b;
    }
    const sigStd = Math.sqrt(sig2) / N2;                     /* real-space signal rms */
    const nAmp = NC * sigStd / v.snr;                        /* Fourier noise std per component */

    const dR = new Float64Array(N2), dI = new Float64Array(N2);
    for (let i = 0; i < N2; i++) {
      dR[i] = PH_RE[i] * C[i] + nAmp * NZ_RE[i];
      dI[i] = PH_IM[i] * C[i] + nAmp * NZ_IM[i];
    }
    dR[0] = 0; dI[0] = 0;

    const fR = new Float64Array(N2), fI = new Float64Array(N2);
    const wR = new Float64Array(N2), wI = new Float64Array(N2);
    for (let i = 0; i < N2; i++) {
      const s = C[i] >= 0 ? 1 : -1;
      fR[i] = dR[i] * s; fI[i] = dI[i] * s;
      const wgt = C[i] / (C[i] * C[i] + 1 / v.ssnr);
      wR[i] = dR[i] * wgt; wI[i] = dI[i] * wgt;
    }
    const oR = new Float64Array(N2), oI = new Float64Array(N2);
    oR.set(dR); oI.set(dI); CX.fft2(oR, oI, NC, true);
    CX.fft2(fR, fI, NC, true);
    CX.fft2(wR, wI, NC, true);

    const bar = [[PHANTOM, 'projected potential'], [oR, 'recorded image'],
                 [fR, 'phase flipped'], [wR, 'Wiener filtered']];
    for (let i = 0; i < 4; i++) {
      ctx.image([i * 230, 0, 230, 300], bar[i][0], NC, NC,
        { cmap: 'emgray', percentile: 0.005, smooth: true, title: (i + 1) + '. ' + bar[i][1],
          xlabel: i === 0 ? '192 ' + ANG + ' field, 1.5 ' + ANG + '/px' : '' });
    }

    const zs = zerosOf(lam, 2.7, dfA, 0.10, 0, 1 / (2 * PXC));
    ctx.readout(
      'first CTF zero at <b>' + (zs.length ? (1 / zs[0]).toFixed(1) + ' ' + ANG : 'beyond Nyquist') +
      '</b> &nbsp;\u00b7&nbsp; Nyquist <b>' + (2 * PXC).toFixed(1) + ' ' + ANG + '</b>' +
      ' &nbsp;\u00b7&nbsp; <b>' + zs.length + '</b> zeros inside the band' +
      ' &nbsp;\u00b7&nbsp; Wiener weight magnitude where |CTF| = 1: <b>' + (1 / (1 + 1 / v.ssnr)).toFixed(3) +
      '</b>, where |CTF| = 0.05: <b>' + (0.05 / (0.0025 + 1 / v.ssnr)).toFixed(4) + '</b>' +
      '<br><span class="k">Compare panels 3 and 4 at the particle edge: phase flipping restores the ' +
      'shape, the Wiener filter restores the shape and the relative amplitudes, and both leave a ' +
      'hole at every zero.</span>'
    );
  }
});

/* ================================================================== */
/* 4. Defocus gradient across a tilted field                           */
/* ================================================================== */
CX.widget('w06-tilt', {
  title: 'Defocus gradient across a tilted specimen',
  caption: 'Tilt the stage and a single defocus per image stops being meaningful: a feature at ' +
           'distance x from the tilt axis sits at height x tan(alpha) and is defocused by exactly ' +
           'that amount. The left panel is the geometry drawn to scale; the right panel is the ' +
           'resulting defocus ramp, with the shaded band marking the pi/4 phase tolerance at your ' +
           'target resolution and the vertical lines marking how wide a constant-defocus correction ' +
           'strip may therefore be. Push the target to 4 ' + ANG + ' at 60 degrees and watch the ' +
           'strips collapse to a couple of hundred pixels - the point at which strip-based ' +
           'correction is abandoned for per-particle defocus in Chapter 10 and Chapter 11.',
  width: 920, height: 410,
  controls: [
    { id: 'tilt', label: 'Tilt \u03b1',      min: 0,   max: 70,  step: 1,    value: 45,  unit: '\u00b0' },
    { id: 'df0',  label: 'Defocus at axis',  min: 1.0, max: 6.0, step: 0.1,  value: 3.0, unit: '\u00b5m' },
    { id: 'npx',  label: 'Field width',      min: 1024, max: 8192, step: 256, value: 4096, unit: 'px' },
    { id: 'apx',  label: 'Pixel size',       min: 0.5, max: 3.0, step: 0.05, value: 1.00, unit: ANG + '/px' },
    { id: 'dtgt', label: 'Target resolution', min: 3,  max: 40,  step: 0.5,  value: 10,  unit: ANG },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), lam = P.lambda(3e5);
    const half = v.npx * v.apx / 2;                 /* half field, A */
    const ta = Math.tan(v.tilt * Math.PI / 180);
    const swing = half * ta;                        /* +/- defocus excursion, A */
    const dz = v.dtgt * v.dtgt / (4 * lam);         /* defocus tolerance for a pi/4 phase error, A */
    const stripA = ta > 1e-6 ? 2 * dz / ta : Infinity;
    const stripPx = stripA / v.apx;

    /* ---------- left: geometry, equal aspect ---------- */
    const RW = 470, RH = 410, mL = 62, mR = 16, mT = 30, mB = 44;
    const pw = RW - mL - mR, phh = RH - mT - mB;
    const yhalf = half * phh / pw;
    const s = ctx.plot({
      rect: [0, 0, RW, RH], xlim: [-half, half], ylim: [-yhalf, yhalf], grid: false,
      margin: { l: mL, r: mR, t: mT, b: mB },
      xlabel: 'x across the field (\u00b5m)', ylabel: 'height z (nm)',
      title: 'specimen geometry, drawn to scale',
      xfmt: x => (x / 1e4).toFixed(2), yfmt: y => (y / 10).toFixed(0), nyticks: 5,
    });
    const gx = s.ctx;
    gx.save();
    gx.beginPath(); gx.rect(s.x0, s.y1, s.W, s.H); gx.clip();

    /* tilted slab (clipped to the axes) */
    const t2 = Math.max(250, yhalf * 0.09);          /* drawn half-thickness */
    gx.beginPath();
    const pts = [[-half, -half * ta - t2], [half, half * ta - t2],
                 [half, half * ta + t2], [-half, -half * ta + t2]];
    pts.forEach((pt, i) => { const X = s.X(pt[0]), Y = s.Y(pt[1]); i ? gx.lineTo(X, Y) : gx.moveTo(X, Y); });
    gx.closePath();
    gx.fillStyle = T.ac3; gx.globalAlpha = 0.22; gx.fill();
    gx.globalAlpha = 1; gx.strokeStyle = T.ac3; gx.lineWidth = 1.4; gx.stroke();
    gx.restore();

    /* beam */
    for (let i = -4; i <= 4; i++) {
      const xx = i * half / 4.8;
      s.arrow(xx, yhalf * 0.88, xx, yhalf * 0.60, { color: T.ac, width: 1.1, head: 5 });
    }
    s.ann(0, yhalf * 0.99, 'incident beam', { color: T.ac, align: 'center', baseline: 'top' });
    /* in-focus plane */
    s.hline(0, { color: T.ac2, dash: [6, 4], width: 1.4 });
    s.ann(-half * 0.97, yhalf * 0.11, 'plane of nominal focus', { color: T.ac2, align: 'left' });
    /* height annotation, placed where it still fits inside the box */
    const xA = ta > 1e-3 ? Math.min(half * 0.55, 0.5 * yhalf / ta) : half * 0.55;
    if (ta > 1e-3) {
      s.arrow(xA, 0, xA, xA * ta, { color: T.ac4, width: 1.3, head: 6 });
      s.ann(xA, xA * ta * 0.55, '  z = x tan \u03b1', { color: T.ac4, align: 'left' });
    } else {
      s.ann(0, yhalf * 0.3, 'untilted: one defocus for the whole field', { color: T.ac4, align: 'center' });
    }
    s.ann(-half * 0.97, -yhalf * 0.76, 'specimen slab', { color: T.ac3, align: 'left' });
    /* strip markers */
    if (Number.isFinite(stripA) && stripA < 1.9 * half) {
      for (let x = -half + stripA; x < half - 1; x += stripA) s.vline(x, { color: T.tx3, dash: [2, 4] });
      s.ann(-half * 0.97, -yhalf * 0.95, 'dotted: constant-defocus strips', { color: T.tx3, align: 'left' });
    }

    /* ---------- right: defocus ramp ---------- */
    const xs = CX.linspace(-half, half, 300);
    const xum = CX.map(xs, x => x / 1e4);
    const df = CX.map(xs, x => (v.df0 * 1e4 + x * ta) / 1e4);
    const lo = CX.map(xs, () => (v.df0 * 1e4 - dz) / 1e4), hi = CX.map(xs, () => (v.df0 * 1e4 + dz) / 1e4);
    const span = Math.max(swing, dz) * 1.45 / 1e4;
    const q = ctx.plot({
      rect: [470, 0, 450, 410], xlim: [-half / 1e4, half / 1e4],
      ylim: [v.df0 - span, v.df0 + span],
      xlabel: 'x across the field (\u00b5m)', ylabel: 'local defocus (\u00b5m)',
      margin: { l: 66, r: 16, t: 30, b: 44 }, title: 'defocus seen by each part of the field',
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(2), nxticks: 5,
    });
    q.fill(xum, lo, hi, { color: T.ac2, alpha: 0.16,
      label: 'pi/4 tolerance band at ' + v.dtgt.toFixed(1) + ' ' + ANG });
    q.line(xum, df, { color: T.ac, width: 2, label: 'df(x) = df0 + x tan \u03b1' });
    if (Number.isFinite(stripA) && stripA < 1.9 * half) {
      for (let x = -half + stripA; x < half - 1; x += stripA) q.vline(x / 1e4, { color: T.tx3, dash: [2, 4] });
    }
    q.legend({ loc: 'tl' });

    ctx.readout(
      'defocus swing across the field: <b>\u00b1' + (swing / 1e4).toFixed(2) + ' \u00b5m</b>' +
      ' (total ' + (2 * swing / 1e4).toFixed(2) + ' \u00b5m)' +
      ' &nbsp;\u00b7&nbsp; pi/4 phase tolerance at ' + v.dtgt.toFixed(1) + ' ' + ANG +
      ': <b>\u00b1' + dz.toFixed(0) + ' ' + ANG + '</b>' +
      '<br>maximum constant-defocus strip: <b>' +
      (Number.isFinite(stripPx) ? stripPx.toFixed(0) + ' px (' + (stripA / 1e4).toFixed(2) + ' \u00b5m)' : 'the whole field') +
      '</b> &nbsp;\u00b7&nbsp; strips needed across the image: <b>' +
      (Number.isFinite(stripPx) ? Math.max(1, Math.ceil(v.npx / stripPx)) : 1) + '</b>' +
      '<span class="k"> &nbsp;\u00b7&nbsp; the same arithmetic applied through the specimen ' +
      'thickness gives a depth of field (pi/4 tolerance) of \u00b1' + dz.toFixed(0) + ' ' + ANG + '.</span>'
    );
  }
});

/* ================================================================== */
/* 5. Animated defocus sweep - zeros, Thon rings and image contrast    */
/* ================================================================== */
const NSW = 200;                                  /* ring panel grid     */
const KSWMAX = 0.20;                              /* panel edge, 1/A     */
const KSW = new Float64Array(NSW * NSW);
const NSSW = new Float64Array(NSW * NSW);         /* fixed speckle field */
(function () {
  const kN = KSWMAX, d = 2 * kN / NSW, r = CX.rng(606061);
  for (let j = 0; j < NSW; j++) for (let i = 0; i < NSW; i++) {
    const kx = (i - NSW / 2 + 0.5) * d, ky = (j - NSW / 2 + 0.5) * d;
    const id = j * NSW + i;
    KSW[id] = Math.sqrt(kx * kx + ky * ky);
    NSSW[id] = CX.gaussian(r);
  }
})();
const SWB = 80;                                   /* envelope B-factor, A^2 */

function sweepRings(dfA, lam) {
  const out = new Float64Array(NSW * NSW);
  for (let i = 0; i < NSW * NSW; i++) {
    const kk = KSW[i];
    const c = ctfOf(kk, lam, 2.7, dfA, 0.10, 0) * Math.exp(-SWB * kk * kk / 4);
    const sig = Math.exp(-22 * kk * kk);
    const clean = (sig * c * c + 0.04) / (sig + 0.04);
    out[i] = Math.max(0, clean * (1 + 0.20 * NSSW[i]));
  }
  return out;
}
function sweepImage(dfA, lam, nAmp) {
  const N2 = NC * NC;
  const dR = new Float64Array(N2), dI = new Float64Array(N2);
  for (let i = 0; i < N2; i++) {
    const kk = KC[i];
    const C = -ctfOf(kk, lam, 2.7, dfA, 0.10, 0) * Math.exp(-SWB * kk * kk / 4);
    dR[i] = PH_RE[i] * C + nAmp * NZ_RE[i];
    dI[i] = PH_IM[i] * C + nAmp * NZ_IM[i];
  }
  dR[0] = 0; dI[0] = 0;
  CX.fft2(dR, dI, NC, true);
  return dR;
}
/* fixed noise level and fixed grey scale, so the panel really does show the
   contrast changing rather than an autoscaled version of it */
const SW = (function () {
  const lam = P.lambda(3e5), dfRef = 1.2e4, N2 = NC * NC;
  let s2 = 0;
  for (let i = 0; i < N2; i++) {
    const kk = KC[i];
    const C = ctfOf(kk, lam, 2.7, dfRef, 0.10, 0) * Math.exp(-SWB * kk * kk / 4);
    const a = PH_RE[i] * C, b = PH_IM[i] * C;
    s2 += a * a + b * b;
  }
  const nAmp = NC * (Math.sqrt(s2) / N2) / 0.8;       /* reference SNR 0.8 */
  const img = sweepImage(dfRef, lam, nAmp);
  let m = 0; for (let i = 0; i < N2; i++) m += img[i];
  m /= N2;
  let q = 0; for (let i = 0; i < N2; i++) q += (img[i] - m) * (img[i] - m);
  return { nAmp: nAmp, clim: 3.0 * Math.sqrt(q / N2) };
})();
/* zeros read straight off the sampled curve: works at every defocus, including
   zero, where the only sign changes come from the Cs term */
function zerosFromCurve(k, y, nmax) {
  const out = [];
  for (let i = 1; i < k.length && out.length < nmax; i++) {
    if ((y[i - 1] <= 0 && y[i] > 0) || (y[i - 1] >= 0 && y[i] < 0)) {
      const f = y[i - 1] / (y[i - 1] - y[i]);
      out.push(k[i - 1] + f * (k[i] - k[i - 1]));
    }
  }
  return out;
}

CX.widget('w06-sweep', {
  title: 'Defocus sweep: the zeros march, the rings breathe, the image changes',
  caption: 'One defocus, three locked views of it. Press play and the defocus ramps from focus ' +
           'to 3.5 ' + '\u00b5m' + ' and back. Watch the zero crossings of the curve march in ' +
           'towards the origin as k_n = sqrt(n / lambda df), watch the simulated Thon rings ' +
           'contract in exact step - the n-th ring is the n-th zero - and watch the test panel, ' +
           'which is the same object with the same noise and only the defocus changed, go from ' +
           'nearly invisible at focus to strongly contrasted but fringed at high defocus. The ' +
           'grey scale of that panel is fixed, so what you see is the contrast itself changing, ' +
           'not an autoscaled version of it. Pause at any point and scrub the defocus by hand.',
  hint: 'press play',
  width: 920, height: 408,
  controls: [
    { id: 'go', label: 'Play the sweep', type: 'play', value: false },
    { id: 'df', label: 'Defocus \u0394f', min: 0, max: 3.5, step: 0.01, value: 1.20, unit: '\u00b5m' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const df = CX.clamp(CXV.timeline(v, ctx, {
      play: 'go', pos: 'df', max: 3.5, integer: false, pingpong: true, period: 12,
    }), 0, 3.5);
    const lam = P.lambda(3e5), dfA = df * 1e4, kN = 0.5;

    /* ---- panel 1: simulated power spectrum ---- */
    ctx.image([4, 0, 296, 408], sweepRings(dfA, lam), NSW, NSW, {
      cmap: 'gray', vmin: 0, vmax: 1.25, smooth: false,
      title: 'simulated power spectrum, |CTF|\u00b2',
      xlabel: '0 to 0.20 ' + IK + ' (5 ' + ANG + ') at the edge  \u00b7  one ring per zero',
    });

    /* ---- panel 2: the curve itself ---- */
    const k = CX.linspace(1e-4, kN, 1400);
    const y = CX.map(k, kk => ctfOf(kk, lam, 2.7, dfA, 0.10, 0) * Math.exp(-SWB * kk * kk / 4));
    const env = CX.map(k, kk => Math.exp(-SWB * kk * kk / 4));
    const p = ctx.plot({
      rect: [304, 0, 312, 408], xlim: [0, kN], ylim: [-1.18, 1.18],
      xlabel: 'spatial frequency k (' + IK + ')', ylabel: 'CTF \u00d7 envelope',
      margin: { l: 56, r: 14, t: 28, b: 46 },
      title: '\u0394f = ' + df.toFixed(2) + ' \u00b5m',
      xfmt: x => x.toFixed(2), yticks: [-1, -0.5, 0, 0.5, 1],
    });
    p.hline(0, { dash: null, color: T.line });
    const zsAll = zerosFromCurve(k, y, Infinity), zs = zsAll.slice(0, 8);
    for (let i = 0; i < zs.length; i++) {
      p.vline(zs[i], { color: i === 0 ? T.ac4 : T.tx3, dash: i === 0 ? [5, 4] : [2, 3],
                       width: i === 0 ? 1.6 : 1 });
    }
    p.line(k, env, { color: T.ac2, dash: [6, 4], width: 1.2 });
    p.line(k, CX.map(env, e => -e), { color: T.ac2, dash: [6, 4], width: 1.2 });
    p.line(k, y, { color: T.ac, width: 1.8 });
    if (zs.length) {
      p.ann(zs[0], 1.09, ' ' + (1 / zs[0]).toFixed(1) + ' ' + ANG,
            { color: T.ac4, align: 'left', box: true });
    } else {
      p.ann(0.02, 1.09, ' no zero below Nyquist', { color: T.ac4, align: 'left', box: true });
    }

    /* ---- panel 3: the same object, the same noise ---- */
    ctx.image([620, 0, 296, 408], sweepImage(dfA, lam, SW.nAmp), NC, NC, {
      cmap: 'emgray', vmin: -SW.clim, vmax: SW.clim, smooth: true,
      title: 'the recorded image, fixed grey scale',
      xlabel: '192 ' + ANG + ' field, 1.5 ' + ANG + '/px, SNR fixed at 0.8',
    });

    /* ---- numbers ---- */
    const kd = 1 / 3;
    const ctf3 = ctfOf(kd, lam, 2.7, dfA, 0.10, 0) * Math.exp(-SWB * kd * kd / 4);
    const ctf50 = ctfOf(0.02, lam, 2.7, dfA, 0.10, 0) * Math.exp(-SWB * 4e-4 / 4);
    ctx.readout(
      '\u0394f = <b>' + df.toFixed(2) + ' \u00b5m</b> &nbsp;\u00b7&nbsp; first zero at <b>' +
      (zs.length ? (1 / zs[0]).toFixed(1) + ' ' + ANG : 'beyond Nyquist') + '</b>' +
      (zs.length > 1 ? ', second at <b>' + (1 / zs[1]).toFixed(1) + ' ' + ANG + '</b>' : '') +
      ' &nbsp;\u00b7&nbsp; <b>' + zsAll.length + '</b> zeros below 0.5 ' + IK +
      '<br><span class="k">transfer at 50 ' + ANG + ' (where the particle envelope lives): </span><b>' +
      ctf50.toFixed(3) + '</b><span class="k">, at 3 ' + ANG + ': </span><b>' + ctf3.toFixed(3) +
      '</b><span class="k"> &nbsp;\u00b7&nbsp; \u221a(\u03bb\u0394f) = ' +
      (dfA > 0 ? Math.sqrt(lam * dfA).toFixed(1) + ' ' + ANG : 'undefined at focus') +
      ', the Cs-free estimate of the first zero.</span>'
    );
  }
});

})();
