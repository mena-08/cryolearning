/* Chapter 02 widgets - detectors and the dose problem */
(function () {
"use strict";
const ANG = '\u00c5';

/* Boxed annotation whose background follows the text alignment. */
function labelAt(p, x, y, txt, color, align, dx, dy) {
  const c = p.ctx, T = CX.theme();
  c.save();
  c.font = '11.5px ui-sans-serif,system-ui,sans-serif';
  const w = c.measureText(txt).width;
  const px = p.X(x) + (dx || 0), py = p.Y(y) + (dy || 0);
  const bx = align === 'right' ? px - w - 4 : align === 'center' ? px - w / 2 - 4 : px - 4;
  c.fillStyle = T.bg; c.globalAlpha = 0.88;
  c.fillRect(bx, py - 9, w + 8, 18);
  c.globalAlpha = 1;
  c.fillStyle = color; c.textAlign = align; c.textBaseline = 'middle';
  c.fillText(txt, px, py);
  c.restore();
}

function sinc(x) { return Math.abs(x) < 1e-9 ? 1 : Math.sin(x) / x; }
/* DQE penalty from coincidence loss: lambda / (exp(lambda) - 1) */
function coinFactor(lam) {
  if (lam < 1e-6) return 1;
  return lam / (Math.exp(lam) - 1);
}

/* ================================================================== */
/* 1. MTF and DQE of a modelled detector                               */
/* ================================================================== */
/* Single-electron response: pixel box aperture x Gaussian charge spread.
   f in cycles per PHYSICAL pixel. In super-resolution the event-coordinate
   bin is half a physical pixel wide, so its aperture factor is sinc(pi*f/2). */
function Sresp(f, sig, superres) {
  const gauss = Math.exp(-2 * Math.PI * Math.PI * sig * sig * f * f);
  return sinc(Math.PI * f * (superres ? 0.5 : 1.0)) * gauss;
}
/* Sum of |S|^2 over all aliases of a grid with sampling pitch d (physical px) */
function alias2(f, sig, superres, d) {
  let s = 0;
  for (let m = -5; m <= 5; m++) {
    const v = Sresp(f + m / d, sig, superres);
    s += v * v;
  }
  return s;
}

const DET = {
  k3:     { n: 'Gatan K3',            p: 5.0,  sig: 0.373, eta: 1.00, w: 0.136, re: 0.7, fs: 1.0 },
  k2:     { n: 'Gatan K2 Summit',     p: 5.0,  sig: 0.426, eta: 1.00, w: 0.250, re: 0.7, fs: 1.0 },
  f4:     { n: 'Falcon 4 / 4i',       p: 14.0, sig: 0.307, eta: 1.00, w: 0.136, re: 0.8, fs: 1.0 },
  f3:     { n: 'Falcon 3EC',          p: 14.0, sig: 0.390, eta: 1.00, w: 0.429, re: 0.8, fs: 1.0 },
  apollo: { n: 'DE Apollo',           p: 8.0,  sig: 0.348, eta: 1.00, w: 0.149, re: 0.8, fs: 1.0 },
  de64:   { n: 'DE-64',               p: 6.5,  sig: 0.408, eta: 1.00, w: 0.389, re: 0.8, fs: 1.0 },
  ccd:    { n: 'Scintillator CCD',    p: 15.0, sig: 0.613, eta: 0.90, w: 0.000, re: 1.5, fs: 1.25,
            intOnly: true },
};
const FGRID = CX.linspace(1e-4, 1.0, 400);

CX.widget('w02-dqe', {
  title: 'MTF and DQE of a modelled detector: counting, super-resolution, integrating',
  caption: 'Everything here is evaluated from the sampled-DQE expression derived in section 2, ' +
           'with a single-electron response modelled as a pixel-box aperture times a Gaussian ' +
           'charge cloud. The charge-cloud width of each preset is set so the modelled MTF at ' +
           'Nyquist roughly matches published values, and the white-noise term so DQE(0) does ' +
           '(these are illustrative, vendor- and dose-rate-dependent numbers); the ' +
           'mid-band DQE is consequently an optimistic upper bound, because the model omits ' +
           'charge sharing and thresholding losses. Watch three things: DQE for a counting ' +
           'detector cannot exceed the 50 % aliasing ceiling at Nyquist no matter how good the pixels ' +
           'are; super-resolution largely removes that ceiling; and the integrating curve sits a factor ' +
           'F = 1 + (sigma_E/E)^2 lower, collapsing further at low dose per frame where read ' +
           'noise dominates. Slide the dose per frame and watch counting and integrating fail ' +
           'in opposite directions.',
  width: 920, height: 410,
  controls: [
    { id: 'det', label: 'Detector', type: 'select', value: 'k3', options: [
        ['k3', 'Gatan K3'], ['k2', 'Gatan K2 Summit'], ['f4', 'Falcon 4 / 4i'],
        ['f3', 'Falcon 3EC'], ['apollo', 'DE Apollo'], ['de64', 'DE-64'],
        ['ccd', 'Scintillator CCD (integrating)']] },
    { id: 'sr',   label: 'Super-resolution (2\u00d7)', type: 'check', value: false },
    { id: 'si',   label: 'Show integrating mode',      type: 'check', value: true },
    { id: 'npx',  label: 'Dose per pixel per read-out frame (log scale)',
      min: -2, max: 1.8, step: 0.02, value: -1.3, unit: 'e\u207b/px/fr',
      fmt: x => Math.pow(10, x).toFixed(Math.pow(10, x) < 1 ? 3 : 1) },
    { id: 'land', label: 'Landau width \u03c3_E/\u27e8E\u27e9',
      min: 0, max: 1.5, step: 0.05, value: 1.00 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const D = DET[v.det] || DET.k3;
    const sr = !!v.sr && !D.intOnly;
    const lam = Math.pow(10, v.npx);
    const coin = coinFactor(lam);
    const Fint = D.fs * (1 + v.land * v.land);
    const rn = D.re * D.re / (D.eta * lam);

    /* DQE curves. f is in cycles per physical pixel; physical Nyquist = 0.5. */
    const dqeCount = (f) => {
      if (!sr && f > 0.5) return NaN;
      const d = sr ? 0.5 : 1.0;
      const S = Sresp(f, D.sig, sr);
      return coin * D.eta * S * S / (1 * alias2(f, D.sig, sr, d) + D.w);
    };
    const dqeInt = (f) => {
      if (f > 0.5) return NaN;
      const S = Sresp(f, D.sig, false);
      return D.eta * S * S / (Fint * alias2(f, D.sig, false, 1.0) + D.w + rn);
    };
    const mtfCount = (f) => (!sr && f > 0.5) ? NaN : Sresp(f, D.sig, sr);
    const mtfInt = (f) => (f > 0.5) ? NaN : Sresp(f, D.sig, false);

    /* ---------------- panel 1: MTF ---------------- */
    const p = ctx.plot({
      rect: [0, 0, 452, 410], xlim: [0, 1], ylim: [0, 1.05],
      xlabel: 'spatial frequency f (cycles / physical pixel)', ylabel: 'MTF',
      title: 'Modulation transfer function', margin: { l: 56, r: 14, t: 28, b: 46 },
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(1),
    });
    p.line(FGRID, CX.map(FGRID, f => (f <= 1.0 ? Math.abs(sinc(Math.PI * f)) : NaN)),
           { color: T.tx3, width: 1.4, dash: [3, 4], label: 'perfect pixel (sinc)' });
    p.line(FGRID, CX.map(FGRID, mtfInt),
           { color: T.ac, width: 2.2, label: sr ? 'counting (1\u00d7)' : 'this detector' });
    if (sr) p.line(FGRID, CX.map(FGRID, mtfCount),
                   { color: T.ac3, width: 2.2, label: 'super-resolution' });
    p.vline(0.5, { color: T.ac2, dash: [5, 4], width: 1.5 });
    labelAt(p, 0.5, 0.12, 'physical Nyquist', T.ac2, 'right', -5, 0);
    if (sr) {
      p.vline(1.0, { color: T.ac3, dash: [5, 4], width: 1.4 });
      labelAt(p, 1.0, 0.24, 'super-res Nyquist', T.ac3, 'right', -5, 0);
    }
    p.legend({ loc: 'tr' });

    /* ---------------- panel 2: DQE ---------------- */
    const q = ctx.plot({
      rect: [462, 0, 458, 410], xlim: [0, 1], ylim: [0, 1.05],
      xlabel: 'spatial frequency f (cycles / physical pixel)', ylabel: 'DQE',
      title: 'Detective quantum efficiency', margin: { l: 56, r: 14, t: 28, b: 46 },
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(1),
    });
    q.hline(0.5, { color: T.tx3, dash: [2, 5] });
    labelAt(q, 0.03, 0.5, '\u03b7 / 2F aliasing ceiling', T.tx3, 'left', 0, -10);
    if (!D.intOnly) q.line(FGRID, CX.map(FGRID, f => (f > 0.5 ? NaN : dqeCount(f))),
                           { color: T.ac, width: 2.4, label: 'counting' });
    if (sr) q.line(FGRID, CX.map(FGRID, dqeCount),
                   { color: T.ac3, width: 2.4, label: 'counting + super-res' });
    if (v.si || D.intOnly) q.line(FGRID, CX.map(FGRID, dqeInt),
                                  { color: T.ac4, width: 2.0, dash: [6, 4], label: 'integrating' });
    q.vline(0.5, { color: T.ac2, dash: [5, 4], width: 1.5 });
    if (v.si || D.intOnly) {
      labelAt(q, 0.02, dqeInt(1e-4),
              rn > 1 ? 'integrating: read-noise limited at this \u03bb'
                     : 'integrating: F = ' + Fint.toFixed(2),
              T.ac4, 'left', 0, -12);
    }
    q.legend({ loc: 'tr' });

    const dq = f => {
      const x = D.intOnly ? dqeInt(f) : dqeCount(f);
      return Number.isFinite(x) ? x.toFixed(2) : '\u2014';
    };
    const di = f => { const x = dqeInt(f); return Number.isFinite(x) ? x.toFixed(2) : '\u2014'; };
    q.points([0.25, 0.5], [D.intOnly ? dqeInt(0.25) : dqeCount(0.25),
                           D.intOnly ? dqeInt(0.5) : dqeCount(0.5)],
             { color: T.ac2, size: 4 });

    /* ---------------- readout ---------------- */
    const modeTxt = D.intOnly ? 'integrating only'
                  : sr ? 'counting + 2\u00d7 super-resolution' : 'counting';
    ctx.readout(
      '<b>' + D.n + '</b> \u00b7 ' + D.p.toFixed(1) + ' \u00b5m pixel \u00b7 ' + modeTxt +
      ' \u00b7 charge-cloud \u03c3 = ' + D.sig.toFixed(2) + ' px' +
      '<br>' + (D.intOnly ? 'integrating' : (sr ? 'super-res' : 'counting')) +
      ': DQE(0) = <b>' + dq(1e-4) + '</b>, DQE(\u00bd Nyq) = <b>' + dq(0.25) +
      '</b>, DQE(Nyq) = <b>' + dq(0.5) + '</b>' +
      ' &nbsp;\u00b7&nbsp; MTF(Nyq) = <b>' +
      Sresp(0.5, D.sig, sr).toFixed(2) + '</b>' +
      (D.intOnly ? '' :
        '<br>integrating, same sensor: DQE(0) = <b>' + di(1e-4) +
        '</b>, DQE(\u00bd Nyq) = <b>' + di(0.25) + '</b>  <span class="k">(F = ' +
        Fint.toFixed(2) + ', read-noise term \u03c3_r\u00b2/(\u03b7\u03bb) = ' + rn.toFixed(2) + ')</span>') +
      (D.intOnly ? '<br><span class="k">A single-read CCD has one frame per exposure, so ' +
        '\u03bb here is the <i>total</i> electrons per pixel: set it to 20\u201350 for a ' +
        'realistic comparison.</span>' : '') +
      '<br><span class="k">at \u03bb = ' + lam.toFixed(3) +
      ' e\u207b/px/frame the coincidence factor \u03bb/(e^\u03bb\u22121) is </span><b>' +
      coin.toFixed(3) + '</b>' +
      '<span class="k"> \u2014 the one-pixel model loses 5 % at \u03bb = 0.1, so counting cameras run at a few hundredths; integrating wants \u03bb above ~3 ' +
      'so that read noise is negligible. No single frame rate suits both.</span>'
    );
  }
});

/* ================================================================== */
/* 2. Counting simulator: coincidence loss and a real noisy frame      */
/* ================================================================== */
const NIM = 128;
const OBJ = (function () {
  const r = CX.rng(7), o = new Float64Array(NIM * NIM);
  for (let b = 0; b < 7; b++) {
    const cx = 14 + r() * (NIM - 28), cy = 14 + r() * (NIM - 28);
    const s = 9 + r() * 17, amp = (b % 2 ? -1 : 1) * (0.11 + 0.10 * r());
    for (let y = 0; y < NIM; y++) for (let x = 0; x < NIM; x++) {
      const dx = x - cx, dy = y - cy;
      o[y * NIM + x] += amp * Math.exp(-(dx * dx + dy * dy) / (2 * s * s));
    }
  }
  for (let i = 0; i < o.length; i++) o[i] = CX.clamp(o[i], -0.45, 0.45);
  return o;
})();
const LGRID = (function () {
  const n = 260, o = new Float64Array(n);
  for (let i = 0; i < n; i++) o[i] = Math.pow(10, -3 + 4 * i / (n - 1));   /* 1e-3 .. 10 */
  return o;
})();

CX.widget('w02-count', {
  title: 'Counting mode: coincidence loss, and what a single frame actually looks like',
  caption: 'The left panel is the exact Poisson result: a counting pixel registers an event with ' +
           'probability 1 - exp(-lambda), so the measured count is biased low and the corrected ' +
           'estimate carries extra variance. The middle panel is one simulated read-out frame at ' +
           'your settings - at a sane dose rate it is almost entirely black, which is the whole ' +
           'point of counting. The right panel sums every frame of the exposure over a synthetic ' +
           'specimen and applies the -ln(1-m) correction, so you can see the image emerge from ' +
           'frames that individually contain nothing. Push the exposure rate up or the frame ' +
           'rate down and watch the single frame fill in and the DQE factor collapse.',
  width: 920, height: 440,
  controls: [
    { id: 'rate', label: 'Exposure rate', min: 1, max: 120, step: 1, value: 15,
      unit: 'e\u207b/' + ANG + '\u00b2/s' },
    { id: 'fps',  label: 'Sensor read-out rate', min: 10, max: 1500, step: 10, value: 300, unit: 'fps' },
    { id: 'apx',  label: 'Pixel size', min: 0.3, max: 2.0, step: 0.05, value: 1.00, unit: ANG + '/px' },
    { id: 'dose', label: 'Total dose', min: 10, max: 120, step: 5, value: 40,
      unit: 'e\u207b/' + ANG + '\u00b2' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = v.rate * v.apx * v.apx / v.fps;          /* e-/px/read-out frame */
    const texp = v.dose / v.rate;                        /* s */
    const nf = Math.max(1, Math.round(texp * v.fps));    /* read-out frames */
    const Ntrue = v.dose * v.apx * v.apx;                /* e-/px over the exposure */

    /* ---------------- panel A: the two curves ---------------- */
    const effc = CX.map(LGRID, L => (1 - Math.exp(-L)) / L);
    const dqef = CX.map(LGRID, coinFactor);
    const p = ctx.plot({
      rect: [0, 0, 390, 440], xlim: [1e-3, 10], xlog: true, ylim: [0, 1.06],
      xlabel: '\u03bb  (electrons per pixel per read-out frame)', ylabel: 'fraction retained',
      title: 'Coincidence loss', margin: { l: 58, r: 14, t: 28, b: 48 },
      yfmt: y => y.toFixed(1),
    });
    p.rect(1e-3, 0, 0.1 - 1e-3, 1.06, { fill: T.ac3, alpha: 0.10 });
    p.line(LGRID, effc, { color: T.ac, width: 2.2, label: 'counting efficiency m/\u03bb' });
    p.line(LGRID, dqef, { color: T.ac4, width: 2.2, label: 'DQE factor \u03bb/(e^\u03bb\u22121)' });
    p.vline(0.1, { color: T.ac3, dash: [4, 4] });
    labelAt(p, 0.1, 0.12, '5% single-pixel loss at 0.1', T.ac3, 'right', -5, 0);
    const lamC = CX.clamp(lam, 1.05e-3, 9.5);
    p.vline(lamC, { color: T.ac2, dash: null, width: 1.7 });
    p.points([lamC, lamC], [(1 - Math.exp(-lam)) / lam, coinFactor(lam)],
             { color: T.ac2, size: 4.5 });
    labelAt(p, lamC, 0.50, '\u03bb = ' + lam.toFixed(3), T.ac2,
            lam > 0.1 ? 'right' : 'left', lam > 0.1 ? -6 : 6, 0);
    p.legend({ loc: 'bl' });

    /* ---------------- panel B: one read-out frame ---------------- */
    const r1 = CX.rng(20240501);
    const frame = new Float64Array(NIM * NIM);
    for (let i = 0; i < frame.length; i++) {
      frame[i] = CX.poisson(r1, lam * (1 + OBJ[i])) >= 1 ? 1 : 0;
    }
    let lit = 0;
    for (let i = 0; i < frame.length; i++) lit += frame[i];
    ctx.image([398, 40, 248, 360], frame, NIM, NIM, {
      cmap: 'gray', vmin: 0, vmax: 1, smooth: false,
      title: 'one read-out frame (128\u00b2)',
      xlabel: (100 * lit / frame.length).toFixed(1) + ' % of pixels lit',
    });

    /* ---------------- panel C: the whole exposure, corrected ---------------- */
    const r2 = CX.rng(99173);
    const acc = new Float64Array(NIM * NIM);
    for (let i = 0; i < acc.length; i++) {
      const li = lam * (1 + OBJ[i]);
      const pi = 1 - Math.exp(-li);
      const mu = nf * pi;
      let M;
      if (mu < 25) M = CX.poisson(r2, mu);
      else M = Math.max(0, Math.round(mu + Math.sqrt(mu * (1 - pi)) * CX.gaussian(r2)));
      const mbar = Math.min(M / nf, 1 - 1e-6);
      acc[i] = nf * (-Math.log(1 - mbar));              /* corrected fluence estimate, e-/px */
    }
    ctx.image([654, 40, 248, 360], acc, NIM, NIM, {
      cmap: 'emgray', percentile: 0.005, smooth: false,
      title: 'summed exposure, corrected',
      xlabel: nf + ' frames \u00b7 ' + Ntrue.toFixed(0) + ' e/px total',
    });

    /* ---------------- readout ---------------- */
    const meas = nf * (1 - Math.exp(-lam));
    let s1 = 0, s2 = 0;
    for (let i = 0; i < acc.length; i++) { s1 += acc[i]; s2 += acc[i] * acc[i]; }
    const mean = s1 / acc.length, varr = s2 / acc.length - mean * mean;
    ctx.readout(
      '\u03bb = \u1e0a a\u00b2 / f_read = ' + v.rate + ' \u00d7 ' + v.apx.toFixed(2) + '\u00b2 / ' +
      v.fps + ' = <b>' + lam.toFixed(4) + ' e\u207b/px/frame</b>' +
      ' &nbsp;\u00b7&nbsp; exposure ' + texp.toFixed(2) + ' s \u00b7 <b>' + nf + '</b> read-out frames' +
      '<br>true fluence <b>' + Ntrue.toFixed(1) + ' e\u207b/px</b>' +
      ' &nbsp;\u00b7&nbsp; raw counts <b>' + meas.toFixed(1) + '</b>' +
      ' <span class="k">(' + (100 * (1 - meas / Ntrue)).toFixed(1) + ' % low)</span>' +
      ' &nbsp;\u00b7&nbsp; after \u2212ln(1\u2212m): <b>' + mean.toFixed(1) + ' e\u207b/px</b>' +
      ' <span class="k">(bias removed; the simulated mean also carries the object modulation)</span>' +
      '<br>DQE penalty <b>\u00d7' + coinFactor(lam).toFixed(3) + '</b>' +
      ' &nbsp;\u00b7&nbsp; measured variance/mean = <b>' + (varr / mean).toFixed(2) + '</b>' +
      '<span class="k"> \u2014 for pure Poisson counting this is 1; the excess here is the ' +
      'object contrast plus the coincidence-correction noise, which is exactly e^\u03bb\u22121 ' +
      'over \u03bb = ' + (1 / coinFactor(lam)).toFixed(2) + '\u00d7 the Poisson variance.</span>'
    );
  }
});

/* ================================================================== */
/* 3. Dose, pixels, frames and counts                                  */
/* ================================================================== */
const AGRID = CX.linspace(0.2, 3.0, 220);
const DGRID = (function () {
  const n = 220, o = new Float64Array(n);
  for (let i = 0; i < n; i++) o[i] = Math.pow(10, Math.log10(1) + i / (n - 1) * (Math.log10(300) - 0));
  return o;
})();
const CONTRAST = 0.05;     /* low-frequency image contrast of a protein in ice */

CX.widget('w02-dose', {
  title: 'Dose, pixel size, frames and counts \u2014 the converter',
  caption: 'Left: electrons per pixel per read-out frame as a function of pixel size, for your ' +
           'frame rate and for one fifth and five times it. The green band is the region below ' +
           '0.1 e-/px/frame (single-pixel loss under 5 %); the dot is your setting. Right: signal-to-noise ' +
           'ratio against total dose, per pixel and integrated over one particle, assuming a ' +
           '5 % low-frequency image contrast. Note that the per-pixel SNR of a typical cryo-EM ' +
           'micrograph sits below 1, and that it only rises as the square root of the dose ' +
           'while radiation damage attenuates high-resolution signal exponentially with dose (Chapter 7).',
  width: 920, height: 420,
  controls: [
    { id: 'dose', label: 'Total dose D', min: 5, max: 150, step: 5, value: 40,
      unit: 'e\u207b/' + ANG + '\u00b2' },
    { id: 'apx',  label: 'Pixel size a', min: 0.3, max: 3.0, step: 0.05, value: 1.00,
      unit: ANG + '/px' },
    { id: 'texp', label: 'Exposure time', min: 0.2, max: 10, step: 0.1, value: 2.0, unit: 's' },
    { id: 'fps',  label: 'Sensor read-out rate', min: 10, max: 1500, step: 10, value: 300, unit: 'fps' },
    { id: 'dp',   label: 'Particle diameter', min: 50, max: 500, step: 10, value: 200, unit: ANG },
    { id: 'dqe',  label: 'DQE at the relevant frequency', min: 0.2, max: 1.0, step: 0.05, value: 0.80 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const nf = Math.max(1, Math.round(v.texp * v.fps));
    const lam = v.dose * v.apx * v.apx / nf;
    const Ntot = v.dose * v.apx * v.apx;
    const rate = v.dose / v.texp;

    /* ---------------- panel A: lambda versus pixel size ---------------- */
    const rates = [Math.max(10, v.fps / 5), v.fps, Math.min(2000, v.fps * 5)];
    const cols = [T.ac4, T.ac, T.ac5];
    const curves = rates.map(fr => {
      const n = Math.max(1, Math.round(v.texp * fr));
      return CX.map(AGRID, a => v.dose * a * a / n);
    });
    let lo = Infinity, hi = -Infinity;
    curves.forEach(c => { const mm = CX.minmax(c); lo = Math.min(lo, mm[0]); hi = Math.max(hi, mm[1]); });
    lo = Math.max(1e-5, Math.min(lo, lam) / 4); hi = Math.max(hi, lam, 0.5) * 4;

    const p = ctx.plot({
      rect: [0, 0, 452, 420], xlim: [0.2, 3.0], ylim: [lo, hi], ylog: true,
      xlabel: 'pixel size a (' + ANG + '/px)', ylabel: '\u03bb (e/px/read-out frame)',
      title: 'Are you inside the counting regime?', margin: { l: 66, r: 14, t: 28, b: 48 },
      xfmt: x => x.toFixed(1),
    });
    if (lo < 0.1) p.rect(0.2, lo, 2.8, 0.1 - lo, { fill: T.ac3, alpha: 0.12 });
    p.hline(0.1, { color: T.ac3, dash: [4, 4], width: 1.4 });
    labelAt(p, 2.95, 0.1, '5% single-pixel loss at 0.1', T.ac3, 'right', 0, -10);
    curves.forEach((c, i) => p.line(AGRID, c, {
      color: cols[i], width: i === 1 ? 2.4 : 1.5, dash: i === 1 ? null : [5, 4],
      label: rates[i].toFixed(0) + ' fps',
    }));
    p.points([v.apx], [lam], { color: T.ac2, size: 5.5 });
    labelAt(p, v.apx, lam, '\u03bb = ' + lam.toFixed(3), T.ac2,
            v.apx > 1.8 ? 'right' : 'left', v.apx > 1.8 ? -8 : 8, -12);
    p.legend({ loc: 'tl' });

    /* ---------------- panel B: SNR versus dose ---------------- */
    const npPart = Math.PI * Math.pow(v.dp / (2 * v.apx), 2);     /* pixels in the particle */
    const snrPx = CX.map(DGRID, Dd =>
      Math.max(1e-4, CONTRAST * Math.sqrt(v.dqe * Dd * v.apx * v.apx)));
    const snrPart = CX.map(snrPx, s => s * Math.sqrt(npPart));
    const q = ctx.plot({
      rect: [462, 0, 458, 420], xlim: [1, 300], ylim: [0.01, 1000],
      xlog: true, ylog: true,
      xlabel: 'total dose D (e/' + ANG + '\u00b2)', ylabel: 'signal-to-noise ratio',
      title: 'SNR of one micrograph', margin: { l: 62, r: 14, t: 28, b: 48 },
      xfmt: x => x.toFixed(0),
    });
    q.hline(1, { color: T.tx3, dash: [3, 4] });
    labelAt(q, 1.05, 1, 'SNR = 1', T.tx3, 'left', 0, -10);
    q.line(DGRID, snrPx, { color: T.ac, width: 2.3, label: 'per pixel' });
    q.line(DGRID, snrPart, { color: T.ac3, width: 2.3, label: 'integrated over the particle' });
    q.vline(v.dose, { color: T.ac2, dash: null, width: 1.5 });
    const sPx = CONTRAST * Math.sqrt(v.dqe * v.dose * v.apx * v.apx);
    const sPt = sPx * Math.sqrt(npPart);
    q.points([v.dose, v.dose], [sPx, sPt], { color: T.ac2, size: 4.5 });
    labelAt(q, v.dose, sPt, sPt.toFixed(0), T.ac2, v.dose > 60 ? 'right' : 'left',
            v.dose > 60 ? -8 : 8, -12);
    labelAt(q, v.dose, sPx, sPx.toFixed(2), T.ac2, v.dose > 60 ? 'right' : 'left',
            v.dose > 60 ? -8 : 8, -12);
    q.legend({ loc: 'bl' });

    /* ---------------- readout ---------------- */
    const safe = lam <= 0.1;
    ctx.readout(
      '<b>' + Ntot.toFixed(1) + ' e\u207b/px</b> total (= D a\u00b2) &nbsp;\u00b7&nbsp; ' +
      'exposure rate <b>' + rate.toFixed(1) + ' e\u207b/' + ANG + '\u00b2/s</b> = ' +
      (rate * v.apx * v.apx).toFixed(1) + ' e\u207b/px/s &nbsp;\u00b7&nbsp; <b>' + nf +
      '</b> read-out frames &nbsp;\u00b7&nbsp; \u03bb = <b>' + lam.toFixed(4) +
      ' e\u207b/px/frame</b> ' +
      (safe ? '<span class="k">(single-pixel model loss below 5%; check detector guidance)</span>'
            : '<span class="k">(above the one-pixel limit of 0.1 \u2014 ' +
              (100 * (1 - (1 - Math.exp(-lam)) / lam)).toFixed(1) +
              ' % loss in the one-pixel model and more in a real camera, DQE \u00d7' + coinFactor(lam).toFixed(3) + ')</span>') +
      '<br>Nyquist <b>' + (2 * v.apx).toFixed(2) + ' ' + ANG + '</b> (k = ' +
      (0.5 / v.apx).toFixed(3) + ' /' + ANG + ') &nbsp;\u00b7&nbsp; ' +
      'in counting mode the summed micrograph should have a mean pixel value of about <b>' +
      Ntot.toFixed(0) + ' counts</b>' +
      '<br>SNR per pixel <b>' + sPx.toFixed(2) + '</b> &nbsp;\u00b7&nbsp; particle covers ' +
      npPart.toFixed(0) + ' px &rarr; SNR over the particle <b>' + sPt.toFixed(0) + '</b>' +
      '<span class="k"> (contrast fixed at ' + (100 * CONTRAST).toFixed(0) +
      ' %; at 3 ' + ANG + ' the contrast is nearer 0.1 %, which is why you need ' +
      '10\u2074\u201310\u2075 particles \u2014 Chapter 9).</span>'
    );
  }
});

/* ================================================================== */
/* 4. Animated: a counting sensor filling up, event by event           */
/* ================================================================== */
const NS = 128;                 /* sensor is 128 x 128 physical pixels */
const NFMAX = 400;

/* The specimen: real deposited density if the map asset is present,
   otherwise the synthetic blob field used by the widget above.         */
let SPEC = null;
function specimen() {
  if (SPEC) return SPEC;
  let img = null, src = null, apix = 1.0;
  const vol = (typeof CXV !== 'undefined' && CXV.map) ? CXV.map('apoferritin_overview') : null;
  if (vol) {
    const pr = vol.project(2), n = vol.n;
    img = new Float64Array(NS * NS);
    for (let y = 0; y < NS; y++) {
      const fy = (y + 0.5) * n / NS - 0.5, y0 = Math.floor(fy), ty = fy - y0;
      for (let x = 0; x < NS; x++) {
        const fx = (x + 0.5) * n / NS - 0.5, x0 = Math.floor(fx), tx = fx - x0;
        const xa = CX.clamp(x0, 0, n - 1), xb = CX.clamp(x0 + 1, 0, n - 1);
        const ya = CX.clamp(y0, 0, n - 1), yb = CX.clamp(y0 + 1, 0, n - 1);
        img[y * NS + x] = (1 - tx) * (1 - ty) * pr[ya * n + xa] + tx * (1 - ty) * pr[ya * n + xb] +
                          (1 - tx) * ty * pr[yb * n + xa] + tx * ty * pr[yb * n + xb];
      }
    }
    src = 'apoferritin_overview';
    apix = vol.apix * n / NS;
  } else {
    img = Float64Array.from(OBJ);
    apix = 1.0;
  }
  /* zero mean, then scale so the largest excursion is 1: the contrast slider
     then means exactly 'peak modulation of the incident fluence'.          */
  let mean0 = 0;
  for (let i = 0; i < img.length; i++) mean0 += img[i];
  mean0 /= img.length;
  let peak = 1e-9;
  for (let i = 0; i < img.length; i++) {
    img[i] -= mean0;
    if (Math.abs(img[i]) > peak) peak = Math.abs(img[i]);
  }
  let s2 = 0;
  for (let i = 0; i < img.length; i++) { img[i] /= peak; s2 += img[i] * img[i]; }
  SPEC = { o: img, src: src, apix: apix, norm2: s2 };
  return SPEC;
}

/* incremental accumulation state */
const ACC = { key: '', n: 0, acc: null, frame: null, lost: 0, hist: null, rng: null };
function accReset(key) {
  ACC.key = key; ACC.n = 0;
  ACC.acc = new Float64Array(NS * NS);
  ACC.frame = new Float64Array(NS * NS);
  ACC.lost = 0; ACC.hist = new Float64Array(NFMAX + 1); ACC.hist.fill(NaN);
  ACC.rng = CX.rng(80531);
}
function addFrames(k, lamPx, coin) {
  const r = ACC.rng, acc = ACC.acc, fr = ACC.frame;
  for (let f = 0; f < k; f++) {
    let lost = 0;
    for (let i = 0; i < acc.length; i++) {
      const c = CX.poisson(r, lamPx[i]);
      const rec = coin ? (c >= 1 ? 1 : 0) : c;
      if (c > 1) lost += c - 1;
      acc[i] += rec; fr[i] = rec;
    }
    ACC.lost = lost;
    ACC.n++;
  }
}
function jumpTo(n, lamPx, coin) {
  const r = ACC.rng, acc = ACC.acc, fr = ACC.frame;
  for (let i = 0; i < acc.length; i++) {
    const L = lamPx[i];
    if (coin) {
      const p = 1 - Math.exp(-L), mu = n * p;
      acc[i] = mu < 25 ? CX.poisson(r, mu)
                       : Math.max(0, Math.round(mu + Math.sqrt(mu * (1 - p)) * CX.gaussian(r)));
    } else {
      const mu = n * L;
      acc[i] = mu < 25 ? CX.poisson(r, mu)
                       : Math.max(0, Math.round(mu + Math.sqrt(mu) * CX.gaussian(r)));
    }
    const c = CX.poisson(r, L);
    fr[i] = coin ? (c >= 1 ? 1 : 0) : c;
  }
  ACC.n = n;
}

CX.widget('w02-fill', {
  title: 'Animated: a counting detector filling up',
  caption: 'Press play and watch the exposure accumulate one read-out frame at a time on a ' +
           '128 x 128 patch of sensor. The left panel is the frame the sensor just read out: ' +
           'at a sane dose rate it is a scatter of isolated single events and shows you ' +
           'nothing. The middle panel is their running sum, and the structure appears out of ' +
           'nothing at all somewhere around a few electrons per pixel. The right panel traces ' +
           'the measured matched-filter SNR against the square-root law. Switch coincidence ' +
           'loss on and the sensor can only report one event per pixel per frame: the counts ' +
           'bend away from the true fluence and the SNR trace drops onto the lower curve. ' +
           'Pause at any point and drag the frame slider to step through by hand. The ' +
           'modulation is set well above the few per cent a real protein in ice gives, so ' +
           'that one 128-pixel patch is enough to see something: wind the contrast down to ' +
           '0.05 and watch the particle disappear into the noise for good. That is the real ' +
           'situation, and it is why single-particle analysis averages.',
  hint: 'press play',
  width: 920, height: 356,
  controls: [
    { id: 'go',    label: 'Play', type: 'play', value: false },
    { id: 'frame', label: 'Read-out frame', min: 0, max: NFMAX, step: 1, value: 150 },
    { id: 'rate',  label: 'Exposure rate', min: 1, max: 120, step: 1, value: 15,
      unit: 'e\u207b/' + ANG + '\u00b2/s' },
    { id: 'fps',   label: 'Sensor read-out rate', min: 10, max: 1500, step: 10, value: 300, unit: 'fps' },
    { id: 'con',   label: 'Image contrast', min: 0.02, max: 0.40, step: 0.01, value: 0.30 },
    { id: 'coin',  label: 'Coincidence loss (one count per pixel per frame)', type: 'check', value: false },
    { id: 'lp',    label: 'Low-pass the summed image to 20 ' + ANG + ' (as the viewer does)',
      type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), S = specimen();
    const nf = Math.round(CXV.timeline(v, ctx, { play: 'go', pos: 'frame', max: NFMAX, period: 14 }));
    const apix = S.apix;
    const lam = v.rate * apix * apix / v.fps;        /* e-/px/read-out frame */
    const coin = !!v.coin;
    const key = [v.rate, v.fps, v.con, coin ? 1 : 0].join('|');

    if (ACC.key !== key || nf < ACC.n) accReset(key);
    if (nf > ACC.n) {
      const lamPx = new Float64Array(NS * NS);
      for (let i = 0; i < lamPx.length; i++) lamPx[i] = Math.max(0, lam * (1 + v.con * S.o[i]));
      if (nf - ACC.n <= 12) addFrames(nf - ACC.n, lamPx, coin); else jumpTo(nf, lamPx, coin);
    }

    /* ---------- measured matched-filter SNR of the accumulated image ---------- */
    const acc = ACC.acc, o = S.o, M = acc.length;
    let sa = 0, so = 0;
    for (let i = 0; i < M; i++) { sa += acc[i]; so += acc[i] * o[i]; }
    const mean = sa / M, amp = so / S.norm2;
    let res = 0;
    for (let i = 0; i < M; i++) { const d = acc[i] - mean - amp * o[i]; res += d * d; }
    const sig = Math.sqrt(res / Math.max(1, M - 2));
    const snrMeas = (nf > 0 && sig > 0) ? Math.abs(amp) * Math.sqrt(S.norm2) / sig : 0;
    if (nf >= 0 && nf <= NFMAX) ACC.hist[nf] = snrMeas;

    /* ---------- panel A: the frame just read out ---------- */
    let lit = 0;
    for (let i = 0; i < M; i++) if (ACC.frame[i] > 0) lit++;
    ctx.image([4, 10, 246, 346], ACC.frame, NS, NS, {
      cmap: 'gray', vmin: 0, vmax: 1, smooth: false,
      title: 'frame ' + nf + ' as read out',
      xlabel: nf === 0 ? 'press play, or drag the frame slider'
                       : lit + ' pixels lit (' + (100 * lit / M).toFixed(1) + ' %)'
                         + (coin ? ', ' + ACC.lost + ' lost to coincidence' : ''),
    });
    /* ---------- panel B: the running sum ---------- */
    let shown = acc;
    if (v.lp && nf > 0 && typeof CXV !== 'undefined' && CXV.lowpass2) {
      shown = CXV.lowpass2(acc, NS, apix, 20, { soft: 0.2 });
    }
    ctx.image([252, 10, 246, 346], shown, NS, NS, {
      cmap: 'emgray', percentile: 0.004, smooth: false,
      title: 'sum of ' + nf + ' frames' + (nf === 0 ? '' : v.lp ? ', low-passed' : ', raw'),
      xlabel: (nf * lam).toFixed(2) + ' e/px = ' + (nf * lam / (apix * apix)).toFixed(2) +
              ' e/' + ANG + '^2',
    });

    /* ---------- panel C: SNR against the square-root law ---------- */
    const normC = v.con * Math.sqrt(S.norm2);
    const cf = coinFactor(lam);
    const fg = CX.linspace(1, NFMAX, 160);
    const ideal = CX.map(fg, n => normC * Math.sqrt(n * lam));
    const withC = CX.map(fg, n => normC * Math.sqrt(n * lam * cf));
    const yhi = Math.max(ideal[ideal.length - 1], 1) * 1.28;
    const p = ctx.plot({
      rect: [506, 2, 414, 354], xlim: [0, NFMAX], ylim: [0, yhi],
      xlabel: 'read-out frames accumulated', ylabel: 'matched-filter SNR of the image',
      title: 'Signal emerging from the noise', margin: { l: 60, r: 16, t: 26, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    p.line(fg, ideal, { color: T.ac3, width: 1.8, dash: [6, 4], label: 'ideal counting \u221a(n\u03bb)' });
    if (coin) p.line(fg, withC, { color: T.ac4, width: 1.8, dash: [3, 4],
                                  label: 'with coincidence loss' });
    const hx = [], hy = [];
    for (let i = 0; i <= Math.min(nf, NFMAX); i++) {
      if (Number.isFinite(ACC.hist[i])) { hx.push(i); hy.push(ACC.hist[i]); }
    }
    if (hx.length > 1) p.line(hx, hy, { color: T.ac, width: 2.0, label: 'measured' });
    if (nf > 0) p.points([nf], [snrMeas], { color: T.ac2, size: 5 });
    p.hline(5, { color: T.tx3, dash: [2, 5] });
    labelAt(p, NFMAX * 0.98, 5, 'SNR = 5', T.tx3, 'right', 0, -10);
    p.legend({ loc: 'tl' });

    /* ---------- readout ---------- */
    const trueN = nf * lam, recN = nf * (coin ? 1 - Math.exp(-lam) : lam);
    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' e\u207b/px/frame</b> ' +
      '<span class="k">(' + v.rate + ' e\u207b/' + ANG + '\u00b2/s \u00d7 (' + apix.toFixed(2) +
      ' ' + ANG + '/px)\u00b2 / ' + v.fps + ' fps)</span> &nbsp;\u00b7&nbsp; frame <b>' + nf +
      '</b> of ' + NFMAX + ' = <b>' + (nf / v.fps).toFixed(3) + ' s</b> of exposure<br>' +
      'true fluence <b>' + trueN.toFixed(2) + ' e\u207b/px</b> \u00b7 recorded <b>' +
      recN.toFixed(2) + '</b> ' +
      (coin ? '<span class="k">(' +
              (100 * (1 - recN / Math.max(trueN, 1e-9))).toFixed(1) +
              ' % lost; DQE penalty \u00d7' + cf.toFixed(3) + ')</span>'
            : '<span class="k">(ideal counting: every event reported)</span>') +
      ' &nbsp;\u00b7&nbsp; measured SNR <b>' + snrMeas.toFixed(1) +
      '</b> <span class="k">vs predicted ' +
      (normC * Math.sqrt(trueN * (coin ? cf : 1))).toFixed(1) + '</span><br>' +
      '<span class="k">image modulation set to \u00b1' + (100 * v.con).toFixed(0) +
      ' % of the mean; a real protein in ice gives nearer 5 % at low frequency and far less ' +
      'at high frequency, which is why one exposure is never enough. ' +
      (S.src ? CXV.provenance(S.src) + '; projected along z and resampled so that 1 pixel = ' +
               apix.toFixed(2) + ' ' + ANG + '.'
             : 'Density asset unavailable, so the specimen here is a synthetic blob field.') +
      '</span>'
    );
  }
});

})();
