/* Primer P7 - Single particles: interactives.
   Each CX.widget(...) below fills the <div id="wp07-..."> of the same name in index.html.
   All pictures are computed from deposited density (TRPV1, EMD-65644; apoferritin, EMD-68809):
   projections, noise, alignment, classification, reconstruction and FSC are run on the data shown. */
(function () {
"use strict";
const S = CXS, TAU = S.TAU;
const N = 64, NN = N * N;
const TRP = CXV.map('trpv1_overview');          /* 64 x 64 x 64 voxels, 1.635 A per voxel */
const APIX = TRP ? TRP.apix : 1.635;

/* ---------------------------------------------------------------- helpers */
/* fill `out` with independent standard-normal numbers (Box-Muller, both outputs used) */
function gfill(r, out) {
  for (let i = 0; i < out.length; i += 2) {
    let u = 0; while (u === 0) u = r();
    const m = Math.sqrt(-2 * Math.log(u)), a = TAU * r();
    out[i] = m * Math.cos(a); if (i + 1 < out.length) out[i + 1] = m * Math.sin(a);
  }
  return out;
}
/* turn an n x n image by `deg` about its centre (clockwise on screen), bilinear, zero outside */
function rot(src, n, deg, out) {
  const h = (n - 1) / 2, a = deg * Math.PI / 180, c = Math.cos(a), s = Math.sin(a);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const u = x - h, v = y - h, xs = c * u + s * v + h, ys = -s * u + c * v + h;
    let val = 0;
    if (xs >= 0 && ys >= 0 && xs < n - 1 && ys < n - 1) {
      const x0 = xs | 0, y0 = ys | 0, fx = xs - x0, fy = ys - y0, p = y0 * n + x0;
      val = (1 - fy) * ((1 - fx) * src[p] + fx * src[p + 1]) + fy * ((1 - fx) * src[p + n] + fx * src[p + n + 1]);
    }
    out[y * n + x] = val;
  }
  return out;
}
/* 2 x 2 box average */
function bin2(src, n) {
  const m = n >> 1, o = new Float32Array(m * m);
  for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
    const p = 2 * y * n + 2 * x;
    o[y * m + x] = (src[p] + src[p + 1] + src[p + n] + src[p + n + 1]) / 4;
  }
  return o;
}
function meanSd(a) {
  let mu = 0; for (let i = 0; i < a.length; i++) mu += a[i]; mu /= a.length;
  let q = 0; for (let i = 0; i < a.length; i++) q += (a[i] - mu) * (a[i] - mu);
  return [mu, Math.sqrt(q / a.length)];
}
/* copy scaled to zero mean and unit standard deviation */
function unit(a) {
  const ms = meanSd(a), o = new Float32Array(a.length), sd = ms[1] || 1;
  for (let i = 0; i < a.length; i++) o[i] = (a[i] - ms[0]) / sd;
  return o;
}
/* correlation coefficient of two images */
function corr(a, b) {
  let ma = 0, mb = 0; for (let i = 0; i < a.length; i++) { ma += a[i]; mb += b[i]; } ma /= a.length; mb /= a.length;
  let ab = 0, aa = 0, bb = 0;
  for (let i = 0; i < a.length; i++) { const x = a[i] - ma, y = b[i] - mb; ab += x * y; aa += x * x; bb += y * y; }
  return ab / (Math.sqrt(aa * bb) || 1);
}
function noMap(g) { S.text(g, 'density map not loaded', 30, 40, { color: CX.theme().ac4 }); }
const fmtInt = x => Math.round(x).toLocaleString('en-US');

/* ====================================================================== */
/* 1. A micrograph: many copies, random orientations, very little signal   */
/* ====================================================================== */
(function () {
  const F = 256, FF = F * F, PB = 32, PX = 2 * APIX;                 /* field of 256 pixels of 3.27 A */
  const SIG = CX.PH.sigma(300e3), BENV = 100, DV = 3.38; // chapter 4, Example 4.1: 7.92 - 4.54 V
  const ICE_NM = 40, COH = Math.exp(-ICE_NM / 350);                   /* electrons that cross the ice without losing energy carry the image */
  const VMOL = 240e3 * 1.66054 / 1.35; // chosen mass (Da) * Da in 1e-24 g / protein density (g/cm³) -> Å³
  const DIRS = [[0, 0], [0, 90], [45, 90], [20, 35], [60, 55], [10, 70], [80, 120], [40, 145], [70, 20], [25, 105]];
  let pool = null, field = null, fieldSeed = -1, out = null, outKey = '';

  /* ten viewing directions, as maps of phase shift (radians) on 32 x 32 pixels */
  function getPool() {
    if (pool) return pool;
    let tot = 0; for (let i = 0; i < TRP.data.length; i++) tot += TRP.data[i];
    const toRad = SIG * DV * VMOL / tot / (APIX * APIX);              /* projected density -> thickness (A) -> phase */
    pool = DIRS.map(a => { const p = bin2(TRP.rotproj(a[0], a[1], 0), N); for (let i = 0; i < p.length; i++) p[i] *= toRad; return p; });
    return pool;
  }
  function build(seed) {
    const P = getPool(), r = CX.rng(4100 + seed * 97), parts = [], ph = new Float64Array(FF);
    let guard = 0;
    while (parts.length < 22 && guard++ < 5000) {
      const x0 = Math.round(8 + r() * (F - 16 - PB)), y0 = Math.round(8 + r() * (F - 16 - PB));
      if (parts.some(q => Math.hypot(q.x0 - x0, q.y0 - y0) < 37)) continue;
      const im = rot(P[Math.floor(r() * P.length)], PB, r() * 360, new Float32Array(PB * PB));
      for (let y = 0; y < PB; y++) for (let x = 0; x < PB; x++) ph[(y0 + y) * F + x0 + x] += im[y * PB + x];
      const neg = new Float32Array(PB * PB); for (let i = 0; i < neg.length; i++) neg[i] = -im[i];
      parts.push({ x0: x0, y0: y0, neg: neg });
    }
    for (let i = 0; i < FF; i++) ph[i] *= COH;
    return { parts: parts, phase: ph };
  }
  /* weak-phase image: contrast = 2 x phase, filtered by the CTF; then counting statistics */
  function render(seed, df, dose, lp) {
    const key = [seed, df, dose, lp].join('|'); if (key === outKey) return out;
    const dk = 1 / (F * PX), lam = dose * PX * PX;
    const options = { defocus: df, bfactor: BENV };
    const ideal = CXV.expose(field.phase, F, PX, options);
    const cnt = CXV.expose(field.phase, F, PX, { defocus: df, bfactor: BENV, dose: dose, rng: CX.rng(771 + seed * 13) });
    let cmax = 0;
    /* typical change a molecule makes: root-mean-square contrast inside the boxes that hold one */
    field.parts.forEach(p => { for (let y = 0; y < PB; y++) for (let x = 0; x < PB; x++) { const a = ideal[(p.y0 + y) * F + p.x0 + x] - 1; cmax += a * a; } });
    cmax = Math.sqrt(cmax / (field.parts.length * PB * PB));
    let show = cnt;
    if (lp) {                                         /* Gaussian low-pass, half amplitude at 1/20 A */
      const a = Float64Array.from(cnt), b = new Float64Array(FF), q = Math.LN2 * 400;
      CX.fft2(a, b, F, false);
      for (let y = 0; y < F; y++) {
        const fy = y > F / 2 ? y - F : y;
        for (let x = 0; x < F; x++) {
          const fx = x > F / 2 ? x - F : x, w = Math.exp(-q * (fx * fx + fy * fy) * dk * dk), p = y * F + x;
          a[p] *= w; b[p] *= w;
        }
      }
      CX.fft2(a, b, F, true); show = Float32Array.from(a);
    }
    const ms = meanSd(show);
    out = { img: show, lo: ms[0] - 3.5 * ms[1], hi: ms[0] + 3.5 * ms[1], lam: lam, cmax: cmax };
    outKey = key; return out;
  }
  /* side view of the ice film: the same shape in many orientations, and the shadow each casts */
  const GLYPH = [[-0.5, -1], [0.5, -1], [0.5, -0.1], [1, 0.15], [1, 1], [-1, 1], [-1, 0.15], [-0.5, -0.1]];
  const ICE = (function () { const r = CX.rng(31), a = []; for (let i = 0; i < 7; i++) a.push({ ang: r() * TAU, dy: (r() * 2 - 1) * 8, flat: 0.45 + 0.55 * r() }); return a; })();
  function drawIce(g, T, x, y, w) {
    S.text(g, 'Seen from the side: one shape, frozen in every orientation', x, y, { size: 12.5, color: T.tx2 });
    const fy = y + 68, fh = 56, dy = y + 160, mw = w - 112;                /* molecules on the left, labels in a column on the right */
    for (let i = 0; i < 7; i++) S.arrow(g, x + 20 + i * (mw - 40) / 6, y + 18, x + 20 + i * (mw - 40) / 6, y + 34, { color: T.ac, width: 1.2, head: 6, alpha: 0.85 });
    S.text(g, 'electron beam', x + mw + 12, y + 26, { size: 11.5, color: T.ac });
    S.rrect(g, x, fy - fh / 2, mw, fh, 6, { fill: S.rgba(T.ac, 0.1), color: S.rgba(T.ac, 0.5) });
    S.text(g, 'ice film, about\n' + ICE_NM + ' nm thick', x + mw + 12, fy, { size: 11.5, color: T.tx2 });
    S.line(g, x, dy, x + mw, dy, { color: T.tx3, width: 2 });
    S.text(g, 'detector', x + mw + 12, dy - 2, { size: 11.5, color: T.tx2 });
    S.text(g, 'each molecule casts a different shadow', x + mw / 2, dy + 16, { size: 11.5, color: T.ac2, align: 'center' });
    ICE.forEach((p, i) => {
      const cx = x + 20 + i * (mw - 40) / 6, cy = fy + p.dy, c = Math.cos(p.ang), s = Math.sin(p.ang), R = 12;
      const pts = GLYPH.map(q => [cx + R * (q[0] * c - q[1] * s * p.flat), cy + R * (q[0] * s + q[1] * c * p.flat)]);
      let lo = Infinity, hi = -Infinity; pts.forEach(q => { lo = Math.min(lo, q[0]); hi = Math.max(hi, q[0]); });
      [lo, hi].forEach(xx => S.line(g, xx, fy + fh / 2 + 3, xx, dy - 8, { color: T.ac2, width: 1, dash: [2, 4], alpha: 0.55 }));
      S.path(g, pts, { close: true, fill: S.rgba(T.ac2, 0.4), color: T.ac2, width: 1.3 });
      S.line(g, lo, dy - 4, hi, dy - 4, { color: T.ac2, width: 5, cap: 'butt' });
    });
  }

  CX.widget('wp07-micrograph', {
    primary: ['df', 'show', 'again'],
    title: 'A micrograph of single particles',
    caption: 'A simulated exposure of TRPV1 molecules lying in random orientations in a film of ice. The picture holds about twenty of them. ' +
             'Can you find them? Tick the box to check. Then increase the defocus and watch them appear, and lower the dose and watch them sink into the noise.',
    width: 880, height: 470,
    controls: [
      { id: 'dose', label: 'Electron dose', min: 2, max: 80, step: 2, value: 40, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'df', label: 'Defocus (underfocus)', min: 0.2, max: 4, step: 0.1, value: 0.5, unit: '\u00b5m' },
      { id: 'lp', type: 'check', label: 'Low-pass filter the picture to 20 \u00c5', value: false },
      { id: 'show', type: 'check', label: 'Show where the molecules are', value: false },
      { id: 'again', type: 'button', label: 'New field' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      if (!field || v.again !== fieldSeed) { fieldSeed = v.again; field = build(fieldSeed); outKey = ''; }
      const o = render(fieldSeed, v.df, v.dose, v.lp);
      const pa = api.image([8, 4, 452, 462], o.img, F, F, { cmap: 'gray', vmin: o.lo, vmax: o.hi,
        title: 'What the detector recorded (' + (F * PX / 10).toFixed(0) + ' nm across)' });
      const sc = pa.side / F, barL = 200 / PX * sc, bx0 = pa.x + pa.side - barL - 16, by0 = pa.y + pa.side - 16;
      S.rrect(g, bx0 - 8, by0 - 24, barL + 16, 32, 4, { fill: 'rgba(0,0,0,0.62)' });                        /* scale bar on a dark plate */
      S.line(g, bx0, by0, bx0 + barL, by0, { color: '#fff', width: 3, cap: 'butt' });
      S.text(g, '20 nm', bx0 + barL / 2, by0 - 12, { size: 11.5, color: '#fff', align: 'center' });
      if (v.show) field.parts.forEach((p, i) => {
        const cx = pa.x + (p.x0 + 16) * sc, cy = pa.y + (p.y0 + 16) * sc;
        S.circle(g, cx, cy, 17 * sc, { color: T.ac3, width: 1.6 });
        if (i < 4) S.text(g, String(i + 1), cx + 17 * sc * 0.72, cy - 17 * sc * 0.72 - 6, { size: 12, bold: true, color: T.ac3, align: 'center', box: true });
      });
      /* four particles, clean and as recorded */
      const tx0 = 476, tw = 91, gap = 10, crop = new Float32Array(PB * PB);
      S.text(g, 'Four of the molecules, without noise', tx0, 13, { size: 12.5, color: T.tx2 });
      S.text(g, 'The same four, cut from the picture', tx0, 137, { size: 12.5, color: T.tx2 });
      for (let i = 0; i < 4; i++) {
        const p = field.parts[i], x = tx0 + i * (tw + gap);
        api.image([x, 24, tw, tw], p.neg, PB, PB, { cmap: 'gray' });
        for (let yy = 0; yy < PB; yy++) for (let xx = 0; xx < PB; xx++) crop[yy * PB + xx] = o.img[(p.y0 + yy) * F + p.x0 + xx];
        api.image([x, 148, tw, tw], crop, PB, PB, { cmap: 'gray', vmin: o.lo, vmax: o.hi });
        S.text(g, String(i + 1), x + 9, 34, { size: 12, bold: true, color: T.ac3, align: 'center', box: true });
      }
      drawIce(g, T, tx0, 268, 394);
      const noise = 100 / Math.sqrt(o.lam);
      api.readout('<span class="k">dose</span> <b>' + v.dose + ' e\u207b/\u00c5\u00b2</b> = <b>' + o.lam.toFixed(0) + '</b> electrons per ' + PX.toFixed(2) +
        ' \u00c5 pixel \u00b7 <span class="k">counting noise in each pixel</span> <b>\u00b1' + noise.toFixed(1) + ' %</b> \u00b7 <span class="k">typical change a molecule makes to a pixel</span> <b>\u00b1' +
        (o.cmax * 100).toFixed(1) + ' %</b>' + (v.lp ? ' \u00b7 filtered to 20 \u00c5 for display' : '') +
        '<br>The pixels shown are coarse. In a 1 \u00c5 pixel of a real detector the same dose gives only ' + v.dose + ' electrons and a noise of <b>\u00b1' + (100 / Math.sqrt(v.dose)).toFixed(0) + ' %</b>.' +
        '<br>Chosen model: 240 kDa of ordered protein, 40 nm of ice, 300 kV, C<sub>s</sub> 2.7 mm, amplitude contrast 0.07 and envelope B = 100 Å². The mass scale is not the mass of the full deposited fusion construct. ' +
        'Protein density 1.35 g/cm³ gives 1.23 Å³/Da; excess potential 7.92 − 4.54 = 3.38 V (chapter 4). The ice attenuates contrast by exp(−40/350) = 0.892. ' +
        'Shared weak-phase CTF model and Poisson counting statistics; ice texture, detergent, drift and damage are omitted.' +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 2. Averaging beats noise                                               */
/* ====================================================================== */
(function () {
  const NS = []; for (let k = 0; k <= 24; k++) { const n = Math.round(Math.pow(10, k / 8)); if (!NS.length || n > NS[NS.length - 1]) NS.push(n); }
  const KMAX = NS.length - 1;
  let clean = null, sums = [], first = null, rnd = null, seed = -1;
  const tmp = new Float32Array(NN), avg = new Float32Array(NN), one = new Float32Array(NN);
  function reset(s) { seed = s; rnd = CX.rng(2024 + s * 7); sums = []; first = null; }
  /* running sum of the noise in the first NS[k] images */
  function sumFor(k) {
    while (sums.length <= k) {
      const j = sums.length, sacc = j ? Float32Array.from(sums[j - 1]) : new Float32Array(NN), dN = NS[j] - (j ? NS[j - 1] : 0);
      if (dN <= 12) for (let q = 0; q < dN; q++) { gfill(rnd, tmp); if (!first) first = Float32Array.from(tmp); for (let i = 0; i < NN; i++) sacc[i] += tmp[i]; }
      else { gfill(rnd, tmp); const f = Math.sqrt(dN); for (let i = 0; i < NN; i++) sacc[i] += f * tmp[i]; }   /* the sum of dN Gaussian images is one Gaussian image, sqrt(dN) times stronger */
      sums.push(sacc);
    }
    return sums[k];
  }
  const XL = CX.linspace(0, 3, 40).map(x => Math.pow(10, x));

  CX.widget('wp07-average', {
    primary: ['k', 'go', 'again'],
    title: 'Averaging beats noise', animate: true,
    caption: 'Every image is the same view of TRPV1 plus fresh noise. Watch the middle panel as more images are averaged, and watch the ' +
             'measured signal-to-noise ratio climb the square-root line. Untick \u201cKeep adding\u201d to move the slider yourself, and try a noisier image.',
    width: 880, height: 330,
    controls: [
      { id: 'k', label: 'Images averaged', min: 0, max: KMAX, step: 1, value: 0, fmt: k => String(NS[Math.round(k)]) },
      { id: 'snr', type: 'select', label: 'Noise in each image', value: 0.3, options: [[1, 'mild: signal-to-noise 1'], [0.3, 'typical: 0.3'], [0.1, 'severe: 0.1']] },
      { id: 'go', type: 'play', label: 'Keep adding images', value: true },
      { id: 'again', type: 'button', label: 'New noise' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      if (!clean) clean = unit(TRP.rotproj(0, 90, 0));
      if (v.again !== seed) reset(v.again);
      if (v.go) { const u = (v.t % 13) / 13, kk = Math.min(KMAX, Math.floor(u * (KMAX + 7))); if (kk !== v.k) api.set('k', kk); }
      const k = CX.clamp(Math.round(v.k), 0, KMAX), n = NS[k], sm = sumFor(k), sig = 1 / v.snr;
      for (let i = 0; i < NN; i++) { avg[i] = clean[i] + sig * sm[i] / n; one[i] = clean[i] + sig * first[i]; }
      const W = 204, y0 = 6, Hh = 250;
      api.image([8, y0, W, Hh], one, N, N, { cmap: 'gray', title: 'One image', xlabel: 'signal-to-noise ' + v.snr });
      api.image([8 + W + 6, y0, W, Hh], avg, N, N, { cmap: 'gray', title: 'Average of ' + n + (n > 1 ? ' images' : ' image'), xlabel: 'aligned, then added pixel by pixel' });
      api.image([8 + 2 * (W + 6), y0, W, Hh], clean, N, N, { cmap: 'gray', title: 'Without any noise', xlabel: 'what we are trying to recover' });
      /* measured signal-to-noise of each average so far: spread of the signal / spread of what is left over */
      const p = api.plot({ rect: [634, 0, 246, 262], xlim: [0.8, 1400], ylim: [0.05, 50], xlog: true, ylog: true, xlabel: 'images averaged', xticks: [1, 10, 100, 1000],
        ylabel: 'signal-to-noise ratio', title: 'Grows as \u221aN', margin: { l: 56, r: 10, b: 42 } });
      p.line(XL, CX.map(XL, x => v.snr * Math.sqrt(x)), { color: T.tx3, dash: [5, 4], width: 1.4 });
      const xs = [], ys = [];
      for (let j = 0; j <= k; j++) {
        const sj = sums[j]; let q = 0; for (let i = 0; i < NN; i++) q += sj[i] * sj[i];
        xs.push(NS[j]); ys.push(1 / (sig * Math.sqrt(q / NN) / NS[j]));
      }
      p.points(xs, ys, { color: T.ac2, size: 2.6 });
      p.points([xs[k]], [ys[k]], { color: T.ac3, size: 5 });
      p.ann(1.3, 28, 'dashed: \u221aN law', { color: T.tx3 });
      S.text(g, 'Each extra factor of 4 in the number of images doubles the signal-to-noise ratio.', 8, 288, { size: 12, color: T.tx2 });
      S.text(g, 'A 100-fold gain needs 10 000 images. The gain never stops, but it gets slower and slower.', 8, 308, { size: 12, color: T.tx2 });
      api.readout('<span class="k">images averaged</span> <b>' + n + '</b> \u00b7 <span class="k">signal-to-noise ratio, measured</span> <b>' + ys[k].toFixed(2) +
        '</b> \u00b7 <span class="k">predicted, ' + v.snr + ' \u00d7 \u221a' + n + '</span> <b>' + (v.snr * Math.sqrt(n)).toFixed(2) + '</b>' +
        ' \u00b7 <span class="k">match with the noise-free picture</span> <b>' + (corr(avg, clean) * 100).toFixed(0) + ' %</b>' +
        '<br>Signal-to-noise ratio here means the spread of the true picture divided by the spread of the noise left in the average.' +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 3. Aligning one particle: shift, turn, score                           */
/* ====================================================================== */
(function () {
  const NROT = 120, STEP = 360 / NROT, SC = 6.4, CROP = 16, CW = 2 * CROP + 1, PXA = 2 * APIX, HB = N / 2, DEG = Math.PI / 180;   /* pixels of 3.27 A */
  let raw = null, ref = null, part = null, partShow = null, pRe = null, pIm = null, key = '', truth = null;
  let dx = 0, dy = 0, grab = null, bestUser = -1, curve = null, ccCache = {}, sweep = null, found = null;
  const q = new Float32Array(NN), qr = new Float64Array(NN), qi = new Float64Array(NN), land = new Float32Array(CW * CW);
  let cvKey = '', cvRef = null, cvPart = null;

  function setup(seed, snr) {
    key = seed + '|' + snr;
    if (!ref) {
      raw = bin2(TRP.rotproj(0, 90, 0), N);                              /* 32 x 32, placed in the middle of a 64 x 64 box */
      const pad = new Float32Array(NN);
      for (let y = 0; y < HB; y++) for (let x = 0; x < HB; x++) pad[(y + HB / 2) * N + x + HB / 2] = raw[y * HB + x];
      ref = unit(pad);
    }
    const r = CX.rng(555 + seed * 29), sx = Math.round((r() * 2 - 1) * 9), sy = Math.round((r() * 2 - 1) * 9), beta = Math.round((r() * 2 - 1) * 55) * 3;
    const sh = new Float32Array(NN), cl = new Float32Array(NN), nz = new Float32Array(NN);
    for (let y = 0; y < HB; y++) for (let x = 0; x < HB; x++) sh[(y + HB / 2 + sy) * N + x + HB / 2 + sx] = raw[y * HB + x];
    rot(sh, N, beta, cl); gfill(r, nz);
    const u = unit(cl);
    for (let i = 0; i < NN; i++) u[i] += nz[i] / snr;
    part = unit(u); pRe = Float64Array.from(part); pIm = new Float64Array(NN); CX.fft2(pRe, pIm, N, false);
    truth = { rot: -beta, dx: -sx, dy: -sy, peak: snr / Math.sqrt(1 + snr * snr) };
    /* the overlay is blurred slightly for the eye (a Gaussian about 4 A wide); the score uses the image as recorded */
    partShow = snr > 1 ? part : unit(CXV.lowpass2(part, N, PXA, 2 * PXA, { bfactor: 1400 }));
    dx = 0; dy = 0; bestUser = -1; curve = new Float32Array(NROT).fill(NaN); ccCache = {}; sweep = null; found = null; cvKey = '';
  }
  /* Score for every shift at one rotation, by Fourier transform. Turning the particle by an angle is the same as turning
     the reference the other way, so it is the smooth reference that is resampled and the noisy image is left untouched. */
  function ccAt(idx) {
    if (ccCache[idx]) return ccCache[idx];
    const th = idx * STEP - 180, rr = unit(rot(ref, N, -th, q));
    for (let i = 0; i < NN; i++) { qr[i] = rr[i]; qi[i] = 0; }
    CX.fft2(qr, qi, N, false);
    for (let i = 0; i < NN; i++) { const a = qr[i] * pRe[i] + qi[i] * pIm[i], b = qi[i] * pRe[i] - qr[i] * pIm[i]; qr[i] = a; qi[i] = b; }
    CX.fft2(qr, qi, N, true);                                            /* qr[e] = sum over pixels of particle(p) x turned reference(p + e) */
    const m = new Float32Array(NN); let mx = -2, am = 0;
    for (let i = 0; i < NN; i++) { m[i] = qr[i] / NN; if (m[i] > mx) { mx = m[i]; am = i; } }
    let ex = am % N, ey = (am / N) | 0; if (ex > N / 2) ex -= N; if (ey > N / 2) ey -= N;
    const c = Math.cos(th * DEG), s = Math.sin(th * DEG);
    curve[idx] = mx;
    return (ccCache[idx] = { m: m, max: mx, c: c, s: s, bx: c * ex - s * ey, by: s * ex + c * ey });   /* the shift, turned back into the frame of the screen */
  }
  const at = (m, x, y) => m[((y % N + N) % N) * N + ((x % N + N) % N)];
  /* score of the pose drawn on the screen: the particle turned, then shifted by (x, y) */
  function scoreOf(cc, x, y) {
    const ex = cc.c * x + cc.s * y, ey = -cc.s * x + cc.c * y, x0 = Math.floor(ex), y0 = Math.floor(ey), fx = ex - x0, fy = ey - y0;
    return (1 - fy) * ((1 - fx) * at(cc.m, x0, y0) + fx * at(cc.m, x0 + 1, y0)) + fy * ((1 - fx) * at(cc.m, x0, y0 + 1) + fx * at(cc.m, x0 + 1, y0 + 1));
  }
  function tint(data, lo, hi, color, amax) {
    const cv = document.createElement('canvas'); cv.width = N; cv.height = N;
    const c = cv.getContext('2d'), im = c.createImageData(N, N), d = im.data, col = S.rgb(color);
    for (let i = 0; i < NN; i++) {
      const a = CX.clamp((data[i] - lo) / (hi - lo), 0, 1), p = i * 4;
      d[p] = col[0]; d[p + 1] = col[1]; d[p + 2] = col[2]; d[p + 3] = Math.round(255 * amax * a);
    }
    c.putImageData(im, 0, 0); return cv;
  }
  const idxOf = deg => ((Math.round((deg + 180) / STEP) % NROT) + NROT) % NROT;

  CX.widget('wp07-align', {
    primary: ['rot', 'auto', 'again'],
    title: 'Align a particle by hand, then let the computer do it', hint: 'drag the particle', drag: true,
    caption: 'The amber image is one noisy particle. It is shifted and turned relative to the cyan reference. Drag it and turn it with the slider ' +
             'until the match score is as high as you can make it. The map in the middle shows the score for every possible shift at the current rotation: ' +
             'a bright spot appears only when the rotation is nearly right. Then let the computer try everything, and try again with more noise.',
    width: 880, height: 400,
    controls: [
      { id: 'rot', label: 'Turn the particle', min: -180, max: 180, step: 3, value: 0, unit: '\u00b0' },
      { id: 'snr', type: 'select', label: 'Noise', value: 0.6, options: [[4, 'almost none'], [0.6, 'moderate'], [0.25, 'strong'], [0.1, 'severe']] },
      { id: 'auto', type: 'play', label: 'Let the computer search' },
      { id: 'again', type: 'button', label: 'New particle' },
    ],
    onmouse(x, y, v, api, kind) {
      if (kind === 'down') { grab = { x: x, y: y, dx: dx, dy: dy }; return true; }
      if (kind === 'drag' && grab) {
        dx = CX.clamp(grab.dx + (x - grab.x) / SC, -CROP, CROP); dy = CX.clamp(grab.dy + (y - grab.y) / SC, -CROP, CROP);
        return true;
      }
      return false;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      if (key !== v.again + '|' + v.snr) setup(v.again, v.snr);
      /* exhaustive search: every rotation in 3-degree steps, every shift */
      if (v.auto) {
        if (!sweep) sweep = { i: 0, best: -2, rot: 0, bx: 0, by: 0 };
        const target = Math.min(NROT, Math.floor(v.t * 40) + 1); let nn = 0;
        while (sweep.i < target && nn++ < 5) {
          const c = ccAt(sweep.i);
          if (c.max > sweep.best) { sweep.best = c.max; sweep.rot = sweep.i * STEP - 180; sweep.bx = c.bx; sweep.by = c.by; }
          sweep.i++;
        }
        if (sweep.i >= NROT) {
          const dr = Math.abs(((sweep.rot - truth.rot) % 360 + 540) % 360 - 180), dd = Math.hypot(sweep.bx - truth.dx, sweep.by - truth.dy);
          found = { rot: sweep.rot, dx: sweep.bx, dy: sweep.by, score: sweep.best, dr: dr, ok: dr <= 6 && dd <= 3, near: dr <= 21 && dd <= 6 };
          api.set('rot', sweep.rot); dx = CX.clamp(sweep.bx, -CROP, CROP); dy = CX.clamp(sweep.by, -CROP, CROP); api.set('auto', false); sweep = null;
        } else api.set('rot', (sweep.i - 1) * STEP - 180);
      } else sweep = null;
      const idx = idxOf(v.rot), cc = ccAt(idx);
      if (sweep) { dx = CX.clamp(cc.bx, -CROP, CROP); dy = CX.clamp(cc.by, -CROP, CROP); }
      const score = scoreOf(cc, dx, dy);
      if (!sweep && score > bestUser) bestUser = score;

      /* overlay: the middle 54 pixels of the 64-pixel box */
      const px = 14, py = 30, bw = 348, cx = px + bw / 2, cy = py + bw / 2;
      S.rrect(g, px, py, bw, bw, 6, { fill: T.pane, color: T.line });
      S.text(g, 'Reference (cyan) and particle (amber)', cx, 14, { align: 'center', size: 12.5, color: T.tx2 });
      const ck = T.ac + T.ac2 + key;
      if (ck !== cvKey) {
        const mr = CX.minmax(ref)[1], mp = CX.minmax(partShow)[1];
        cvKey = ck; cvRef = tint(ref, 0.05 * mr, 0.85 * mr, T.ac, 0.95); cvPart = tint(partShow, (v.snr > 1 ? 0.08 : 0.3) * mp, 0.9 * mp, T.ac2, 0.8);
      }
      g.save(); g.beginPath(); g.rect(px + 1, py + 1, bw - 2, bw - 2); g.clip();
      g.imageSmoothingEnabled = true;
      g.drawImage(cvRef, cx - N * SC / 2, cy - N * SC / 2, N * SC, N * SC);
      g.translate(cx + dx * SC, cy + dy * SC); g.rotate(v.rot * DEG);
      g.drawImage(cvPart, -N * SC / 2, -N * SC / 2, N * SC, N * SC);
      g.strokeStyle = g.fillStyle = S.rgba(T.ac2, 0.9); g.lineWidth = 1.4;                 /* a pointer that turns with the particle */
      g.beginPath(); g.moveTo(0, -19 * SC); g.lineTo(0, -22.5 * SC); g.stroke();
      g.beginPath(); g.moveTo(0, -24.5 * SC); g.lineTo(-5, -22.5 * SC); g.lineTo(5, -22.5 * SC); g.closePath(); g.fill();
      g.restore();
      S.text(g, 'arrow: the top of the particle image', px + 8, py + bw - 12, { size: 11, color: T.tx3 });

      /* score landscape at this rotation */
      const top = Math.max(truth.peak * 1.3, 0.14);
      for (let yy = -CROP; yy <= CROP; yy++) for (let xx = -CROP; xx <= CROP; xx++) land[(yy + CROP) * CW + xx + CROP] = scoreOf(cc, xx, yy);
      const lp = api.image([376, 4, 236, 262], land, CW, CW, { cmap: 'magma', vmin: -0.3 * top, vmax: 0.8 * top,
        title: 'Score for every shift', xlabel: 'at this rotation \u00b7 + marks your shift' });
      const lx = lp.x + (dx + CROP + 0.5) * lp.side / CW, ly = lp.y + (dy + CROP + 0.5) * lp.side / CW;
      S.line(g, lx - 9, ly, lx + 9, ly, { color: '#fff', width: 1.6 }); S.line(g, lx, ly - 9, lx, ly + 9, { color: '#fff', width: 1.6 });
      /* meter */
      const mx0 = 382, mw = 224, my = 316, X = s => mx0 + mw * CX.clamp(s / top, 0, 1);
      S.text(g, 'Match score', mx0, 284, { size: 12.5, color: T.tx2 });
      S.text(g, score.toFixed(3), mx0 + mw, 284, { size: 17, bold: true, color: T.ac2, align: 'right', mono: true });
      S.rrect(g, mx0, my - 9, mw, 18, 4, { fill: T.pane, color: T.line });
      if (score > 0) S.rrect(g, mx0, my - 9, X(score) - mx0, 18, 4, { fill: T.ac2 });
      if (bestUser > 0) { S.line(g, X(bestUser), my - 14, X(bestUser), my + 14, { color: T.tx, width: 2 }); }
      if (found) S.line(g, X(found.score), my - 14, X(found.score), my + 14, { color: T.ac3, width: 2.5 });
      S.text(g, 'white line: your best so far (' + (bestUser > 0 ? bestUser.toFixed(3) : '\u2014') + ')', mx0, 344, { size: 11, color: T.tx3 });
      S.text(g, found ? 'green line: computer\u2019s best (' + found.score.toFixed(3) + ')' : 'score = correlation of the two images', mx0, 361, { size: 11, color: found ? T.ac3 : T.tx3 });
      S.text(g, '1 = perfect match; noise keeps it lower', mx0, 378, { size: 11, color: T.tx3 });

      /* best score at each rotation */
      const p = api.plot({ rect: [622, 0, 258, 272], xlim: [-180, 180], ylim: [-0.02, top], xlabel: 'rotation (\u00b0)', ylabel: 'best score over all shifts',
        title: 'Rotations tried', xticks: [-180, -90, 0, 90, 180], nyticks: 4, margin: { l: 58, r: 12, b: 42 } });
      const rx = [], ry = []; for (let i = 0; i < NROT; i++) { rx.push(i * STEP - 180); ry.push(curve[i]); }
      p.points(rx, ry, { color: T.ac2, size: 1.9 });
      p.vline(v.rot, { color: T.tx2 });
      if (found) p.points([found.rot], [found.score], { color: found.ok ? T.ac3 : T.ac4, size: 5 });
      const tried = ry.filter(Number.isFinite).length;
      S.text(g, sweep ? 'Searching: rotation ' + sweep.i + ' of ' + NROT + ',\n4096 shifts at each \u2026'
        : found ? (found.ok ? 'The highest point is the true pose:\nthe computer has aligned the particle.'
          : found.near ? 'Close, but ' + found.dr.toFixed(0) + '\u00b0 off: the noise has\npulled the best match away from the truth.'
            : 'Fooled: a chance match in the noise\nscored higher than the true pose.')
          : 'Each dot is a rotation you have tried.\nThe computer tries all ' + NROT + '.', 632, 300, { size: 11.5, color: sweep ? T.ac2 : found ? (found.ok ? T.ac3 : T.ac4) : T.tx2 });
      S.text(g, 'Poses tested by the computer:\n' + NROT + ' \u00d7 4096 = ' + fmtInt(NROT * NN), 632, 352, { size: 11.5, color: T.tx3 });
      api.readout('<span class="k">your pose</span> shift <b>(' + dx.toFixed(1) + ', ' + dy.toFixed(1) + ')</b> pixels, rotation <b>' + v.rot + '\u00b0</b> \u00b7 <span class="k">score</span> <b>' + score.toFixed(3) +
        '</b> \u00b7 <span class="k">rotations tried</span> <b>' + tried + '</b> of ' + NROT +
        (found ? ' \u00b7 <span class="k">computer</span> shift <b>(' + found.dx.toFixed(1) + ', ' + found.dy.toFixed(1) + ')</b>, rotation <b>' + found.rot + '\u00b0</b>, score <b>' + found.score.toFixed(3) + '</b>' +
          (found.ok ? ', which is the true pose' : ', but the true pose is shift (' + truth.dx + ', ' + truth.dy + '), rotation ' + truth.rot + '\u00b0') : '') +
        '<br>At this noise level the true pose scores about <b>' + truth.peak.toFixed(2) + '</b>: the noise in each image matches nothing and lowers the score. ' +
        'One pixel is ' + PXA.toFixed(2) + ' \u00c5' + (v.snr > 1 ? '.' : '; the amber overlay is blurred a little so that you can see it, the score is not.') +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 4. Sorting images into 2-D classes                                     */
/* ====================================================================== */
(function () {
  const M = 32, MM = M * M, C0 = (M - 1) / 2, NR = 12, PER = 50, NJ = 40, SNR = 0.5;
  const VIEWS = [[0, 0], [0, 90], [30, 50], [70, 125]];
  const VNAME = ['top view', 'side view', 'tilted view A', 'tilted view B', 'junk'];
  const ITERS = [null, 0, 1, 2, 3, 6, 12, 12];
  const MASK = new Float32Array(MM);
  for (let i = 0; i < MM; i++) { const r = Math.hypot(i % M - C0, ((i / M) | 0) - C0); MASK[i] = r < 13 ? 1 : r > 15.5 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (r - 13) / 2.5)); }
  let cleanV = null, hidden = null;
  function masked(a) {                                   /* zero mean and unit spread inside the round mask */
    const o = new Float32Array(MM); let mu = 0, w = 0;
    for (let i = 0; i < MM; i++) { mu += a[i] * MASK[i]; w += MASK[i]; } mu /= w;
    let s = 0; for (let i = 0; i < MM; i++) { o[i] = (a[i] - mu) * MASK[i]; s += o[i] * o[i]; }
    s = Math.sqrt(s / w) || 1; for (let i = 0; i < MM; i++) o[i] /= s;
    return o;
  }
  function makeData(seed) {
    if (!cleanV) {
      cleanV = VIEWS.map(a => TRP.rotproj(a[0], a[1], 0));
      hidden = cleanV.map(c => masked(bin2(c, N)));                      /* the four views and one piece of junk, without noise */
      const blob = new Float32Array(MM);
      for (let i = 0; i < MM; i++) blob[i] = Math.exp(-((i % M - C0 - 4) * (i % M - C0 - 4) + (((i / M) | 0) - C0 + 3) * (((i / M) | 0) - C0 + 3)) / 50);
      hidden.push(masked(blob));
    }
    const r = CX.rng(110 + seed * 11), parts = [], big = new Float32Array(NN), nz = new Float32Array(MM);
    const add = (img, label) => {
      const u = img ? masked(img) : new Float32Array(MM); gfill(r, nz);
      for (let i = 0; i < MM; i++) u[i] = (u[i] + nz[i] / SNR) * MASK[i];
      parts.push({ img: u, label: label });
    };
    for (let k = 0; k < VIEWS.length; k++) for (let j = 0; j < PER; j++) { rot(cleanV[k], N, Math.floor(r() * NR) * 360 / NR, big); add(bin2(big, N), k); }
    for (let j = 0; j < NJ; j++) {
      const t = j % 3, im = new Float32Array(MM);
      if (t === 0) { add(null, 4); continue; }                                            /* empty ice */
      if (t === 1) {                                                                       /* a blob of contamination */
        const bx = C0 + (r() * 2 - 1) * 7, by = C0 + (r() * 2 - 1) * 7, sg = 3 + r() * 4;
        for (let i = 0; i < MM; i++) im[i] = Math.exp(-((i % M - bx) * (i % M - bx) + (((i / M) | 0) - by) * (((i / M) | 0) - by)) / (2 * sg * sg));
      } else {                                                                             /* a broken particle: part of a view */
        rot(cleanV[Math.floor(r() * 4)], N, r() * 360, big); const b = bin2(big, N), cut = (r() * 2 - 1) * 4, an = r() * TAU;
        for (let i = 0; i < MM; i++) im[i] = ((i % M - C0) * Math.cos(an) + (((i / M) | 0) - C0) * Math.sin(an)) > cut ? b[i] : 0;
      }
      add(im, 4);
    }
    for (let i = parts.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)), t = parts[i]; parts[i] = parts[j]; parts[j] = t; }
    return parts;
  }
  /* k-means with in-plane rotation: state after `it` rounds, computed on demand and kept */
  function newRun(parts, K, seed) {
    const r = CX.rng(9 + seed * 5 + K), P = parts.length, cls = new Int32Array(P), ang = new Int32Array(P), tmp = new Float32Array(MM);
    for (let i = 0; i < P; i++) { cls[i] = Math.floor(r() * K); ang[i] = Math.floor(r() * NR); }
    const hist = [];
    function averages() {
      const avg = [], cnt = new Int32Array(K), comp = [];
      for (let k = 0; k < K; k++) { avg.push(new Float32Array(MM)); comp.push([0, 0, 0, 0, 0]); }
      for (let i = 0; i < P; i++) {
        rot(parts[i].img, M, -ang[i] * 360 / NR, tmp); const a = avg[cls[i]];
        for (let j = 0; j < MM; j++) a[j] += tmp[j];
        cnt[cls[i]]++; comp[cls[i]][parts[i].label]++;
      }
      for (let k = 0; k < K; k++) if (cnt[k]) for (let j = 0; j < MM; j++) avg[k][j] /= cnt[k];
      return { avg: avg, cnt: cnt, comp: comp, cls: Int32Array.from(cls), moved: 0 };
    }
    function step(prev) {
      const refs = [];
      for (let k = 0; k < K; k++) {
        const rr = [];
        for (let a = 0; a < NR; a++) { const o = rot(prev.avg[k], M, a * 360 / NR, new Float32Array(MM)); let s = 0; for (let j = 0; j < MM; j++) s += o[j] * o[j]; s = Math.sqrt(s) || 1; for (let j = 0; j < MM; j++) o[j] /= s; rr.push(o); }
        refs.push(rr);
      }
      let moved = 0;
      for (let i = 0; i < P; i++) {
        const x = parts[i].img; let best = -1e9, bk = 0, ba = 0;
        for (let k = 0; k < K; k++) {
          if (!prev.cnt[k]) continue;
          for (let a = 0; a < NR; a++) { const o = refs[k][a]; let s = 0; for (let j = 0; j < MM; j++) s += x[j] * o[j]; if (s > best) { best = s; bk = k; ba = a; } }
        }
        if (bk !== cls[i]) moved++;
        cls[i] = bk; ang[i] = ba;
      }
      const st = averages(); st.moved = moved; return st;
    }
    return { get(it) { if (!hist.length) hist.push(averages()); while (hist.length <= it) hist.push(step(hist[hist.length - 1])); return hist[it]; } };
  }
  let parts = null, run = null, key = '', allAvg = null;

  CX.widget('wp07-classify', {
    primary: ['K', 'again'],
    title: 'Sorting the pile: 2-D classification',
    caption: 'Left: 48 of 240 boxed-out images. 200 are TRPV1 seen from four directions, each turned by a random angle in the plane; 40 are junk. ' +
             'Right: the class averages. Step through the rounds and watch the averages sharpen and the coloured frames on the left settle. ' +
             'The line under each average says what the class really contains, which a real experiment never tells you.',
    width: 880, height: 470,
    steps: [
      { title: 'The pile', text: 'Each small square is one particle image, 32 pixels across. Could you sort these by eye? The average of all of them, on the right, is a featureless disc, because different views and different rotations have been added together. The row beneath it shows what is hidden in the pile; the method is not told.' },
      { title: 'Start with random groups', text: 'Deal the images into groups at random and average each group. Every average is the same blur, apart from small accidents of the noise. Those accidents are all the method needs to get started.' },
      { title: 'Round 1', text: 'Compare <b>every image with every average, at every rotation</b>, and move it to the group it matches best, turned the way it matches best. Then average each group again. Already the groups are no longer alike.' },
      { title: 'Round 2', text: 'Repeat. Better averages attract the right images, and the right images make better averages. This feedback is why the method works, and also why it must be watched: it would sharpen a mistake just as happily.' },
      { title: 'Round 3', text: 'Different views of the molecule are now in different classes. Count the frames on the left that are still changing colour.' },
      { title: 'Round 6', text: 'Nearly settled. A class average of forty images has more than six times the signal-to-noise ratio of one image (the square root of forty), which is why you can now see what no single image shows.' },
      { title: 'Round 12: settled', text: 'Hardly any image moves any more. Good classes look like sharp projections of a protein. Classes that collect empty ice, contamination and broken particles stay fuzzy or shapeless.' },
      { title: 'Clean up', text: 'This is what 2-D classification is for. <b>Discard</b> the classes that do not look like your molecule and keep the images in the rest. And <b>check the views</b>: if every good class shows the same view, the molecule has a preferred orientation and a 3-D map will suffer (section 7).' },
    ],
    controls: [
      { id: 'K', type: 'select', label: 'Number of classes', value: 6, options: [[4, '4'], [6, '6'], [9, '9']] },
      { id: 'again', type: 'button', label: 'New particles' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      const kk = v.again + '|' + v.K;
      if (kk !== key) {
        if (!parts || key.split('|')[0] !== String(v.again)) {
          parts = makeData(v.again); allAvg = new Float32Array(MM);
          parts.forEach(p => { for (let j = 0; j < MM; j++) allAvg[j] += p.img[j] / parts.length; });
        }
        run = newRun(parts, v.K, v.again); key = kk;
      }
      const K = v.K, it = ITERS[v.step], st = it === null ? null : run.get(it), last = v.step === 7;
      const PAL = [T.ac, T.ac2, T.ac3, T.ac5, T.tx, T.tx3, T.ac, T.ac2, T.ac3];
      const DASH = k => (k >= 6 ? [3, 2] : null);
      /* which classes would a careful eye throw away? here: those that are not mostly one view */
      const verdict = k => {
        const c = st.comp[k], n = st.cnt[k]; if (!n) return { txt: 'empty', bad: true, lab: -1 };
        let b = 0; for (let j = 1; j < 5; j++) if (c[j] > c[b]) b = j;
        const f = c[b] / n;
        if (b === 4) return { txt: 'mostly junk', bad: true, lab: 4 };
        if (f < 0.6) return { txt: 'a mixture of views', bad: false, lab: b };
        return { txt: (f * 100).toFixed(0) + ' % ' + VNAME[b], bad: false, lab: b };
      };
      const verd = st ? Array.from({ length: K }, (_, k) => verdict(k)) : null;
      /* left: 48 particle images */
      const gx = 10, gy = 26, cell = 46, pitch = 49;
      S.text(g, '48 of the ' + parts.length + ' particle images' + (st ? ', framed in the colour of their class' : ''), gx, 12, { size: 12.5, color: T.tx2 });
      for (let i = 0; i < 48; i++) {
        const x = gx + (i % 8) * pitch, y = gy + Math.floor(i / 8) * pitch;
        api.image([x, y, cell, cell], parts[i].img, M, M, { cmap: 'gray' });
        if (st) {
          const k = st.cls[i];
          S.rrect(g, x + 0.5, y + 0.5, cell, cell, 2, { color: PAL[k], width: 2.4, dash: DASH(k) });
          if (last && verd[k].bad) { S.rrect(g, x, y, cell, cell, 2, { fill: S.rgba(T.bg, 0.72) }); S.line(g, x + 8, y + 8, x + cell - 8, y + cell - 8, { color: T.ac4, width: 2 }); S.line(g, x + cell - 8, y + 8, x + 8, y + cell - 8, { color: T.ac4, width: 2 }); }
        }
      }
      /* class populations */
      const by = gy + 6 * pitch + 30, bw = 8 * pitch - 3;
      if (st) {
        S.text(g, 'How the ' + parts.length + ' images are shared out', gx, by - 14, { size: 12, color: T.tx2 });
        let x = gx;
        for (let k = 0; k < K; k++) {
          const w = bw * st.cnt[k] / parts.length;
          S.rrect(g, x, by, Math.max(0, w - 1.5), 20, 2, { fill: S.rgba(PAL[k], k >= 6 ? 0.45 : 0.9) });
          if (w > 20) S.text(g, String(st.cnt[k]), x + w / 2, by + 34, { size: 11, color: T.tx2, align: 'center' });
          x += w;
        }
        S.text(g, it === 0 ? 'Random groups: all about the same size.' : 'Images that changed class in this round: ' + st.moved + ' of ' + parts.length,
          gx, by + 58, { size: 12, color: T.tx2 });
        if (last) {
          let kept = 0, good = 0, junk = 0;
          for (let k = 0; k < K; k++) if (!verd[k].bad) { kept += st.cnt[k]; good += st.cnt[k] - st.comp[k][4]; } else junk += st.comp[k][4];
          S.text(g, 'Kept ' + kept + ' images, of which ' + good + ' are real particles.', gx, by + 78, { size: 12, color: T.ac3 });
          S.text(g, junk + ' of the ' + NJ + ' junk images have been thrown out.', gx, by + 96, { size: 12, color: T.ac3 });
        }
      } else {
        S.text(g, 'No groups yet. Every image is mostly noise: the noise', gx, by - 6, { size: 12, color: T.tx2 });
        S.text(g, 'in each pixel is twice as strong as the signal.', gx, by + 12, { size: 12, color: T.tx2 });
      }
      /* right: class averages */
      const rx = 420, rw = 452;
      if (!st) {
        api.image([rx + 106, 6, 240, 270], allAvg, M, M, { cmap: 'gray', title: 'The average of all ' + parts.length + ' images', xlabel: 'different views and rotations, added together' });
        S.text(g, 'Hidden in the pile (shown here without noise)', rx + rw / 2, 302, { size: 12.5, color: T.tx2, align: 'center' });
        hidden.forEach((im, j) => api.image([rx + 4 + j * 90, 314, 84, 104], im, M, M, { cmap: 'gray', xlabel: VNAME[j] }));
      } else {
        const cols = 3, rows = Math.ceil(K / cols), pw = rw / cols, ph = rows === 3 ? 153 : 222, side = rows === 3 ? 86 : 150;
        for (let k = 0; k < K; k++) {
          const x = rx + (k % cols) * pw, y = 6 + Math.floor(k / cols) * ph, vd = verd[k];
          const a = api.image([x, y, pw, side + 20], st.avg[k], M, M, { cmap: 'gray', title: 'class ' + (k + 1) + ' \u00b7 ' + st.cnt[k] + ' images' });
          S.rrect(g, a.x + 0.5, a.y + 0.5, a.side, a.side, 2, { color: PAL[k], width: 2.4, dash: DASH(k) });
          S.text(g, vd.txt, x + pw / 2, y + side + 32, { size: 11.5, align: 'center', color: vd.bad ? T.ac4 : vd.lab >= 0 && vd.txt.indexOf('%') > 0 ? T.ac3 : T.tx2 });
          if (last && vd.bad) {
            S.line(g, a.x + 10, a.y + 10, a.x + a.side - 10, a.y + a.side - 10, { color: T.ac4, width: 3 }); S.line(g, a.x + a.side - 10, a.y + 10, a.x + 10, a.y + a.side - 10, { color: T.ac4, width: 3 });
            S.text(g, 'discard', x + pw / 2, y + side + 47, { size: 11.5, align: 'center', color: T.ac4, bold: true });
          } else if (last) S.text(g, 'keep', x + pw / 2, y + side + 47, { size: 11.5, align: 'center', color: T.ac3, bold: true });
        }
      }
      api.readout((st ? '<span class="k">round</span> <b>' + it + '</b> \u00b7 <span class="k">classes</span> <b>' + K + '</b> \u00b7 <span class="k">images that changed class</span> <b>' + st.moved + '</b>'
          : '<span class="k">images</span> <b>' + parts.length + '</b>: 4 views \u00d7 ' + PER + ', plus ' + NJ + ' junk (empty ice, blobs of contamination, broken particles)') +
        '<br>The sorting is a real k-means run on the images shown: ' + parts.length + ' images \u00d7 ' + K + ' classes \u00d7 ' + NR + ' rotations are compared in every round. ' +
        'This small demonstration aligns rotations only, in 30° steps, with no shift search; the particles were centred before simulation. Production programs search shifts too and replace “best match” by weighted contributions from possible poses.' +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ---- one-dimensional projections for the 2-D matching demonstration ---- */
const H = (N - 1) / 2;
let SLAB = null;
/* the 2-D object: an oblique slab 13 A thick cut through the centre of the TRPV1 map (no symmetry left in it).
   The slab is oriented like the image plane of rotproj(30, 60, 0). */
function slabObject() {
  if (SLAB) return SLAB;
  const d = TRP.data, a = 30 * Math.PI / 180, b = 60 * Math.PI / 180, ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b);
  const R = [ca * cb, -sa, ca * sb, sa * cb, ca, sa * sb, -sb, 0, cb], o = new Float64Array(NN), TH = 8;
  let mx = 0;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const u = i - H, v = j - H; let s = 0;
    for (let w = 0; w < TH; w++) {
      const t = w - (TH - 1) / 2, x = R[0] * u + R[1] * v + R[2] * t + H, y = R[3] * u + R[4] * v + R[5] * t + H, z = R[6] * u + R[7] * v + R[8] * t + H;
      if (x < 0 || y < 0 || z < 0 || x > N - 1.001 || y > N - 1.001 || z > N - 1.001) continue;
      const x0 = x | 0, y0 = y | 0, z0 = z | 0, fx = x - x0, fy = y - y0, fz = z - z0, p = (z0 * N + y0) * N + x0;
      s += (1 - fz) * ((1 - fy) * ((1 - fx) * d[p] + fx * d[p + 1]) + fy * ((1 - fx) * d[p + N] + fx * d[p + N + 1])) +
           fz * ((1 - fy) * ((1 - fx) * d[p + NN] + fx * d[p + NN + 1]) + fy * ((1 - fx) * d[p + NN + N] + fx * d[p + NN + N + 1]));
    }
    const r = Math.hypot(u, v), wm = r < 26 ? 1 : r > 30 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (r - 26) / 4));
    o[j * N + i] = s * wm; if (o[j * N + i] > mx) mx = o[j * N + i];
  }
  for (let i = 0; i < NN; i++) o[i] /= mx;
  return (SLAB = o);
}
/* 1-D projection of image f: sum along the direction (-s, c); detector coordinate along (c, s) */
function project1(f, c, s, out) {
  for (let i = 0; i < N; i++) {
    const u = i - H; let acc = 0;
    for (let j = 0; j < N; j++) {
      const t = j - H, x = u * c - t * s + H, y = u * s + t * c + H;
      if (x < 0 || y < 0 || x >= N - 1 || y >= N - 1) continue;
      const x0 = x | 0, y0 = y | 0, fx = x - x0, fy = y - y0, p = y0 * N + x0;
      acc += (1 - fy) * ((1 - fx) * f[p] + fx * f[p + 1]) + fy * ((1 - fx) * f[p + N] + fx * f[p + N + 1]);
    }
    out[i] = acc;
  }
  return out;
}
/* multiply the 1-D Fourier transform of p by w(f), f in cycles per pixel; the result is valid until the next call */
const F1R = new Float64Array(N), F1I = new Float64Array(N);
function filt1(p, w) {
  for (let i = 0; i < N; i++) { F1R[i] = p[i]; F1I[i] = 0; }
  CX.fft1(F1R, F1I, false);
  for (let k = 0; k < N; k++) { const g = w(Math.abs(k > N / 2 ? k - N : k) / N); F1R[k] *= g; F1I[k] *= g; }
  CX.fft1(F1R, F1I, true);
  return F1R;
}
/* back-project one filtered 1-D profile q across the image o, for the view direction (c, s) */
function smear(o, q, c, s, w) {
  for (let y = 0; y < N; y++) {
    let u = -H * c + (y - H) * s + H;
    for (let x = 0; x < N; x++, u += c) {
      if (u < 0 || u >= N - 1) continue;
      const u0 = u | 0, fu = u - u0; o[y * N + x] += w * ((1 - fu) * q[u0] + fu * q[u0 + 1]);
    }
  }
}

/* ====================================================================== */
/* 5. Projection matching, in two dimensions                              */
/* ====================================================================== */
(function () {
  const NA = 72, MP = 600, ITMAX = 30, DEG = Math.PI / 180;
  const COS = [], SIN = []; for (let a = 0; a < NA; a++) { COS.push(Math.cos(a * TAU / NA)); SIN.push(Math.sin(a * TAU / NA)); }
  let truth = null, sim = null, simKey = '', bank = null;

  /* filtered back-projection of the averaged projections, then: nothing negative, nothing outside a disc */
  function reconstruct(avgs, wt, kc) {
    const o = new Float64Array(NN), taper = f => (f >= kc ? 0 : f * 0.5 * (1 + Math.cos(Math.PI * f / kc)));   /* ramp filter, tapered to zero at kc */
    for (let a = 0; a < NA; a++) if (wt[a] > 0) smear(o, filt1(avgs[a], taper), COS[a], SIN[a], wt[a]);
    for (let i = 0; i < NN; i++) {
      const r = Math.hypot(i % N - H, ((i / N) | 0) - H), w = r < 27 ? 1 : r > 31 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (r - 27) / 4));
      o[i] = Math.max(0, o[i]) * w;
    }
    return o;
  }
  function newSim(seed, snr) {
    const r = CX.rng(seed * 13 + 5), th = new Float64Array(MP), data = [], tmp = new Float64Array(N), nz = new Float32Array(N);
    let ss = 0, pmax = 0;
    for (let a = 0; a < NA; a++) { project1(truth, COS[a], SIN[a], tmp); for (let i = 0; i < N; i++) { ss += tmp[i] * tmp[i]; if (tmp[i] > pmax) pmax = tmp[i]; } }
    const srms = Math.sqrt(ss / (NA * N)), sigma = srms / snr;
    for (let m = 0; m < MP; m++) {
      th[m] = r() * 360;
      const p = project1(truth, Math.cos(th[m] * DEG), Math.sin(th[m] * DEG), new Float64Array(N)); gfill(r, nz);
      for (let i = 0; i < N; i++) p[i] += sigma * nz[i];
      data.push(p);
    }
    const asg0 = new Int32Array(MP); for (let m = 0; m < MP; m++) asg0[m] = Math.floor(r() * NA);
    const hist = [];
    /* how wrong are the angles, once a common turn and a possible mirror are allowed for? */
    function orient(asg) {
      let best = null;
      [1, -1].forEach(sg => {
        let sx = 0, sy = 0;
        for (let m = 0; m < MP; m++) { const d = (asg[m] * 360 / NA - sg * th[m]) * DEG; sx += Math.cos(d); sy += Math.sin(d); }
        const off = Math.atan2(sy, sx), es = [];
        for (let m = 0; m < MP; m++) { const d = (asg[m] * 360 / NA - sg * th[m]) * DEG - off; es.push(Math.abs(Math.atan2(Math.sin(d), Math.cos(d)))); }
        es.sort((a, b) => a - b);
        const e = es[MP >> 1] / DEG;
        if (!best || e < best.e) best = { e: e, sg: sg, off: off / DEG };
      });
      return best;
    }
    function state(asg, changed, it) {
      const avgs = [], cnt = new Float64Array(NA);
      for (let a = 0; a < NA; a++) avgs.push(new Float64Array(N));
      for (let m = 0; m < MP; m++) { const a = asg[m], p = data[m], q = avgs[a]; cnt[a]++; for (let i = 0; i < N; i++) q[i] += p[i]; }
      const wt = new Float64Array(NA), sino = new Float32Array(NA * N);
      for (let a = 0; a < NA; a++) { if (cnt[a]) for (let i = 0; i < N; i++) { avgs[a][i] /= cnt[a]; sino[a * N + i] = avgs[a][i]; } wt[a] = cnt[a] / (cnt[a] + 2); }
      const kc = Math.min(0.25, 0.15 + it * 0.005);                     /* resolution is raised a little every round */
      const model = reconstruct(avgs, wt, kc), refs = [];
      let num = 0, den = 0;
      for (let a = 0; a < NA; a++) { const p = project1(model, COS[a], SIN[a], new Float64Array(N)); refs.push(p); for (let i = 0; i < N; i++) { num += wt[a] * p[i] * avgs[a][i]; den += wt[a] * p[i] * p[i]; } }
      const scl = num / (den || 1);                                     /* put the model on the scale of the data */
      for (let i = 0; i < NN; i++) model[i] *= scl;
      for (let a = 0; a < NA; a++) for (let i = 0; i < N; i++) refs[a][i] *= scl;
      const f = orient(asg);
      return { asg: asg, changed: changed, model: model, refs: refs, sino: sino, err: f.e, sg: f.sg, off: f.off, kc: kc, turned: null };
    }
    /* the matching step: each projection takes the angle whose reference projection fits it best (least squares) */
    function next(prev) {
      const asg = new Int32Array(MP), rn = prev.refs.map(q => { let s = 0; for (let i = 0; i < N; i++) s += q[i] * q[i]; return s; });
      let changed = 0;
      for (let m = 0; m < MP; m++) {
        const p = data[m]; let best = -1e30, ba = 0;
        for (let a = 0; a < NA; a++) { const q = prev.refs[a]; let c = 0; for (let i = 0; i < N; i++) c += p[i] * q[i]; const l = 2 * c - rn[a]; if (l > best) { best = l; ba = a; } }
        asg[m] = ba; if (ba !== prev.asg[m]) changed++;
      }
      return state(asg, changed, hist.length);
    }
    return { th: th, data: data, sigma: sigma, pmax: pmax,
      get(it) { if (!hist.length) hist.push(state(asg0, MP, 0)); while (hist.length <= it) hist.push(next(hist[hist.length - 1])); return hist[it]; } };
  }
  /* the model turned (and mirrored if need be) to lie on the hidden object, for comparison by eye */
  function turned(st) {
    if (st.turned) return st.turned;
    const flip = new Float64Array(NN), tmp = new Float32Array(NN); let best = null;
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) flip[y * N + x] = st.model[y * N + N - 1 - x];
    [st.model, flip].forEach((src, f) => {
      for (let a = 0; a < 360; a += 5) { rot(src, N, a, tmp); const c = corr(tmp, truth); if (!best || c > best.c) best = { c: c, img: Float32Array.from(tmp), mirror: f === 1, ang: a }; }
    });
    return (st.turned = best);
  }

  CX.widget('wp07-projmatch', {
    primary: ['snr', 'again'],
    title: 'Projection matching, one dimension down', animate: true,
    caption: 'A flat stand-in for the real problem. The object is a 2-D picture, and the data are 600 noisy 1-D projections of it taken at unknown angles. ' +
             'The algorithm never sees the object or the true angles: they appear here only so that you can check its work. ' +
             'Step through, then try more noise and a new data set.',
    width: 880, height: 500,
    steps: [
      { title: 'A flat stand-in', text: 'Real particles are 3-D and their images are 2-D. To watch the whole procedure run, drop one dimension: a <b>2-D object</b> and its <b>1-D projections</b>. Each projection adds up the object along one direction (cyan arrows). The points are what is actually recorded: that sum, plus noise.' },
      { title: 'The data', text: 'Six hundred such projections, each from a direction nobody wrote down. Five are plotted. This is all the algorithm gets. In 3-D the same statement reads: hundreds of thousands of particle images, orientation unknown.' },
      { title: 'A first guess: a blob', text: 'Give every projection a <b>random</b> angle and back-project them all. The result is a round blur with no features. In the scatter plot, assigned angle against true angle, the points fill the whole square: the angles are pure guesses.' },
      { title: 'Compare, and re-assign', text: 'Project the current model in 72 directions. Give each recorded projection the angle of the model projection it matches best, then back-project again with the new angles. Slight lumps in the blur are enough to pull similar projections together.' },
      { title: 'Repeat', text: 'Model \u2192 projections of the model \u2192 best angle for each recorded projection \u2192 new model. Watch the model sharpen, the points collect on a line, and the fraction of projections that still change angle fall towards zero. That fraction is what a real program watches, because it has no red curve.' },
      { title: 'Converged', text: 'The points lie on a straight line: assigned angle equals true angle, up to a constant turn that nothing in the data could fix. If the line runs downhill, the model came out as the <b>mirror image</b>. Projections cannot tell an object from its mirror image, and in 3-D that is why the handedness of a map has to be checked separately.' },
    ],
    controls: [
      { id: 'snr', type: 'select', label: 'Noise in each projection', value: 2, options: [[4, 'mild'], [2, 'strong'], [1, 'too strong']] },
      { id: 'again', type: 'button', label: 'New data set' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      if (!truth) { truth = slabObject(); bank = []; const r = CX.rng(404); for (let k = 0; k < 6; k++) bank.push(gfill(r, new Float32Array(N))); }
      const key = v.again + '|' + v.snr; if (key !== simKey) { sim = newSim(v.again, v.snr); simKey = key; }
      const it = v.step === 2 ? 0 : v.step === 3 ? 1 : v.step === 4 ? Math.min(ITMAX, 1 + Math.floor(v.stepT * 3)) : v.step === 5 ? ITMAX : -1;
      const st = it >= 0 ? sim.get(it) : null;
      const XS = CX.linspace(-H * APIX, H * APIX, N);

      /* hidden object */
      const pa = api.image([6, 4, 212, 236], truth, N, N, { cmap: 'gray', title: 'Hidden object: a slab of TRPV1' });
      /* current model */
      if (st) api.image([224, 4, 220, 236], st.model, N, N, { cmap: 'gray', title: 'Model after round ' + it });
      else {
        S.rrect(g, 228, 28, 212, 208, 5, { fill: T.pane, color: T.line });
        S.text(g, 'no model yet', 334, 132, { align: 'center', size: 12.5, color: T.tx3 });
      }
      /* scatter: assigned against true angle */
      const sp = api.plot({ rect: [448, 0, 432, 244], xlim: [0, 360], ylim: [0, 360], xlabel: 'true angle (\u00b0), known only to us', ylabel: 'assigned angle (\u00b0)',
        title: 'Has each projection found its angle?', xticks: [0, 90, 180, 270, 360], yticks: [0, 90, 180, 270, 360], margin: { l: 60, r: 14, b: 42 } });
      if (st) {
        const ys = new Float64Array(MP); for (let m = 0; m < MP; m++) ys[m] = st.asg[m] * 360 / NA + ((m * 37) % 50) / 10;
        sp.points(sim.th, ys, { color: T.ac2, size: 1.7 });
      } else sp.ann(180, 180, 'no angles assigned yet', { align: 'center', color: T.tx3 });

      if (v.step <= 1) {
        const sg = sim.sigma;
        if (v.step === 0) {
          /* a projection direction that turns slowly */
          const ang = (v.stepT * 24) % 360, c = Math.cos(ang * DEG), s = Math.sin(ang * DEG), k = pa.side / N, cx = pa.x + pa.side / 2, cy = pa.y + pa.side / 2;
          g.save(); g.beginPath(); g.rect(pa.x, pa.y, pa.side, pa.side); g.clip();
          for (let j = -2; j <= 2; j++) { const ox = j * 14 * k * c, oy = j * 14 * k * s, L = 0.44 * pa.side; S.arrow(g, cx + ox + s * L, cy + oy - c * L, cx + ox - s * L, cy + oy + c * L, { color: T.ac, width: 1.3, head: 7, alpha: 0.85 }); }
          g.restore();
          const p = project1(truth, c, s, new Float64Array(N)), nz = bank[Math.floor(v.stepT * 1.5) % bank.length];
          const pl = api.plot({ rect: [6, 246, 438, 254], xlim: [-H * APIX, H * APIX], ylim: [-2.6 * sg, 1.5 * (sim.pmax + 2.6 * sg)], xlabel: 'position on the detector (\u00c5)', ylabel: 'summed density',
            title: 'One projection, direction ' + ang.toFixed(0) + '\u00b0', yticks: [0], margin: { l: 44, r: 12, b: 42 } });
          pl.line(XS, p, { color: T.ac, width: 2.2, label: 'exact sum along the arrows' });
          pl.points(XS, CX.map(p, (y, i) => y + sg * nz[i]), { color: T.ac2, size: 2.3, label: 'what is recorded' });
          pl.legend({ loc: 'tr' });
        } else {
          const pl = api.plot({ rect: [6, 246, 438, 254], xlim: [-H * APIX, H * APIX], ylim: [0, 5], xlabel: 'position on the detector (\u00c5)', ylabel: 'five projections',
            title: 'Five of the ' + MP + ' projections, angles unknown', yticks: [], margin: { l: 44, r: 12, b: 42 } });
          const span = sim.pmax + 5 * sg;
          for (let j = 0; j < 5; j++) pl.line(XS, CX.map(sim.data[j], y => j + 0.28 + 0.9 * (y + 2 * sg) / span), { color: T.ac2, width: 1.3 });
        }
        const q = api.plot({ rect: [448, 246, 432, 254], xlim: [0, ITMAX], ylim: [0, 100], xlabel: 'round', ylabel: '% or degrees', title: 'Progress', margin: { l: 60, r: 14, b: 42 } });
        q.ann(ITMAX / 2, 50, 'nothing has run yet', { align: 'center', color: T.tx3 });
        api.readout('<span class="k">object</span> 64 \u00d7 64 pixels of ' + APIX.toFixed(2) + ' \u00c5 \u00b7 <span class="k">projections</span> <b>' + MP + '</b>, each 64 numbers \u00b7 <span class="k">noise</span> <b>' +
          (100 / v.snr).toFixed(0) + ' %</b> of the typical signal in every number' +
          '<br>This is the 2-D analogue of single-particle reconstruction: object 3-D \u2192 2-D, images 2-D \u2192 1-D, three unknown angles and two shifts \u2192 one angle (the projections are centred).' +
          '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
        return;
      }
      /* the averaged projections, one row per assigned angle, and the model turned for comparison */
      api.image([6, 246, 216, 254], st.sino, N, NA, { cmap: 'gray', title: 'Projections averaged by angle', xlabel: 'one row per assigned angle' });
      const tu = turned(st);
      api.image([228, 246, 216, 254], tu.img, N, N, { cmap: 'gray', title: 'Model, turned to compare', xlabel: (tu.mirror ? 'mirrored and ' : '') + 'turned ' + tu.ang + '\u00b0 \u00b7 match ' + (tu.c * 100).toFixed(0) + ' %' });
      const q = api.plot({ rect: [448, 246, 432, 254], xlim: [0, ITMAX], ylim: [0, 100], xlabel: 'round', ylabel: '% or degrees', title: 'Progress', margin: { l: 60, r: 14, b: 42 } });
      const xi = [], ch = [], er = [];
      for (let j = 0; j <= it; j++) { const h = sim.get(j); xi.push(j); ch.push(j ? 100 * h.changed / MP : NaN); er.push(h.err); }
      q.line(xi, ch, { color: T.ac2, width: 2.2, label: 'projections that changed angle (%)' });
      q.line(xi, er, { color: T.ac4, width: 2.2, label: 'typical angle error (\u00b0), needs the truth' });
      q.points([it], [er[it]], { color: T.ac4, size: 4 });
      if (it) q.points([it], [ch[it]], { color: T.ac2, size: 4 });
      q.legend({ loc: 'tr' });
      const ok = st.err < 10, done = it >= ITMAX;
      api.readout('<span class="k">round</span> <b>' + it + '</b> of ' + ITMAX + ' \u00b7 <span class="k">changed angle</span> <b>' + (it ? (100 * st.changed / MP).toFixed(0) + ' %' : '\u2014') +
        '</b> \u00b7 <span class="k">typical angle error</span> <b>' + st.err.toFixed(0) + '\u00b0</b> \u00b7 <span class="k">model resolution</span> <b>' + (APIX / st.kc).toFixed(1) + ' \u00c5</b>' +
        ' \u00b7 <span class="k">match with the hidden object</span> <b>' + (tu.c * 100).toFixed(0) + ' %</b><br>' +
        (!done ? 'Each round: 72 projections of the model, ' + fmtInt(MP * NA) + ' comparisons, one filtered back-projection. The resolution of the model is raised a little each round.'
          : ok ? '<b>Converged on the right answer</b>' + (st.sg < 0 ? ', as its mirror image (the line runs downhill).' : '.') + ' The angles were never given: they were found from the data and a blob.'
            : v.snr < 2 ? '<b>Did not converge.</b> With this much noise a single projection no longer carries enough signal to find its angle. The same wall stops single-particle analysis of very small proteins.'
              : '<b>Stuck in a wrong answer</b> that agrees with itself. It happens with real data too, which is why first models are computed several times from different starts. Press \u201cNew data set\u201d.') +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 6. Real 3-D reconstruction and Fourier shell correlation                */
/* ====================================================================== */
(function () {
  const M = 32, MM = M * M, SIZE = MM * M, PX = 2 * APIX, BOX = M * PX;
  const COUNTS = [8, 16, 32, 64, 128, 256, 512, 1024], LAST_SHELL = M / 2 - 2;
  const DOSE = 1, BFACTOR = 400, PEAK_PHASE = 0.3;
  const cache = new Map();
  let volume = null, active = null;

  function getVolume() {
    if (volume) return volume;
    const data = new Float32Array(SIZE);
    for (let z = 0; z < M; z++) for (let y = 0; y < M; y++) for (let x = 0; x < M; x++) {
      let sum = 0;
      for (let dz = 0; dz < 2; dz++) for (let dy = 0; dy < 2; dy++) for (let dx = 0; dx < 2; dx++) sum += TRP.at(2 * x + dx, 2 * y + dy, 2 * z + dz);
      data[(z * M + y) * M + x] = sum / 8;
    }
    volume = new CXV.Volume(data, M, PX);
    let peak = 0; for (const p of volume.project(2)) peak = Math.max(peak, p);
    for (let i = 0; i < SIZE; i++) data[i] *= PEAK_PHASE / peak;
    volume._cache = {};
    return volume;
  }
  function rotation(a, b, c) {
    const d = Math.PI / 180; a *= d; b *= d; c *= d;
    const ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b), cc = Math.cos(c), sc = Math.sin(c);
    return [ca * cb * cc - sa * sc, -ca * cb * sc - sa * cc, ca * sb,
      sa * cb * cc + ca * sc, -sa * cb * sc + ca * cc, sa * sb, -sb * cc, sb * sc, cb];
  }
  function accumulator() { return { re: new Float64Array(SIZE), im: new Float64Array(SIZE), wt: new Float64Array(SIZE) }; }

  /* Insert a centred Fourier plane into a centred 3-D transform. The denominator is
     sum(interpolation weight * CTF^2), not a phase-flipped image average. The envelope
     is retained in the reconstruction; no inverse-envelope sharpening is applied. */
  function insert(acc, img, R, defocus) {
    const re = Float64Array.from(img), im = new Float64Array(MM), h = (M - 1) / 2, opts = { defocus: defocus };
    CX.fft2(re, im, M, false);
    for (let y = 0; y < M; y++) for (let x = 0; x < M; x++) {
      const u = x < M / 2 ? x : x - M, v = y < M / 2 ? y : y - M, radius = Math.hypot(u, v);
      if (!radius || radius >= M / 2 - 1) continue;
      const p = y * M + x, phase = TAU * h * (u + v) / M, cs = Math.cos(phase), sn = Math.sin(phase);
      const ctf = CXV.ctf1(radius / BOX, opts), ar = (re[p] * cs - im[p] * sn) * ctf, ai = (re[p] * sn + im[p] * cs) * ctf;
      const kx = R[0] * u + R[1] * v, ky = R[3] * u + R[4] * v, kz = R[6] * u + R[7] * v;
      const ix = Math.floor(kx), iy = Math.floor(ky), iz = Math.floor(kz), fx = kx - ix, fy = ky - iy, fz = kz - iz;
      for (let dz = 0; dz < 2; dz++) for (let dy = 0; dy < 2; dy++) for (let dx = 0; dx < 2; dx++) {
        const w = (dx ? fx : 1 - fx) * (dy ? fy : 1 - fy) * (dz ? fz : 1 - fz);
        const j = (((iz + dz + M) % M * M + (iy + dy + M) % M) * M + (ix + dx + M) % M);
        acc.re[j] += w * ar; acc.im[j] += w * ai; acc.wt[j] += w * ctf * ctf;
      }
    }
  }
  function halfMap(acc) {
    const re = new Float64Array(SIZE), im = new Float64Array(SIZE), h = (M - 1) / 2;
    for (let z = 0; z < M; z++) for (let y = 0; y < M; y++) for (let x = 0; x < M; x++) {
      const i = (z * M + y) * M + x, kx = x < M / 2 ? x : x - M, ky = y < M / 2 ? y : y - M, kz = z < M / 2 ? z : z - M;
      const phase = -TAU * h * (kx + ky + kz) / M, den = acc.wt[i] + 1, ar = acc.re[i] / den, ai = acc.im[i] / den;
      re[i] = ar * Math.cos(phase) - ai * Math.sin(phase); im[i] = ar * Math.sin(phase) + ai * Math.cos(phase);
    }
    CXV.fft3(re, im, M, true);
    return new CXV.Volume(Float32Array.from(re), M, PX);
  }
  function compare(A, B) {
    const ar = Float64Array.from(A.data), ai = new Float64Array(SIZE), br = Float64Array.from(B.data), bi = new Float64Array(SIZE);
    CXV.fft3(ar, ai, M, false); CXV.fft3(br, bi, M, false);
    const num = new Float64Array(M / 2), pa = new Float64Array(M / 2), pb = new Float64Array(M / 2);
    for (let z = 0; z < M; z++) for (let y = 0; y < M; y++) for (let x = 0; x < M; x++) {
      const kx = x < M / 2 ? x : x - M, ky = y < M / 2 ? y : y - M, kz = z < M / 2 ? z : z - M;
      const j = Math.round(Math.hypot(kx, ky, kz)), i = (z * M + y) * M + x;
      if (!j || j > LAST_SHELL) continue;
      num[j] += ar[i] * br[i] + ai[i] * bi[i]; pa[j] += ar[i] * ar[i] + ai[i] * ai[i]; pb[j] += br[i] * br[i] + bi[i] * bi[i];
    }
    const f = [], k = [];
    for (let j = 1; j <= LAST_SHELL; j++) { f.push(num[j] / (Math.sqrt(pa[j] * pb[j]) || 1)); k.push(j / BOX); }
    let res = BOX / LAST_SHELL, limited = true;
    for (let j = 0; j < f.length; j++) if (f[j] < 0.143) {
      limited = false;
      res = j ? 1 / (k[j - 1] + (k[j] - k[j - 1]) * (f[j - 1] - 0.143) / (f[j - 1] - f[j])) : Infinity;
      break;
    }
    /* Full-map figure-of-merit filter, then stop at the first threshold crossing.
       No real-space mask, shared noise, neighbouring-shell smoothing or pooled pairs. */
    for (let z = 0; z < M; z++) for (let y = 0; y < M; y++) for (let x = 0; x < M; x++) {
      const kx = x < M / 2 ? x : x - M, ky = y < M / 2 ? y : y - M, kz = z < M / 2 ? z : z - M;
      const radius = Math.hypot(kx, ky, kz), j = Math.round(radius), i = (z * M + y) * M + x;
      const fsc = Math.max(0, f[j - 1] || 0);
      const w = j && j <= LAST_SHELL && radius / BOX <= 1 / res ? Math.sqrt(2 * fsc / (1 + fsc)) : 0;
      ar[i] = (ar[i] + br[i]) * 0.5 * w; ai[i] = (ai[i] + bi[i]) * 0.5 * w;
    }
    CXV.fft3(ar, ai, M, true);
    const full = new CXV.Volume(Float32Array.from(ar), M, PX);
    return { f: f, k: k, res: res, limited: limited, a: A.slice(1, M / 2), b: B.slice(1, M / 2), side: full.slice(1, M / 2), top: full.slice(2, M / 2) };
  }
  function start(key, count, seed, pref, api) {
    const job = { key: key, n: 0, count: count, pref: pref, seed: seed, stage: 0, r: CX.rng(912 + seed * 1009), halves: null, started: performance.now() };
    active = job;
    function work() {
      if (active !== job) return;
      if (!job.halves) { getVolume(); job.halves = [accumulator(), accumulator()]; }
      if (job.n < count) {
        /* Fixed upper bound also works with a stopped clock in the Node checker. */
        const end = Math.min(count, job.n + 6);
        for (; job.n < end; job.n++) {
          const r = job.r, phi = r() * 360;
          const theta = Math.acos(pref ? 1 - r() * (1 - Math.cos(15 * Math.PI / 180)) : 1 - 2 * r()) * 180 / Math.PI, psi = r() * 360;
          const df = 1 + 1.4 * r(), projection = volume.rotproj(phi, theta, psi);
          const img = CXV.expose(projection, M, PX, { defocus: df, dose: DOSE, bfactor: BFACTOR, rng: r });
          volume._cache = {}; // Random continuous views are not reused: do not retain thousands of projections.
          for (let i = 0; i < MM; i++) img[i] = 0.5 * (1 - img[i] / (DOSE * PX * PX));
          insert(job.halves[job.n % 2], img, rotation(phi, theta, psi), df);
        }
      } else if (job.stage < 2) {
        if (!job.maps) job.maps = [];
        job.maps.push(halfMap(job.halves[job.stage++]));
      } else {
        const result = compare(job.maps[0], job.maps[1]);
        result.count = count; result.seed = seed; result.pref = pref; result.ms = performance.now() - job.started;
        cache.set(key, result); if (cache.size > 20) cache.delete(cache.keys().next().value);
        job.halves = null; job.maps = null; active = null;
      }
      if (api.el && api.el._cx) api.el._cx.render();
      if (active === job) setTimeout(work, 0);
    }
    setTimeout(work, 0);
  }
  CX.widget('wp07-fsc', {
    primary: ['k', 'again'],
    presets: [
      { label: 'Views from all directions', values: { views: 'all' } },
      { label: 'Views near the pore axis', values: { views: 'pref' } },
    ],
    title: 'Two independent reconstructions, in three dimensions',
    caption: 'Every particle is a new 2-D projection of the 3-D TRPV1 map, recorded with a CTF and counting noise. Known orientations isolate reconstruction from alignment. Change the particle count; then restrict the views and compare slices along and across the pore axis.',
    width: 880, height: 500,
    controls: [
      { id: 'k', label: 'Particles actually simulated', min: 0, max: COUNTS.length - 1, step: 1, value: 4, fmt: k => String(COUNTS[Math.round(k)]) },
      { id: 'views', type: 'select', label: 'Viewing directions', value: 'all', options: [['all', 'uniform on the sphere'], ['pref', 'within 15 degrees of the pore axis']] },
      { id: 'again', type: 'button', label: 'New particles and noise' },
    ],
    draw(g, v, api) {
      const T = CX.theme(); if (!TRP) return noMap(g);
      const count = COUNTS[Math.round(v.k)], pref = v.views === 'pref', key = [count, v.again, pref].join('|'), c = cache.get(key);
      if (active && active.key !== key) active = null;
      if (!c) {
        if (!active) start(key, count, v.again, pref, api);
        const fraction = active.n / count;
        S.text(g, 'Reconstructing real 3-D half maps', 440, 180, { size: 18, color: T.tx, align: 'center' });
        S.rrect(g, 160, 220, 560, 16, 5, { fill: T.pane, color: T.line });
        if (fraction) S.rrect(g, 160, 220, 560 * fraction, 16, 5, { fill: T.ac });
        S.text(g, active.n + ' / ' + count + ' particle images' + (active.n === count ? ' · Fourier transforms and shells' : ''), 440, 270, { size: 13, color: T.tx2, align: 'center' });
        api.readout('Computing in small batches outside drawing; changing a control cancels the old calculation.'); return;
      }
      const resText = !Number.isFinite(c.res) ? 'not resolved' : (c.limited ? '\u2264 ' : '') + c.res.toFixed(1) + ' \u00c5';
      const panels = [c.a, c.b, c.side, c.top], titles = ['Half 1 · xz slice', 'Half 2 · xz slice', 'Combined · xz slice', 'Combined · xy slice'];
      panels.forEach((img, j) => api.image([4 + j * 218, 4, 216, 236], img, M, M, { cmap: 'gray', title: titles[j],
        xlabel: j < 2 ? count / 2 + ' independent images' : j === 2 ? 'FSC-filtered · z runs vertically' : 'across the pore axis' }));
      const p = api.plot({ rect: [0, 246, 500, 254], xlim: [0, LAST_SHELL / BOX], ylim: [-0.2, 1.05],
        xlabel: 'spatial frequency (1/\u00c5)', ylabel: 'half-map correlation', title: 'Fourier shell correlation',
        xticks: [0, 0.025, 0.05, 0.075, 0.1, 0.125], yticks: [0, 0.143, 0.5, 1], margin: { l: 62, r: 14, b: 42 } });
      p.hline(0.143, { color: T.ac4, dash: [6, 4] }); p.line(c.k, c.f, { color: T.ac2, width: 2.3 }); p.points(c.k, c.f, { color: T.ac2, size: 2.2 });
      if (Number.isFinite(c.res)) p.vline(1 / c.res, { color: T.ac3, dash: [5, 4] });
      p.ann(0.07, 0.85, resText, { color: T.ac3, box: true });
      const q = api.plot({ rect: [500, 246, 380, 254], xlim: [6, 1300], ylim: [5, 35], xlog: true, title: 'Settings computed so far',
        xlabel: 'particle images', ylabel: 'resolution (\u00c5)', xticks: [8, 32, 128, 512, 1024], margin: { l: 56, r: 16, b: 42 } });
      const points = Array.from(cache.values()).filter(a => a.seed === v.again && a.pref === pref && Number.isFinite(a.res)).sort((a, b) => a.count - b.count);
      q.points(points.map(a => a.count), points.map(a => a.res), { color: T.ac2, size: 4 });
      q.hline(BOX / LAST_SHELL, { color: T.tx3, dash: [3, 3] }); q.ann(10, 32, 'lower is finer; dashed = grid limit', { color: T.tx3 });
      api.readout('<span class="k">particles</span> <b>' + count + '</b> · <span class="k">0.143 crossing</span> <b>' + resText + '</b> · calculated in ' + (c.ms / 1000).toFixed(2) + ' s (including yielding).' +
        '<br>32³ maps, ' + PX.toFixed(2) + ' \u00c5/voxel. One pair of independent half maps; unsmoothed spherical shells, no real-space mask or imposed symmetry. First downward crossing is linearly interpolated; \u2264 means no crossing before the retained-shell limit (' + (BOX / LAST_SHELL).toFixed(1) + ' \u00c5).' +
        '<br>Simulation choices, not experimental measurements: top-view peak phase ' + PEAK_PHASE + ' rad; dose ' + DOSE + ' e\u207b/\u00c5²; envelope exp(−' + BFACTOR + ' k²/4). 300 kV, C\u209b = 2.7 mm, amplitude contrast 0.07; defocus varies uniformly from 1.0 to 2.4 \u00b5m to fill CTF zeros. Every displayed particle is computed separately.' +
        '<br>Trilinear Fourier insertion, sum(CTF × image) / (sum(CTF²) + 1); the +1 stabilises empty or weakly sampled voxels. Interpolation softens the map. Combined-map amplitudes are weighted by \u221a(2 FSC/(1 + FSC)) and cut off at the crossing; half maps are unfiltered.' +
        (pref ? '<br><b>Missing views:</b> the xz slices are stretched along z, whereas xy is better sampled. Zero-filled missing Fourier regions contribute neither signal nor noise to the shell sums: a good global FSC cannot certify those directions.' : '<br>Orientations and centres are known exactly. This is a reconstruction/noise experiment, not an end-to-end resolution prediction for a microscope.') +
        '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 7. Einstein from noise: aligning pure noise to a reference              */
/* ====================================================================== */
(function () {
  const NMAX = 1000;
  const REFS = {
    top: { name: 'TRPV1, seen down the pore', make: () => TRP.rotproj(0, 0, 0), prov: 'trpv1_overview' },
    side: { name: 'TRPV1, seen from the side', make: () => TRP.rotproj(0, 90, 0), prov: 'trpv1_overview' },
    apo: { name: 'apoferritin', make: () => CXV.map('apoferritin_overview').project(2), prov: 'apoferritin_overview' },
  };
  const MODES = { full: { name: 'every shift, 8 orientations', t: 8, s: 32, per: 2 }, s8: { name: 'shifts up to \u00b18 pixels', t: 1, s: 8, per: 6 }, s2: { name: 'shifts up to \u00b12 pixels', t: 1, s: 2, per: 6 } };
  /* the 8 exact ways to turn or flip a square image: PERM[t][i] is the source pixel for output pixel i */
  const PERM = [];
  for (let t = 0; t < 8; t++) {
    const m = new Int32Array(NN);
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      let xs = x, ys = y; if (t >= 4) xs = N - 1 - xs;
      for (let q = 0; q < t % 4; q++) { const tmp = xs; xs = ys; ys = N - 1 - tmp; }
      m[y * N + x] = ys * N + xs;
    }
    PERM.push(m);
  }
  let st = null, key = '';
  const xr = new Float64Array(NN), xi = new Float64Array(NN), cr = new Float64Array(NN), ci = new Float64Array(NN), x = new Float32Array(NN);

  function reset(refId, mode, seed) {
    const ref = unit(REFS[refId].make()), F = [];
    for (let t = 0; t < MODES[mode].t; t++) {
      const re = new Float64Array(NN), im = new Float64Array(NN);
      for (let i = 0; i < NN; i++) re[i] = ref[PERM[t][i]];
      CX.fft2(re, im, N, false); F.push([re, im]);
    }
    st = { ref: ref, F: F, r: CX.rng(31 + seed * 17), n: 0, sumA: new Float32Array(NN), sumU: new Float32Array(NN), last: new Float32Array(NN),
      hx: [0], ha: [0], hu: [0], lastT: null, pose: null };
  }
  /* take one image of pure noise, find the shift and orientation that best match the reference, add it to the sum */
  function addOne(mode) {
    const M = MODES[mode], s = st;
    gfill(s.r, x);
    for (let i = 0; i < NN; i++) { xr[i] = x[i]; xi[i] = 0; s.sumU[i] += x[i]; }
    CX.fft2(xr, xi, N, false);
    let best = -1e30, bt = 0, bx = 0, by = 0;
    for (let t = 0; t < M.t; t++) {
      const R = s.F[t][0], I = s.F[t][1];
      for (let i = 0; i < NN; i++) { cr[i] = xr[i] * R[i] + xi[i] * I[i]; ci[i] = xi[i] * R[i] - xr[i] * I[i]; }
      CX.fft2(cr, ci, N, true);                                          /* cr[shift] = sum over pixels of noise(p + shift) x reference(p) */
      for (let sy = -M.s; sy < M.s + (M.s < 32 ? 1 : 0); sy++) for (let sx = -M.s; sx < M.s + (M.s < 32 ? 1 : 0); sx++) {
        const c = cr[((sy + N) % N) * N + ((sx + N) % N)];
        if (c > best) { best = c; bt = t; bx = sx; by = sy; }
      }
    }
    const P = PERM[bt];
    for (let yy = 0; yy < N; yy++) for (let xx = 0; xx < N; xx++) s.sumA[P[yy * N + xx]] += x[((yy + by + N) % N) * N + ((xx + bx + N) % N)];
    s.n++; s.pose = { t: bt, x: bx, y: by, c: best / NN };
    if (s.n % 10 === 0 || s.n === 1) { s.hx.push(s.n); s.ha.push(corr(s.sumA, s.ref)); s.hu.push(corr(s.sumU, s.ref)); }
  }

  CX.widget('wp07-einstein', {
    primary: ['ref', 'again'],
    title: 'A structure from nothing', animate: true,
    caption: 'Every input image is pure random noise: there is no molecule in any of them. Each is shifted and turned to match the reference as well as it can, ' +
             'then added to the average on the right. Watch the reference appear. Change the reference, and something else appears from the same kind of noise.',
    width: 880, height: 440,
    controls: [
      { id: 'ref', type: 'select', label: 'Reference', value: 'top', options: Object.keys(REFS).map(k => [k, REFS[k].name]) },
      { id: 'mode', type: 'select', label: 'Freedom given to the alignment', value: 'full', options: Object.keys(MODES).map(k => [k, MODES[k].name]) },
      { id: 'again', type: 'button', label: 'Start again with new noise' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!TRP) return noMap(g);
      const k = v.ref + '|' + v.mode + '|' + v.again; if (k !== key) { key = k; reset(v.ref, v.mode, v.again); }
      const M = MODES[v.mode];
      if (st.lastT !== null && v.t > st.lastT && st.n < NMAX) for (let q = 0; q < M.per && st.n < NMAX; q++) addOne(v.mode);
      if (!st.n) addOne(v.mode);
      st.lastT = v.t;
      if (st.lastN !== st.n) { for (let i = 0; i < NN; i++) st.last[i] = x[i]; st.lastN = st.n; }
      const W = 216, ca = corr(st.sumA, st.ref), cu = corr(st.sumU, st.ref);
      api.image([4, 4, W, 236], st.ref, N, N, { cmap: 'gray', title: 'The reference', xlabel: 'what we expect to find' });
      api.image([4 + 218, 4, W, 236], st.last, N, N, { cmap: 'gray', title: 'Input image ' + st.n, xlabel: 'pure noise, nothing else' });
      api.image([4 + 436, 4, W, 236], st.sumU, N, N, { cmap: 'gray', title: 'Average, not aligned', xlabel: 'noise averages to nothing' });
      const pa = api.image([4 + 654, 4, W, 236], st.sumA, N, N, { cmap: 'gray', title: 'Average, aligned to the reference', xlabel: 'the reference, made of noise' });
      S.rrect(g, pa.x + 0.5, pa.y + 0.5, pa.side, pa.side, 2, { color: T.ac4, width: 2 });
      const p = api.plot({ rect: [0, 246, 560, 194], xlim: [0, NMAX], ylim: [-0.1, 1], xlabel: 'noise images averaged', ylabel: 'match with the reference',
        title: 'How much the average looks like the reference', yticks: [0, 0.25, 0.5, 0.75, 1], margin: { l: 62, r: 14, b: 42 } });
      p.line(st.hx, st.hu, { color: T.tx3, width: 1.8 });
      p.line(st.hx, st.ha, { color: T.ac4, width: 2.4 });
      const tipR = st.n > 620;
      p.ann(tipR ? NMAX - 12 : st.n + 14, tipR ? Math.max(0.12, ca - 0.1) : ca, 'aligned to the reference', { color: T.ac4, align: tipR ? 'right' : 'left' });
      p.ann(tipR ? NMAX - 12 : st.n + 14, tipR ? 0.09 : cu - 0.03, 'not aligned', { color: T.tx2, align: tipR ? 'right' : 'left' });
      const poses = M.t * (M.s < 32 ? (2 * M.s + 1) * (2 * M.s + 1) : NN);
      S.text(g, (ca * 100).toFixed(0) + ' %', 720, 284, { size: 30, bold: true, color: T.ac4, align: 'center' });
      S.text(g, 'match between the reference and an\naverage that contains no signal at all', 720, 324, { size: 12, color: T.tx2, align: 'center' });
      S.text(g, 'Each noise image was tried in\n' + fmtInt(poses) + ' poses, and the best was kept.\nKeeping the best is what builds the picture.', 720, 384, { size: 12, color: T.tx2, align: 'center' });
      api.readout('<span class="k">noise images</span> <b>' + st.n + '</b> of ' + NMAX + ' \u00b7 <span class="k">poses tried for each</span> <b>' + fmtInt(poses) + '</b>' +
        ' \u00b7 <span class="k">match with the reference: aligned</span> <b>' + (ca * 100).toFixed(0) + ' %</b>, <span class="k">not aligned</span> <b>' + (cu * 100).toFixed(0) + ' %</b>' +
        '<br>Nothing is faked: the images are independent random numbers, the alignment is an exhaustive cross-correlation search, and the average is a plain sum. ' +
        'Give the alignment less freedom and the ghost grows more slowly, but it still grows.' +
        '<br><span class="k">reference: ' + CXV.provenance(REFS[v.ref].prov) + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 8. What a map shows at each resolution                                 */
/* ====================================================================== */
(function () {
  const DET = CXV.map('trpv1_detail');
  const RES = [20, 15, 12, 10, 8, 7, 6, 5, 4.5, 4, 3.5, 3, 2.5, 2], LAST = RES.length - 1;
  const LADDER = [
    [20, 'overall shape'],
    [8, '\u03b1-helices as rods'],
    [4.5, '\u03b2-strands separate'],
    [3.5, 'bulky side chains'],
    [2.2, 'water and ligands'],
  ];
  const cache = {};
  function views(i) {
    if (cache[i]) return cache[i];
    const vol = DET.lowpass(Math.max(RES[i], DET.meta.deposited_res)), n = DET.n, slab = new Float32Array(n * n);
    for (let k = 27; k < 37; k++) { const s = vol.slice(1, k); for (let j = 0; j < slab.length; j++) slab[j] += s[j]; }
    return (cache[i] = { slice: vol.slice(2, 32), slab: slab, proj: Float32Array.from(vol.project(1)) });
  }
  CX.widget('wp07-resolve', {
    primary: ['i', 'go'],
    title: 'What you can see at each resolution',
    caption: 'One block from the middle of the TRPV1 map, 64 \u00c5 across, low-pass filtered to the resolution on the slider. ' +
             'Rods become visible around 8–10 Å, with side-chain bumps below 4 Å. These are guides, not guaranteed thresholds. Filtering stops at the deposited resolution; it cannot create finer information.',
    width: 880, height: 330,
    controls: [
      { id: 'i', label: 'Requested low-pass cutoff', min: 0, max: LAST, step: 1, value: 4, fmt: i => RES[Math.round(i)] + ' \u00c5' },
      { id: 'go', type: 'play', label: 'Sharpen step by step' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!DET) return noMap(g);
      const i = CX.clamp(Math.round(CXV.timeline(v, api, { play: 'go', pos: 'i', max: LAST, period: 14 })), 0, LAST), res = RES[i], vw = views(i), n = DET.n;
      const effective = Math.max(res, DET.meta.deposited_res);
      const bar = { frac: 20 / (n * DET.apix), label: '20 \u00c5' };
      api.image([4, 4, 222, 270], vw.slice, n, n, { cmap: 'gray', title: 'Slice across the pore', xlabel: '1 \u00c5 thick: helices cut across', scalebar: bar });
      api.image([4 + 224, 4, 222, 270], vw.slab, n, n, { cmap: 'gray', title: 'Slab along the pore', xlabel: '10 \u00c5 thick: helices lengthwise' });
      api.image([4 + 448, 4, 222, 270], vw.proj, n, n, { cmap: 'gray', title: 'Projection of the whole block', xlabel: 'everything superimposed' });
      /* the resolution ladder: rungs evenly spaced, the marker interpolated between them on a logarithmic scale */
      const lx = 748, y0 = 46, dyr = 52, NL = LADDER.length;
      const Y = r => {
        for (let j = 0; j < NL - 1; j++) if (r >= LADDER[j + 1][0]) return y0 + dyr * (j + Math.log(LADDER[j][0] / Math.min(r, LADDER[j][0])) / Math.log(LADDER[j][0] / LADDER[j + 1][0]));
        return y0 + dyr * (NL - 1);
      };
      S.text(g, 'Approximate guides', lx - 14, 14, { size: 12.5, color: T.tx2 });
      S.line(g, lx, y0, lx, y0 + dyr * (NL - 1), { color: T.line, width: 3 });
      S.line(g, lx, y0, lx, Y(effective), { color: T.ac3, width: 3 });
      LADDER.forEach((L, j) => {
        const y = y0 + dyr * j, on = effective <= L[0], lim = L[0] < DET.meta.deposited_res;
        S.circle(g, lx, y, 5, { fill: on ? T.ac3 : T.bg, color: on ? T.ac3 : T.tx3, width: 1.6 });
        S.text(g, L[0] + ' \u00c5', lx + 13, y - 8, { size: 12, bold: true, color: on ? T.ac3 : T.tx3 });
        S.text(g, L[1], lx + 13, y + 8, { size: 11.5, color: on && !lim ? T.tx : T.tx3, baseline: 'middle' });
      });
      const ym = Y(effective);
      S.path(g, [[lx - 20, ym - 6], [lx - 8, ym], [lx - 20, ym + 6]], { close: true, fill: T.ac2, color: T.ac2 });
      S.text(g, effective + ' \u00c5', lx - 25, ym, { size: 12, bold: true, color: T.ac2, align: 'right' });
      S.text(g, 'Helical pitch: 5.4 Å; β-strand spacing: about 4.8 Å (Mills et al., 2013).', 8, 292, { size: 12, color: T.tx2 });
      S.text(g, 'Visibility also depends on local order and noise. Individual atoms need better than 1.5 Å.', 8, 310, { size: 12, color: T.tx2 });
      const dep = DET.meta.deposited_res;
      api.readout('<span class="k">requested cutoff</span> <b>' + res + ' \u00c5</b> · <span class="k">display cutoff</span> <b>' + effective + ' \u00c5</b> · ' +
        (res >= 15 ? 'overall shape; fitting known components can still be ambiguous'
          : res >= 5 ? 'long helices may appear as rods; a known fold can help interpret the map'
            : res >= 3.6 ? 'helix grooves and, in suitable structures, separated β-strands may become visible'
              : res > dep ? 'bulky side chains can anchor sequence assignment where locally ordered'
                : 'display held at the deposited ' + dep + ' Å: the slider cannot recover missing detail') +
        '<br>This helical TRPV1 region contains no β-sheet to illustrate the strand rung. The 2.2 Å water/ligand example is from β-galactosidase (Bartesaghi et al., 2015), not this map. Individual atomic positions require better than 1.5 Å (Yip et al., 2020).' +
        '<br>Sampling: ' + DET.apix.toFixed(2) + ' Å/voxel; Nyquist = twice that, ' + DET.nyquist().toFixed(1) + ' Å. The slab sums ten 1 Å slices. References and DOI links are in Sources.' +
        '<br><span class="k">' + CXV.provenance('trpv1_detail') + '</span>');
    },
  });
})();

})();
