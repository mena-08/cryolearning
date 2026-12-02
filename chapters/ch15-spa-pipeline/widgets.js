/* Chapter 15 widgets - running the single-particle pipeline */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const IA  = '1/\u00c5';

/* ===================================================================== */
/* shared helpers                                                        */
/* ===================================================================== */

function noMap(g, ctx, name) {
  const T = CX.theme();
  g.fillStyle = T.tx2;
  g.font = '13px ui-sans-serif,system-ui,sans-serif';
  g.textAlign = 'left'; g.textBaseline = 'top';
  g.fillText('Deposited density "' + name + '" is not available in this build.', 20, 24);
  g.fillText('The widget needs the embedded EMDB map asset.', 20, 46);
  ctx.readout('<span class="k">Real deposited density not loaded.</span>');
}

/* bilinear in-plane rotation, degrees, about the image centre */
function rot2(src, n, deg) {
  const out = new Float32Array(n * n), c = (n - 1) / 2, r = deg * Math.PI / 180;
  const co = Math.cos(r), si = Math.sin(r);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const dx = x - c, dy = y - c;
    const sx = co * dx + si * dy + c, sy = -si * dx + co * dy + c;
    if (sx < 0 || sy < 0 || sx > n - 1.001 || sy > n - 1.001) continue;
    const x0 = sx | 0, y0 = sy | 0, fx = sx - x0, fy = sy - y0, i = y0 * n + x0;
    out[y * n + x] = (1 - fy) * ((1 - fx) * src[i] + fx * src[i + 1]) +
                     fy * ((1 - fx) * src[i + n] + fx * src[i + n + 1]);
  }
  return out;
}

/* bilinear resample of an ns x ns image into an nd x nd grid.
   step = source pixels per destination pixel; centres are aligned. */
function resample(src, ns, nd, step) {
  const out = new Float32Array(nd * nd), cs = (ns - 1) / 2, cd = (nd - 1) / 2;
  for (let y = 0; y < nd; y++) for (let x = 0; x < nd; x++) {
    const sx = (x - cd) * step + cs, sy = (y - cd) * step + cs;
    if (sx < 0 || sy < 0 || sx > ns - 1.001 || sy > ns - 1.001) continue;
    const x0 = sx | 0, y0 = sy | 0, fx = sx - x0, fy = sy - y0, i = y0 * ns + x0;
    out[y * nd + x] = (1 - fy) * ((1 - fx) * src[i] + fx * src[i + 1]) +
                      fy * ((1 - fx) * src[i + ns] + fx * src[i + ns + 1]);
  }
  return out;
}

function rms(a) {
  let s = 0, m = 0;
  for (let i = 0; i < a.length; i++) m += a[i];
  m /= a.length;
  for (let i = 0; i < a.length; i++) { const d = a[i] - m; s += d * d; }
  return Math.sqrt(s / a.length);
}

/* soft circular mask, radius in pixels, cosine edge of width w */
function diskMask(n, rad, w) {
  const m = new Float32Array(n * n), c = (n - 1) / 2;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const r = Math.hypot(x - c, y - c);
    m[y * n + x] = r <= rad ? 1 : (r >= rad + w ? 0
      : 0.5 * (1 + Math.cos(Math.PI * (r - rad) / w)));
  }
  return m;
}

/* zero-mean, unit-norm inside the mask; zero outside */
function normMask(img, mask) {
  const n = img.length, out = new Float32Array(n);
  let s = 0, w = 0;
  for (let i = 0; i < n; i++) { s += img[i] * mask[i]; w += mask[i]; }
  const mu = w > 0 ? s / w : 0;
  let q = 0;
  for (let i = 0; i < n; i++) { out[i] = (img[i] - mu) * mask[i]; q += out[i] * out[i]; }
  q = Math.sqrt(q) || 1;
  for (let i = 0; i < n; i++) out[i] /= q;
  return out;
}

function dot(a, b) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; }

/* Fourier ring correlation of two n x n images; returns shell values 0..n/2-1 */
function frc(a, b, n) {
  const ar = Float64Array.from(a), ai = new Float64Array(n * n);
  const br = Float64Array.from(b), bi = new Float64Array(n * n);
  CX.fft2(ar, ai, n, false); CX.fft2(br, bi, n, false);
  const nb = n / 2;
  const num = new Float64Array(nb), pa = new Float64Array(nb), pb = new Float64Array(nb);
  for (let y = 0; y < n; y++) {
    const fy = y > n / 2 ? y - n : y;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      const r = Math.round(Math.sqrt(fx * fx + fy * fy));
      if (r < 1 || r >= nb) continue;
      const p = y * n + x;
      num[r] += ar[p] * br[p] + ai[p] * bi[p];
      pa[r] += ar[p] * ar[p] + ai[p] * ai[p];
      pb[r] += br[p] * br[p] + bi[p] * bi[p];
    }
  }
  const out = new Float64Array(nb);
  for (let r = 0; r < nb; r++) out[r] = (pa[r] > 0 && pb[r] > 0) ? num[r] / Math.sqrt(pa[r] * pb[r]) : 0;
  return out;
}

/* A 2-D ring holds far fewer samples than a 3-D shell, so the raw ring
   correlation is noisy; average over neighbouring shells to give a curve with
   the smoothness a real 3-D FSC has. */
function smooth3(a) {
  const o = new Float64Array(a.length);
  for (let i = 1; i < a.length; i++) {
    let s = 0, w = 0;
    for (let j = i - 1; j <= i + 1; j++) if (j >= 1 && j < a.length) { s += a[j]; w++; }
    o[i] = s / w;
  }
  return o;
}

/* first crossing of a threshold, converted to a resolution in angstrom */
function resAt(fr, n, apix, thr) {
  for (let r = 2; r < fr.length; r++) {
    if (fr[r] < thr) {
      const f0 = fr[r - 1], f1 = fr[r];
      const t = (f0 - thr) / ((f0 - f1) || 1e-9);
      const rr = (r - 1) + CX.clamp(t, 0, 1);
      const k = rr / (n * apix);
      return k > 0 ? 1 / k : Infinity;
    }
  }
  return 2 * apix;
}

/* Fourier-friendly box sizes (factors 2, 3, 5, 7 only) */
const BOXES = [64, 72, 80, 84, 96, 100, 112, 120, 128, 140, 144, 160, 168, 180, 192, 200,
  216, 224, 240, 252, 256, 280, 288, 300, 320, 336, 350, 360, 384, 400, 420, 432, 448,
  480, 500, 512, 540, 560, 576, 600, 640, 648, 672, 700, 720, 768, 800, 840, 864, 900,
  960, 1008, 1024, 1120, 1152, 1200, 1280];
function goodBox(px) {
  for (let i = 0; i < BOXES.length; i++) if (BOXES[i] >= px) return BOXES[i];
  return Math.ceil(px / 2) * 2;
}

/* ===================================================================== */
/* 1. Box-size and extraction calculator                                 */
/* ===================================================================== */

const BOXCACHE = {};
function boxImage(ap, dfA, lam, cs, D) {
  const key = [ap.toFixed(3), dfA.toFixed(0), lam.toFixed(5), cs.toFixed(2), D].join('|');
  if (BOXCACHE[key]) return BOXCACHE[key];
  const vol = CXV.map('apoferritin_overview');
  if (!vol) return null;
  const N = 256;
  const proj = vol.project(2);
  /* the apoferritin shell is about 120 A across inside its 135 A box; scale it
     so that its outer diameter matches the particle diameter the reader set */
  const srcApix = vol.apix * (120 / D);
  const img = resample(proj, vol.n, N, ap / srcApix);
  const re = Float64Array.from(img), im = new Float64Array(N * N);
  CX.fft2(re, im, N, false);
  const dk = 1 / (N * ap);
  for (let y = 0; y < N; y++) {
    const fy = y > N / 2 ? y - N : y;
    for (let x = 0; x < N; x++) {
      const fx = x > N / 2 ? x - N : x;
      const k = Math.sqrt(fx * fx + fy * fy) * dk;
      const w = -P.ctf(k, lam, cs, dfA, 0.07) * Math.exp(-100 * k * k / 4);
      const p = y * N + x;
      re[p] *= w; im[p] *= w;
    }
  }
  CX.fft2(re, im, N, true);
  const out = new Float32Array(N * N);
  for (let i = 0; i < N * N; i++) out[i] = re[i];
  const s = rms(out) || 1;
  const rnd = CX.rng(11);
  for (let i = 0; i < N * N; i++) out[i] += 0.22 * s * CX.gaussian(rnd);
  const res = { img: out, n: N };
  BOXCACHE[key] = res;
  return res;
}

CX.widget('w15-box', {
  title: 'Box size, CTF delocalisation and what gets cut off',
  caption: 'The box is set by how far the CTF smears information outside the particle, not by ' +
           'the particle diameter. Drag the defocus and the target resolution and watch the ' +
           'required box grow. Left: a real projection of the deposited apoferritin density ' +
           'EMD-68809, scaled to the diameter you set and then multiplied by a SIMULATED CTF ' +
           'at your parameters, with noise added - the fringe halo around the particle is the ' +
           'delocalised signal. The solid square is the box the calculation demands. Right: ' +
           'the delocalisation radius as a function of spatial frequency.',
  hint: 'drag defocus and target resolution',
  width: 920, height: 430,
  controls: [
    { id:'a',  label:'Pixel size',        min:0.4, max:2.0, step:0.01, value:1.08, unit:ANG + '/px' },
    { id:'df', label:'Defocus \u0394f',   min:0.3, max:3.0, step:0.05, value:1.50, unit:'\u00b5m' },
    { id:'d',  label:'Target resolution', min:1.8, max:8.0, step:0.1,  value:3.0,  unit:ANG },
    { id:'D',  label:'Particle diameter', min:60,  max:400, step:10,   value:200,  unit:ANG },
    { id:'kv', label:'Voltage', type:'select', value:300, options:[[200,'200 kV'],[300,'300 kV']] },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3), cs = 2.7, dfA = v.df * 1e4;
    const rDeloc = lam * dfA / v.d + cs * 1e7 * lam * lam * lam / (v.d * v.d * v.d);  /* safe bound, A */
    const boxA = v.D + 2 * rDeloc;
    const boxPx = Math.ceil(boxA / v.a);
    const box = goodBox(boxPx);
    const kNyq = 1 / (2 * v.a);

    /* ---------------- left: simulated particle image ---------------- */
    const ap = Math.max(2.0, 1.15 * boxA / 256);
    const sim = boxImage(ap, dfA, lam, cs, v.D);
    if (!sim) { noMap(g, ctx, 'apoferritin_overview'); return; }
    const pan = ctx.image([6, 6, 396, 418], sim.img, sim.n, sim.n, {
      cmap: 'emgray', percentile: 0.004, smooth: true,
      title: 'real apoferritin projection \u00d7 simulated CTF',
      xlabel: 'field of view ' + (256 * ap).toFixed(0) + ' ' + ANG +
              '  \u00b7  preview band-limited to ' + (2 * ap).toFixed(1) + ' ' + ANG,
    });
    const s = pan.side / (256 * ap);                /* pixels per angstrom */
    const cx = pan.x + pan.side / 2, cy = pan.y + pan.side / 2;
    const rVis = lam * dfA / (2 * ap);              /* halo visible in this preview */
    g.save();
    g.lineWidth = 1.4; g.setLineDash([4, 4]); g.strokeStyle = T.ac3;
    g.beginPath(); g.arc(cx, cy, Math.max(2, v.D / 2 * s), 0, 6.2832); g.stroke();
    g.strokeStyle = T.ac2;
    g.beginPath(); g.arc(cx, cy, Math.max(2, (v.D / 2 + rVis) * s), 0, 6.2832); g.stroke();
    g.setLineDash([]); g.strokeStyle = T.ac; g.lineWidth = 2;
    const half = Math.min(boxA / 2 * s, pan.side / 2 - 1);
    g.strokeRect(cx - half, cy - half, 2 * half, 2 * half);
    g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillStyle = T.ac3; g.fillText('particle ' + v.D.toFixed(0) + ' ' + ANG, pan.x + 5, pan.y + 4);
    g.fillStyle = T.ac2; g.fillText('visible halo +' + rVis.toFixed(0) + ' ' + ANG, pan.x + 5, pan.y + 18);
    g.fillStyle = T.ac;  g.fillText('box ' + box + ' px', pan.x + 5, pan.y + 32);
    g.restore();

    /* ---------------- right: delocalisation versus frequency --------- */
    const kmax = Math.max(kNyq, 1 / v.d) * 1.05;
    const k = CX.linspace(1e-4, kmax, 400);
    const approx = CX.map(k, kk => lam * dfA * kk + cs * 1e7 * lam * lam * lam * kk * kk * kk);
    const exact = CX.map(k, kk => lam * kk * Math.abs(cs * 1e7 * lam * lam * kk * kk - dfA));
    const ymax = Math.max(1.15 * (lam * dfA * kmax + cs * 1e7 * lam * lam * lam * kmax * kmax * kmax), 20);
    const q = ctx.plot({
      rect: [410, 6, 505, 418], xlim: [0, kmax], ylim: [0, ymax],
      xlabel: 'spatial frequency k (' + IA + ')',
      ylabel: 'delocalisation radius (' + ANG + ')',
      title: 'How far outside the particle the signal lands',
      margin: { l: 60, r: 18, t: 28, b: 46 },
      xfmt: x => x.toFixed(2),
    });
    q.fill(k, CX.map(k, () => 0), approx, { color: T.ac, alpha: 0.10 });
    q.line(k, approx, { color: T.ac, width: 2, label: '\u03bb\u0394f k + Cs\u03bb\u00b3k\u00b3 (safe bound)' });
    q.line(k, exact, { color: T.ac5, width: 1.4, dash: [5, 4], label: 'exact \u03bbk|\u0394f \u2212 Cs\u03bb\u00b2k\u00b2|' });
    q.vline(1 / v.d, { color: T.ac2, width: 1.6, dash: [6, 4] });
    q.ann(1 / v.d, ymax * 0.94, ' target ' + v.d.toFixed(1) + ' ' + ANG,
          { color: T.ac2, align: 'left', box: true });
    q.vline(kNyq, { color: T.tx3, dash: [3, 3] });
    q.ann(kNyq, ymax * 0.06, ' Nyquist ' + (2 * v.a).toFixed(2) + ' ' + ANG,
          { color: T.tx3, align: 'right', box: true });
    q.hline(rDeloc, { color: T.ac2, dash: [2, 3] });
    q.ann(0.02 * kmax, rDeloc, ' r = ' + rDeloc.toFixed(0) + ' ' + ANG,
          { color: T.ac2, align: 'left', baseline: 'bottom' });
    q.legend({ loc: 'tl' });

    const mb = box * box * 4 / 1048576;
    ctx.readout(
      '<b>' + CXV.provenance('apoferritin_overview') + '</b><br>' +
      '\u03bb = ' + lam.toFixed(4) + ' ' + ANG + ' &nbsp;\u00b7&nbsp; ' +
      'delocalisation bound r = \u03bb\u0394f/d + Cs\u03bb\u00b3/d\u00b3 = ' + (lam * dfA / v.d).toFixed(0) + ' + ' +
      (cs * 1e7 * lam * lam * lam / (v.d * v.d * v.d)).toFixed(0) + ' = <b>' + rDeloc.toFixed(0) + ' ' + ANG + '</b><br>' +
      'minimum box = D + 2r = ' + v.D.toFixed(0) + ' + ' + (2 * rDeloc).toFixed(0) +
      ' = <b>' + boxA.toFixed(0) + ' ' + ANG + '</b> = ' + boxPx + ' px &rarr; use <b>' + box +
      ' px</b> (' + (box * v.a).toFixed(0) + ' ' + ANG + ', ' +
      (box * v.a / v.D).toFixed(1) + ' particle diameters, ' + mb.toFixed(2) +
      ' MB per particle as float32)<br>' +
      '<span class="k">The preview on the left is band-limited to ' + (2 * ap).toFixed(1) + ' ' +
      ANG + ', so the halo you can actually see reaches only ' + rVis.toFixed(0) + ' ' + ANG +
      '. The box has to hold the halo at your <i>target</i> resolution, which is larger - that ' +
      'is the whole point of the calculation.</span>'
    );
  }
});

/* ===================================================================== */
/* 2. Animated 2D classification                                         */
/* ===================================================================== */

const C2D = {};
const NS2 = 32, NP2 = 120, IT2 = 10, NANG = 8;

function junkImage(rnd, n) {
  const out = new Float32Array(n * n), c = (n - 1) / 2;
  const nb = 2 + Math.floor(rnd() * 3);
  for (let b = 0; b < nb; b++) {
    const bx = c + (rnd() - 0.5) * n * 0.5, by = c + (rnd() - 0.5) * n * 0.5;
    const w = 2 + rnd() * 6, amp = 0.4 + rnd();
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const d2 = (x - bx) * (x - bx) + (y - by) * (y - by);
      out[y * n + x] += amp * Math.exp(-d2 / (2 * w * w));
    }
  }
  return out;
}

function build2D(snr, K, junkPct) {
  const key = snr.toFixed(3) + '|' + K + '|' + junkPct;
  if (C2D[key]) return C2D[key];
  const vol = CXV.map('trpv1_overview');
  if (!vol) return null;
  const mask = diskMask(NS2, NS2 * 0.44, 3);
  const views = [[0, 0], [0, 90], [0, 48], [40, 70]];
  const tmpl = views.map(function (vw) {
    const pr = vol.rotproj(vw[0], vw[1], 0);
    const dn = resample(pr, vol.n, NS2, vol.n / NS2);
    const sd = rms(dn) || 1;
    const o = new Float32Array(NS2 * NS2);
    for (let i = 0; i < o.length; i++) o[i] = dn[i] / sd;
    return o;
  });

  const apix = vol.apix * vol.n / NS2;
  const rnd = CX.rng(2024);
  const imgs = [], truth = [];
  for (let i = 0; i < NP2; i++) {
    const isJunk = ((i * 37) % 100) < junkPct;
    const a = Math.floor(rnd() * NANG) * (360 / NANG);
    const base = isJunk ? junkImage(rnd, NS2) : tmpl[i % 4];
    const rotd = rot2(base, NS2, a);
    const sd = rms(rotd) || 1;
    const im = new Float32Array(NS2 * NS2);
    for (let p = 0; p < im.length; p++) im[p] = rotd[p] / sd * snr + CX.gaussian(rnd);
    imgs.push(im); truth.push(isJunk ? -1 : (i % 4));
  }

  /* pre-rotate every particle to every search angle, masked and normalised */
  const rots = [];
  for (let i = 0; i < NP2; i++) {
    const r = [];
    for (let a = 0; a < NANG; a++) r.push(normMask(rot2(imgs[i], NS2, -a * (360 / NANG)), mask));
    rots.push(r);
  }

  /* references are low-pass filtered on a schedule, exactly as RELION and
     cryoSPARC limit the alignment resolution as the classification settles */
  const lim = it => 18 - 10 * (it / IT2);          /* 18 A -> 8 A */
  function filtNorm(img, resA) {
    return normMask(CXV.lowpass2(img, NS2, apix, resA, { soft: 1.5 }), mask);
  }

  let refs = [];
  for (let c = 0; c < K; c++) {
    const seed = Math.floor(rnd() * NP2);
    refs.push(filtNorm(rots[seed][0], 18));
  }
  const snaps = [{ refs: refs.map(r => Float32Array.from(r)), occ: new Array(K).fill(0) }];
  for (let it = 0; it < IT2; it++) {
    const sums = [], cnt = new Array(K).fill(0);
    for (let c = 0; c < K; c++) sums.push(new Float32Array(NS2 * NS2));
    for (let i = 0; i < NP2; i++) {
      let bs = -1e9, bc = 0, ba = 0;
      for (let c = 0; c < K; c++) for (let a = 0; a < NANG; a++) {
        const sc = dot(rots[i][a], refs[c]);
        if (sc > bs) { bs = sc; bc = c; ba = a; }
      }
      const src = rots[i][ba], dst = sums[bc];
      for (let p = 0; p < dst.length; p++) dst[p] += src[p];
      cnt[bc]++;
    }
    const nr = [];
    for (let c = 0; c < K; c++) {
      nr.push(cnt[c] > 2 ? filtNorm(sums[c], lim(it + 1)) : Float32Array.from(refs[c]));
    }
    refs = nr;
    snaps.push({ refs: refs.map(r => Float32Array.from(r)), occ: cnt.slice() });
  }
  const res = { imgs: imgs, snaps: snaps, K: K, truth: truth, apix: apix, lim: lim };
  C2D[key] = res;
  return res;
}

CX.widget('w15-class2d', {
  title: 'Animated 2D classification: averages emerging from noise',
  caption: 'A small 2D classification run in the browser, using hard-assignment ' +
           'expectation-maximisation. The ' +
           'particles are SIMULATED: four projection directions of the real deposited TRPV1 ' +
           'density EMD-65644, each given a random in-plane rotation, optionally mixed with ' +
           'junk images, and buried in white noise at the signal-to-noise ratio you choose. ' +
           'Press play. Each iteration assigns every particle to its single best (class, rotation) ' +
           'and re-averages (RELION probability-weights pose and class assignments; cryoSPARC normally uses the single best pose but probability-weights class assignments). Watch the averages sharpen and the occupancies settle; then set ' +
           'the number of classes to 3 and see two views forced to share one class.',
  hint: 'press play, then change SNR and K',
  width: 920, height: 500,
  controls: [
    { id:'go',   label:'Play', type:'play', value:false },
    { id:'it',   label:'Iteration', min:0, max:IT2, step:1, value:0 },
    { id:'snr',  label:'Signal / noise', min:0.06, max:0.80, step:0.02, value:0.26 },
    { id:'junk', label:'Junk fraction', min:0, max:40, step:5, value:15, unit:'%' },
    { id:'K',    label:'Classes K', type:'select', value:4,
      options:[[3,'3 classes'],[4,'4 classes'],[5,'5 classes']] },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const it = CXV.timeline(v, ctx, { play:'go', pos:'it', max:IT2, period:9 });
    const S = build2D(v.snr, v.K, v.junk);
    if (!S) { noMap(g, ctx, 'trpv1_overview'); return; }
    const snap = S.snaps[CX.clamp(Math.round(it), 0, IT2)];

    g.font = '12.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillStyle = T.tx2;
    g.fillText('input particles (SNR ' + v.snr.toFixed(2) + ')', 8, 6);
    g.fillText('class averages \u2014 iteration ' + Math.round(it) + ' of ' + IT2, 262, 6);

    /* nine raw particles */
    for (let i = 0; i < 9; i++) {
      const r = i / 3 | 0, c = i % 3;
      ctx.image([8 + c * 72, 24 + r * 72, 68, 68], S.imgs[i], NS2, NS2,
        { cmap: 'emgray', percentile: 0.02, smooth: true });
    }

    /* class averages */
    const K = S.K, avail = 915 - 262, w = avail / K;
    const tot = snap.occ.reduce((a, b) => a + b, 0) || 1;
    for (let c = 0; c < K; c++) {
      const pan = ctx.image([262 + c * w, 22, w - 6, 212], snap.refs[c], NS2, NS2,
        { cmap: 'emgray', percentile: 0.005, smooth: true,
          xlabel: it === 0 ? 'random seed' : (snap.occ[c] + ' / ' + NP2 +
                  '  (' + (100 * snap.occ[c] / tot).toFixed(0) + '%)') });
      g.save();
      g.strokeStyle = CX.cycle()[c % CX.cycle().length]; g.lineWidth = 2;
      g.strokeRect(pan.x + 0.5, pan.y + 0.5, pan.side, pan.side);
      g.restore();
    }

    /* occupancy history */
    const xs = CX.linspace(0, IT2, IT2 + 1);
    const pl = ctx.plot({
      rect: [8, 248, 905, 246], xlim: [0, IT2], ylim: [0, 70],
      xlabel: 'EM iteration', ylabel: 'class occupancy (%)',
      title: 'Class occupancies converging',
      margin: { l: 62, r: 20, t: 26, b: 42 },
      xfmt: x => x.toFixed(0),
    });
    const cyc = CX.cycle();
    for (let c = 0; c < K; c++) {
      const ys = [];
      for (let i = 0; i <= IT2; i++) {
        const o = S.snaps[i].occ, t2 = o.reduce((a, b) => a + b, 0);
        ys.push(i === 0 ? NaN : 100 * o[c] / (t2 || 1));
      }
      pl.line(xs, ys, { color: cyc[c % cyc.length], width: 1.8, label: 'class ' + (c + 1) });
    }
    pl.hline(100 / 4, { color: T.tx3, dash: [3, 3] });
    pl.ann(IT2 * 0.30, 4.5, '25% dashed = an equal split over the four true views',
           { color: T.tx3, align: 'left' });
    pl.vline(it, { color: T.tx2, width: 1.4, dash: [4, 4] });
    pl.legend({ loc: 'tr' });

    const nj = S.truth.filter(t => t < 0).length;
    ctx.readout(
      '<b>' + CXV.provenance('trpv1_overview') + '</b><br>' +
      NP2 + ' simulated particles (' + nj + ' junk), ' + NS2 + '\u00d7' + NS2 +
      ' px at ' + S.apix.toFixed(2) + ' ' + ANG + '/px after downsampling (Nyquist ' +
      (2 * S.apix).toFixed(1) + ' ' + ANG + ') &nbsp;\u00b7&nbsp; ' + NANG +
      ' in-plane angles searched &nbsp;\u00b7&nbsp; references low-passed to <b>' +
      (it === 0 ? 18 : S.lim(Math.round(it))).toFixed(1) + ' ' + ANG +
      '</b> at this iteration &nbsp;\u00b7&nbsp; iteration <b>' + Math.round(it) + '</b><br>' +
      '<span class="k">Occupancies now: ' +
      snap.occ.map((o, i) => 'class ' + (i + 1) + ' = ' + o).join(', ') +
      '. No resolution claim is made here: these are 2-D averages of a down-sampled ' +
      'projection, far coarser than the 2.87 ' + ANG + ' at which EMD-65644 was deposited.</span>'
    );
  }
});

/* ===================================================================== */
/* 3. Animated refinement convergence with a live FSC                    */
/* ===================================================================== */

const RCACHE = {};
const IT3 = 14, N3 = 64;

/* radial index of a Fourier pixel on an n x n grid */
function radIdx(n) {
  const r = new Int32Array(n * n);
  for (let y = 0; y < n; y++) {
    const fy = y > n / 2 ? y - n : y;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      r[y * n + x] = Math.min(n / 2 - 1, Math.round(Math.sqrt(fx * fx + fy * fy)));
    }
  }
  return r;
}

function buildRefine(ssnr0, leak) {
  const key = ssnr0.toFixed(1) + '|' + leak.toFixed(2);
  if (RCACHE[key]) return RCACHE[key];
  const vol = CXV.map('apoferritin_overview');
  if (!vol) return null;
  const n = N3, ap = vol.apix, nb = n / 2;
  const proj = vol.project(2), sd0 = rms(proj) || 1;
  const base = new Float32Array(n * n);
  for (let i = 0; i < base.length; i++) base[i] = proj[i] / sd0;

  /* radial amplitude profile of the real density's projection */
  const rid = radIdx(n);
  const sr = Float64Array.from(base), si = new Float64Array(n * n);
  CX.fft2(sr, si, n, false);
  const spow = new Float64Array(nb), scnt = new Float64Array(nb);
  for (let p = 0; p < n * n; p++) { spow[rid[p]] += sr[p] * sr[p] + si[p] * si[p]; scnt[rid[p]]++; }
  const samp = new Float64Array(nb);
  for (let r = 0; r < nb; r++) samp[r] = Math.sqrt(spow[r] / (scnt[r] || 1));

  /* two independent white-noise fields, in Fourier space */
  const rnd = CX.rng(99);
  const wAr = new Float64Array(n * n), wAi = new Float64Array(n * n);
  const wBr = new Float64Array(n * n), wBi = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) { wAr[i] = CX.gaussian(rnd); wBr[i] = CX.gaussian(rnd); }
  CX.fft2(wAr, wAi, n, false); CX.fft2(wBr, wBi, n, false);
  const wpow = new Float64Array(nb);
  for (let p = 0; p < n * n; p++) wpow[rid[p]] += wAr[p] * wAr[p] + wAi[p] * wAi[p];
  const wamp = new Float64Array(nb);
  for (let r = 0; r < nb; r++) wamp[r] = Math.sqrt(wpow[r] / (scnt[r] || 1)) || 1;

  const mix = Math.sqrt(Math.max(0, 1 - leak * leak));
  const steps = [];
  for (let i = 0; i <= IT3; i++) {
    /* the resolution at which the spectral SNR is designed to reach 1/6,
       improving as more particles are averaged into the reconstruction */
    const dTarget = 5.0 + 22 * Math.exp(-i / 2.6);
    const ki = 1 / dTarget;
    const B = 2 * Math.log(ssnr0 * 6) / (ki * ki);
    /* shape the white noise so that SSNR(k) = ssnr0 exp(-B k^2 / 2) */
    const ar = new Float64Array(n * n), ai = new Float64Array(n * n);
    const br = new Float64Array(n * n), bi = new Float64Array(n * n);
    for (let p = 0; p < n * n; p++) {
      const r = rid[p], k = r / (n * ap);
      const ssnr = Math.max(1e-6, ssnr0 * Math.exp(-B * k * k / 2));
      const s = samp[r] / Math.sqrt(ssnr) / wamp[r];
      const na_r = wAr[p] * s, na_i = wAi[p] * s;
      const nb_r = wBr[p] * s, nb_i = wBi[p] * s;
      ar[p] = na_r; ai[p] = na_i;
      br[p] = leak * na_r + mix * nb_r; bi[p] = leak * na_i + mix * nb_i;
    }
    CX.fft2(ar, ai, n, true); CX.fft2(br, bi, n, true);
    const A = new Float32Array(n * n), Bh = new Float32Array(n * n), M = new Float32Array(n * n);
    for (let p = 0; p < n * n; p++) {
      A[p] = base[p] + ar[p];
      Bh[p] = base[p] + br[p];
      M[p] = 0.5 * (A[p] + Bh[p]);
    }
    const fr = smooth3(frc(A, Bh, n));
    /* the map a refinement actually writes out each iteration is weighted by
       the figure of merit 2 FSC / (1 + FSC) derived from the two half-sets */
    function fom(img) {
      const xr = Float64Array.from(img), xi = new Float64Array(n * n);
      CX.fft2(xr, xi, n, false);
      for (let p = 0; p < n * n; p++) {
        const f = fr[rid[p]];
        const w = CX.clamp(2 * f / (1 + f), 0, 1);
        xr[p] *= w; xi[p] *= w;
      }
      CX.fft2(xr, xi, n, true);
      return Float32Array.from(xr);
    }
    steps.push({ A: fom(A), M: fom(M), fr: fr, dTarget: dTarget,
                 res: resAt(fr, n, ap, 0.143) });
  }
  const res = { steps: steps, apix: ap, nyq: vol.nyquist() };
  RCACHE[key] = res;
  return res;
}

CX.widget('w15-refine', {
  title: 'Animated refinement: the map and the number improve together',
  caption: 'Press play. The ground truth is the REAL deposited apoferritin density EMD-68809; ' +
           'the two half-maps are SIMULATED by adding to its projection two independent noise ' +
           'fields, spectrally shaped so that the signal-to-noise ratio crosses 1/6 at a ' +
           'design resolution that tightens each iteration, as it does when more particles are ' +
           'averaged. The correlation curve is then computed honestly from those two half-maps ' +
           'and the resolution read off at 0.143 - it should recover the design value. Now ' +
           'raise "noise shared between half-sets": the reported resolution improves while the ' +
           'map does not. That is what a too-tight mask, or a broken gold-standard split, does ' +
           'to you.',
  hint: 'press play, then raise the noise leakage',
  width: 920, height: 486,
  controls: [
    { id:'go',    label:'Play', type:'play', value:false },
    { id:'it',    label:'Refinement iteration', min:0, max:IT3, step:1, value:0 },
    { id:'ssnr',  label:'Peak spectral SNR', min:20, max:400, step:20, value:200 },
    { id:'leak',  label:'Noise shared between half-sets', min:0, max:0.9, step:0.05, value:0 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const it = CXV.timeline(v, ctx, { play:'go', pos:'it', max:IT3, period:9 });
    const R = buildRefine(v.ssnr, v.leak);
    if (!R) { noMap(g, ctx, 'apoferritin_overview'); return; }
    const i = CX.clamp(Math.round(it), 0, IT3), st = R.steps[i];

    ctx.image([6, 8, 215, 232], st.A, N3, N3, {
      cmap: 'emgray', percentile: 0.005, smooth: true,
      title: 'half-map A alone', xlabel: 'one of the two independent halves' });
    ctx.image([224, 8, 215, 232], st.M, N3, N3, {
      cmap: 'emgray', percentile: 0.005, smooth: true,
      title: 'merged reconstruction', xlabel: 'iteration ' + i + ' of ' + IT3 });

    /* ---- the correlation curve ---- */
    const nb = st.fr.length;
    const ks = [], ys = [];
    for (let r = 1; r < nb; r++) { ks.push(r / (N3 * R.apix)); ys.push(st.fr[r]); }
    const kmaxp = (nb - 1) / (N3 * R.apix);
    const q = ctx.plot({
      rect: [452, 4, 463, 240], xlim: [0, kmaxp], ylim: [-0.08, 1.06],
      xlabel: 'spatial frequency k (' + IA + ')', ylabel: 'half-map FRC',
      title: 'Half-map correlation (2-D analogue of the FSC)',
      margin: { l: 72, r: 16, t: 26, b: 44 },
      xfmt: x => x.toFixed(2), yticks: [0, 0.143, 0.5, 1],
      yfmt: y => (Math.abs(y - 0.143) < 1e-6 ? '0.143' : y.toFixed(1)),
    });
    q.hline(0, { color: T.line, dash: null });
    q.hline(0.143, { color: T.ac4, dash: [5, 4] });
    q.line(ks, ys, { color: T.ac, width: 2 });
    const kr = 1 / st.res;
    if (kr < kmaxp) {
      q.vline(kr, { color: T.ac3, width: 1.6, dash: null });
      q.ann(kr, 0.78, ' ' + st.res.toFixed(1) + ' ' + ANG, { color: T.ac3, align: 'left', box: true });
    }

    /* ---- resolution history ---- */
    const xs = [], rmeas = [], rnom = [];
    for (let j = 0; j <= IT3; j++) { xs.push(j); rmeas.push(R.steps[j].res); rnom.push(R.steps[j].dTarget); }
    const pl = ctx.plot({
      rect: [6, 250, 909, 232], xlim: [0, IT3], ylim: [3.5, 30],
      xlabel: 'refinement iteration', ylabel: 'resolution (' + ANG + ')',
      title: 'Measured resolution at FRC = 0.143 versus the design resolution of the half-maps',
      margin: { l: 62, r: 20, t: 26, b: 42 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
    });
    pl.line(xs, rnom, { color: T.ac5, width: 1.6, dash: [5, 4], label: 'design resolution' });
    pl.line(xs, rmeas, { color: T.ac, width: 2.2, label: 'measured at 0.143' });
    pl.points([i], [st.res], { color: T.ac3, size: 5 });
    pl.hline(R.nyq, { color: T.ac4, dash: [3, 3] });
    pl.ann(IT3 * 0.02, R.nyq + 0.6, 'display Nyquist of this volume, ' + R.nyq.toFixed(1) + ' ' + ANG,
           { color: T.ac4, align: 'left' });
    pl.legend({ loc: 'tr' });

    const over = st.res < st.dTarget * 0.92;
    ctx.readout(
      '<b>' + CXV.provenance('apoferritin_overview') + '</b><br>' +
      'iteration <b>' + i + '</b> &nbsp;\u00b7&nbsp; design resolution of the half-maps <b>' +
      st.dTarget.toFixed(1) + ' ' + ANG + '</b> &nbsp;\u00b7&nbsp; measured at FRC = 0.143 <b>' +
      st.res.toFixed(2) + ' ' + ANG + '</b> &nbsp;\u00b7&nbsp; shared noise ' +
      (100 * v.leak).toFixed(0) + '%<br>' +
      (over
        ? '<span class="k" style="color:var(--ac4)">The measured value is now better than the ' +
          'resolution the half-maps were actually built to. That cannot come from signal: the ' +
          'correlation is being carried by noise the two half-sets share.</span>'
        : '<span class="k">Measured and nominal agree, as they should when the two half-sets ' +
          'are independent. Nothing finer than the ' + R.nyq.toFixed(1) + ' ' + ANG +
          ' display Nyquist of this volume is being claimed.</span>')
    );
  }
});

/* ===================================================================== */
/* 4. Diagnostic gallery                                                 */
/* ===================================================================== */

const GCACHE = {};

/* --- case 0: a power spectrum and a wrong CTF fit --- */
function ctfZeroK(n, lam, cs, dfA, w) {
  const target = -n * Math.PI + Math.asin(w);
  const A = 0.5 * cs * 1e7 * lam * lam * lam, B = -lam * dfA, C = -target / Math.PI;
  const disc = B * B - 4 * A * C;
  if (disc < 0) return NaN;
  const r1 = (-B - Math.sqrt(disc)) / (2 * A), r2 = (-B + Math.sqrt(disc)) / (2 * A);
  const pos = [r1, r2].filter(r => r > 0);
  if (!pos.length) return NaN;
  return Math.sqrt(Math.min.apply(null, pos));
}

function gCase0() {
  if (GCACHE.c0) return GCACHE.c0;
  const n = 200, ap = 1.5, lam = P.lambda(3e5), cs = 2.7;
  const df1 = 1.52e4, df2 = 1.40e4, ast = 0.6, dfFit = 1.02e4;
  const spec = new Float32Array(n * n);
  const rnd = CX.rng(5), dk = 1 / (n * ap), c = n / 2;
  /* left half: a simulated measured spectrum.  right half: the model at the
     fitted defocus - the standard side-by-side CTFFIND diagnostic. */
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const fx = x - c, fy = y - c, k = Math.hypot(fx, fy) * dk;
    const az = Math.atan2(fy, fx);
    const env = Math.exp(-90 * k * k / 2);
    let val;
    if (x < c) {
      const df = 0.5 * (df1 + df2) + 0.5 * (df1 - df2) * Math.cos(2 * (az - ast));
      const ct = P.ctf(k, lam, cs, df, 0.07);
      val = ct * ct * env;
      val += 0.5 * Math.exp(-Math.pow((k - 1 / 3.7) / 0.008, 2));   /* crystalline ice ring */
      val *= (1 + 0.45 * CX.gaussian(rnd));
    } else {
      const ct = P.ctf(k, lam, cs, dfFit, 0.07);
      val = ct * ct * env;
    }
    spec[y * n + x] = Math.max(0, val) + 0.015;
  }
  /* radial profile of the measured half, for the fit-quality curve */
  const nb = Math.floor(n / 2);
  const prof = new Float64Array(nb), cnt = new Float64Array(nb);
  for (let y = 0; y < n; y++) for (let x = 0; x < c; x++) {
    const r = Math.round(Math.hypot(x - c, y - c));
    if (r < nb) { prof[r] += spec[y * n + x]; cnt[r]++; }
  }
  for (let r = 0; r < nb; r++) prof[r] /= (cnt[r] || 1);
  const W = 18;
  function bandCC(dfA) {
    const ks = [], cc = [];
    for (let r0 = 5; r0 + W < nb; r0 += 2) {
      let sa = 0, sb = 0, sab = 0, saa = 0, sbb = 0, m = 0;
      for (let r = r0; r < r0 + W; r++) {
        const k = r * dk;
        const md = Math.pow(P.ctf(k, lam, cs, dfA, 0.07), 2) * Math.exp(-90 * k * k / 2);
        sa += prof[r]; sb += md; sab += prof[r] * md;
        saa += prof[r] * prof[r]; sbb += md * md; m++;
      }
      const num = sab - sa * sb / m;
      const den = Math.sqrt(Math.max(1e-12, (saa - sa * sa / m) * (sbb - sb * sb / m)));
      const kc = (r0 + W / 2) * dk;
      ks.push(1 / kc); cc.push(CX.clamp(num / den, -0.4, 1));
    }
    return { d: ks, cc: cc };
  }
  const zeros = [];
  for (let m = 1; m <= 7; m++) {
    const z = ctfZeroK(m, lam, cs, dfFit, 0.07);
    if (Number.isFinite(z)) zeros.push(z);
  }
  GCACHE.c0 = { spec: spec, n: n, dk: dk, kmax: (n / 2) * dk,
                good: bandCC(0.5 * (df1 + df2)), bad: bandCC(dfFit), zeros: zeros,
                dfTrue: 0.5 * (df1 + df2) / 1e4, dfFit: dfFit / 1e4 };
  return GCACHE.c0;
}

/* --- case 1: a gallery of 2D classes, mostly junk --- */
function gCase1() {
  if (GCACHE.c1) return GCACHE.c1;
  const vol = CXV.map('trpv1_overview');
  if (!vol) return null;
  const n = 48, mask = diskMask(n, n * 0.45, 3), rnd = CX.rng(31);
  function fromView(phi, th) {
    const pr = resample(vol.rotproj(phi, th, 0), vol.n, n, vol.n / n);
    const o = new Float32Array(n * n), s = rms(pr) || 1;
    for (let i = 0; i < o.length; i++) o[i] = pr[i] / s * mask[i];
    return o;
  }
  const side = fromView(0, 90), top = fromView(0, 0);
  function noisy(img, lev) {
    const o = new Float32Array(n * n);
    for (let i = 0; i < o.length; i++) o[i] = img[i] + lev * CX.gaussian(rnd) * mask[i];
    return o;
  }
  const edge = new Float32Array(n * n), ring = new Float32Array(n * n),
        ice = new Float32Array(n * n), agg = new Float32Array(n * n),
        pure = new Float32Array(n * n), pair = new Float32Array(n * n);
  const c = (n - 1) / 2;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = y * n + x, r = Math.hypot(x - c, y - c);
    edge[i] = (1 / (1 + Math.exp(-(x - n * 0.42) / 1.6)) * 2.2 + 0.25 * CX.gaussian(rnd)) * mask[i];
    ring[i] = (1.6 * Math.cos(r * 0.95) * Math.exp(-r / 22) + 0.25 * CX.gaussian(rnd)) * mask[i];
    ice[i] = (2.6 * Math.exp(-((x - c * 0.6) * (x - c * 0.6) + (y - c * 1.35) * (y - c * 1.35)) / 60)
              + 0.25 * CX.gaussian(rnd)) * mask[i];
    agg[i] = (1.5 * Math.exp(-((x - c * 0.7) * (x - c * 0.7) + (y - c * 0.8) * (y - c * 0.8)) / 40)
            + 1.3 * Math.exp(-((x - c * 1.4) * (x - c * 1.4) + (y - c * 1.3) * (y - c * 1.3)) / 55)
            + 1.1 * Math.exp(-((x - c * 1.1) * (x - c * 1.1) + (y - c * 0.5) * (y - c * 0.5)) / 30)
            + 0.3 * CX.gaussian(rnd)) * mask[i];
    pure[i] = 0.9 * CX.gaussian(rnd) * mask[i];
  }
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = y * n + x;
    const xa = Math.round(x + n * 0.18), xb = Math.round(x - n * 0.18);
    let s = 0;
    if (xa >= 0 && xa < n) s += side[y * n + xa];
    if (xb >= 0 && xb < n) s += side[y * n + xb];
    pair[i] = (s + 0.3 * CX.gaussian(rnd)) * mask[i];
  }
  GCACHE.c1 = { n: n, panels: [
    { im: noisy(side, 0.22), occ: 18, good: true,  lab: 'side view' },
    { im: noisy(top, 0.22),  occ: 11, good: true,  lab: 'top view' },
    { im: edge, occ: 14, good: false, lab: 'carbon / hole edge' },
    { im: ice,  occ: 9,  good: false, lab: 'ice contamination' },
    { im: agg,  occ: 12, good: false, lab: 'aggregate' },
    { im: pure, occ: 21, good: false, lab: 'noise class' },
    { im: pair, occ: 8,  good: false, lab: 'two particles per box' },
    { im: ring, occ: 7,  good: false, lab: 'concentric rings' },
  ] };
  return GCACHE.c1;
}

/* --- case 2: a too-tight mask inflating the correlation --- */
function gCase2() {
  if (GCACHE.c2) return GCACHE.c2;
  const vol = CXV.map('apoferritin_overview');
  if (!vol) return null;
  const n = vol.n, ap = vol.apix;
  const proj = vol.project(2), s0 = rms(proj) || 1;
  const base = new Float32Array(n * n);
  for (let i = 0; i < base.length; i++) base[i] = proj[i] / s0;
  const sig = CXV.lowpass2(base, n, ap, 7.0, { soft: 2 });
  const ss = rms(sig) || 1, rnd = CX.rng(77);
  const A = new Float32Array(n * n), B = new Float32Array(n * n);
  for (let i = 0; i < A.length; i++) {
    A[i] = sig[i] + 0.45 * ss * CX.gaussian(rnd);
    B[i] = sig[i] + 0.45 * ss * CX.gaussian(rnd);
  }
  const loose = diskMask(n, n * 0.40, 6);
  const tight = diskMask(n, n * 0.21, 0.8);
  function masked(img, m) { const o = new Float32Array(n * n); for (let i = 0; i < o.length; i++) o[i] = img[i] * m[i]; return o; }
  const fr0 = smooth3(frc(A, B, n));
  const frL = smooth3(frc(masked(A, loose), masked(B, loose), n));
  const frT = smooth3(frc(masked(A, tight), masked(B, tight), n));
  GCACHE.c2 = { n: n, ap: ap, img: masked(sig, tight), sig: sig,
                rTight: n * 0.21, rLoose: n * 0.40,
                fr0: fr0, frL: frL, frT: frT,
                res0: resAt(fr0, n, ap, 0.143), resL: resAt(frL, n, ap, 0.143),
                resT: resAt(frT, n, ap, 0.143) };
  return GCACHE.c2;
}

/* --- case 3: preferred orientation --- */
function gCase3() {
  if (GCACHE.c3) return GCACHE.c3;
  const vol = CXV.map('apoferritin_overview');
  if (!vol) return null;
  const n = vol.n, ap = vol.apix;
  const proj = vol.project(2), s0 = rms(proj) || 1;
  const base = new Float32Array(n * n);
  for (let i = 0; i < base.length; i++) base[i] = proj[i] / s0;
  /* anisotropic filter: the direction that was never viewed stays blurred */
  const re = Float64Array.from(base), im = new Float64Array(n * n);
  CX.fft2(re, im, n, false);
  const dk = 1 / (n * ap);
  for (let y = 0; y < n; y++) {
    const fy = y > n / 2 ? y - n : y;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      const kx = fx * dk, ky = fy * dk;
      const w = Math.exp(-Math.pow(ky / 0.035, 2)) + Math.exp(-Math.pow(kx / 0.16, 2)) * 0.0;
      const g2 = Math.exp(-Math.pow(kx / 0.16, 2) - Math.pow(ky / 0.035, 2));
      const wt = Math.max(g2, Math.exp(-Math.pow(Math.hypot(kx, ky) / 0.05, 2)));
      const p = y * n + x;
      re[p] *= wt; im[p] *= wt;
      if (w < 0) { re[p] = 0; im[p] = 0; }
    }
  }
  CX.fft2(re, im, n, true);
  const smear = new Float32Array(n * n);
  for (let i = 0; i < smear.length; i++) smear[i] = re[i];
  /* orientation distribution concentrated around one viewing direction (the y axis),
     which leaves a missing cone around k_y: the map smears along y */
  const rnd = CX.rng(13), phis = [], thetas = [];
  for (let i = 0; i < 600; i++) {
    phis.push(CX.clamp(90 + 12 * CX.gaussian(rnd), 0, 360));
    thetas.push(CX.clamp(90 + 9 * CX.gaussian(rnd), 0, 180));
  }
  for (let i = 0; i < 40; i++) { phis.push(rnd() * 360); thetas.push(rnd() * 180); }
  GCACHE.c3 = { n: n, smear: smear, iso: base, phis: phis, thetas: thetas };
  return GCACHE.c3;
}

const CASES = [
  'CTF estimation: is this fit any good?',
  '2D classification: which classes would you keep?',
  'Masking: why does this FSC look like that?',
  'Orientations: what is wrong with this refinement?',
];
const VERDICT = [
  '<b>Bad CTF fit \u2014 defocus underestimated.</b> Follow any ring across the divider: near ' +
  'the origin the measured and modelled rings meet, but by half way out the model ring is ' +
  'clearly outside the measured one and the two are in antiphase at the edge. Too widely ' +
  'spaced zeros mean too small a fitted defocus (ring spacing \u0394k = 1/(2\u03bb\u0394f k), ' +
  'so smaller \u0394f gives wider rings). The measured half is also elliptical and the model ' +
  'half circular: the astigmatism was not fitted. The fit-quality curve collapses past about ' +
  '8 ' + ANG + ' while a correct fit holds correlation to 4 ' + ANG + ', and there is a ' +
  'crystalline-ice ring at 3.7 ' + ANG + ' that the fit keeps trying to explain. Fix: widen ' +
  'the defocus search range, enable astigmatism, set the high-resolution fit limit inside the ' +
  'ice ring, refit. <i>(Both halves of the spectrum and both curves are computed from a ' +
  'simulated CTF; no real micrograph is involved.)</i>',

  '<b>Junk-dominated 2D classification.</b> Keep the two outlined in green \u2014 the side and ' +
  'top views with internal detail \u2014 which hold 29% of the particles. Discard: the ' +
  'straight bright edge (carbon film or hole rim), the off-centre bright blob (ice ' +
  'contamination), the multi-lobed class (aggregate), the featureless disc (a noise class, and ' +
  'at 21% the largest class in the set, which is the usual sign of an over-permissive picking ' +
  'threshold), the class with two copies side by side (inter-particle distance too small), and ' +
  'the concentric-ring class. Note that discarding 71% of the particles here is normal and ' +
  'correct. <i>(The two good classes are real projections of EMD-65644 plus noise; the six junk ' +
  'classes are simulated.)</i>',

  '<b>The mask is far too tight and its edge is too sharp.</b> The tight-mask curve never ' +
  'falls through 0.143 at all, so the job will report the Nyquist limit as its "resolution". ' +
  'A curve pinned at Nyquist means either that the sampling is limiting or, as here, that ' +
  'something other than signal is holding the curve up. The loose-mask curve decays smoothly and crosses properly. ' +
  'A mask is a multiplication in real space, hence a convolution in Fourier space, so applying ' +
  'the same sharp-edged mask to both half-maps correlates their noise \u2014 the narrower the ' +
  'edge, the wider the kernel, the more correlation. The image shows the second symptom: real ' +
  'density amputated at the mask boundary. Fix: dilate the mask by several pixels and use a ' +
  '5\u20138 px raised-cosine edge, and always read the phase-randomised curve alongside. ' +
  '<i>(Half-maps are the real EMD-68809 projection plus independent simulated noise; the three ' +
  'correlation curves are computed from them.)</i>',

  '<b>Preferred orientation.</b> The Euler plot shows almost every particle within about ' +
  '20\u201330\u00b0 of a single viewing direction (\u03c6 = 90\u00b0, \u03b8 = 90\u00b0): a cluster, not a sphere. ' +
  'The reconstruction is therefore missing a cone of Fourier space, and the map is smeared along ' +
  'that viewing direction \u2014 compare the two images. The global FSC can still look healthy, because the FSC ' +
  'averages over all directions and can hide anisotropy; you need a directional measure such as 3D-FSC ' +
  'sphericity. This is a grid problem, not a processing problem: a support film, a surfactant, ' +
  'or tilted collection. <i>(The smeared panel is the real EMD-68809 projection with a ' +
  'simulated missing-cone filter applied.)</i>',
];

CX.widget('w15-gallery', {
  title: 'Diagnostic gallery: four classic failure signatures',
  caption: 'Four things that go wrong, drawn the way you would actually meet them. Step through ' +
           'with the case slider (or press play to auto-advance), decide what is wrong, then ' +
           'tick reveal. Each readout says which parts are real deposited density and which are ' +
           'simulated.',
  hint: 'diagnose, then tick reveal',
  width: 920, height: 440,
  controls: [
    { id:'go',     label:'Auto-advance', type:'play', value:false },
    { id:'cs',     label:'Case', min:0, max:3, step:1, value:0 },
    { id:'reveal', label:'Reveal the diagnosis', type:'check', value:false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const cse = CX.clamp(Math.round(CXV.timeline(v, ctx, { play:'go', pos:'cs', max:3, period:6 })), 0, 3);
    g.font = '600 13.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'top'; g.fillStyle = T.tx;
    g.fillText('Case ' + (cse + 1) + ' of 4 \u2014 ' + CASES[cse], 10, 6);

    let note = '';

    if (cse === 0) {
      const C = gCase0();
      const pan = ctx.image([8, 26, 400, 400], C.spec, C.n, C.n, {
        cmap: 'inferno', percentile: 0.008, smooth: false,
        title: 'measured spectrum (left) against the fit (right)',
        xlabel: 'simulated; true defocus ' + C.dfTrue.toFixed(2) +
                ' \u00b5m, fitted ' + C.dfFit.toFixed(2) + ' \u00b5m' });
      const cx0 = pan.x + pan.side / 2, cy0 = pan.y + pan.side / 2;
      g.save(); g.strokeStyle = '#7ee787'; g.lineWidth = 1.1; g.setLineDash([3, 4]);
      C.zeros.forEach(function (z) {
        const rr = z / C.kmax * pan.side / 2;
        if (rr < pan.side / 2 - 1) { g.beginPath(); g.arc(cx0, cy0, rr, 0, 6.2832); g.stroke(); }
      });
      g.setLineDash([]); g.strokeStyle = '#ffffff'; g.lineWidth = 1;
      g.beginPath(); g.moveTo(cx0, pan.y); g.lineTo(cx0, pan.y + pan.side); g.stroke();
      g.restore();
      g.font = '11px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'left'; g.textBaseline = 'top';
      g.fillStyle = '#7ee787';
      g.fillText('green: zeros of the fitted CTF', pan.x + 6, pan.y + 6);

      const q = ctx.plot({
        rect: [418, 26, 495, 400], xlim: [25, 3], ylim: [-0.45, 1.12],
        xlabel: 'resolution (' + ANG + ')', ylabel: 'fit cross-correlation',
        title: 'CTF fit quality against resolution',
        margin: { l: 60, r: 18, t: 26, b: 44 },
        xticks: [25, 20, 15, 10, 8, 6, 5, 4, 3], xfmt: x => x.toFixed(0),
      });
      q.hline(0, { color: T.line, dash: null });
      q.line(C.good.d, C.good.cc, { color: T.ac3, width: 2 });
      q.line(C.bad.d, C.bad.cc, { color: T.ac4, width: 2 });
      q.ann(18, 1.02, 'correct defocus', { color: T.ac3, align: 'left' });
      q.ann(18, -0.14, 'the fit shown on the left', { color: T.ac4, align: 'left' });
      q.vline(3.7, { color: T.ac2, dash: [3, 3] });
      q.ann(3.7, 0.95, 'ice ring ', { color: T.ac2, align: 'right' });
      note = 'Follow a bright ring across the white divider into the model half, and watch ' +
             'where the red curve falls away.';

    } else if (cse === 1) {
      const C = gCase1();
      if (!C) { noMap(g, ctx, 'trpv1_overview'); return; }
      const w = 226, h = 196;
      C.panels.forEach(function (pp, idx) {
        const col = idx % 4, row = idx / 4 | 0;
        const pan = ctx.image([8 + col * w, 28 + row * h, w - 8, h - 12], pp.im, C.n, C.n, {
          cmap: 'emgray', percentile: 0.01, smooth: true,
          xlabel: pp.occ + '% of particles' });
        if (v.reveal) {
          g.save();
          g.strokeStyle = pp.good ? T.ac3 : T.ac4; g.lineWidth = 2.5;
          g.strokeRect(pan.x + 1, pan.y + 1, pan.side - 2, pan.side - 2);
          g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
          g.fillStyle = pp.good ? T.ac3 : T.ac4;
          g.textAlign = 'center'; g.textBaseline = 'top';
          g.fillText(pp.good ? 'KEEP \u2014 ' + pp.lab : pp.lab, pan.x + pan.side / 2, pan.y + 4);
          g.restore();
        }
      });
      note = 'Eight class averages with their occupancies. Which would you select?';

    } else if (cse === 2) {
      const C = gCase2();
      if (!C) { noMap(g, ctx, 'apoferritin_overview'); return; }
      const pan = ctx.image([8, 26, 400, 400], C.img, C.n, C.n, {
        cmap: 'emgray', percentile: 0.005, smooth: true,
        title: 'half-map after the tight mask',
        xlabel: 'real EMD-68809 projection, simulated noise and mask' });
      const sc = pan.side / C.n, cx0 = pan.x + pan.side / 2, cy0 = pan.y + pan.side / 2;
      g.save(); g.lineWidth = 1.6;
      g.setLineDash([5, 4]); g.strokeStyle = T.ac4;
      g.beginPath(); g.arc(cx0, cy0, C.rTight * sc, 0, 6.2832); g.stroke();
      g.strokeStyle = T.ac3;
      g.beginPath(); g.arc(cx0, cy0, C.rLoose * sc, 0, 6.2832); g.stroke();
      g.restore();
      g.font = '11px ui-sans-serif,system-ui,sans-serif'; g.textAlign = 'left'; g.textBaseline = 'top';
      g.fillStyle = T.ac4; g.fillText('tight mask', pan.x + 6, pan.y + 6);
      g.fillStyle = T.ac3; g.fillText('sensible mask', pan.x + 6, pan.y + 20);

      const nb = C.fr0.length, ks = [];
      for (let r = 1; r < nb; r++) ks.push(r / (C.n * C.ap));
      const cut = a => Array.prototype.slice.call(a, 1);
      const q = ctx.plot({
        rect: [418, 26, 495, 400], xlim: [0, (nb - 1) / (C.n * C.ap)], ylim: [-0.1, 1.05],
        xlabel: 'spatial frequency k (' + IA + ')', ylabel: 'half-map FRC',
        title: 'The same data, three masks',
        margin: { l: 70, r: 16, t: 26, b: 44 }, xfmt: x => x.toFixed(2),
        yticks: [0, 0.143, 0.5, 1],
        yfmt: y => (Math.abs(y - 0.143) < 1e-6 ? '0.143' : y.toFixed(1)),
      });
      q.hline(0, { color: T.line, dash: null });
      q.hline(0.143, { color: T.tx3, dash: [5, 4] });
      q.line(ks, cut(C.frT), { color: T.ac4, width: 2.2,
        label: 'tight, sharp mask \u2014 ' + C.resT.toFixed(1) + ' ' + ANG +
               (C.resT <= 2 * C.ap + 1e-6 ? ' (= Nyquist)' : '') });
      q.line(ks, cut(C.frL), { color: T.ac3, width: 2,
        label: 'sensible soft mask \u2014 ' + C.resL.toFixed(1) + ' ' + ANG });
      q.line(ks, cut(C.fr0), { color: T.ac, width: 1.6, dash: [5, 4],
        label: 'no mask \u2014 ' + C.res0.toFixed(1) + ' ' + ANG });
      q.legend({ loc: 'bl' });
      note = 'Three correlation curves from identical half-maps. Only the mask differs.';

    } else {
      const C = gCase3();
      if (!C) { noMap(g, ctx, 'apoferritin_overview'); return; }
      const q = ctx.plot({
        rect: [8, 26, 470, 400], xlim: [0, 360], ylim: [0, 180],
        xlabel: 'azimuth \u03c6 (degrees)', ylabel: 'tilt \u03b8 (degrees)',
        title: 'Orientation distribution of the assigned particles',
        margin: { l: 58, r: 16, t: 26, b: 44 },
        xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0),
      });
      q.points(C.phis, C.thetas, { color: T.ac, size: 2.1, alpha: 0.5 });
      q.hline(70, { color: T.ac2, dash: [4, 4] });
      q.hline(110, { color: T.ac2, dash: [4, 4] });
      q.vline(55, { color: T.ac2, dash: [4, 4] });
      q.vline(125, { color: T.ac2, dash: [4, 4] });
      q.ann(130, 130, 'almost every particle inside this box',
            { color: T.ac2, align: 'left' });
      ctx.image([488, 92, 210, 248], C.iso, C.n, C.n, {
        cmap: 'emgray', percentile: 0.005, smooth: true,
        title: 'isotropic coverage', xlabel: 'real EMD-68809 projection' });
      ctx.image([702, 92, 210, 248], C.smear, C.n, C.n, {
        cmap: 'emgray', percentile: 0.005, smooth: true,
        title: 'with the missing cone', xlabel: 'simulated anisotropic filter' });
      note = 'Compare the two projections, and look at where the orientations actually sit.';
    }

    ctx.readout(v.reveal
      ? VERDICT[cse]
      : '<span class="k">' + note + ' Tick <b>reveal the diagnosis</b> when you have ' +
        'committed to an answer.</span>');
  }
});

})();
