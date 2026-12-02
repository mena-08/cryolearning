/* Chapter 90 widgets - a Fourier toolkit for cryo-EM */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const IA = '1/' + ANG;            /* inverse angstrom, ASCII-safe for canvas */
const DOT = ' \u00b7 ';

/* ------------------------------------------------------------ helpers -- */
function pearson(a, b) {
  const n = a.length;
  let ma = 0, mb = 0;
  for (let i = 0; i < n; i++) { ma += a[i]; mb += b[i]; }
  ma /= n; mb /= n;
  let sa = 0, sb = 0, sab = 0;
  for (let i = 0; i < n; i++) {
    const da = a[i] - ma, db = b[i] - mb;
    sa += da * da; sb += db * db; sab += da * db;
  }
  return sab / Math.sqrt(sa * sb + 1e-30);
}
function standardise(src) {
  const n = src.length, o = new Float64Array(n);
  let m = 0; for (let i = 0; i < n; i++) m += src[i]; m /= n;
  let s = 0; for (let i = 0; i < n; i++) { const d = src[i] - m; s += d * d; }
  s = Math.sqrt(s / n) || 1;
  for (let i = 0; i < n; i++) o[i] = (src[i] - m) / s;
  return o;
}
function wrapPi(x) { return Math.atan2(Math.sin(x), Math.cos(x)); }
function fcoord(i, n) { return i > n / 2 ? i - n : i; }
function noDensity(g, ctx, msg) {
  const T = CX.theme();
  g.fillStyle = T.tx2;
  g.font = '13px ui-sans-serif,system-ui,sans-serif';
  g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillText(msg, ctx.W / 2, ctx.H / 2);
  ctx.readout('<span class="k">Embedded EMDB density is not available in this build.</span>');
}

/* ====================================================================== */
/* 1. ANIMATED Fourier synthesis on real deposited density                */
/* ====================================================================== */
const SYNTH = {};
function synthPrep(name) {
  if (Object.prototype.hasOwnProperty.call(SYNTH, name)) return SYNTH[name];
  const vol = CXV.map(name);
  if (!vol) { SYNTH[name] = null; return null; }
  const n = vol.n, N = n * n;
  const img = vol.project(2);
  const re = new Float64Array(N), im = new Float64Array(N);
  for (let i = 0; i < N; i++) re[i] = img[i];
  CX.fft2(re, im, n, false);

  const maxR = n >> 1;
  const rad = new Int16Array(N);
  const shellPow = new Float64Array(maxR + 1), shellCnt = new Float64Array(maxR + 1);
  for (let y = 0; y < n; y++) {
    const fy = fcoord(y, n);
    for (let x = 0; x < n; x++) {
      const fx = fcoord(x, n), p = y * n + x;
      const r = Math.round(Math.sqrt(fx * fx + fy * fy));
      rad[p] = r;
      if (r <= maxR) { shellPow[r] += re[p] * re[p] + im[p] * im[p]; shellCnt[r] += 1; }
    }
  }
  let tot = 0; for (let r = 0; r <= maxR; r++) tot += shellPow[r];
  const cum = new Float64Array(maxR + 1), cnt = new Float64Array(maxR + 1),
        amp = new Float64Array(maxR + 1);
  let s = 0, c = 0;
  for (let r = 0; r <= maxR; r++) {
    s += shellPow[r]; c += shellCnt[r];
    cum[r] = s / (tot || 1); cnt[r] = c;
    amp[r] = Math.sqrt(shellPow[r] / Math.max(1, shellCnt[r]));
  }
  const la = new Float64Array(N);
  for (let i = 0; i < N; i++) la[i] = Math.log10(1e-3 + Math.sqrt(re[i] * re[i] + im[i] * im[i]));
  const lamm = CX.minmax(la);

  const full = Float64Array.from(img);
  const mm = CX.minmax(full);
  const o = {
    name: name, n: n, apix: vol.apix, re: re, im: im, rad: rad, maxR: maxR,
    cum: cum, cnt: cnt, amp: amp, logamp: CX.fftshift2(la, n),
    dk: 1 / (n * vol.apix), clim: mm, nyq: vol.nyquist(),
    laMax: lamm[1], laMin: Math.max(lamm[0], lamm[1] - 2.6),
    depos: vol.meta.deposited_res, emdb: vol.meta.emdb,
  };
  SYNTH[name] = o;
  return o;
}
function synthPartial(o, R) {
  const n = o.n, N = n * n;
  const re = new Float64Array(N), im = new Float64Array(N);
  for (let i = 0; i < N; i++) if (o.rad[i] <= R) { re[i] = o.re[i]; im[i] = o.im[i]; }
  CX.fft2(re, im, n, true);
  return re;
}

CX.widget('w90-synth', {
  title: 'Fourier synthesis: a real cryo-EM projection built one shell at a time',
  caption: 'Press Play and watch a genuine deposited density assemble out of plane waves, ' +
           'lowest spatial frequency first. Pause at any point and drag the shell slider to ' +
           'scrub. Left: the partial sum so far. Middle: the single shell that was just added ' +
           '(red positive, blue negative) - note how little each outer shell contributes in ' +
           'absolute terms and how much it changes the appearance. Right: the amplitude ' +
           'spectrum with the disc of included coefficients marked.',
  hint: 'press play, then scrub',
  width: 920, height: 476,
  controls: [
    { id: 'go',   label: 'Play', type: 'play', value: false },
    { id: 'shell', label: 'Shells included', min: 0, max: 32, step: 1, value: 6, unit: 'px' },
    { id: 'which', label: 'Map', type: 'select', value: 'apoferritin_overview',
      options: [['apoferritin_overview', 'EMD-68809 apoferritin'],
                ['trpv1_overview', 'EMD-65644 TRPV1']] },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const o = synthPrep(v.which);
    if (!o) { noDensity(g, ctx, 'Real EMDB density not available in this build.'); return; }
    const R = CXV.timeline(v, ctx, { play: 'go', pos: 'shell', max: o.maxR, period: 9 });
    const n = o.n;

    const cur = synthPartial(o, R);
    const prev = R > 0 ? synthPartial(o, R - 1) : new Float64Array(n * n);
    const inc = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) inc[i] = cur[i] - prev[i];

    const dcut = R > 0 ? 1 / (R * o.dk) : Infinity;
    const label = R === 0 ? 'DC only' : dcut.toFixed(1) + ' ' + ANG;

    ctx.image([8, 4, 292, 264], cur, n, n, {
      cmap: 'emgray', vmin: o.clim[0], vmax: o.clim[1],
      title: 'partial sum: k up to ' + label,
      xlabel: 'projection of ' + o.emdb + ' along z',
    });
    ctx.image([312, 4, 292, 264], inc, n, n, {
      cmap: 'rdbu', sym: true,
      title: R === 0 ? 'the DC term alone' : 'shell ' + R + ' only',
      xlabel: 'what this shell adds',
    });
    const pc = ctx.image([616, 4, 292, 264], o.logamp, n, n, {
      cmap: 'inferno', vmin: o.laMin, vmax: o.laMax,
      title: 'amplitude spectrum, log scale',
      xlabel: 'white circle = coefficients kept',
    });
    /* mark the included disc on the spectrum panel */
    const cx = pc.x + pc.side / 2, cy = pc.y + pc.side / 2, rp = pc.side * R / n;
    g.save();
    g.strokeStyle = '#ffffff'; g.lineWidth = 1.6; g.setLineDash([4, 3]);
    g.beginPath(); g.arc(cx, cy, Math.max(1.2, rp), 0, 6.2832); g.stroke();
    g.restore();

    /* radial amplitude profile with the kept band shaded */
    const ks = new Float64Array(o.maxR), as = new Float64Array(o.maxR);
    for (let r = 1; r <= o.maxR; r++) { ks[r - 1] = r * o.dk; as[r - 1] = Math.log10(o.amp[r] + 1e-6); }
    const lo = CX.minmax(as);
    const p = ctx.plot({
      rect: [6, 276, 908, 196], xlim: [0, o.maxR * o.dk], ylim: [lo[0] - 0.2, lo[1] + 0.45],
      xlabel: 'spatial frequency k (' + IA + ')',
      ylabel: 'log10 mean |F|',
      title: 'Radial amplitude profile - the shaded band is what the left-hand image contains',
      margin: { l: 70, r: 18, t: 26, b: 44 },
      xfmt: x => x.toFixed(2),
    });
    if (R > 0) p.rect(0, lo[0] - 0.2, R * o.dk, (lo[1] + 0.45) - (lo[0] - 0.2), { fill: T.ac, alpha: 0.14 });
    p.line(ks, as, { color: T.ac2, width: 1.8 });
    p.vline(R * o.dk, { color: T.ac, width: 1.8, dash: null });
    p.vline(1 / o.nyq, { color: T.tx3, dash: [3, 3] });
    p.ann(1 / o.nyq, lo[1] + 0.18, 'display Nyquist ' + o.nyq.toFixed(1) + ' ' + ANG + ' ',
      { color: T.tx3, align: 'right', box: true });
    p.ann(R * o.dk, lo[0] - 0.05, ' ' + label, { color: T.ac, align: 'left', box: true });

    ctx.readout(
      CXV.provenance(v.which) +
      '<br>shells kept: <b>' + R + ' of ' + o.maxR + '</b>' + DOT +
      'cut-off resolution <b>' + label + '</b>' + DOT +
      'Fourier coefficients used <b>' + o.cnt[R].toFixed(0) + '</b> of ' + (n * n) +
      ' (' + (100 * o.cnt[R] / (n * n)).toFixed(1) + '%)' + DOT +
      'power captured <b>' + (100 * o.cum[R]).toFixed(2) + '%</b>' +
      '<br><span class="k">Almost all of the power is in the DC term and the first few shells; ' +
      'the recognisable detail is in the rest. Deposited resolution ' + o.depos + ' ' + ANG +
      ', but this 64-voxel box is displayed at ' + o.nyq.toFixed(1) + ' ' + ANG +
      ' Nyquist, so nothing finer than that is shown here.</span>'
    );
  }
});

/* ====================================================================== */
/* 2. Amplitude / phase swap between two real maps                        */
/* ====================================================================== */
let SWAP;
function swapPrep() {
  if (SWAP !== undefined) return SWAP;
  const A = CXV.map('apoferritin_overview'), B = CXV.map('trpv1_overview');
  if (!A || !B || A.n !== B.n) { SWAP = null; return null; }
  const n = A.n, N = n * n;
  const pA = standardise(A.project(2)), pB = standardise(B.rotproj(0, 90, 0));
  function spec(img) {
    const re = Float64Array.from(img), im = new Float64Array(N);
    CX.fft2(re, im, n, false);
    const amp = new Float64Array(N), ph = new Float64Array(N);
    for (let i = 0; i < N; i++) { amp[i] = Math.hypot(re[i], im[i]); ph[i] = Math.atan2(im[i], re[i]); }
    return { amp: amp, ph: ph };
  }
  const sA = spec(pA), sB = spec(pB);
  /* Band-limit mask, Fourier shells RMIN..RMAX. Removing the first few shells
     stops the comparison being dominated by the overall blob envelope, which is
     similar for any compact particle; dropping the outermost shells removes the
     noisiest coefficients. */
  const RMIN = 3, RMAX = 22;
  const band = new Float64Array(N);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const fy = fcoord(y, n), fx = fcoord(x, n);
    const r = Math.sqrt(fx * fx + fy * fy);
    band[y * n + x] = (r >= RMIN - 0.5 && r <= RMAX + 0.5) ? 1 : 0;
  }
  function bandOf(sp) {
    const re = new Float64Array(N), im = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      re[i] = band[i] * sp.amp[i] * Math.cos(sp.ph[i]);
      im[i] = band[i] * sp.amp[i] * Math.sin(sp.ph[i]);
    }
    CX.fft2(re, im, n, true);
    return re;
  }
  /* deterministic Hermitian-symmetric random phases */
  const rnd = CX.rng(20240917), rph = new Float64Array(N);
  const done = new Uint8Array(N);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = y * n + x;
    if (done[i]) continue;
    const j = ((n - y) % n) * n + ((n - x) % n);
    const a = (rnd() * 2 - 1) * Math.PI;
    rph[i] = a; rph[j] = (i === j) ? (a > 0 ? Math.PI : 0) : -a;
    done[i] = 1; done[j] = 1;
  }
  SWAP = { n: n, N: N, pA: pA, pB: pB, sA: sA, sB: sB, rph: rph, band: band,
           bA: bandOf(sA), bB: bandOf(sB), rmin: RMIN, rmax: RMAX,
           dA: 1 / (n * A.apix), dB: 1 / (n * B.apix),
           apixA: A.apix, apixB: B.apix };
  return SWAP;
}
function blendImage(S, amp, phBase, phTarget, t) {
  const N = S.N, n = S.n, band = S.band;
  const re = new Float64Array(N), im = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const ph = phBase[i] + t * wrapPi(phTarget[i] - phBase[i]);
    const a = band[i] * amp[i];
    re[i] = a * Math.cos(ph); im[i] = a * Math.sin(ph);
  }
  CX.fft2(re, im, n, true);
  return re;
}

CX.widget('w90-swap', {
  title: 'Whose structure is it? Swapping amplitudes and phases between two deposited maps',
  caption: 'Panels 1 and 2 are true projections of two different EMDB entries. Panels 3 and 4 ' +
           'combine one map\u2019s amplitudes with the other map\u2019s phases. Slide the blend ' +
           'from 0 (no swap) to 1 (complete swap) and watch each hybrid turn into its phase ' +
           'donor, not its amplitude donor. The correlation coefficients in the readout make it ' +
           'quantitative. Tick \u201crandom phases\u201d to keep correct amplitudes and destroy ' +
           'the phases altogether.',
  width: 920, height: 318,
  controls: [
    { id: 'blend', label: 'Phase blend t', min: 0, max: 1, step: 0.05, value: 1 },
    { id: 'rand', label: 'Random phases instead', type: 'check', value: false },
  ],
  draw(g, v, ctx) {
    const S = swapPrep();
    if (!S) { noDensity(g, ctx, 'Real EMDB density not available in this build.'); return; }
    const n = S.n, t = v.blend;
    const tgtA = v.rand ? S.rph : S.sB.ph;        /* phases donated to amplitude-A hybrid */
    const tgtB = v.rand ? S.rph : S.sA.ph;
    const h1 = blendImage(S, S.sA.amp, S.sA.ph, tgtA, t);   /* |A| with B's (or random) phases */
    const h2 = blendImage(S, S.sB.amp, S.sB.ph, tgtB, t);   /* |B| with A's (or random) phases */

    const c1A = pearson(h1, S.bA), c1B = pearson(h1, S.bB);
    const c2A = pearson(h2, S.bA), c2B = pearson(h2, S.bB);

    const W = 230, Y = 2, Hh = 292;
    ctx.image([0, Y, W, Hh], S.bA, n, n, { cmap: 'emgray', percentile: 0.005,
      title: 'A - apoferritin EMD-68809', xlabel: '2.11 ' + ANG + '/voxel' });
    ctx.image([W, Y, W, Hh], S.bB, n, n, { cmap: 'emgray', percentile: 0.005,
      title: 'B - TRPV1 EMD-65644, side', xlabel: '1.64 ' + ANG + '/voxel' });
    const fullRand = v.rand && t >= 1;
    ctx.image([2 * W, Y, W, Hh], h1, n, n, { cmap: 'emgray', percentile: 0.005,
      title: v.rand ? (fullRand ? '|A| + random phases' : '|A|, phase blend toward random')
                    : '|A| with phases of B',
      xlabel: 'corr: A ' + c1A.toFixed(2) + ' , B ' + c1B.toFixed(2) });
    ctx.image([3 * W, Y, W, Hh], h2, n, n, { cmap: 'emgray', percentile: 0.005,
      title: v.rand ? (fullRand ? '|B| + random phases' : '|B|, phase blend toward random')
                    : '|B| with phases of A',
      xlabel: 'corr: A ' + c2A.toFixed(2) + ' , B ' + c2B.toFixed(2) });

    const verdict = v.rand
      ? (fullRand
        ? 'With the phases fully randomised, both hybrids keep perfectly good cryo-EM amplitude ' +
          'spectra and show no molecule at all.'
        : 'Random phases are only partly blended in; move t to 1 for full randomisation.')
      : (c1B > c1A && c2A > c2B
        ? 'Panel 3 now correlates more strongly with <b>B</b> (' + c1B.toFixed(2) + ') than with ' +
          'its own amplitude donor <b>A</b> (' + c1A.toFixed(2) + '), and panel 4 more strongly ' +
          'with <b>A</b> (' + c2A.toFixed(2) + ') than with <b>B</b> (' + c2B.toFixed(2) + '). ' +
          'The phases won.'
        : 'At this blend at least one hybrid still resembles its own amplitude donor at least as ' +
          'much as its phase donor; push the slider towards 1.');

    ctx.readout(
      'A: ' + CXV.provenance('apoferritin_overview') + '<br>' +
      'B: ' + CXV.provenance('trpv1_overview') + '<br>' +
      'blend t = <b>' + t.toFixed(2) + '</b>' + DOT + verdict +
      '<br><span class="k">The swap is done index by index on the two 64\u00d764 Fourier grids, ' +
      'and all four panels are band-limited to Fourier shells ' + S.rmin + '-' + S.rmax +
      ' (about ' + (1 / (S.rmin * S.dA)).toFixed(0) + '-' + (1 / (S.rmax * S.dA)).toFixed(0) +
      ' ' + ANG + ' for A, ' + (1 / (S.rmin * S.dB)).toFixed(0) + '-' +
      (1 / (S.rmax * S.dB)).toFixed(0) + ' ' + ANG + ' for B) so that the correlations measure ' +
      'structure rather than the overall blob envelope, which any compact particle shares. ' +
      'Because the boxes differ in physical size (135 ' + ANG + ' versus 105 ' + ANG + '), a ' +
      'given Fourier pixel is a slightly different spatial frequency in each map; the ' +
      'demonstration is about phase versus amplitude, not about matched resolution.</span>'
    );
  }
});

/* ====================================================================== */
/* 3. Live convolution: kernel, transfer function, convolved image        */
/* ====================================================================== */
const CN = 128;
let CONV;
function convPrep() {
  if (CONV !== undefined) return CONV;
  const vol = CXV.map('apoferritin_overview');
  if (!vol) { CONV = null; return null; }
  const n = CN, N = n * n, m = vol.n, apix = vol.apix;
  const field = new Float64Array(N);
  /* soft circular aperture, so pasted projections leave no square seams */
  const mask = new Float64Array(m * m), hc = (m - 1) / 2;
  for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
    const r = Math.hypot(x - hc, y - hc);
    mask[y * m + x] = r <= 22 ? 1 : (r >= 30 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (r - 22) / 8)));
  }
  const views = [[0, 0, 0], [0, 45, 0], [30, 70, 0], [15, 90, 0], [60, 30, 0]];
  const at = [[16, 14], [74, 22], [22, 70], [72, 72], [44, 44]];
  for (let c = 0; c < views.length; c++) {
    const pr = vol.rotproj(views[c][0], views[c][1], views[c][2]);
    let bg = 0, nb = 0;
    for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
      if (Math.hypot(x - hc, y - hc) > 30) { bg += pr[y * m + x]; nb++; }
    }
    bg = nb ? bg / nb : 0;
    const ox = at[c][0], oy = at[c][1];
    for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
      const yy = oy + y, xx = ox + x;
      if (yy >= 0 && yy < n && xx >= 0 && xx < n)
        field[yy * n + xx] += (pr[y * m + x] - bg) * mask[y * m + x];
    }
  }
  const base = standardise(field);
  const rnd = CX.rng(7717), noise = new Float64Array(N);
  for (let i = 0; i < N; i++) noise[i] = CX.gaussian(rnd);
  CONV = { n: n, N: N, apix: apix, base: base, noise: noise, emdb: vol.meta.emdb, fft: {} };
  return CONV;
}
function convInputFFT(C, withNoise) {
  const key = withNoise ? 'n' : 'c';
  if (C.fft[key]) return C.fft[key];
  const N = C.N, re = new Float64Array(N), im = new Float64Array(N);
  for (let i = 0; i < N; i++) re[i] = C.base[i] + (withNoise ? 0.7 * C.noise[i] : 0);
  const img = Float64Array.from(re);
  CX.fft2(re, im, C.n, false);
  C.fft[key] = { re: re, im: im, img: img };
  return C.fft[key];
}
/* returns {H: real transfer function (unshifted), ker: real-space kernel (unshifted), crop} */
function convKernel(C, v) {
  const n = C.n, N = n * n, apix = C.apix, dk = 1 / (n * apix);
  const H = new Float64Array(N), ker = new Float64Array(N);
  const kind = v.kern;
  let crop = 49, desc = '';
  if (kind === 'gauss' || kind === 'box' || kind === 'dog') {
    const sg = v.sig;
    for (let y = 0; y < n; y++) {
      const dy = fcoord(y, n);
      for (let x = 0; x < n; x++) {
        const dx = fcoord(x, n), r2 = dx * dx + dy * dy, p = y * n + x;
        if (kind === 'gauss') ker[p] = Math.exp(-r2 / (2 * sg * sg));
        else if (kind === 'box') ker[p] = (Math.sqrt(r2) <= sg) ? 1 : 0;
        else ker[p] = Math.exp(-r2 / (2 * sg * sg)) / (sg * sg) -
                      Math.exp(-r2 / (2 * 6.25 * sg * sg)) / (6.25 * sg * sg);
      }
    }
    let s = 0; for (let i = 0; i < N; i++) s += ker[i];
    if (Math.abs(s) > 1e-9) for (let i = 0; i < N; i++) ker[i] /= s;
    const re = Float64Array.from(ker), im = new Float64Array(N);
    CX.fft2(re, im, n, false);
    for (let i = 0; i < N; i++) H[i] = re[i];
    crop = Math.min(n, Math.max(25, Math.round(9 * sg) | 1));
    desc = kind === 'gauss' ? 'Gaussian blur, \u03c3 = ' + sg.toFixed(1) + ' px = ' +
             (sg * apix).toFixed(1) + ' ' + ANG
         : kind === 'box' ? 'top-hat disc, radius ' + sg.toFixed(1) + ' px = ' +
             (sg * apix).toFixed(1) + ' ' + ANG
         : 'difference of Gaussians, \u03c3 and 2.5\u03c3 (band-pass)';
  } else {
    const lam = P.lambda(300e3);
    for (let y = 0; y < n; y++) {
      const fy = fcoord(y, n);
      for (let x = 0; x < n; x++) {
        const fx = fcoord(x, n), p = y * n + x;
        const k = Math.sqrt(fx * fx + fy * fy) * dk;
        H[p] = (kind === 'disc') ? (k <= 1 / v.res ? 1 : 0)
                                 : P.ctf(k, lam, 2.7, v.df * 1e4, 0.07);
      }
    }
    const re = Float64Array.from(H), im = new Float64Array(N);
    CX.fft2(re, im, n, true);
    for (let i = 0; i < N; i++) ker[i] = re[i];
    crop = n;
    desc = (kind === 'disc')
      ? 'hard low-pass disc, cut-off ' + v.res.toFixed(0) + ' ' + ANG + ' (defined in Fourier space)'
      : 'CTF at 300 kV, Cs 2.7 mm, \u0394f = ' + v.df.toFixed(2) + ' \u00b5m, 7% amplitude contrast';
  }
  return { H: H, ker: ker, crop: crop, desc: desc, dk: dk };
}
function radialProfile(a, n, dk, nb) {
  const sum = new Float64Array(nb), cnt = new Float64Array(nb);
  const maxR = n / 2;
  for (let y = 0; y < n; y++) {
    const fy = fcoord(y, n);
    for (let x = 0; x < n; x++) {
      const fx = fcoord(x, n), r = Math.sqrt(fx * fx + fy * fy);
      if (r > maxR) continue;
      const b = Math.min(nb - 1, Math.floor(r / maxR * nb));
      sum[b] += a[y * n + x]; cnt[b] += 1;
    }
  }
  const ks = new Float64Array(nb), vs = new Float64Array(nb);
  for (let b = 0; b < nb; b++) {
    ks[b] = (b + 0.5) / nb * maxR * dk;
    vs[b] = cnt[b] ? sum[b] / cnt[b] : 0;
  }
  return [ks, vs];
}

CX.widget('w90-conv', {
  title: 'Live convolution: a kernel, its transfer function, and what it does to an image',
  caption: 'Choose a kernel and watch all four views update together. The real-space kernel ' +
           'and the transfer function are the same object in two bases - narrow one way means ' +
           'broad the other. Select the hard low-pass disc to see the sinc ringing a sharp ' +
           'Fourier cut-off produces, and select the CTF to see the strange, delocalised, ' +
           'sign-changing kernel that a defocused microscope actually applies. The test field ' +
           'is assembled from five genuine projections of EMD-68809 apoferritin.',
  width: 920, height: 516,
  controls: [
    { id: 'kern', label: 'Kernel', type: 'select', value: 'gauss',
      options: [['gauss', 'Gaussian blur'], ['box', 'Top-hat disc'],
                ['dog', 'Difference of Gaussians'], ['disc', 'Hard low-pass disc (Fourier)'],
                ['ctf', 'Contrast transfer function']] },
    { id: 'sig', label: 'Real-space width', min: 0.6, max: 8, step: 0.1, value: 2.0, unit: 'px' },
    { id: 'res', label: 'Low-pass cut-off', min: 5, max: 40, step: 0.5, value: 12, unit: ANG },
    { id: 'df', label: 'Defocus \u0394f', min: 0.2, max: 2.0, step: 0.05, value: 1.00, unit: '\u00b5m' },
    { id: 'noise', label: 'Add noise to the input', type: 'check', value: false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const C = convPrep();
    if (!C) { noDensity(g, ctx, 'Real EMDB density not available in this build.'); return; }
    const n = C.n, N = C.N;
    const K = convKernel(C, v);
    const inp = convInputFFT(C, v.noise);

    const re = new Float64Array(N), im = new Float64Array(N);
    for (let i = 0; i < N; i++) { re[i] = inp.re[i] * K.H[i]; im[i] = inp.im[i] * K.H[i]; }
    CX.fft2(re, im, n, true);

    /* kernel display: shift, then crop the central crop x crop region */
    const sh = CX.fftshift2(K.ker, n), cp = K.crop, off = (n - cp) >> 1;
    const kdisp = new Float64Array(cp * cp);
    let kmax = 1e-30;
    for (let i = 0; i < n * n; i++) if (Math.abs(sh[i]) > kmax) kmax = Math.abs(sh[i]);
    for (let y = 0; y < cp; y++) for (let x = 0; x < cp; x++)
      kdisp[y * cp + x] = sh[(y + off) * n + (x + off)] / kmax;

    ctx.image([10, 2, 288, 256], kdisp, cp, cp, {
      cmap: 'rdbu', sym: true, smooth: false,
      title: 'kernel in real space',
      xlabel: 'field shown: ' + (cp * C.apix).toFixed(0) + ' ' + ANG,
    });
    ctx.image([306, 2, 288, 256], inp.img, n, n, {
      cmap: 'emgray', percentile: 0.005,
      title: 'input' + (v.noise ? ' + noise' : ''),
      xlabel: '5 projections of ' + C.emdb,
    });
    ctx.image([602, 2, 288, 256], re, n, n, {
      cmap: 'emgray', percentile: 0.005,
      title: 'output after convolution',
      xlabel: 'same as multiplying by H(k)',
    });

    /* line profile through the kernel centre */
    const xs = new Float64Array(n), ys = new Float64Array(n);
    for (let x = 0; x < n; x++) { xs[x] = (x - n / 2) * C.apix; ys[x] = sh[(n / 2) * n + x] / kmax; }
    const amx = 1;
    const q = ctx.plot({
      rect: [6, 266, 450, 244], xlim: [-cp * C.apix / 2, cp * C.apix / 2],
      ylim: [-1.15 * amx, 1.25 * amx],
      xlabel: 'distance from kernel centre (' + ANG + ')',
      ylabel: 'kernel value (peak scaled to 1)',
      title: 'Kernel profile - the ringing lives here',
      margin: { l: 66, r: 14, t: 26, b: 44 },
      yfmt: y => y.toFixed(2),
    });
    q.hline(0, { dash: null, color: T.line });
    q.line(xs, ys, { color: T.ac3, width: 1.7 });

    /* radial transfer function */
    const rp = radialProfile(K.H, n, K.dk, 56);
    const hmax = Math.max(1.05, Math.max.apply(null, Array.prototype.map.call(rp[1], Math.abs)) * 1.15);
    const r2 = ctx.plot({
      rect: [466, 266, 448, 244], xlim: [0, n / 2 * K.dk], ylim: [-hmax, hmax],
      xlabel: 'spatial frequency k (' + IA + ')   -   right edge is Nyquist, ' +
              (2 * C.apix).toFixed(1) + ' ' + ANG,
      ylabel: 'transfer function H(k)',
      title: 'Transfer function - the same kernel, Fourier side',
      margin: { l: 66, r: 14, t: 26, b: 44 },
      xfmt: x => x.toFixed(2),
    });
    r2.hline(0, { dash: null, color: T.line });
    r2.line(rp[0], rp[1], { color: T.ac, width: 1.8 });
    r2.vline(1 / (2 * C.apix), { color: T.tx3, dash: [3, 3] });

    /* a couple of derived numbers */
    let extra = '';
    if (v.kern === 'gauss') {
      const sk = 1 / (2 * Math.PI * v.sig * C.apix);
      extra = 'Fourier width \u03c3_k = 1/(2\u03c0\u03c3_x) = <b>' + sk.toFixed(4) + ' ' + IA +
              '</b>, i.e. ' + (1 / sk).toFixed(1) + ' ' + ANG;
    } else if (v.kern === 'disc') {
      extra = 'first dark ring of the real-space kernel at 0.61/k_c = <b>' +
              (0.61 * v.res).toFixed(1) + ' ' + ANG + '</b> - those rings are the artefact';
    } else if (v.kern === 'ctf') {
      const lam = P.lambda(300e3), kN = 1 / (2 * C.apix);
      extra = '\u03bb = ' + lam.toFixed(4) + ' ' + ANG + ', delocalisation at Nyquist ' +
              '\u03bb\u00b7\u0394f\u00b7k = <b>' + (lam * v.df * 1e4 * kN).toFixed(0) + ' ' + ANG + '</b>';
    } else if (v.kern === 'box') {
      extra = 'first zero of the transfer function near k = 0.61/R = <b>' +
              (0.61 / (v.sig * C.apix)).toFixed(3) + ' ' + IA + '</b>';
    } else {
      extra = 'band-pass: zero response at k = 0 and a peak near 1/(2\u03c0\u03c3_x)';
    }
    ctx.readout(
      CXV.provenance('apoferritin_overview') +
      '<br><b>' + K.desc + '</b>' + DOT + extra +
      '<br><span class="k">Input field: five true projections of the deposited map placed in a ' +
      '128\u00d7128 box at 2.11 ' + ANG + '/px' +
      (v.noise ? ', plus simulated Gaussian noise at 0.7\u00d7 the signal standard deviation' : '') +
      '. The convolution is performed as a multiplication in Fourier space, which is exactly ' +
      'what the identity says it should be.</span>'
    );
  }
});

/* ====================================================================== */
/* 4. ANIMATED aliasing: a frequency sweep past Nyquist                   */
/* ====================================================================== */
const AL_A = 1.0;                     /* sampling interval, angstrom per pixel */
const AL_NF = 192, AL_NC = 48;        /* fine render grid, coarse sampled grid */
const AL_FIELD = 48;                  /* field of view, angstrom */
const AL_TH = 0;                      /* pattern normal along the detector x axis, so the 1-D fold rule applies */

CX.widget('w90-alias', {
  title: 'Aliasing: what happens when the pattern gets finer than the sampling',
  caption: 'Press Play. The spatial frequency of a simulated sinusoidal pattern sweeps upward ' +
           'through the Nyquist limit of a 1.0 \u00c5/px detector. Below Nyquist the sampled ' +
           'pattern tracks the real one. Above it the samples start describing a pattern that ' +
           'is getting coarser again - and the spectra on the bottom row show why: the replica ' +
           'centred on 1/a walks down into the measured band as the true peak walks up out of ' +
           'it. Pause and drag the frequency slider to sit on any point of the sweep.',
  hint: 'press play, then scrub',
  width: 920, height: 478,
  controls: [
    { id: 'go', label: 'Play', type: 'play', value: false },
    { id: 'k', label: 'Pattern frequency k', min: 0.04, max: 0.95, step: 0.01, value: 0.30, unit: IA },
    { id: 'show', label: 'Show the aliased reconstruction', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    CXV.timeline(v, ctx, { play: 'go', pos: 'k', max: 0.95, period: 13, pingpong: true, integer: false });
    const k = Math.max(0.04, v.k);
    const fs = 1 / AL_A, kNyq = fs / 2;
    const m = Math.round(k / fs);
    const kAl = Math.abs(k - m * fs);
    const aliased = k > kNyq + 1e-9;

    /* ---- panel 1: real space, 1-D cut ---- */
    const xs = CX.linspace(0, 24, 600);
    const yc = CX.map(xs, x => Math.cos(2 * Math.PI * k * x));
    const ya = CX.map(xs, x => Math.cos(2 * Math.PI * kAl * x));
    const sx = new Float64Array(25), sy = new Float64Array(25);
    for (let i = 0; i < 25; i++) { sx[i] = i * AL_A; sy[i] = Math.cos(2 * Math.PI * k * sx[i]); }
    const p = ctx.plot({
      rect: [4, 2, 606, 212], xlim: [0, 24], ylim: [-1.35, 3.05],
      xlabel: 'position x (' + ANG + ')', ylabel: 'signal',
      title: 'Real space: the detector only ever sees the dots',
      margin: { l: 58, r: 14, t: 26, b: 42 },
      yticks: [-1, 0, 1],
    });
    p.line(xs, yc, { color: T.ac, width: 1.5, label: 'true pattern, d = ' + (1 / k).toFixed(2) + ' ' + ANG });
    if (v.show && aliased)
      p.line(xs, ya, { color: T.ac4, width: 1.8, dash: [6, 4],
        label: 'what the samples say: ' + (1 / kAl).toFixed(2) + ' ' + ANG });
    p.points(sx, sy, { color: T.ac2, size: 3.6, label: 'samples, 1.0 ' + ANG + '/px' });
    p.legend({ loc: 'tr' });

    /* ---- panels 2 and 3: the 2-D pattern, finely rendered and sampled ---- */
    const fine = new Float64Array(AL_NF * AL_NF), samp = new Float64Array(AL_NC * AL_NC);
    const ct = Math.cos(AL_TH), st = Math.sin(AL_TH);
    for (let j = 0; j < AL_NF; j++) for (let i = 0; i < AL_NF; i++) {
      const X = i * AL_FIELD / AL_NF, Y = j * AL_FIELD / AL_NF;
      fine[j * AL_NF + i] = Math.cos(2 * Math.PI * k * (X * ct + Y * st));
    }
    for (let j = 0; j < AL_NC; j++) for (let i = 0; i < AL_NC; i++) {
      const X = i * AL_A, Y = j * AL_A;
      samp[j * AL_NC + i] = Math.cos(2 * Math.PI * k * (X * ct + Y * st));
    }
    ctx.image([616, 2, 148, 212], fine, AL_NF, AL_NF, {
      cmap: 'gray', vmin: -1, vmax: 1, title: 'continuous', xlabel: '0.25 ' + ANG + '/px' });
    ctx.image([766, 2, 148, 212], samp, AL_NC, AL_NC, {
      cmap: 'gray', vmin: -1, vmax: 1, smooth: false,
      title: 'sampled', xlabel: '1.0 ' + ANG + '/px' });

    /* ---- panels 4 and 5: the two spectra, side by side ---- */
    const XL = 1.25;
    const s1 = ctx.plot({
      rect: [4, 224, 450, 250], xlim: [-XL, XL], ylim: [0, 1.25],
      xlabel: 'spatial frequency k (' + IA + ')', ylabel: 'amplitude',
      title: 'Spectrum of the continuous pattern',
      margin: { l: 58, r: 14, t: 26, b: 44 }, yticks: [0, 0.5, 1],
      xfmt: x => x.toFixed(1),
    });
    s1.rect(-kNyq, 0, 2 * kNyq, 1.25, { fill: T.ac3, alpha: 0.10 });
    s1.vline(-kNyq, { color: T.ac3, dash: [4, 3] });
    s1.vline(kNyq, { color: T.ac3, dash: [4, 3] });
    [-k, k].forEach(kk => {
      s1.ctx.save();
      s1.ctx.strokeStyle = T.ac; s1.ctx.lineWidth = 2.4;
      s1.ctx.beginPath(); s1.ctx.moveTo(s1.X(kk), s1.Y(0)); s1.ctx.lineTo(s1.X(kk), s1.Y(0.5));
      s1.ctx.stroke(); s1.ctx.restore();
    });
    s1.ann(0, 1.12, 'band the detector can represent', { color: T.ac3, align: 'center', box: true });
    s1.ann(k, 0.56, ' k = ' + k.toFixed(2), { color: T.ac, align: 'left', box: true });

    const s2 = ctx.plot({
      rect: [466, 224, 450, 250], xlim: [-XL, XL], ylim: [0, 1.25],
      xlabel: 'spatial frequency k (' + IA + ')', ylabel: 'amplitude',
      title: 'After sampling: replicas every 1/a = 1.00 ' + IA,
      margin: { l: 58, r: 14, t: 26, b: 44 }, yticks: [0, 0.5, 1],
      xfmt: x => x.toFixed(1),
    });
    s2.rect(-kNyq, 0, 2 * kNyq, 1.25, { fill: T.ac3, alpha: 0.10 });
    s2.vline(-kNyq, { color: T.ac3, dash: [4, 3] });
    s2.vline(kNyq, { color: T.ac3, dash: [4, 3] });
    for (let mm = -2; mm <= 2; mm++) {
      [-k, k].forEach(kk => {
        const pos = kk + mm * fs;
        if (pos < -XL || pos > XL) return;
        const inBand = Math.abs(pos) <= kNyq + 1e-9;
        s2.ctx.save();
        s2.ctx.strokeStyle = inBand ? T.ac4 : T.tx3;
        s2.ctx.lineWidth = inBand ? 2.6 : 1.5;
        if (!inBand) s2.ctx.setLineDash([4, 3]);
        s2.ctx.beginPath(); s2.ctx.moveTo(s2.X(pos), s2.Y(0));
        s2.ctx.lineTo(s2.X(pos), s2.Y(inBand ? 0.5 : 0.38));
        s2.ctx.stroke(); s2.ctx.restore();
      });
    }
    s2.ann(0, 1.12, aliased ? 'a replica has moved into the band' : 'no replica inside the band',
      { color: aliased ? T.ac4 : T.ac3, align: 'center', box: true });
    s2.ann(kAl, 0.56, ' measured at ' + kAl.toFixed(2), { color: T.ac4, align: 'left', box: true });

    ctx.readout(
      'true spacing d = 1/k = <b>' + (1 / k).toFixed(2) + ' ' + ANG + '</b>' + DOT +
      'sampling a = 1.00 ' + ANG + '/px, so Nyquist = <b>2.00 ' + ANG + '</b> (k = 0.50 ' + IA + ')' +
      DOT + 'apparent spacing <b>' + (1 / kAl).toFixed(2) + ' ' + ANG + '</b>' +
      '<br>' + (aliased
        ? '<b>Aliased.</b> The measured frequency is |k \u2212 m/a| = |' + k.toFixed(2) + ' \u2212 ' +
          (m * fs).toFixed(2) + '| = <b>' + kAl.toFixed(2) + ' ' + IA + '</b>. No filter applied ' +
          'afterwards can separate this from genuine signal at that frequency.'
        : '<b>Correctly sampled.</b> Every replica of the spectrum lies outside the band, so the ' +
          'original pattern is recoverable exactly by sinc interpolation.') +
      '<br><span class="k">This pattern is simulated, not experimental data: it is a pure ' +
      'cosine so that the spectrum is two clean lines and the folding can be followed by eye.</span>'
    );
  }
});
})();
