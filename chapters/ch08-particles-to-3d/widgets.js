/* Chapter 08 widgets - single-particle analysis */
(function () {
"use strict";
const ANG = '\u00c5';
const DEG = '\u00b0';

/* ================================================================== */
/* shared helpers                                                      */
/* ================================================================== */
function bilin(f, N, x, y) {
  const x0 = Math.floor(x), y0 = Math.floor(y);
  if (x0 < 0 || y0 < 0 || x0 >= N - 1 || y0 >= N - 1) return 0;
  const fx = x - x0, fy = y - y0, i0 = y0 * N + x0;
  return (1 - fx) * (1 - fy) * f[i0] + fx * (1 - fy) * f[i0 + 1] +
         (1 - fx) * fy * f[i0 + N] + fx * fy * f[i0 + N + 1];
}
function safeLog(v, floor) { return v > floor ? v : floor; }

/* ================================================================== */
/* 1. Projection-slice theorem                                         */
/* ================================================================== */
const NS = 128, HS = NS / 2;

/* a molecule-like phantom: a few overlapping ellipsoidal "domains"    */
let _ph = null, _Fre = null, _Fim = null, _Fmag = null;
function phantom() {
  if (_ph) return _ph;
  const f = new Float64Array(NS * NS);
  /* [cx, cy, a, b, tilt, amplitude] in pixels */
  const blobs = [
    [-10, 4, 26, 19, 0.3, 1.00],
    [14, -8, 18, 14, -0.5, 0.85],
    [2, 22, 12, 9, 0.9, 0.70],
    [-22, -16, 9, 7, 0.0, 0.60],
    [20, 16, 7, 7, 0.0, 0.95],
    [-4, -2, 6, 5, 0.0, -0.45],
  ];
  for (let y = 0; y < NS; y++) for (let x = 0; x < NS; x++) {
    const px = x - HS, py = y - HS;
    let v = 0;
    for (let b = 0; b < blobs.length; b++) {
      const B = blobs[b], c = Math.cos(B[4]), s = Math.sin(B[4]);
      const u = ((px - B[0]) * c + (py - B[1]) * s) / B[2];
      const w = (-(px - B[0]) * s + (py - B[1]) * c) / B[3];
      const q = u * u + w * w;
      v += B[5] * Math.exp(-q * q * 1.6);       /* soft-edged super-Gaussian */
    }
    f[y * NS + x] = v;
  }
  _ph = f;
  return f;
}
function masterFFT() {
  if (_Fre) return;
  const f = phantom();
  const re = Float64Array.from(f), im = new Float64Array(NS * NS);
  CX.fft2(re, im, NS, false);
  _Fre = CX.fftshift2(re, NS);
  _Fim = CX.fftshift2(im, NS);
  _Fmag = new Float64Array(NS * NS);
  for (let i = 0; i < NS * NS; i++) _Fmag[i] = Math.log10(1 + Math.hypot(_Fre[i], _Fim[i]));
}
/* real-space line integral at angle th (radians), y-up convention */
function project(f, th) {
  const out = new Float64Array(NS), c = Math.cos(th), s = Math.sin(th);
  for (let si = 0; si < NS; si++) {
    const sv = si - HS;
    let acc = 0;
    for (let ti = 0; ti < NS; ti++) {
      const tv = ti - HS;
      acc += bilin(f, NS, sv * c - tv * s + HS, sv * s + tv * c + HS);
    }
    out[si] = acc;
  }
  return out;
}
/* 1D DFT of a projection, returned as {re,im} with index 0 = DC */
function projFFT(p) {
  const re = new Float64Array(NS), im = new Float64Array(NS);
  for (let j = 0; j < NS; j++) re[j] = p[(j + HS) % NS];
  CX.fft1(re, im, false);
  return { re: re, im: im };
}
/* bilinear sample of the (shifted) master transform at frequency (u,v) */
function sliceSample(u, v) {
  const x = u + HS, y = v + HS;
  return [bilin(_Fre, NS, x, y), bilin(_Fim, NS, x, y)];
}

let _reconKey = '', _recon = null, _wsum = 0, _filled = 0;
function reconstruct(nang, dens) {
  const key = nang + '|' + (dens ? 1 : 0);
  if (key === _reconKey) return _recon;
  const f = phantom();
  const Rre = new Float64Array(NS * NS), Rim = new Float64Array(NS * NS),
        W = new Float64Array(NS * NS);
  for (let j = 0; j < nang; j++) {
    const th = Math.PI * j / nang;
    const P = projFFT(project(f, th));
    const c = Math.cos(th), s = Math.sin(th);
    for (let m = -HS; m < HS; m++) {
      const idx = m < 0 ? m + NS : m;
      const iu = Math.round(m * c) + HS, iv = Math.round(m * s) + HS;
      if (iu < 0 || iu >= NS || iv < 0 || iv >= NS) continue;
      const g = iv * NS + iu;
      Rre[g] += P.re[idx]; Rim[g] += P.im[idx]; W[g] += 1;
    }
  }
  let filled = 0;
  for (let i = 0; i < NS * NS; i++) {
    if (W[i] > 0) { filled++; if (dens) { Rre[i] /= W[i]; Rim[i] /= W[i]; } }
  }
  const ure = CX.fftshift2(Rre, NS), uim = CX.fftshift2(Rim, NS);
  CX.fft2(ure, uim, NS, true);
  _recon = ure; _reconKey = key; _filled = filled;
  return _recon;
}

CX.widget('w08-slice', {
  title: 'The projection-slice theorem, made visible',
  caption: 'Left column: the object and its 2D Fourier transform, with one measured direction ' +
           'picked out in orange and all the others in grey. Top right: the real-space line ' +
           'integral of the object at that angle. Bottom left: the 1D Fourier transform of that ' +
           'line integral (orange points) plotted on top of the values read off the central ' +
           'slice of the 2D transform (blue line) - they coincide, which is the theorem. ' +
           'Bottom right: direct Fourier inversion of all the measured slices. Raise the number ' +
           'of angles and watch the unfilled wedges close; switch the density weighting off to ' +
           'see what happens if you forget to divide by how many slices hit each voxel.',
  width: 920, height: 450,
  controls: [
    { id: 'nang', label: 'Number of projection angles', min: 1, max: 60, step: 1, value: 9 },
    { id: 'ang', label: 'Highlighted angle', min: 0, max: 179, step: 1, value: 35, unit: DEG },
    { id: 'dens', label: 'Divide by sampling density W(k)', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    masterFFT();
    const f = phantom();
    const th = v.ang * Math.PI / 180;
    const p = project(f, th);
    const P = projFFT(p);

    /* ---- A: object with the integration direction ---- */
    const pa = ctx.plot({
      rect: [6, 2, 218, 218], xlim: [-HS, HS], ylim: [-HS, HS], grid: false,
      xticks: [], yticks: [], margin: { l: 6, r: 6, t: 20, b: 6 },
      title: 'object  V(r)',
    });
    pa.imshow(f, NS, NS, { cmap: 'emgray' });
    const c = Math.cos(th), s = Math.sin(th);
    for (let q = -3; q <= 3; q++) {
      const o = q * 16;
      pa.line([-HS * c - o * -s, HS * c - o * -s], [-HS * s - o * c, HS * s - o * c],
              { color: T.ac2, width: q === 0 ? 1.8 : 0.8, alpha: q === 0 ? 1 : 0.45 });
    }
    pa.ann(-HS + 6, HS - 10, 'beam at ' + v.ang + DEG, { color: T.ac2 });

    /* ---- B: Fourier transform with the slices drawn on it ---- */
    const pb = ctx.plot({
      rect: [230, 2, 218, 218], xlim: [-HS, HS], ylim: [-HS, HS], grid: false,
      xticks: [], yticks: [], margin: { l: 6, r: 6, t: 20, b: 6 },
      title: 'Fourier transform  log|V(k)|',
    });
    pb.imshow(_Fmag, NS, NS, { cmap: 'inferno' });
    for (let j = 0; j < v.nang; j++) {
      const t2 = Math.PI * j / v.nang, cc = Math.cos(t2), ss = Math.sin(t2);
      pb.line([-HS * cc, HS * cc], [-HS * ss, HS * ss],
              { color: T.ac3, width: 1.0, alpha: 0.55 });
    }
    pb.line([-HS * c, HS * c], [-HS * s, HS * s], { color: T.ac2, width: 2.0 });
    pb.ann(-HS + 6, HS - 10, v.nang + ' central slices', { color: T.ac3 });

    /* ---- C: the projection itself ---- */
    const xs = CX.linspace(-HS, HS - 1, NS);
    const pc = ctx.plot({
      rect: [456, 2, 460, 218], xlim: [-HS, HS], ylim: CX.minmax(p)[1] > 0
        ? [Math.min(0, CX.minmax(p)[0]) * 1.1 - 1, CX.minmax(p)[1] * 1.15] : [-1, 1],
      xlabel: 'position along the detector  s (px)', ylabel: 'p(s)',
      margin: { l: 58, r: 14, t: 24, b: 40 },
      title: 'projection at ' + v.ang + DEG + ':  p(s) = \u222b V dt',
      xfmt: x => x.toFixed(0),
    });
    pc.hline(0, { dash: null, color: T.line });
    pc.line(xs, p, { color: T.ac2, width: 1.8 });

    /* ---- D: 1D FT of the projection vs the central slice ---- */
    const nm = HS;
    const mx = CX.linspace(0, nm - 1, nm);
    const amp1 = new Float64Array(nm), amp2 = new Float64Array(nm);
    for (let m = 0; m < nm; m++) {
      amp1[m] = Math.hypot(P.re[m], P.im[m]);
      const sv = sliceSample(m * c, m * s);
      amp2[m] = Math.hypot(sv[0], sv[1]);
    }
    const top = Math.max(CX.minmax(amp1)[1], 1e-6);
    const flo = top * 1e-4;
    const pd = ctx.plot({
      rect: [6, 226, 452, 222], xlim: [0, nm], ylim: [flo, top * 2], ylog: true,
      xlabel: 'radial frequency index m   (physical k = m/(N\u00b7a), a = pixel size)',
      ylabel: 'amplitude',
      margin: { l: 62, r: 14, t: 24, b: 44 },
      title: '1D FT of the projection  =  central slice of the 2D FT',
      xfmt: x => x.toFixed(0),
    });
    pd.line(mx, CX.map(amp2, a => safeLog(a, flo)),
            { color: T.ac, width: 2.4, label: 'central slice of V(k)' });
    pd.points(mx.filter((_, i) => i % 2 === 0),
              Array.prototype.filter.call(CX.map(amp1, a => safeLog(a, flo)), (_, i) => i % 2 === 0),
              { color: T.ac2, size: 2.4, label: 'FT of p(s)' });
    pd.legend({ loc: 'tr' });

    /* ---- E: direct Fourier reconstruction ---- */
    const rec = reconstruct(v.nang, v.dens);
    ctx.image([466, 226, 222, 222], rec, NS, NS,
      { cmap: 'emgray', percentile: 0.004, title: 'reconstruction from ' + v.nang + ' slices',
        xlabel: v.dens ? 'with 1/W(k) weighting' : 'NO density weighting' });
    const diff = new Float64Array(NS * NS);
    for (let i = 0; i < NS * NS; i++) diff[i] = rec[i] - f[i];
    ctx.image([694, 226, 222, 222], diff, NS, NS,
      { cmap: 'rdbu', sym: true, percentile: 0.004, title: 'reconstruction \u2212 truth',
        xlabel: 'streaks = unmeasured directions' });

    /* ---- readout ---- */
    let rms = 0, pw = 0;
    for (let i = 0; i < NS * NS; i++) { rms += diff[i] * diff[i]; pw += f[i] * f[i]; }
    const frac = _filled / (NS * NS);
    const dtheta = 180 / v.nang;
    const dCrow = Math.PI * 100 / v.nang;      /* object ~100 px across */
    ctx.readout(
      '<b>' + v.nang + '</b> slices at ' + dtheta.toFixed(1) + DEG + ' spacing fill <b>' +
      (100 * frac).toFixed(1) + '%</b> of the Fourier grid &nbsp;\u00b7&nbsp; relative error ' +
      '<b>' + (100 * Math.sqrt(rms / pw)).toFixed(1) + '%</b>' +
      '<br><span class="k">Crowther for a ' + 100 + '-px object: N = \u03c0D/d so these ' +
      v.nang + ' views support d \u2248 </span><b>' + dCrow.toFixed(0) + ' px</b>' +
      '<span class="k">; beyond that radius the slices are further apart than 1/D and the ' +
      'gaps between them are real missing information, not interpolation error.</span>'
    );
  }
});

/* ================================================================== */
/* 2. Fourier coverage versus number of orientations                   */
/* ================================================================== */
const MAPN = 90;                      /* Lambert disc image is MAPN x MAPN */
let _dirx = null, _diry = null, _dirz = null, _inside = null;
function mapDirs() {
  if (_dirx) return;
  _dirx = new Float64Array(MAPN * MAPN); _diry = new Float64Array(MAPN * MAPN);
  _dirz = new Float64Array(MAPN * MAPN); _inside = new Uint8Array(MAPN * MAPN);
  for (let j = 0; j < MAPN; j++) for (let i = 0; i < MAPN; i++) {
    const X = (i + 0.5) / MAPN * 2 - 1, Y = (j + 0.5) / MAPN * 2 - 1;
    const r = Math.hypot(X, Y);
    const g = j * MAPN + i;
    if (r > 1) { _inside[g] = 0; continue; }
    _inside[g] = 1;
    /* Lambert azimuthal equal-area, hemisphere -> unit disc */
    const theta = 2 * Math.asin(Math.min(1, r / Math.SQRT2));
    const phi = Math.atan2(Y, X);
    _dirx[g] = Math.sin(theta) * Math.cos(phi);
    _diry[g] = Math.sin(theta) * Math.sin(phi);
    _dirz[g] = Math.cos(theta);
  }
}
function normals(n, mode, kappa, seed) {
  const r = CX.rng(seed);
  const nx = new Float64Array(n), ny = new Float64Array(n), nz = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let x, y, z;
    if (mode === 'uniform') {
      z = 2 * r() - 1;
      const ph = 2 * Math.PI * r(), st = Math.sqrt(Math.max(0, 1 - z * z));
      x = st * Math.cos(ph); y = st * Math.sin(ph);
    } else {
      /* von Mises-Fisher about +z (or about a tilted axis) */
      const u = r();
      const w = 1 + Math.log(u + (1 - u) * Math.exp(-2 * kappa)) / kappa;
      const ph = 2 * Math.PI * r(), sw = Math.sqrt(Math.max(0, 1 - w * w));
      x = sw * Math.cos(ph); y = sw * Math.sin(ph); z = w;
      if (mode === 'tilt') {
        /* half the particles seen on a 35 deg tilted stage */
        if (i % 2 === 1) {
          const a = 35 * Math.PI / 180, ca = Math.cos(a), sa = Math.sin(a);
          const y2 = ca * y - sa * z, z2 = sa * y + ca * z;
          y = y2; z = z2;
        }
      }
    }
    if (z < 0) { x = -x; y = -y; z = -z; }       /* normals live on RP2 */
    nx[i] = x; ny[i] = y; nz[i] = z;
  }
  return [nx, ny, nz];
}

/* Incremental nearest-plane gap. The orientation list is a deterministic
   prefix sequence, so particle N+1 can be added to the running minimum
   rather than recomputing it - which is what makes the animation cheap. */
const NCOVMAX = 300;
let _gapKey = '', _gapN = 0, _gapArr = null, _gapNm = null;
function gapTo(N, mode, kappa, seed) {
  const key = [mode, kappa, seed].join('|');
  if (key !== _gapKey || N < _gapN || !_gapArr) {
    _gapKey = key; _gapN = 0;
    _gapArr = new Float64Array(MAPN * MAPN);
    _gapArr.fill(1e9);
    _gapNm = normals(NCOVMAX, mode, kappa, seed);
  }
  const nx = _gapNm[0], ny = _gapNm[1], nz = _gapNm[2];
  for (let i = _gapN; i < N; i++) {
    const ax = nx[i], ay = ny[i], az = nz[i];
    for (let p = 0; p < MAPN * MAPN; p++) {
      if (!_inside[p]) continue;
      const d = Math.abs(_dirx[p] * ax + _diry[p] * ay + _dirz[p] * az);
      if (d < _gapArr[p]) _gapArr[p] = d;
    }
  }
  _gapN = N;
  return _gapArr;
}

CX.widget('w08-cover', {
  title: 'Fourier-space coverage versus the number of orientations',
  caption: 'Every particle donates one central plane. The left map is the hemisphere of ' +
           'Fourier directions in an equal-area projection, coloured by the angular distance ' +
           'to the nearest measured plane: dark means covered, bright means a hole. The right ' +
           'panel converts that into the fraction of each Fourier shell that is actually ' +
           'measured, for an object of the stated diameter. Start in "uniform" and raise N to ' +
           'watch the holes close; then switch to "preferred" and discover that 300 ' +
           'particles in one orientation leave almost the same hole as 100 did. Press play to insert ' +
           'the particles one at a time: the first dozen each punch a visible dark stripe into ' +
           'the map, the hundredth is almost invisible, and the measured-shell curve on the ' +
           'right marches outwards and then stalls. In the preferred-orientation modes it ' +
           'stalls almost immediately, however long you let it run.',
  width: 920, height: 420,
  controls: [
    { id: 'go', label: 'Insert particles one by one', type: 'play', value: false },
    { id: 'n', label: 'Number of distinct orientations N', min: 0, max: NCOVMAX, step: 2, value: 60 },
    { id: 'mode', label: 'Orientation distribution', type: 'select', value: 'uniform',
      options: [['uniform', 'uniform (ideal)'], ['pref', 'preferred (air-water interface)'],
                ['tilt', 'preferred + 35\u00b0 stage tilt']] },
    { id: 'kap', label: 'Preference strength \u03ba', min: 2, max: 60, step: 1, value: 14 },
    { id: 'D', label: 'Particle diameter D', min: 80, max: 500, step: 10, value: 200, unit: ANG },
    { id: 'seed', label: 'New draw', type: 'button' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    mapDirs();
    const N = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'n', max: NCOVMAX, period: 16, ease: true,
    })), 1, NCOVMAX);
    const sgap = gapTo(N, v.mode, v.kap, 1000 + 37 * (v.seed | 0));
    const nx = _gapNm[0], ny = _gapNm[1], nz = _gapNm[2];
    const gapdeg = new Float64Array(MAPN * MAPN);
    const vals = [];
    for (let p = 0; p < MAPN * MAPN; p++) {
      if (!Number.isFinite(sgap[p])) { gapdeg[p] = -2; continue; }
      gapdeg[p] = Math.asin(Math.min(1, sgap[p])) * 180 / Math.PI;
      vals.push(sgap[p]);
    }
    vals.sort((a, b) => a - b);

    /* ---- left: coverage map ---- */
    const pa = ctx.plot({
      rect: [4, 2, 330, 416], xlim: [-1.05, 1.05], ylim: [-1.05, 1.05], grid: false,
      xticks: [], yticks: [], margin: { l: 10, r: 46, t: 24, b: 26 },
      title: 'gap to the nearest measured plane',
      xlabel: 'equal-area map of the Fourier hemisphere',
    });
    pa.imshow(gapdeg, MAPN, MAPN, { cmap: 'inferno', vmin: 0, vmax: 12, smooth: true });
    pa.colorbar({ clim: [0, 12], cmap: 'inferno', label: 'gap (' + DEG + ')' });
    /* overlay the plane normals themselves */
    const sx = [], sy = [];
    for (let i = 0; i < N; i++) {
      const theta = Math.acos(CX.clamp(nz[i], -1, 1));
      const rr = Math.SQRT2 * Math.sin(theta / 2), ph = Math.atan2(ny[i], nx[i]);
      sx.push(rr * Math.cos(ph)); sy.push(rr * Math.sin(ph));
    }
    pa.points(sx, sy, { color: T.ac3, size: 1.7, alpha: 0.85 });
    const nNew = Math.min(3, N);
    pa.points(sx.slice(N - nNew), sy.slice(N - nNew), { color: T.ac4, size: 3.4 });
    pa.ann(-1.0, 0.96, 'green dots = beam directions', { color: T.ac3 });
    pa.ann(-1.0, -0.96, 'red = the last ' + nNew + ' inserted', { color: T.ac4 });

    /* ---- right: coverage fraction versus frequency ---- */
    const nk = 90;
    const kmax = 0.5;
    const ks = CX.linspace(0.004, kmax, nk);
    const cov = new Float64Array(nk);
    const delta = 1 / (2 * v.D);                 /* half the Fourier sample spacing */
    for (let i = 0; i < nk; i++) {
      const thr = delta / ks[i];
      /* fraction of equal-area pixels with sin(gap) <= thr  (binary search) */
      let lo = 0, hi = vals.length;
      while (lo < hi) { const mid = (lo + hi) >> 1; if (vals[mid] <= thr) lo = mid + 1; else hi = mid; }
      cov[i] = lo / vals.length;
    }
    const pb = ctx.plot({
      rect: [344, 2, 572, 416], xlim: [0, kmax], ylim: [0, 1.06],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'fraction of the shell measured',
      margin: { l: 66, r: 92, t: 26, b: 44 },
      title: 'how much of each Fourier shell is actually sampled',
      xfmt: x => x.toFixed(2),
    });
    pb.fill(ks, CX.zeros(nk), cov, { color: T.ac, alpha: 0.16 });
    pb.line(ks, cov, { color: T.ac, width: 2.2, label: 'N = ' + N });
    pb.hline(0.9, { color: T.ac4, dash: [5, 4], label: '90% covered' });
    /* Crowther prediction */
    const dCrow = Math.PI * v.D / N;
    if (1 / dCrow < kmax) {
      pb.vline(1 / dCrow, { color: T.ac2, dash: [4, 4], width: 1.6 });
      pb.ann(1 / dCrow, 1.0, ' Crowther \u03c0D/N = ' + dCrow.toFixed(1) + ' ' + ANG,
             { color: T.ac2, align: 'left', box: true });
    }
    /* resolution at which coverage drops below 0.9 */
    let k90 = NaN;
    for (let i = 0; i < nk; i++) if (cov[i] < 0.9) { k90 = ks[i]; break; }
    if (Number.isFinite(k90)) {
      pb.points([k90], [0.9], { color: T.ac4, size: 4.5 });
      if (k90 > 0.02) {
        pb.ann(k90, 0.955, (1 / k90).toFixed(1) + ' ' + ANG + ' ', { color: T.ac4, align: 'right', box: true });
      }
    }
    pb.legend({ loc: 'bl' });

    const medGap = vals.length ? Math.asin(Math.min(1, vals[Math.floor(vals.length / 2)])) * 180 / Math.PI : 0;
    const worst = vals.length ? Math.asin(Math.min(1, vals[vals.length - 1])) * 180 / Math.PI : 0;
    ctx.readout(
      'N = <b>' + N + '</b> planes &nbsp;\u00b7&nbsp; median gap <b>' + medGap.toFixed(2) + DEG +
      '</b>, worst gap <b>' + worst.toFixed(1) + DEG + '</b>' +
      ' &nbsp;\u00b7&nbsp; 90% coverage holds to <b>' +
      (Number.isFinite(k90) ? (1 / k90).toFixed(1) + ' ' + ANG : 'beyond Nyquist') + '</b>' +
      '<br><span class="k">Crowther (a single-axis estimate) says N = \u03c0D/d, i.e. ' + N + ' views support ' +
      dCrow.toFixed(1) + ' ' + ANG + ' for a ' + v.D + ' ' + ANG + ' particle. ' +
      'In the preferred-orientation modes the median gap stays small while the worst gap ' +
      'does not: the average is measured, one cone is not, and no number of extra copies ' +
      'in the same orientation repairs it.</span>'
    );
  }
});

/* ================================================================== */
/* 3. 2D classification by expectation-maximisation                    */
/* ================================================================== */
const IMN = 40, IMH = IMN / 2, NR = 12, NT = 32, RMAX = 17;
const SHIFTS = [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]];

/* three distinct 2D "molecules", each a list of [x, y, sigma, amp] */
const TRUTH = [
  [[-6, 0, 3.4, 1.0], [6, 0, 3.4, 1.0], [0, 7, 2.6, 0.85], [0, -7, 2.6, 0.85]],
  [[0, 0, 4.4, 1.0], [9, 3, 2.6, 0.9], [-9, 3, 2.6, 0.9], [0, -9, 2.2, 0.7]],
  [[-8, -5, 3.0, 1.0], [0, 0, 3.0, 1.0], [8, 5, 3.0, 1.0], [-2, 8, 2.2, 0.6]],
];
function renderTemplate(blobs, rot, dx, dy) {
  const img = new Float64Array(IMN * IMN), c = Math.cos(rot), s = Math.sin(rot);
  for (let b = 0; b < blobs.length; b++) {
    const B = blobs[b];
    const bx = B[0] * c - B[1] * s + dx, by = B[0] * s + B[1] * c + dy;
    const sg = B[2], a = B[3], inv = 1 / (2 * sg * sg);
    for (let y = 0; y < IMN; y++) for (let x = 0; x < IMN; x++) {
      const px = x - IMH + 0.5 - bx, py = y - IMH + 0.5 - by;
      const q = (px * px + py * py) * inv;
      if (q < 12) img[y * IMN + x] += a * Math.exp(-q);
    }
  }
  return img;
}
function toPolar(img, ox, oy) {
  const out = new Float64Array(NR * NT);
  for (let ir = 0; ir < NR; ir++) {
    const rr = (ir + 0.5) * RMAX / NR;
    for (let it = 0; it < NT; it++) {
      const a = 2 * Math.PI * it / NT;
      out[ir * NT + it] = bilin(img, IMN, IMH + rr * Math.cos(a) - ox,
                                          IMH + rr * Math.sin(a) - oy);
    }
  }
  return out;
}
function fromPolar(pol) {
  const img = new Float64Array(IMN * IMN);
  for (let y = 0; y < IMN; y++) for (let x = 0; x < IMN; x++) {
    const px = x - IMH + 0.5, py = y - IMH + 0.5;
    const rr = Math.hypot(px, py);
    if (rr > RMAX) continue;
    const fr = rr * NR / RMAX - 0.5;
    const i0 = CX.clamp(Math.floor(fr), 0, NR - 2), f1 = CX.clamp(fr - i0, 0, 1);
    let a = Math.atan2(py, px); if (a < 0) a += 2 * Math.PI;
    const ft = a * NT / (2 * Math.PI);
    const j0 = Math.floor(ft) % NT, f2 = ft - Math.floor(ft), j1 = (j0 + 1) % NT;
    img[y * IMN + x] =
      (1 - f1) * ((1 - f2) * pol[i0 * NT + j0] + f2 * pol[i0 * NT + j1]) +
      f1 * ((1 - f2) * pol[(i0 + 1) * NT + j0] + f2 * pol[(i0 + 1) * NT + j1]);
  }
  return img;
}
function ringFFT(pol) {
  const re = new Float64Array(NR * NT), im = new Float64Array(NR * NT);
  const tr = new Float64Array(NT), ti = new Float64Array(NT);
  for (let ir = 0; ir < NR; ir++) {
    for (let it = 0; it < NT; it++) { tr[it] = pol[ir * NT + it]; ti[it] = 0; }
    CX.fft1(tr, ti, false);
    for (let it = 0; it < NT; it++) { re[ir * NT + it] = tr[it]; im[ir * NT + it] = ti[it]; }
  }
  return { re: re, im: im };
}

let _emKey = '', _em = null;
function demean(pol) {
  let m = 0;
  for (let q = 0; q < pol.length; q++) m += pol[q];
  m /= pol.length;
  for (let q = 0; q < pol.length; q++) pol[q] -= m;
  return pol;
}
function smoothRing(pol) {
  const o = new Float64Array(NR * NT);
  for (let ir = 0; ir < NR; ir++) for (let it = 0; it < NT; it++) {
    const a = pol[ir * NT + (it + NT - 1) % NT], b = pol[ir * NT + it],
          c = pol[ir * NT + (it + 1) % NT];
    const up = pol[Math.min(NR - 1, ir + 1) * NT + it], dn = pol[Math.max(0, ir - 1) * NT + it];
    o[ir * NT + it] = (a + c + up + dn + 3 * b) / 7;
  }
  return o;
}
function runEM(M, K, snr, seed, niter) {
  const key = [M, K, snr.toFixed(3), seed, niter].join('|');
  if (key === _emKey) return _em;
  const r = CX.rng(7919 + seed * 131);

  /* ---- synthesise particles ---- */
  const clean = [], noisy = [], truth = [], polars = [], polFFT = [], xnorm = [];
  let sigPow = 0, nIn = 0;
  for (let i = 0; i < M; i++) {
    const t = i % TRUTH.length;
    const rot = 2 * Math.PI * r();
    const dx = (r() * 2 - 1) * 1.5, dy = (r() * 2 - 1) * 1.5;
    const img = renderTemplate(TRUTH[t], rot, dx, dy);
    clean.push(img); truth.push(t);
    for (let q = 0; q < IMN * IMN; q++) { sigPow += img[q] * img[q]; nIn++; }
  }
  const sigma = Math.sqrt((sigPow / nIn) / Math.max(snr, 1e-4));
  for (let i = 0; i < M; i++) {
    const n = new Float64Array(IMN * IMN);
    for (let q = 0; q < IMN * IMN; q++) n[q] = clean[i][q] + sigma * CX.gaussian(r);
    noisy.push(n);
    const ps = [], pf = [], xn = [];
    for (let s = 0; s < SHIFTS.length; s++) {
      /* background normalisation is implicit: the constant component of a ring
         carries no orientational information, so it is removed */
      const pl = demean(toPolar(n, SHIFTS[s][0], SHIFTS[s][1]));
      ps.push(pl); pf.push(ringFFT(pl));
      let e = 0; for (let q = 0; q < NR * NT; q++) e += pl[q] * pl[q];
      xn.push(e);
    }
    polars.push(ps); polFFT.push(pf); xnorm.push(xn);
  }

  /* ---- initialise classes from smoothed random particles ---- */
  let A = [];
  const used = {};
  for (let k = 0; k < K; k++) {
    let pick = Math.floor(r() * M), guard = 0;
    while (used[pick] && guard++ < 50) pick = Math.floor(r() * M);
    used[pick] = 1;
    A.push(demean(smoothRing(smoothRing(polars[pick][0]))));
  }

  const history = [];
  const tr = new Float64Array(NT), ti = new Float64Array(NT);
  const logp = new Float64Array(K * SHIFTS.length * NT);

  for (let it = 0; it <= niter; it++) {
    history.push({ imgs: A.map(a => fromPolar(a)), assign: null, pop: null, purity: 0, ll: 0 });
    if (it === niter) break;

    /* annealing: start with a deliberately over-estimated noise level so that the
       first posteriors are broad, exactly as RELION's tau2 fudge does */
    const sEff = sigma * (1 + 3 * Math.exp(-it / 1.6));
    const twoS2 = 2 * sEff * sEff;

    const Af = A.map(a => ringFFT(a));
    const Anorm = A.map(a => { let e = 0; for (let q = 0; q < NR * NT; q++) e += a[q] * a[q]; return e; });
    const num = [], den = new Float64Array(K);
    for (let k = 0; k < K; k++) num.push({ re: new Float64Array(NR * NT), im: new Float64Array(NR * NT) });
    const assign = new Int32Array(M), pop = new Float64Array(K);
    let llTot = 0;

    for (let i = 0; i < M; i++) {
      let best = -Infinity;
      for (let k = 0; k < K; k++) {
        for (let s = 0; s < SHIFTS.length; s++) {
          for (let m = 0; m < NT; m++) { tr[m] = 0; ti[m] = 0; }
          const Xf = polFFT[i][s], Bf = Af[k];
          for (let ir = 0; ir < NR; ir++) {
            const o = ir * NT;
            for (let m = 0; m < NT; m++) {
              const xr = Xf.re[o + m], xi = Xf.im[o + m];
              const br = Bf.re[o + m], bi = Bf.im[o + m];
              tr[m] += xr * br + xi * bi;          /* X-hat * conj(A-hat) */
              ti[m] += xi * br - xr * bi;
            }
          }
          CX.fft1(tr, ti, true);                   /* -> circular correlation c[rot] */
          for (let m = 0; m < NT; m++) {
            const lp = -(xnorm[i][s] - 2 * tr[m] + Anorm[k]) / twoS2;
            logp[(k * SHIFTS.length + s) * NT + m] = lp;
            if (lp > best) best = lp;
          }
        }
      }
      let Z = 0;
      for (let q = 0; q < logp.length; q++) { const e = Math.exp(logp[q] - best); logp[q] = e; Z += e; }
      if (!(Z > 0) || !Number.isFinite(Z)) Z = 1;
      llTot += best + Math.log(Z);

      let bk = 0, bv = -1;
      for (let k = 0; k < K; k++) {
        let wk = 0;
        for (let s = 0; s < SHIFTS.length; s++) {
          for (let m = 0; m < NT; m++) { tr[m] = logp[(k * SHIFTS.length + s) * NT + m] / Z; ti[m] = 0; }
          let ws = 0; for (let m = 0; m < NT; m++) ws += tr[m];
          wk += ws;
          if (ws < 1e-9) continue;
          CX.fft1(tr, ti, false);                  /* gamma-hat */
          const Xf = polFFT[i][s], Nk = num[k];
          for (let ir = 0; ir < NR; ir++) {
            const o = ir * NT;
            for (let m = 0; m < NT; m++) {
              const xr = Xf.re[o + m], xi = Xf.im[o + m];
              const gr = tr[m], gi = -ti[m];
              Nk.re[o + m] += xr * gr - xi * gi;
              Nk.im[o + m] += xr * gi + xi * gr;
            }
          }
        }
        den[k] += wk; pop[k] += wk;
        if (wk > bv) { bv = wk; bk = k; }
      }
      assign[i] = bk;
    }

    const Anew = [];
    for (let k = 0; k < K; k++) {
      if (den[k] < 0.5) {                          /* empty class: reseed, as RELION does */
        Anew.push(demean(smoothRing(smoothRing(polars[Math.floor(r() * M)][0]))));
        continue;
      }
      const a = new Float64Array(NR * NT), w = den[k];
      for (let ir = 0; ir < NR; ir++) {
        const o = ir * NT;
        for (let m = 0; m < NT; m++) { tr[m] = num[k].re[o + m]; ti[m] = num[k].im[o + m]; }
        CX.fft1(tr, ti, true);
        for (let m = 0; m < NT; m++) a[o + m] = tr[m] / w;
      }
      Anew.push(demean(a));
    }
    A = Anew;

    let hit = 0;
    for (let k = 0; k < K; k++) {
      const cnt = [0, 0, 0];
      for (let i = 0; i < M; i++) if (assign[i] === k) cnt[truth[i]]++;
      hit += Math.max(cnt[0], cnt[1], cnt[2]);
    }
    const h = history[history.length - 1];
    h.assign = assign; h.pop = pop; h.purity = hit / M; h.ll = llTot / M;
  }
  const L = history.length;
  if (L > 1 && history[L - 1].assign === null) {
    history[L - 1].assign = history[L - 2].assign;
    history[L - 1].pop = history[L - 2].pop;
    history[L - 1].purity = history[L - 2].purity;
    history[L - 1].ll = history[L - 2].ll;
  }
  _em = { noisy: noisy, clean: clean, truth: truth, hist: history, sigma: sigma, K: K, M: M };
  _emKey = key;
  return _em;
}

CX.widget('w08-class2d', {
  title: '2D classification by expectation-maximisation',
  caption: 'Synthetic particles are drawn from three different 2D "molecules", each given a ' +
           'random in-plane rotation and shift and buried in Gaussian noise at the stated ' +
           'signal-to-noise ratio. The classifier is the real thing: a marginalised ' +
           'maximum-likelihood EM over 32 in-plane rotations and 5 translations, with soft ' +
           'posterior weights, started from randomly chosen particles. Step the iteration ' +
           'slider, or press play, to watch the averages emerge from noise: iteration 0 is three ' +
           'randomly chosen raw particles, by iteration 2 or 3 the three molecules have separated, ' +
           'and after that the averages only sharpen. Then push the SNR down towards 0.05 and ' +
           'see the classes merge, or ask for more classes than there are molecules and watch ' +
           'the duplicates appear.',
  width: 920, height: 430,
  controls: [
    { id: 'snr', label: 'Per-pixel SNR', min: 0.02, max: 1.0, step: 0.01, value: 0.25 },
    { id: 'M', label: 'Particles', min: 24, max: 72, step: 6, value: 60 },
    { id: 'K', label: 'Classes K', min: 2, max: 4, step: 1, value: 3 },
    { id: 'go', label: 'Play the iterations', type: 'play', value: false },
    { id: 'it', label: 'EM iteration', min: 0, max: 10, step: 1, value: 10 },
    { id: 'seed', label: 'New data set', type: 'button' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const K = Math.round(v.K), M = Math.round(v.M), NIT = 10;
    const em = runEM(M, K, v.snr, (v.seed | 0), NIT);
    const it = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'it', max: NIT, period: 8,
    })), 0, em.hist.length - 1);
    const snap = em.hist[it];

    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'middle';

    /* --- row 1: raw particles --- */
    g.fillStyle = T.tx2;
    g.fillText('raw particles (SNR = ' + v.snr.toFixed(2) + ')', 8, 12);
    for (let i = 0; i < 4; i++) {
      ctx.image([8 + i * 92, 20, 88, 100], em.noisy[i % em.noisy.length], IMN, IMN,
        { cmap: 'emgray', percentile: 0.01, xlabel: 'molecule ' + (em.truth[i % em.truth.length] + 1) });
    }

    /* --- row 2: class averages --- */
    g.fillStyle = T.tx2;
    g.fillText('class averages after ' + it + ' EM iteration' + (it === 1 ? '' : 's'), 8, 136);
    for (let k = 0; k < K; k++) {
      const pop = snap.pop ? snap.pop[k] : 0;
      ctx.image([8 + k * 92, 144, 88, 100], snap.imgs[k], IMN, IMN,
        { cmap: 'emgray', percentile: 0.01, xlabel: 'n \u2248 ' + pop.toFixed(0) });
    }

    /* --- row 3: ground truth --- */
    g.fillStyle = T.tx2;
    g.fillText('ground truth (unknown to the algorithm)', 8, 260);
    for (let t = 0; t < 3; t++) {
      ctx.image([8 + t * 92, 268, 88, 100], renderTemplate(TRUTH[t], 0, 0, 0), IMN, IMN,
        { cmap: 'emgray', percentile: 0.01, xlabel: 'molecule ' + (t + 1) });
    }

    /* --- right: convergence --- */
    const xs = [], ys = [], ls = [];
    for (let i = 1; i < em.hist.length; i++) {
      if (em.hist[i].assign === null) continue;
      xs.push(i); ys.push(em.hist[i].purity); ls.push(em.hist[i].ll);
    }
    const p = ctx.plot({
      rect: [392, 6, 524, 416], xlim: [0, NIT], ylim: [0, 1.08],
      xlabel: 'EM iteration', ylabel: 'fraction of particles correctly grouped',
      margin: { l: 66, r: 22, t: 26, b: 44 },
      title: 'convergence of the classification',
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(1),
    });
    p.hline(1 / 3, { color: T.tx3, dash: [4, 4], label: 'chance (3 molecules)' });
    if (xs.length) {
      p.line(xs, ys, { color: T.ac3, width: 2.2, label: 'classification purity' });
      p.points(xs, ys, { color: T.ac3, size: 3 });
    }
    if (it >= 1 && it <= NIT) p.vline(it, { color: T.ac2, dash: [3, 3], width: 1.5 });
    p.legend({ loc: 'br' });

    const pur = snap.purity || 0;
    ctx.readout(
      'noise \u03c3 = <b>' + em.sigma.toFixed(3) + '</b> per pixel &nbsp;\u00b7&nbsp; ' +
      M + ' particles, K = ' + K + ' classes, iteration <b>' + it + '</b>' +
      ' &nbsp;\u00b7&nbsp; purity <b>' + (100 * pur).toFixed(0) + '%</b>' +
      '<br><span class="k">The E-step evaluates ' + (K * SHIFTS.length * NT) +
      ' poses per particle and keeps all of them with posterior weights; the M-step is the ' +
      'posterior-weighted average derived in the text (here without a CTF). Nothing here is a hard assignment, which is why the ' +
      'averages stay smooth rather than locking onto noise at low SNR.</span>'
    );
  }
});
})();
