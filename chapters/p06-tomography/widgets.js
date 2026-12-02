/* Primer P6 - Tomography: 3-D from tilted views. Interactives.
   Each CX.widget(...) below fills the <div id="wp06-..."> of the same name in index.html.

   Conventions used by every widget in this file
   - Most of the chapter works with a 2-D object and its 1-D projections. Images are n x n, row-major;
     the column index is x (across the beam), the row index is z (along the beam at zero tilt, electrons
     travel down the picture). The origin is pixel (n/2, n/2), as in the FFT.
   - A projection at angle a adds the object up along the direction (-sin a, cos a) and is recorded along
     the direction (cos a, sin a). Its Fourier transform is the line through the centre of the object's
     transform in that same direction (projection-slice theorem).
   - Real-space pictures are drawn like micrographs: dense = dark. Fourier transforms are bright on dark.
   - Colours: ac = electron beam, ac2 = what is being recorded right now (and gold beads), ac3 = detector
     and measured data, ac4 = what is missing or damaged, ac5 = hardware. */
(function () {
"use strict";
const S = CXS, TAU = S.TAU, RAD = Math.PI / 180;
const MFP = 350;                 /* inelastic mean free path in vitreous ice at 300 kV, nm (approx.) */
const sdeg = a => (a > 0 ? '+' : a < 0 ? '\u2212' : '') + Math.abs(a) + '\u00b0';
/* Chosen teaching-model inputs, not measured phase shifts of the deposited map. */
const PEAK_PHASE = 0.3, DEFOCUS = 4;
/* One detector row in the separable 2-D experiment. Same weak-phase transfer as CXV.expose:
   intensity = 1 - 2 CTF(phase); Poisson counts; sign-only CTF correction before reconstruction.
   apix also specifies the detector-row height used to compute electrons per square pixel.
   Uniform defocus and no coupling between rows are assumed. */
function recordedProfile(p, scale, apix, dose, rng) {
  const n = p.length, re = Float64Array.from(p), im = new Float64Array(n), ctf = new Float64Array(n);
  let mean = 0; for (let i = 0; i < n; i++) mean += re[i]; mean /= n;
  for (let i = 0; i < n; i++) re[i] = (re[i] - mean) * scale;
  CX.fft1(re, im, false);
  for (let k = 0; k < n; k++) {
    ctf[k] = CXV.ctf1(Math.min(k, n - k) / (n * apix), { defocus: DEFOCUS });
    re[k] *= ctf[k]; im[k] *= ctf[k];
  }
  CX.fft1(re, im, true);
  const per = dose * apix * apix;
  for (let i = 0; i < n; i++) { re[i] = (1 - CX.poisson(rng, Math.max(0, per * (1 - 2 * re[i]))) / per) / (2 * scale); im[i] = 0; }
  CX.fft1(re, im, false);
  for (let k = 0; k < n; k++) { const sign = ctf[k] < 0 ? -1 : 1; re[k] *= sign; im[k] *= sign; }
  CX.fft1(re, im, true);
  return Float32Array.from(re);
}

/* The real density used throughout: an 80S ribosome averaged from tomograms of yeast cells.
   The deposited box also holds solvent noise and the edges of neighbouring density, which would turn
   with the object and distract; the solvent level is subtracted and a soft spherical mask applied. */
const PNAME = 'ribosome_insitu';
let RIBO_VOL = null;
function ribo() {
  if (RIBO_VOL) return RIBO_VOL;
  const src = CXV.map(PNAME); if (!src) return null;
  const n = src.n, h = (n - 1) / 2, d = new Float32Array(n * n * n);
  for (let z = 0, i = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++, i++) {
    const r = Math.hypot(x - h, y - h, z - h), m = r < 23 ? 1 : r > 28 ? 0 : 0.5 + 0.5 * Math.cos(Math.PI * (r - 23) / 5);
    d[i] = Math.max(0, src.data[i] - 60) * m;
  }
  return (RIBO_VOL = new CXV.Volume(d, n, src.apix, src.meta));
}

/* ====================================================================== */
/* Shared 2-D tomography: project, filter, back-project, Fourier          */
/* ====================================================================== */
/* 1-D projection of img at angle deg (bilinear resampling along the rotated rays) */
function projectInto(out, img, n, deg) {
  const c = n / 2, a = deg * RAD, cs = Math.cos(a), sn = Math.sin(a);
  for (let u = 0; u < n; u++) {
    const U = u - c; let s = 0;
    for (let w = 0; w < n; w++) {
      const W = w - c, x = c + U * cs - W * sn, z = c + U * sn + W * cs;
      if (x < 0 || z < 0 || x >= n - 1 || z >= n - 1) continue;
      const x0 = x | 0, z0 = z | 0, fx = x - x0, fz = z - z0, i = z0 * n + x0;
      s += (1 - fz) * ((1 - fx) * img[i] + fx * img[i + 1]) + fz * ((1 - fx) * img[i + n] + fx * img[i + n + 1]);
    }
    out[u] = s;
  }
  return out;
}
/* ramp ("weighting") filter: multiply the transform of a projection by |frequency|.
   hann: also roll the ramp off smoothly, as every practical program does, reaching zero at `cut`
   (cycles per pixel; default 0.5, the finest detail the pixels can carry). */
const SCR = {};
function rampFilter(p, n, hann, cut) {
  const M = 2 * n, s = SCR[M] || (SCR[M] = [new Float64Array(M), new Float64Array(M)]), re = s[0], im = s[1], fc = cut || 0.5;
  re.fill(0); im.fill(0);
  for (let u = 0; u < n; u++) re[u] = p[u];
  CX.fft1(re, im, false);
  for (let k = 0; k < M; k++) {
    const f = Math.min(k, M - k) / M;                                  /* cycles per pixel, 0 .. 0.5 */
    const w = f * (hann ? (f >= fc ? 0 : 0.5 + 0.5 * Math.cos(Math.PI * f / fc)) : 1);
    re[k] *= w; im[k] *= w;
  }
  CX.fft1(re, im, true);
  const o = new Float32Array(n);
  for (let u = 0; u < n; u++) o[u] = re[u];
  return o;
}
/* back-projection: smear the profile p across the plane along its own beam direction and add it to acc.
   read: sideways offset (pixels) at which the profile is read, i.e. a registration error of that picture. */
function smear(acc, n, p, deg, wgt, read) {
  const c = n / 2, a = deg * RAD, cs = Math.cos(a), sn = Math.sin(a), off = c + (read || 0);
  for (let z = 0, i = 0; z < n; z++) {
    let U = -c * cs + (z - c) * sn + off;
    for (let x = 0; x < n; x++, i++, U += cs) {
      if (U < 0 || U >= n - 1) continue;
      const u0 = U | 0, f = U - u0;
      acc[i] += wgt * ((1 - f) * p[u0] + f * p[u0 + 1]);
    }
  }
}
/* 2-D transform of an n x n image, zero-padded to m x m with the image centre at the origin so that the
   transform is smooth. Returns centred (fftshifted) real and imaginary parts and log10 relative amplitude. */
function transform(img, n, m) {
  const re = new Float64Array(m * m), im = new Float64Array(m * m), h = n / 2;
  for (let z = 0; z < n; z++) for (let x = 0; x < n; x++)
    re[((z - h + m) % m) * m + ((x - h + m) % m)] = img[z * n + x];
  CX.fft2(re, im, m, false);
  const sr = CX.fftshift2(re, m), si = CX.fftshift2(im, m), lg = new Float32Array(m * m);
  let mx = 0;
  for (let i = 0; i < m * m; i++) { const a = Math.hypot(sr[i], si[i]); lg[i] = a; if (a > mx) mx = a; }
  for (let i = 0; i < m * m; i++) lg[i] = Math.log10(lg[i] / (mx || 1) + 1e-6);
  return { re: sr, im: si, log: lg, max: mx };
}

/* The central half of the transform of a picture (out to half the finest detail its pixels could carry),
   n x n log10 relative amplitudes. The picture is first faded out between radius r0 and r1, so that its
   square frame leaves no cross in the transform, and is padded to 2n x 2n. */
function centralFT(img, n, r0, r1) {
  const w = new Float32Array(n * n); let m = 0;
  for (let i = 0; i < n * n; i++) m += img[i]; m /= n * n;
  for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
    const r = Math.hypot(x - n / 2, z - n / 2);
    w[z * n + x] = (img[z * n + x] - m) * (r < r0 ? 1 : r > r1 ? 0 : 0.5 + 0.5 * Math.cos(Math.PI * (r - r0) / (r1 - r0)));
  }
  const f = transform(w, n, 2 * n).log, o = new Float32Array(n * n);
  for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) o[z * n + x] = f[(z + n / 2) * 2 * n + x + n / 2];
  return o;
}

/* ---- the test objects ---- */
const CELL_A = 0.80, CELL_B = 0.56;       /* half-axes of the cartoon cell, as fractions of the half-frame */
const RIBO = [[-0.52, -0.22], [-0.18, -0.33], [0.05, -0.05], [-0.12, 0.30], [0.56, 0.05], [0.52, -0.24]];
const PHS = {};
function phantom(n, kind) {
  const key = n + kind; if (PHS[key]) return PHS[key];
  const o = new Float32Array(n * n), c = n / 2, R = n / 2, sm = n >= 128 ? 0.021 : 0.03;
  const g2 = (d, s) => Math.exp(-d * d / (2 * s * s));
  const segd = (X, Z, x1, z1, x2, z2) => {
    const dx = x2 - x1, dz = z2 - z1; let t = ((X - x1) * dx + (Z - z1) * dz) / (dx * dx + dz * dz);
    t = t < 0 ? 0 : t > 1 ? 1 : t; return Math.hypot(X - x1 - t * dx, Z - z1 - t * dz);
  };
  for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
    const X = (x - c) / R, Z = (z - c) / R; let v = 0;
    if (kind === 'cell' || kind === 'empty') {
      const F = Math.hypot(X / CELL_A, Z / CELL_B);
      if (F > 1e-6) v += 0.9 * g2((F - 1) * F / Math.hypot(X / (CELL_A * CELL_A), Z / (CELL_B * CELL_B)), sm);   /* outer membrane */
      v += 0.8 * g2(Math.hypot(X + 0.40, Z - 0.06) - 0.15, sm);                                               /* a vesicle */
      if (kind === 'cell') {
        for (let k = 0; k < RIBO.length; k++) v += g2(Math.hypot(X - RIBO[k][0], Z - RIBO[k][1]), 0.055);      /* ribosome-sized blobs */
        v += 0.8 * g2(segd(X, Z, 0.08, 0.30, 0.50, 0.30), sm);       /* a filament lying flat: perpendicular to the beam */
        v += 0.8 * g2(segd(X, Z, 0.30, -0.36, 0.30, 0.10), sm);      /* a filament standing up: along the beam */
      }
    } else if (kind === 'dots') {
      v = g2(Math.hypot(X, Z), 0.04) + g2(Math.hypot(X + 0.45, Z + 0.25), 0.04) + g2(Math.hypot(X - 0.42, Z - 0.3), 0.04);
    } else if (kind === 'rods') {
      for (let k = 0; k < 12; k++) {
        const a = k * 15 * RAD, cx = Math.cos(a), sz = Math.sin(a);
        v = Math.max(v, g2(segd(X, Z, 0.2 * cx, 0.2 * sz, 0.8 * cx, 0.8 * sz), sm * 1.2), g2(segd(X, Z, -0.2 * cx, -0.2 * sz, -0.8 * cx, -0.8 * sz), sm * 1.2));
      }
    }
    o[z * n + x] = v;
  }
  return (PHS[key] = o);
}

/* ---- drawing helpers ---- */
/* a density picture, micrograph style: dark = dense; `max` maps to black, the empty background to light grey */
function dens(api, rect, data, n, max, o) {
  return api.image(rect, data, n, n, Object.assign({ cmap: 'gray', vmin: max, vmax: -0.3 * max }, o || {}));
}
/* a Fourier amplitude picture from log10 relative amplitudes */
function four(api, rect, lg, m, o) {
  return api.image(rect, lg, m, m, Object.assign({ cmap: 'magma', vmin: -3.2, vmax: -0.2 }, o || {}));
}
/* beam lines through an object centred at (cx,cy), a detector line on the far side, and the recorded profile on it */
function drawView(g, T, cx, cy, side, n, p, pmax, deg, o) {
  const a = deg * RAD, ux = Math.cos(a), uy = Math.sin(a), wx = -Math.sin(a), wy = Math.cos(a);
  const half = side / 2, R = o.R, s = side / n;
  for (let k = -3; k <= 3; k++) {
    const U = k * half * 0.26;
    S.arrow(g, cx + U * ux - R * wx, cy + U * uy - R * wy, cx + U * ux + (R - 3) * wx, cy + U * uy + (R - 3) * wy,
      { color: T.ac, width: 1.1, head: 6, alpha: 0.55 });
  }
  const pts = [[cx - half * ux + (R + 2) * wx, cy - half * uy + (R + 2) * wy]];
  for (let u = 0; u < n; u++) {
    const U = (u - n / 2) * s, hh = R + 2 + o.h * Math.max(0, p[u]) / pmax;
    pts.push([cx + U * ux + hh * wx, cy + U * uy + hh * wy]);
  }
  pts.push([cx + half * ux + (R + 2) * wx, cy + half * uy + (R + 2) * wy]);
  S.path(g, pts, { color: T.ac2, width: 1.8, fill: S.rgba(T.ac2, 0.28), close: true });
  S.line(g, cx - half * ux + R * wx, cy - half * uy + R * wy, cx + half * ux + R * wx, cy + half * uy + R * wy, { color: T.ac3, width: 3.5, cap: 'butt' });
}

/* ====================================================================== */
/* 1. A picture is a projection                                           */
/* ====================================================================== */
(function () {
  const NAME = PNAME, vol = ribo(), n = vol ? vol.n : 64, h = (n - 1) / 2, NN = n * n;
  const sideA = vol ? vol.project(1) : null;                /* looking along the tilt axis: rows z, columns x */
  const sides = {}, diff = new Float32Array(NN);
  let sMax = 0, pMax = 0;
  /* the object as it sits in the microscope at this tilt, seen along the tilt axis.
     flip: object B, the mirror image of object A reflected top to bottom (z -> -z). */
  function sideView(tilt, flip) {
    const key = tilt + (flip ? 'f' : ''); if (sides[key]) return sides[key];
    const o = new Float32Array(NN), a = tilt * RAD, cs = Math.cos(a), sn = Math.sin(a), sg = flip ? -1 : 1;
    for (let t = 0; t < n; t++) for (let u = 0; u < n; u++) {
      const U = u - h, W = t - h, x = h + U * cs + W * sn, z = h + sg * (-U * sn + W * cs);
      if (x < 0 || z < 0 || x >= n - 1 || z >= n - 1) continue;
      const x0 = x | 0, z0 = z | 0, fx = x - x0, fz = z - z0, i = z0 * n + x0;
      o[t * n + u] = (1 - fz) * ((1 - fx) * sideA[i] + fx * sideA[i + 1]) + fz * ((1 - fx) * sideA[i + n] + fx * sideA[i + n + 1]);
    }
    return (sides[key] = o);
  }
  const X = [50, 330, 620], W = 220;

  CX.widget('wp06-projection', {
    primary: ['tilt', 'go'],
    title: 'One picture cannot tell front from back', animate: true,
    caption: 'Top row: two objects seen from the side, with the beam coming down. Object B is object A reflected top to bottom, as in a mirror lying flat. ' +
             'Bottom row: ideal line-integral projections (not microscope recordings), and their difference. ' +
             'At zero tilt the pictures are identical. Untick the rocking and drag the tilt to see when they start to differ.',
    width: 880, height: 536,
    controls: [
      { id: 'tilt', label: 'Stage tilt', min: -70, max: 70, step: 2, value: 0, unit: '\u00b0' },
      { id: 'go', type: 'play', label: 'Rock the stage back and forth', value: true },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (v.go) { const a = 2 * Math.round(32 * Math.sin(v.t * 0.45)); if (a !== v.tilt) api.set('tilt', a); }
      const tilt = 2 * Math.round(v.tilt / 2);
      /* object B at tilt +t gives exactly the picture that object A gives at tilt -t */
      const pa = vol.rotproj(0, tilt, 0), pb = vol.rotproj(0, -tilt, 0);
      if (!pMax) { pMax = 1.12 * CX.minmax(vol.rotproj(0, 0, 0))[1]; sMax = 1.12 * CX.minmax(sideA)[1]; }
      let ma = 0; for (let i = 0; i < NN; i++) ma += pa[i]; ma /= NN;
      let sd = 0, sv = 0;
      for (let i = 0; i < NN; i++) { diff[i] = pa[i] - pb[i]; sd += diff[i] * diff[i]; sv += (pa[i] - ma) * (pa[i] - ma); }
      const rel = Math.sqrt(sd / (sv || 1));
      const a1 = dens(api, [X[0], 8, W, 240], sideView(tilt, false), n, sMax, { title: 'Object A, seen from the side' });
      dens(api, [X[1], 8, W, 240], sideView(tilt, true), n, sMax, { title: 'Object B: A mirrored top to bottom' });
      dens(api, [X[0], 290, W, 240], pa, n, pMax, { title: 'Ideal projection of A' });
      dens(api, [X[1], 290, W, 240], pb, n, pMax, { title: 'Ideal projection of B' });
      api.image([X[2], 290, W, 240], diff, n, n, { cmap: 'coolwarm', vmin: -0.6 * pMax, vmax: 0.6 * pMax, title: 'Picture of A minus picture of B' });
      [X[0], X[1]].forEach(x => {
        for (let k = 0; k < 7; k++) S.arrow(g, x + 20 + k * 30, 254, x + 20 + k * 30, 284, { color: T.ac, width: 1.3, head: 7, alpha: 0.8 });
        S.circle(g, x + W / 2, a1.y + a1.side / 2, 4.5, { color: T.ac5, width: 1.6 });
        S.circle(g, x + W / 2, a1.y + a1.side / 2, 1.4, { fill: T.ac5 });
      });
      S.text(g, 'beam', X[0] - 8, 269, { align: 'right', size: 11.5, color: T.ac });
      S.text(g, 'tilt\naxis', X[0] - 8, a1.y + a1.side / 2, { align: 'right', size: 11, color: T.ac5 });
      /* verdict */
      const tx = X[2];
      S.text(g, 'Stage tilt', tx, 46, { size: 12, color: T.tx3 });
      S.text(g, sdeg(tilt), tx, 76, { size: 28, bold: true, color: T.ac2 });
      if (tilt === 0) {
        S.text(g, 'The two pictures are identical.', tx, 124, { size: 13.5, bold: true, color: T.ac4 });
        S.text(g, 'Everything along each arrow has\nbeen added up, so the picture cannot\nsay what was above and what below.', tx, 166, { size: 12, color: T.tx2 });
      } else {
        S.text(g, 'The pictures differ by ' + (rel * 100).toFixed(0) + ' %.', tx, 124, { size: 13.5, bold: true, color: T.ac3 });
        S.text(g, 'Parts at different heights have slid\nsideways by different amounts.\nA tilted view carries depth.', tx, 166, { size: 12, color: T.tx2 });
      }
      S.text(g, 'The side views look along the tilt axis,\nwhich points into the screen.', tx, 228, { size: 11, color: T.tx3 });
      api.readout('<span class="k">tilt</span> <b>' + sdeg(tilt) + '</b> \u00b7 <span class="k">difference between the two pictures</span> <b>' + (rel * 100).toFixed(0) +
        ' %</b> of the contrast in one picture \u00b7 the picture of B at ' + sdeg(tilt) + ' is exactly the picture of A at ' + sdeg(-tilt) +
        '<br>Ideal line integrals omit the CTF and noise to isolate depth ambiguity. Difference = RMS(A \u2212 B) / standard deviation(A).' +
        '<br><span class="k">' + CXV.provenance(NAME) + ' \u00b7 surrounding solvent masked out</span>');
    },
  });
})();

/* ====================================================================== */
/* 2. One projection is one line of Fourier space                         */
/* ====================================================================== */
(function () {
  const n = 128, M = 512, MD = 128, NK = 64, NM = 2;         /* frame = 128 pixels of 2 nm = 256 nm */
  const ph = phantom(n, 'cell'), profs = {}, cuts = {};
  let F = null, Fd = null, pmax = 0, flip = false, dragAng = null, cleared = -1;
  let seen = {}, nSeen = 0;
  const CXA = 150, CYA = 170, SIDE = 196;
  /* the plots and the transform panel go out to 1/(8 nm), half of what the pixels could carry: beyond it the object has no detail */
  const KS = CX.linspace(0, 0.25 / NM, NK + 1), XS = CX.linspace(-n / 2 * NM, (n / 2 - 1) * NM, n);
  function prof(deg) { return profs[deg] || (profs[deg] = projectInto(new Float32Array(n), ph, n, deg)); }
  function setup() {
    F = transform(ph, n, M);
    Fd = new Float32Array(MD * MD);                    /* the central half of the transform, for display */
    for (let z = 0; z < MD; z++) for (let x = 0; x < MD; x++) Fd[z * MD + x] = F.log[(M / 4 + 2 * z) * M + M / 4 + 2 * x];
    for (let a = -90; a < 90; a += 3) pmax = Math.max(pmax, CX.minmax(prof(a))[1]);
  }
  /* amplitudes along the central line of the 2-D transform at angle deg, and of the transform of the 1-D projection */
  function cut(deg) {
    if (cuts[deg]) return cuts[deg];
    const a = deg * RAD, cs = Math.cos(a), sn = Math.sin(a), st = 2, two = new Float64Array(NK + 1), one = new Float64Array(NK + 1);
    for (let k = 0; k <= NK; k++) {
      const x = M / 2 + k * st * cs, z = M / 2 + k * st * sn, x0 = Math.floor(x), z0 = Math.floor(z), fx = x - x0, fz = z - z0, i = z0 * M + x0;
      const bl = q => (1 - fz) * ((1 - fx) * q[i] + fx * q[i + 1]) + fz * ((1 - fx) * q[i + M] + fx * q[i + M + 1]);
      two[k] = Math.hypot(bl(F.re), bl(F.im)) / F.max;
    }
    const re = new Float64Array(M), im = new Float64Array(M), p = prof(deg);
    for (let u = 0; u < n; u++) re[(u - n / 2 + M) % M] = p[u];
    CX.fft1(re, im, false);
    for (let k = 0; k <= NK; k++) one[k] = Math.hypot(re[k * st], im[k * st]) / F.max;
    let d = 0, s = 0; for (let k = 0; k <= NK; k++) { d += Math.abs(two[k] - one[k]); s += two[k]; }
    return (cuts[deg] = { two: two, one: one, err: d / s });
  }

  CX.widget('wp06-slice', {
    primary: ['ang', 'go', 'clr'],
    title: 'Each view measures one line through Fourier space', hint: 'drag around the object', drag: true,
    caption: 'Left: a cartoon slice through a small cell, the beam (cyan) and the profile the detector records (amber). ' +
             'Middle: the Fourier transform of the object. The amber line is the only part of it that this view measures; green lines are views already taken. ' +
             'Drag around the object, or press play, and fill the transform spoke by spoke.',
    width: 880, height: 440,
    controls: [
      { id: 'ang', label: 'Viewing angle', min: -90, max: 90, step: 3, value: 0, unit: '\u00b0' },
      { id: 'go', type: 'play', label: 'Sweep through all angles' },
      { id: 'clr', type: 'button', label: 'Forget the views taken' },
    ],
    onmouse(x, y, v, api, kind) {
      if (kind !== 'down' && kind !== 'drag') return false;
      const dx = x - CXA, dy = y - CYA, r = Math.hypot(dx, dy);
      if (r < 14 || r > 200) return false;
      let a = Math.atan2(-dx, dy) / RAD;                 /* the detector sits where the beam leaves the object */
      flip = false;
      if (a > 90) { a -= 180; flip = true; } else if (a < -90) { a += 180; flip = true; }
      a = 3 * Math.round(a / 3); dragAng = a; api.set('ang', a);
      return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (!F) setup();
      if (v.clr !== cleared) { cleared = v.clr; seen = {}; nSeen = 0; }
      if (v.go) { const a = -90 + 3 * Math.min(60, Math.floor(S.loop(v.t, 16) * 61)); if (a !== v.ang) api.set('ang', a); }
      const ang = CX.clamp(3 * Math.round(v.ang / 3), -90, 90);
      if (ang !== dragAng || v.go) flip = false;
      const key = ((ang % 180) + 180) % 180;
      if (!seen[key]) { seen[key] = 1; nSeen++; }
      const view = ang + (flip ? 180 : 0), p = prof(view), c = cut(ang);

      /* A: object, beam, detector */
      S.text(g, 'The object and one viewing direction', CXA, 11, { align: 'center', size: 12.5, color: T.tx2 });
      dens(api, [CXA - SIDE / 2, CYA - SIDE / 2, SIDE, SIDE], ph, n, 1.1);
      drawView(g, T, CXA, CYA, SIDE, n, p, pmax, view, { R: 118, h: 26 });
      S.line(g, 16, 346, 40, 346, { color: T.ac, width: 1.6 });
      S.text(g, 'beam: everything along a line is added up', 46, 346, { size: 11.5, color: T.ac });
      S.line(g, 16, 366, 40, 366, { color: T.ac3, width: 3.5, cap: 'butt' });
      S.text(g, 'detector', 46, 366, { size: 11.5, color: T.ac3 });
      S.line(g, 104, 366, 128, 366, { color: T.ac2, width: 2 });
      S.text(g, 'the profile it records', 134, 366, { size: 11.5, color: T.ac2 });
      S.text(g, 'The frame is 256 nm wide. The round blobs are\nthe size of ribosomes, the thin lines are membranes\nand filaments.', 16, 404, { size: 11, color: T.tx3 });

      /* B: Fourier transform, spokes */
      const b = four(api, [300, 4, 290, 312], Fd, MD, { title: 'Fourier transform of the object' });
      const bx = b.x + b.side / 2, by = b.y + b.side / 2, br = b.side / 2 - 1;
      g.save(); g.beginPath(); g.rect(b.x, b.y, b.side, b.side); g.clip();
      Object.keys(seen).forEach(k => {
        const a = k * RAD; S.line(g, bx - br * Math.cos(a), by - br * Math.sin(a), bx + br * Math.cos(a), by + br * Math.sin(a), { color: T.ac3, width: 1, alpha: 0.6 });
      });
      const a0 = ang * RAD;
      S.line(g, bx - br * Math.cos(a0), by - br * Math.sin(a0), bx + br * Math.cos(a0), by + br * Math.sin(a0), { color: T.ac2, width: 2.6 });
      g.restore();
      S.text(g, 'centre: coarse detail', bx, b.y + b.side + 14, { align: 'center', size: 11, color: T.tx3 });
      S.text(g, 'rim: fine detail (8 nm)', bx, b.y + b.side + 30, { align: 'center', size: 11, color: T.tx3 });
      S.text(g, nSeen + ' of 60 directions measured', bx, 388, { align: 'center', size: 14, bold: true, color: T.ac3 });
      S.text(g, nSeen < 60 ? 'between the spokes nothing is known yet' : 'every direction, 3\u00b0 apart', bx, 410, { align: 'center', size: 11.5, color: T.tx2 });

      /* C: the profile, and the proof */
      const p1 = api.plot({ rect: [598, 0, 282, 208], xlim: [-128, 128], ylim: [0, pmax * 1.08], xlabel: 'position on the detector (nm)', title: 'What the detector records',
        yticks: [], margin: { l: 22, r: 12, b: 42 }, nxticks: 4 });
      p1.fill(XS, CX.zeros(n), p, { color: T.ac2, alpha: 0.25 }); p1.line(XS, p, { color: T.ac2, width: 2 });
      const p2 = api.plot({ rect: [598, 214, 282, 226], xlim: [0, 0.125], ylim: [1e-5, 2], ylog: true, xlabel: 'spatial frequency (1/nm): coarse \u2192 fine',
        title: 'Amplitude along the amber line', yticks: [], margin: { l: 22, r: 12, b: 42 }, nxticks: 4 });
      p2.line(KS, c.two, { color: T.ac3, width: 5, alpha: 0.55, label: 'cut through the 2-D transform' });
      p2.line(KS, c.one, { color: T.ac2, width: 1.8, label: 'transform of the profile' });
      p2.legend({ loc: 'bl' });
      api.readout('<span class="k">viewing angle</span> <b>' + sdeg(ang) + '</b> \u00b7 <span class="k">the two curves on the right differ by</span> <b>' + (c.err * 100).toFixed(1) +
        ' %</b> (the small remainder is interpolation between pixels) \u00b7 <span class="k">directions measured</span> <b>' + nSeen + ' / 60</b>' +
        '<br>Both curves are computed: one from the 128 \u00d7 128 object, the other from its 128-point profile. Ideal line integrals omit the CTF and noise to isolate the projection-slice theorem.');
    },
  });
})();

/* ====================================================================== */
/* 3. Collecting a tilt series                                            */
/* ====================================================================== */
(function () {
  const NAME = PNAME, vol = ribo(), n = vol ? vol.n : 64, NN = n * n;
  const TL = []; for (let a = -60; a <= 60; a += 3) TL.push(a);
  const NT = TL.length, DT = 0.36, HOLD = 3.5;
  const bidi = [], dsym = [0];
  for (let a = 0; a <= 60; a += 3) bidi.push(a);
  for (let a = -3; a >= -60; a -= 3) bidi.push(a);
  for (let k = 1; k <= 20; k++) { const s = (k % 2) ? 1 : -1; dsym.push(s * 3 * k, -s * 3 * k); }
  const SEQ = { 1: TL, 3: bidi, 4: dsym };
  const BLOB = [[-92, 2, 5], [-60, -3, 4], [-24, 3, 5], [14, -2, 4], [52, 2, 5], [86, -1, 4]];
  const XT = CX.linspace(-70, 70, 141);
  let pRef = 0, lastKey = '', lastImg = null;
  const phases = {}, clean = {};
  function phase(q) {
    if (phases[q]) return phases[q];
    if (!pRef) pRef = CX.minmax(vol.rotproj(0, 0, 0))[1];
    return (phases[q] = Float32Array.from(vol.rotproj(0, q, 0), x => PEAK_PHASE * x / pRef));
  }
  function picture(q, th, dose) {
    const key = q + '|' + th + '|' + dose; if (key === lastKey) return lastImg;
    lastImg = CXV.expose(phase(q), n, vol.apix, {
      defocus: DEFOCUS, dose: dose / NT * Math.exp(-th / (MFP * Math.cos(q * RAD))),
      rng: CX.rng(911 + (q + 90) * 131),
    });
    lastKey = key; return lastImg;
  }
  const dcol = (T, f) => f < 0.5 ? S.mix(T.ac3, T.ac2, 2 * f) : S.mix(T.ac2, T.ac4, 2 * f - 1);

  CX.widget('wp06-tiltseries', {
    primary: ['th'],
    title: 'Recording a tilt series', animate: true,
    caption: 'Left: the sample slab on its stage, seen along the tilt axis, under a fixed vertical beam. Middle: the picture being recorded, ' +
             'simulated from a real ribosome map with the counting noise of that exposure. Right: which tilts have been taken, coloured by how much ' +
             'dose the sample had already received. Step through, then change the thickness and the dose.',
    width: 880, height: 430,
    controls: [
      { id: 'th', label: 'Sample thickness', min: 50, max: 400, step: 10, value: 150, unit: 'nm' },
      { id: 'dose', label: 'Total dose for the whole series', min: 40, max: 160, step: 10, value: 120, unit: 'e\u207b/\u00c5\u00b2' },
    ],
    steps: [
      { title: 'One sample, many directions', text: 'The beam never moves. The <b>stage tilts</b> the sample about an axis that points into the screen, and each tilt shows the same object from a new direction. The middle panel shows what an unlimited dose would record: watch the ribosome change shape as it turns.' },
      { title: 'Tilt, stop, expose', text: 'For this example the stage stops every <b>3\u00b0</b> from \u221260\u00b0 to +60\u00b0: (120/3) + 1 = <b>41 pictures</b>. A chosen total exposure of 120 e\u207b/\u00c5\u00b2 gives 120/41 = 2.93 per picture. This is an acquisition budget, not a damage-free threshold: fine detail is lost progressively. The beam is blanked while the stage moves.' },
      { title: 'A tilted slab is a thick slab', text: 'The beam path is thickness \u00f7 cos(tilt). At <b>60\u00b0 it doubles</b>; at 70\u00b0 the multiplier is 1/cos(70\u00b0) = 2.92. Fewer electrons cross without losing energy, making filtered high-tilt pictures darker and noisier. Thickness and obstruction by the grid and holder limit the usable range. Try a 300 nm sample.' },
      { title: 'Order 1: bidirectional', text: 'Start flat, tilt step by step to +60\u00b0, come back and do the other half. The first half is recorded from a fresh sample. But the low tilts of the second half, which are among the best views, are taken after <b>half the budget</b> has already been spent.' },
      { title: 'Order 2: dose-symmetric', text: 'Alternate in pairs: 0\u00b0, +3\u00b0, \u22123\u00b0, \u22126\u00b0, +6\u00b0, and so on outward. Now the <b>low tilts</b>, where the path through the ice is shortest and the picture is best, are all taken <b>first</b>, while the sample is fresh. The damaged sample is left for the high tilts, which were poor anyway. This order (Hagen, Wan and Briggs, 2017) is now the usual choice for high-resolution subtomogram averaging.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const th = v.th, per = v.dose / NT, n0 = per * vol.apix * vol.apix, seq = SEQ[v.step] || null;
      let tilt, nrec = 0, beamOn = true, cur = 0;
      if (!seq) { tilt = 60 * Math.sin(v.stepT * (v.step === 0 ? 0.55 : 0.4)); cur = 3 * Math.round(tilt / 3); }
      else {
        const tau = v.stepT % (NT * DT + HOLD), i = Math.min(NT - 1, Math.floor(tau / DT)), f = tau / DT - i;
        nrec = i + 1; cur = seq[i]; tilt = cur;
        if (tau >= NT * DT) beamOn = false;
        else if (f > 0.55 && i < NT - 1) { beamOn = false; tilt = S.lerp(cur, seq[i + 1], S.ease((f - 0.55) / 0.45)); }
      }
      const cosT = Math.cos(tilt * RAD), path = th / cosT, frac = Math.exp(-path / MFP);

      /* ---- stage, seen along the tilt axis ---- */
      const cx = 150, cy = 182, tp = 9 + th / 400 * 40, bA = beamOn ? 0.34 : 0.1;
      S.rrect(g, cx - 15, 30, 30, cy - 30, 0, { fill: S.rgba(T.ac, bA) });
      S.rrect(g, cx - 15, cy, 30, 352 - cy, 0, { fill: S.rgba(T.ac, bA * (0.25 + 0.75 * frac)) });
      S.text(g, beamOn ? 'beam' : 'beam blanked', cx + 22, 38, { size: 11.5, color: T.ac, alpha: beamOn ? 1 : 0.7 });
      g.save(); g.translate(cx, cy); g.rotate(tilt * RAD);
      S.rrect(g, -124, -tp / 2, 248, tp, 3, { fill: S.rgba(T.ac5, 0.2), color: T.ac5, width: 1.4 });
      BLOB.forEach(b => S.circle(g, b[0], b[1] * tp / 20, Math.min(b[2], tp / 2 - 1), { fill: S.rgba(T.tx2, 0.75) }));
      g.restore();
      S.line(g, cx, cy - tp / (2 * cosT), cx, cy + tp / (2 * cosT), { color: T.ac2, width: 4, cap: 'butt' });
      S.circle(g, cx, cy, 2.6, { fill: T.pane, color: T.ac5, width: 1.4 });
      S.rrect(g, cx - 70, 352, 140, 9, 2, { fill: S.rgba(T.ac3, 0.4), color: T.ac3 });
      S.text(g, 'detector', cx + 78, 356, { size: 11.5, color: T.ac3 });
      S.text(g, 'tilt ' + sdeg(Math.round(tilt)), 14, 22, { size: 15, bold: true, color: T.tx });
      S.text(g, 'sample on the stage', 14, 44, { size: 11.5, color: T.ac5 });
      S.text(g, 'path through the sample: ' + path.toFixed(0) + ' nm', 14, 386, { size: 12, color: T.ac2 });
      S.text(g, 'electrons that cross it without losing energy: ' + (frac * 100).toFixed(0) + ' %', 14, 406, { size: 12, color: T.ac });

      /* ---- the picture ---- */
      if (v.step === 0) {
        if (!clean[cur]) clean[cur] = CXV.expose(phase(cur), n, vol.apix, { defocus: DEFOCUS });
        api.image([302, 6, 282, 322], clean[cur], n, n, { cmap: 'gray', vmin: 0.85, vmax: 1.15, title: 'View at ' + sdeg(cur) + ', no counting noise', xlabel: '4 \u00b5m underfocus \u00b7 weak-phase image' });
      } else {
        api.image([302, 6, 282, 322], picture(cur, th, v.dose), n, n, { cmap: 'gray', vmin: 0, vmax: 1.05 * n0, smooth: false,
          title: 'Tilt ' + sdeg(cur) + ' at 4 \u00b5m underfocus',
          xlabel: 'brightness = electron counts per pixel' });
      }
      S.text(g, 'each square is one ' + vol.apix.toFixed(1) + ' \u00c5 pixel; the frame is 38 nm wide', 443, 344, { align: 'center', size: 11, color: T.tx3 });

      /* ---- right: order of recording, or the path length ---- */
      if (v.step === 2) {
        const p = api.plot({ rect: [596, 4, 280, 300], xlim: [-70, 70], ylim: [0, 3.2], xlabel: 'tilt (\u00b0)', ylabel: 'path \u00f7 thickness', title: 'Path through a tilted slab',
          margin: { l: 50, r: 12, b: 42 }, xticks: [-60, -30, 0, 30, 60], nyticks: 4 });
        p.rect(-70, 0, 10, 3.2, { fill: T.ac4, alpha: 0.12 }); p.rect(60, 0, 10, 3.2, { fill: T.ac4, alpha: 0.12 });
        p.line(XT, CX.map(XT, a => 1 / Math.cos(a * RAD)), { color: T.ac2, width: 2.2 });
        p.points([tilt], [1 / cosT], { color: T.ac2, size: 5.5 });
        p.ann(0, 2.75, 'beyond \u00b160\u00b0: rarely usable', { align: 'center', color: T.ac4 });
        S.text(g, 'In ice, an electron travels about ' + MFP + ' nm\non average before it loses energy.', 606, 334, { size: 11.5, color: T.tx2 });
      } else {
        const fx = 728, fy = 196, R = 120;
        S.text(g, seq ? 'Order of recording' : 'Tilts to be recorded', fx, 16, { align: 'center', size: 12.5, color: T.tx2 });
        TL.forEach(a => S.line(g, fx, fy, fx + R * Math.sin(a * RAD), fy - R * Math.cos(a * RAD), { color: T.line, width: 1.2 }));
        if (seq) for (let k = 0; k < nrec; k++) {
          const a = seq[k] * RAD;
          S.line(g, fx, fy, fx + R * Math.sin(a), fy - R * Math.cos(a), { color: dcol(T, k / (NT - 1)), width: k === nrec - 1 ? 3.4 : 2.2 });
        }
        const ta = tilt * RAD;
        S.circle(g, fx + (R + 8) * Math.sin(ta), fy - (R + 8) * Math.cos(ta), 4, { fill: T.tx });
        S.text(g, '0\u00b0', fx, fy - R - 24, { align: 'center', size: 11, color: T.tx3 });
        S.text(g, '\u221260\u00b0', fx - R * 0.866 - 12, fy - R * 0.5 + 4, { align: 'right', size: 11, color: T.tx3 });
        S.text(g, '+60\u00b0', fx + R * 0.866 + 12, fy - R * 0.5 + 4, { size: 11, color: T.tx3 });
        if (seq) {
          S.text(g, 'colour: dose already taken when recorded', fx, 222, { align: 'center', size: 11, color: T.tx3 });
          for (let k = 0; k < 50; k++) S.rrect(g, 634 + k * 4, 232, 4.4, 9, 0, { fill: dcol(T, k / 49) });
          S.text(g, 'fresh sample', 634, 252, { size: 11, color: T.ac3 });
          S.text(g, 'budget spent', 834, 252, { size: 11, color: T.ac4, align: 'right' });
          const used = nrec * per;
          S.text(g, 'Dose spent', 612, 286, { size: 12, bold: true, color: T.tx2 });
          S.text(g, used.toFixed(0) + ' of ' + v.dose + ' e\u207b/\u00c5\u00b2', 856, 286, { size: 12, color: T.tx, align: 'right' });
          S.rrect(g, 612, 298, 244, 16, 4, { fill: T.pane, color: T.line });
          S.rrect(g, 612, 298, 244 * nrec / NT, 16, 4, { fill: dcol(T, (nrec - 1) / (NT - 1)) });
          S.text(g, 'each picture gets ' + per.toFixed(1) + ' e\u207b/\u00c5\u00b2', 612, 334, { size: 11.5, color: T.tx2 });
          if (nrec === NT) S.text(g, 'series complete: 41 pictures', 612, 354, { size: 11.5, color: T.ac3 });
        } else {
          S.text(g, 'one spoke for each direction\nfrom which a picture will be taken', fx, 236, { align: 'center', size: 11.5, color: T.tx3 });
        }
      }
      api.readout('<span class="k">tilt</span> <b>' + sdeg(Math.round(tilt)) + '</b> \u00b7 <span class="k">path</span> <b>' + path.toFixed(0) + ' nm</b> = ' + th + ' nm \u00f7 cos(tilt) \u00b7 ' +
        '<span class="k">dose per picture</span> <b>' + per.toFixed(1) + ' e\u207b/\u00c5\u00b2</b> \u00b7 <span class="k">electrons counted per pixel</span> <b>about ' +
        (n0 * Math.exp(-th / (MFP * Math.cos(cur * RAD)))).toFixed(0) + '</b> = dose/41 \u00d7 pixel area \u00d7 exp(\u2212path/350 nm).' +
        '<br>300 kV, 4 \u00b5m underfocus; the shared CTF and counting-noise model. The arbitrary map density is scaled to a chosen ' + PEAK_PHASE + ' rad peak phase at zero tilt, not a measured contrast. Energy filtering removes inelastic electrons. Damage is shown in the dose meter, not simulated in the map.' +
        '<br><span class="k">' + CXV.provenance(NAME) + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 4. Back-projection, simple and weighted                                */
/* ====================================================================== */
(function () {
  const n = 128, NA = 60, ph = phantom(n, 'cell');
  const ORDER = []; for (let k = 0; k < NA; k++) ORDER.push(-90 + 3 * ((30 + 23 * k) % NA));   /* well spread from the start */
  let raw = null, filt = null, pmax = 0;
  const st = { mode: '', k: -1, acc: new Float32Array(n * n), disp: new Float32Array(n * n), one: new Float32Array(n * n), max: 1, omax: 1 };
  function setup() {
    raw = ORDER.map(a => projectInto(new Float32Array(n), ph, n, a));
    filt = raw.map(p => rampFilter(p, n, false));
    raw.forEach(p => { pmax = Math.max(pmax, CX.minmax(p)[1]); });
  }
  function update(mode, k) {
    if (mode === st.mode && k === st.k) return;
    const src = mode === 'w' ? filt : raw;
    let from = st.k;
    if (mode !== st.mode || k < st.k || st.k < 0) { st.acc.fill(0); from = 0; }
    for (let i = from; i < k; i++) smear(st.acc, n, src[i], ORDER[i], 1);
    st.mode = mode; st.k = k;
    const sc = k ? (mode === 'w' ? Math.PI / k : 1 / k) : 0;
    let mx = 0; for (let i = 0; i < n * n; i++) { st.disp[i] = st.acc[i] * sc; if (st.disp[i] > mx) mx = st.disp[i]; }
    st.max = mode === 'w' ? Math.max(1.1, 0.75 * mx) : (mx || 1);
    st.one.fill(0);
    if (k) { smear(st.one, n, src[k - 1], ORDER[k - 1], 1); st.omax = CX.minmax(st.one)[1] || 1; }
  }

  CX.widget('wp06-backproject', {
    primary: ['k', 'mode', 'go'],
    title: 'Back-projection: smear each view back and add',
    caption: 'Left: the object and the view being added. Middle: that one view smeared back across the plane along its own beam direction. ' +
             'Right: the sum of all views so far. Press play and watch the object emerge; then switch from the simple sum to the weighted one.',
    width: 880, height: 346,
    controls: [
      { id: 'k', label: 'Views added', min: 0, max: NA, step: 1, value: 3 },
      { id: 'go', type: 'play', label: 'Add them one by one' },
      { id: 'mode', type: 'select', label: 'How the views are combined', value: 's', options: [['s', 'Simple back-projection'], ['w', 'Weighted back-projection (ramp filter)']] },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!raw) setup();
      const k = CX.clamp(Math.round(CXV.timeline(v, api, { play: 'go', pos: 'k', max: NA, period: 15 })), 0, NA), w = v.mode === 'w';
      update(v.mode, k);
      const cx = 146, cy = 176, side = 190;
      S.text(g, k ? 'The object, and view ' + k + ' at ' + sdeg(ORDER[k - 1]) : 'The object', cx, 11, { align: 'center', size: 12.5, color: T.tx2 });
      dens(api, [cx - side / 2, cy - side / 2, side, side], ph, n, 1.1);
      if (k) drawView(g, T, cx, cy, side, n, raw[k - 1], pmax, ORDER[k - 1], { R: 113, h: 24 });
      dens(api, [296, 2, 286, 326], st.one, n, st.omax, { title: k ? (w ? 'View ' + k + ', filtered, smeared back' : 'View ' + k + ' smeared back') : 'Nothing added yet',
        xlabel: w ? 'light bands either side: the filter has subtracted the blur' : 'each stripe: \u201csomewhere along this line\u201d' });
      dens(api, [590, 2, 286, 326], st.disp, n, st.max, { title: 'Sum of ' + k + (k === 1 ? ' view' : ' views'),
        xlabel: w ? 'sharp: coarse detail is no longer over-weighted' : 'right shapes, wrapped in fog' });
      api.readout('<span class="k">views added</span> <b>' + k + ' of ' + NA + '</b>, 3\u00b0 apart over a full half turn \u00b7 <span class="k">method</span> <b>' +
        (w ? 'weighted' : 'simple') + ' back-projection</b><br>Ideal line integrals omit the CTF and noise to isolate reconstruction weighting. ' +
        (w ? 'Before smearing, each view is filtered: coarse detail is turned down and fine detail up, in proportion to its spatial frequency (a ramp). That undoes the crowding of the spokes at the centre of Fourier space.'
           : 'Where the object really is, every smear agrees and the sum piles up. The radial spokes are packed most densely near the centre of Fourier space, so simple back-projection overweights low spatial frequencies and produces a blurred object.'));
    },
  });
})();

/* ====================================================================== */
/* 5. The missing wedge                                                   */
/* ====================================================================== */
(function () {
  const n = 128, NM = 2, DCELL = n * NM;     /* chosen bounding frame extent: 128 x 2 nm */
  const pc = new Map();
  let key = '', rec = null, ft = null, nT = 0, top = 0;
  const NAMES = { cell: 'A slice through a cell', rods: 'Rods in every direction', dots: 'Three small dots' };
  function fproj(kind, a) {
    const k = kind + a; let p = pc.get(k);
    if (!p) { p = rampFilter(projectInto(new Float32Array(n), phantom(n, kind), n, a), n, false); pc.set(k, p); }
    return p;
  }
  function compute(kind, mx, inc) {
    const k = kind + '|' + mx + '|' + inc; if (k === key) return;
    key = k; rec = new Float32Array(n * n); nT = 0; top = 0;
    const add = a => { smear(rec, n, fproj(kind, a), a, inc * RAD); nT++; };
    add(0);
    for (let a = inc; a <= mx + 1e-9; a += inc) { add(a); if (a < 90 - 1e-9) add(-a); top = a; }
    ft = centralFT(rec, n, 46, 63);
  }

  CX.widget('wp06-wedge', {
    primary: ['mx'],
    presets: [
      { label: 'Full angular coverage', values: { mx: 90, inc: 3 } },
      { label: 'Limited to ±60°', values: { mx: 60, inc: 3 } },
    ],
    title: 'The missing wedge',
    caption: 'Left: the true object. Middle: its reconstruction from views between \u2212max and +max tilt; the beam runs down the picture. ' +
             'Right: the Fourier transform of the reconstruction, with the unmeasured wedge outlined. Lower the maximum tilt and watch what stretches and what disappears. ' +
             'Try the rods: which directions survive?',
    width: 880, height: 346,
    controls: [
      { id: 'mx', label: 'Maximum tilt', min: 30, max: 90, step: 2, value: 60, unit: '\u00b0', fmt: x => '\u00b1' + x },
      { id: 'inc', label: 'Tilt increment', min: 1, max: 10, step: 1, value: 3, unit: '\u00b0' },
      { id: 'obj', type: 'select', label: 'Object', value: 'cell', options: Object.keys(NAMES).map(k => [k, NAMES[k]]) },
    ],
    draw(g, v, api) {
      const T = CX.theme(), inc = Math.max(0.5, v.inc);
      compute(v.obj, v.mx, inc);
      dens(api, [4, 2, 286, 326], phantom(n, v.obj), n, 1.1, { title: 'True object', xlabel: 'frame 256 nm wide' });
      const b = dens(api, [297, 2, 286, 326], rec, n, 1.1, { title: 'Reconstruction from ' + nT + ' views', xlabel: top >= 89.9 ? 'every direction measured: nothing is lost' : 'pale halos are artefacts, not holes' });
      S.arrow(g, b.x + 12, b.y + 10, b.x + 12, b.y + 46, { color: T.ac, width: 1.8, head: 8 });
      S.text(g, 'beam', b.x + 20, b.y + 18, { size: 11, color: T.ac, box: true });
      const f = four(api, [590, 2, 286, 326], ft, n, { title: 'Its Fourier transform, out to 1/(8 nm)', xlabel: 'across: detail across the beam \u00b7 up: along the beam', vmin: -2.8, vmax: -0.1 });
      const fx = f.x + f.side / 2, fy = f.y + f.side / 2, R = f.side / 2 - 1, a = top * RAD, miss = 1 - top / 90;
      if (miss > 0.001) {
        g.save(); g.beginPath(); g.rect(f.x, f.y, f.side, f.side); g.clip();
        [-1, 1].forEach(sg => {
          const pts = [[fx, fy]];
          for (let i = 0; i <= 12; i++) { const t = a + (Math.PI - 2 * a) * i / 12; pts.push([fx + 1.5 * R * Math.cos(t), fy + sg * 1.5 * R * Math.sin(t)]); }
          S.path(g, pts, { close: true, fill: S.rgba(T.ac4, 0.13), color: T.ac4, width: 1.3, dash: [5, 4] });
        });
        g.restore();
        if (top <= 80) S.text(g, 'missing wedge', fx, fy - 0.72 * R, { align: 'center', size: 11.5, color: T.ac4, box: true });
      }
      const elong = top >= 89.9 ? 1 : Math.sqrt((a + Math.sin(a) * Math.cos(a)) / (a - Math.sin(a) * Math.cos(a)));
      const dC = DCELL * inc * RAD;
      api.readout('<span class="k">views</span> <b>' + nT + '</b>, every ' + inc + '\u00b0 up to \u00b1' + top + '\u00b0 \u00b7 <span class="k">Fourier space never measured</span> <b>' + (miss * 100).toFixed(0) +
        ' %</b> \u00b7 <span class="k">ideal elongation estimate</span> <b>\u00d7' + elong.toFixed(2) + '</b> \u00b7 <span class="k">path through a slab at the top tilt</span> <b>' +
        (top >= 89.9 ? 'unlimited (edge-on)' : '\u00d7' + (1 / Math.cos(a)).toFixed(2) + ' its thickness, t \u00f7 cos(tilt)') + '</b>' +
        '<br><span class="k">Crowther estimate</span> d \u2248 D \u0394\u03b8 = \u03c0D / N = <b>' + dC.toFixed(1) + ' nm</b>, using the chosen frame extent D = 128 \u00d7 2 = ' + DCELL.toFixed(0) + ' nm, with N = 180/' + inc +
        ' directions per complete half turn. This samples the measured region, not the missing wedge. The CTF and noise are omitted to isolate angular coverage. Elongation uses the formula in section 5.');
    },
  });
})();

/* ====================================================================== */
/* 6. Aligning the tilt series with gold beads                            */
/* ====================================================================== */
(function () {
  const n = 128, NM = 2, ph = phantom(n, 'cell');
  const TL = []; for (let a = -60; a <= 60; a += 3) TL.push(a);
  const K = TL.length, CS = TL.map(a => Math.cos(a * RAD)), SN = TL.map(a => Math.sin(a * RAD));
  const r = CX.rng(4242), BEADS = [];
  [[-50, -0.82, 16], [38, -0.62, -20], [-12, -0.4, 22], [52, -0.16, 6], [-40, 0.06, -18], [10, 0.26, -8], [-22, 0.48, 12], [44, 0.68, 20], [-54, 0.86, -4]]
    .forEach(b => BEADS.push({ x: b[0], yv: b[1], z: b[2] }));                 /* x, z in pixels of 2 nm; yv: position along the tilt axis, -1..1 */
  const J = BEADS.length, G = [], EPS = [];
  for (let i = 0; i < K; i++) G.push(CX.gaussian(r));
  { let s = 0; G.forEach(x => { s += x * x; }); s = Math.sqrt(s / K); for (let i = 0; i < K; i++) G[i] /= s; }
  for (let i = 0; i < K * J; i++) EPS.push(0.25 * CX.gaussian(r));          /* how precisely a bead centre can be located: 0.5 nm */
  const sols = {}, recs = {};
  let filt = null;
  /* the real thing in miniature: unknown bead positions (x, z) and one sideways shift per picture,
     found by alternating least squares from nothing but the measured bead positions */
  function solve(err) {
    if (sols[err]) return sols[err];
    const s = G.map(x => x * err / NM), meas = new Float64Array(K * J), est = new Float64Array(K), bx = new Float64Array(J), bz = new Float64Array(J);
    for (let i = 0; i < K; i++) for (let j = 0; j < J; j++) meas[i * J + j] = BEADS[j].x * CS[i] + BEADS[j].z * SN[i] + s[i] + EPS[i * J + j];
    let cc = 0, ss = 0, cs = 0;
    for (let i = 0; i < K; i++) { cc += CS[i] * CS[i]; ss += SN[i] * SN[i]; cs += CS[i] * SN[i]; }
    const det = cc * ss - cs * cs;
    for (let it = 0; it < 40; it++) {
      for (let j = 0; j < J; j++) {
        let mc = 0, ms = 0;
        for (let i = 0; i < K; i++) { const m = meas[i * J + j] - est[i]; mc += m * CS[i]; ms += m * SN[i]; }
        bx[j] = (mc * ss - ms * cs) / det; bz[j] = (ms * cc - mc * cs) / det;
      }
      for (let i = 0; i < K; i++) {
        let m = 0; for (let j = 0; j < J; j++) m += meas[i * J + j] - bx[j] * CS[i] - bz[j] * SN[i];
        est[i] = m / J;
      }
    }
    /* what is left over, apart from a harmless shift of the whole reconstruction */
    const left = new Float64Array(K); let mc = 0, ms = 0;
    for (let i = 0; i < K; i++) { left[i] = s[i] - est[i]; mc += left[i] * CS[i]; ms += left[i] * SN[i]; }
    const gx = (mc * ss - ms * cs) / det, gz = (ms * cc - mc * cs) / det;
    let q = 0; for (let i = 0; i < K; i++) { left[i] -= gx * CS[i] + gz * SN[i]; q += left[i] * left[i]; }
    return (sols[err] = { s: s, est: est, bx: bx, bz: bz, meas: meas, left: left, gx: gx, gz: gz, rms: Math.sqrt(q / K) * NM });
  }
  function recon(mode, err) {
    const key = mode + err; if (recs[key]) return recs[key];
    if (!filt) filt = TL.map(a => rampFilter(projectInto(new Float32Array(n), ph, n, a), n, false));
    const so = solve(err), o = new Float32Array(n * n);
    TL.forEach((a, i) => smear(o, n, filt[i], a, 3 * RAD, mode === 'ideal' ? 0 : mode === 'raw' ? -so.s[i] : -so.left[i]));
    return (recs[key] = o);
  }

  CX.widget('wp06-align', {
    primary: ['err'],
    title: 'Lining up the tilt series with gold beads', animate: true,
    caption: 'Left: the gold beads as the camera sees them while the stage tilts. Middle: where each bead is found in each of the 41 pictures. ' +
             'Right: the tomogram computed from the series. Step through to see what an imperfect stage does, and how the beads repair it.',
    width: 880, height: 446,
    controls: [
      { id: 'err', label: 'Size of the random jump between pictures', min: 0, max: 12, step: 1, value: 6, unit: 'nm' },
    ],
    steps: [
      { title: 'Beads on a perfect stage', text: 'Gold beads 10 nm across are mixed into the sample before freezing. Gold scatters strongly, so each bead is a sharp black dot even in a noisy picture. As the stage tilts, every bead slides sideways, at right angles to the tilt axis. Plotted against the tilt angle its position is a <b>smooth arc</b>, whose shape depends only on where the bead sits in the ice: beads at different heights move differently.' },
      { title: 'A real stage jumps', text: 'Between tilts the whole picture can <b>jump sideways</b>. This demonstration adds only translations, not angle errors. All beads jump together, so every track shows the same wobble. Back-project these pictures as they are and the smears no longer meet: the tomogram is <b>blurred</b>.' },
      { title: 'Solve for the jumps', text: 'This solve estimates the two coordinates (x, z) of each bead and one sideways shift per picture, with the tilt angles held exact. Green arcs: the fitted bead model. Green dots below: the shifts inferred from the bead tracks, over the true shifts in red. Real alignment can also refine tilt angles, rotation and magnification.' },
      { title: 'Shift every picture back', text: 'Each picture is moved back by its own jump. The tracks are smooth again, the smears meet, and the tomogram is <b>sharp</b>. Real alignment also solves for a small rotation, a change of magnification and the exact tilt angle of every picture, in the same way.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), err = v.step === 0 ? 0 : Math.round(v.err), so = solve(err), st = v.step;
      const idx = Math.min(K - 1, Math.floor(S.loop(v.stepT, 11) * K)), tilt = TL[idx];
      /* bead position (pixels) in picture i as it enters the reconstruction at this step */
      const pos = (i, j) => so.meas[i * J + j] - (st === 3 ? so.est[i] + so.gx * CS[i] + so.gz * SN[i] : 0);
      /* ---- camera view ---- */
      const vx = 12, vy = 30, vs = 250, sc = vs / n, ccx = vx + vs / 2, ccy = vy + vs / 2;
      S.text(g, 'What the camera sees: tilt ' + sdeg(tilt), ccx, 13, { align: 'center', size: 12.5, color: T.tx2 });
      S.rrect(g, vx, vy, vs, vs, 3, { fill: T.pane, color: T.line });
      S.line(g, ccx, vy + 4, ccx, vy + vs - 4, { color: T.ac5, width: 1.2, dash: [5, 4] });
      S.text(g, 'tilt axis', ccx + 5, vy + vs - 10, { size: 11, color: T.ac5 });
      g.save(); g.beginPath(); g.rect(vx, vy, vs, vs); g.clip();
      for (let j = 0; j < J; j++) {
        const y = ccy + BEADS[j].yv * vs * 0.47, pts = [];
        for (let i = 0; i <= idx; i++) pts.push([ccx + pos(i, j) * sc, y]);
        S.path(g, pts, { color: T.ac2, width: 1, alpha: 0.45 });
        for (let i = 0; i < idx; i++) S.circle(g, pts[i][0], y, 1.3, { fill: T.ac2, alpha: 0.5 });
        S.circle(g, pts[idx][0], y, 4.2, { fill: T.ac2 });
      }
      g.restore();
      /* ---- tracks ---- */
      const p = api.plot({ rect: [270, 0, 322, 288], xlim: [-63, 63], ylim: [-135, 135], xlabel: 'tilt angle (\u00b0)', ylabel: 'position across the tilt axis (nm)',
        title: 'Track of each bead through the series', xticks: [-60, -30, 0, 30, 60], margin: { l: 58, r: 10, b: 42 } });
      for (let j = 0; j < J; j++) {
        if (st >= 2) p.line(TL, CX.map(TL, (a, i) => (so.bx[j] * CS[i] + so.bz[j] * SN[i] + (st === 3 ? so.gx * CS[i] + so.gz * SN[i] : 0)) * NM), { color: T.ac3, width: 3.5, alpha: 0.5 });
        p.line(TL, CX.map(TL, (a, i) => pos(i, j) * NM), { color: T.ac2, width: 1.5 });
      }
      p.vline(tilt, { color: T.tx3 });
      /* ---- the jumps ---- */
      const lim = Math.max(4, 2.6 * err);
      const q = api.plot({ rect: [12, 292, 580, 150], xlim: [-63, 63], ylim: [-lim, lim], xlabel: 'tilt angle (\u00b0)', ylabel: 'jump (nm)', title: 'Sideways jump of each picture',
        xticks: [-60, -30, 0, 30, 60], nyticks: 3, margin: { l: 58, r: 10, b: 40, t: 24 } });
      q.bars(TL, so.s.map(x => x * NM), { color: T.ac4, alpha: 0.7, width: 7 });
      if (st >= 2) q.points(TL, CX.map(TL, (a, i) => (so.est[i] + so.gx * CS[i] + so.gz * SN[i]) * NM), { color: T.ac3, size: 3 });
      if (err === 0) q.ann(0, lim * 0.6, 'no jumps: a perfect stage', { align: 'center', color: T.tx3 });
      /* ---- reconstruction ---- */
      const mode = st === 0 ? 'ideal' : st === 3 ? 'fixed' : 'raw';
      dens(api, [598, 0, 278, 312], recon(mode, err), n, 1.1, { title: st === 0 ? 'Tomogram from a perfect series' : st === 3 ? 'Tomogram after alignment' : 'Tomogram from the series as recorded',
        xlabel: 'the same cartoon cell, views from \u221260\u00b0 to +60\u00b0' });
      const left = st === 0 ? 0 : st === 3 ? so.rms : err;
      S.text(g, 'Error left in the series', 604, 340, { size: 12, bold: true, color: T.tx2 });
      S.text(g, left.toFixed(1) + ' nm', 870, 340, { size: 14, bold: true, align: 'right', color: left < 1.5 ? T.ac3 : T.ac4 });
      S.text(g, st === 3 ? 'limited only by how precisely a bead\ncentre can be located (here 0.5 nm)'
        : st === 0 ? 'the bead tracks are smooth arcs' : 'every feature is smeared by about\nthis much in the tomogram', 604, 376, { size: 11.5, color: T.tx3 });
      api.readout('<span class="k">beads</span> <b>' + J + '</b> \u00b7 <span class="k">pictures</span> <b>' + K + '</b> \u00b7 <span class="k">random jump (r.m.s.)</span> <b>' + err.toFixed(0) +
        ' nm</b> \u00b7 <span class="k">error left after this step</span> <b>' + left.toFixed(1) + ' nm</b>' +
        '<br>A bead at sideways position x and height z appears at x\u00b7cos(tilt) + z\u00b7sin(tilt), plus the jump of that picture. ' + (K * J) + ' measured dots are more than enough to find ' +
        (2 * J) + ' bead coordinates and ' + K + ' jumps, up to an arbitrary translation of the whole object. Tilt angles are held exact. The chosen bead-localisation noise is 0.5 nm; it is not an instrument specification. Ideal projections omit the CTF and counting noise to isolate registration errors.');
    },
  });
})();

/* ====================================================================== */
/* The 2-D particle used by widgets 7 and 8: a three-voxel central slab    */
/* through the ribosome map, not a projection through its full depth.      */
/* ====================================================================== */
let PART = null;
function particle() {
  if (PART) return PART;
  const vol = ribo(); if (!vol) return null;
  const n = vol.n, o = new Float32Array(n * n);
  for (let k = n / 2 - 1; k <= n / 2 + 1; k++) {
    const s = vol.slice(1, k);
    for (let i = 0; i < n * n; i++) o[i] += s[i];
  }
  const mx = CX.minmax(o)[1];
  for (let i = 0; i < n * n; i++) o[i] /= mx;
  return (PART = { img: o, n: n, apix: vol.apix });
}

/* ====================================================================== */
/* 7. Template matching                                                   */
/* ====================================================================== */
(function () {
  const n = 128, NM = 2, TS = 24, NPHI = 24, NRIB = 7;
  const TL = []; for (let a = -60; a <= 60; a += 3) TL.push(a);
  let tpls = null, tplShow = null, maskF = null, maskN = 0;    /* template spectra, one per orientation */
  let sceneKey = -1, scene = null, truth = null, sino = null, smax = 0;
  let tomoKey = '', tomo = null, score = null, peaks = null, scMax = 1;
  /* the particle turned by phi and resampled to the 2 nm pixels of the tomogram */
  function stamp(phi) {
    const P = particle(), o = new Float32Array(TS * TS), s = NM * 10 / P.apix, a = phi * RAD, cs = Math.cos(a), sn = Math.sin(a), c = P.n / 2;
    for (let j = 0; j < TS; j++) for (let i = 0; i < TS; i++) {
      let acc = 0;
      for (let q = 0; q < 9; q++) {
        const X = (i - TS / 2 + (q % 3 - 1) / 3) * s, Z = (j - TS / 2 + (Math.floor(q / 3) - 1) / 3) * s;
        const x = c + X * cs + Z * sn, z = c - X * sn + Z * cs;
        if (x < 0 || z < 0 || x >= P.n - 1 || z >= P.n - 1) continue;
        const x0 = x | 0, z0 = z | 0, fx = x - x0, fz = z - z0, k = z0 * P.n + x0;
        acc += (1 - fz) * ((1 - fx) * P.img[k] + fx * P.img[k + 1]) + fz * ((1 - fx) * P.img[k + P.n] + fx * P.img[k + P.n + 1]);
      }
      o[j * TS + i] = acc / 9;
    }
    return o;
  }
  function makeTemplates() {
    tpls = []; tplShow = stamp(0);
    const h = n / 2, t60 = Math.tan(60 * RAD);
    {                                                        /* the round mask the template lives in, for the local normalisation */
      const re = new Float64Array(n * n), im = new Float64Array(n * n); maskN = 0;
      for (let j = -TS / 2; j < TS / 2; j++) for (let i = -TS / 2; i < TS / 2; i++) if (Math.hypot(i, j) <= 10) { re[((j + n) % n) * n + ((i + n) % n)] = 1; maskN++; }
      CX.fft2(re, im, n, false);
      maskF = [re, Float64Array.from(im, x => -x)];
    }
    for (let k = 0; k < NPHI; k++) {
      const st = stamp(k * 360 / NPHI), re = new Float64Array(n * n), im = new Float64Array(n * n);
      let m = 0, cnt = 0;
      for (let j = 0; j < TS; j++) for (let i = 0; i < TS; i++) if (Math.hypot(i - TS / 2, j - TS / 2) <= 10) { m += st[j * TS + i]; cnt++; }
      m /= cnt;
      for (let j = 0; j < TS; j++) for (let i = 0; i < TS; i++) if (Math.hypot(i - TS / 2, j - TS / 2) <= 10)
        re[((j - TS / 2 + n) % n) * n + ((i - TS / 2 + n) % n)] = st[j * TS + i] - m;
      CX.fft2(re, im, n, false);
      /* Apply the same missing wedge and sign-corrected CTF, THEN restrict to the
         spatial mask. Filtering spreads a template beyond its original support. */
      for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
        const kx = x > h ? x - n : x, kz = z > h ? z - n : z, p = z * n + x;
        const transfer = Math.abs(kz) > Math.abs(kx) * t60 + 0.5 ? 0 :
          Math.abs(CXV.ctf1(Math.hypot(kx, kz) / (n * NM * 10), { defocus: DEFOCUS }));
        re[p] *= transfer; im[p] *= transfer;
      }
      CX.fft2(re, im, n, true);
      m = 0;
      const support = [];
      for (let j = -10; j <= 10; j++) for (let i = -10; i <= 10; i++) if (i * i + j * j <= 100) {
        const p = ((j + n) % n) * n + ((i + n) % n); support.push(p); m += re[p];
      }
      m /= maskN;
      const fr = new Float64Array(n * n), fi = new Float64Array(n * n);
      let e = 0;
      support.forEach(p => { fr[p] = re[p] - m; e += fr[p] * fr[p]; });
      e = Math.sqrt(e);
      support.forEach(p => { fr[p] /= e; });
      CX.fft2(fr, fi, n, false);
      for (let p = 0; p < n * n; p++) fi[p] = -fi[p];
      tpls.push([fr, fi]);
    }
  }
  function makeScene(seed) {
    if (seed === sceneKey) return;
    sceneKey = seed; tomoKey = '';
    const r = CX.rng(7001 + 97 * seed), base = phantom(n, 'empty'), R = n / 2, items = [];
    scene = Float32Array.from(base); truth = [];
    for (let tries = 0; tries < 6000 && items.length < NRIB + 4; tries++) {
      const X = (r() * 2 - 1) * CELL_A, Z = (r() * 2 - 1) * CELL_B;
      if (Math.hypot(X / CELL_A, Z / CELL_B) > 0.74 || Math.hypot(X + 0.40, Z - 0.06) < 0.29) continue;
      if (items.some(q => Math.hypot(q[0] - X, q[1] - Z) < 0.235)) continue;
      items.push([X, Z]);
    }
    items.forEach((q, k) => {
      const px = Math.round(R + q[0] * R), pz = Math.round(R + q[1] * R);
      if (k < NRIB) {
        const st = stamp(Math.floor(r() * 360));
        for (let j = 0; j < TS; j++) for (let i = 0; i < TS; i++) scene[(pz + j - TS / 2) * n + px + i - TS / 2] += 0.9 * st[j * TS + i];
        truth.push([px, pz]);
      } else {
        /* look-alikes of about the same size: rings and short rods */
        const a = r() * Math.PI, ring = k % 2 === 0;
        for (let j = -9; j <= 9; j++) for (let i = -9; i <= 9; i++) {
          const d = ring ? Math.abs(Math.hypot(i, j) - 4.5) : Math.hypot(Math.max(0, Math.abs(i * Math.cos(a) + j * Math.sin(a)) - 4.5), -i * Math.sin(a) + j * Math.cos(a));
          scene[(pz + j) * n + px + i] += 0.75 * Math.exp(-d * d / (2 * 1.5 * 1.5));
        }
      }
    });
    sino = TL.map(a => projectInto(new Float32Array(n), scene, n, a));
    smax = 0; sino.forEach(p => { smax = Math.max(smax, CX.minmax(p)[1]); });
  }
  function makeTomo(dose) {
    const key = sceneKey + '|' + dose; if (key === tomoKey) return;
    tomoKey = key;
    const r = CX.rng(31 + sceneKey * 13 + Math.round(dose * 100));
    tomo = new Float32Array(n * n);
    TL.forEach((a, i) => {
      const est = recordedProfile(sino[i], PEAK_PHASE / smax, NM * 10, dose, r);
      smear(tomo, n, rampFilter(est, n, true), a, 3 * RAD);
    });
    /* cross-correlate with the template in every orientation and keep the best score at each position.
       The score is normalised by the spread of the density under the template, so that 1 is a perfect match. */
    let mean = 0; for (let p = 0; p < n * n; p++) mean += tomo[p]; mean /= n * n;
    const tr = new Float64Array(n * n), ti = new Float64Array(n * n), cr = new Float64Array(n * n), ci = new Float64Array(n * n);
    const corr = (ar, ai, br, bi) => {            /* inverse transform of a times b (b already conjugated) */
      for (let p = 0; p < n * n; p++) { cr[p] = ar[p] * br[p] - ai[p] * bi[p]; ci[p] = ar[p] * bi[p] + ai[p] * br[p]; }
      CX.fft2(cr, ci, n, true); return cr;
    };
    for (let p = 0; p < n * n; p++) { tr[p] = (tomo[p] - mean) * (tomo[p] - mean); ti[p] = 0; }
    CX.fft2(tr, ti, n, false);
    const s2 = Float64Array.from(corr(tr, ti, maskF[0], maskF[1]));
    for (let p = 0; p < n * n; p++) { tr[p] = tomo[p] - mean; ti[p] = 0; }
    CX.fft2(tr, ti, n, false);
    const lsd = new Float64Array(n * n), s1 = corr(tr, ti, maskF[0], maskF[1]);
    for (let p = 0; p < n * n; p++) lsd[p] = Math.sqrt(Math.max(0, s2[p] - s1[p] * s1[p] / maskN));
    score = new Float32Array(n * n).fill(-1);
    tpls.forEach(t => {
      const c = corr(tr, ti, t[0], t[1]);
      for (let p = 0; p < n * n; p++) {
        /* Constant patches have undefined correlation: assign zero; no variance floor. */
        const s = lsd[p] > 1e-12 ? CX.clamp(c[p] / lsd[p], -1, 1) : 0;
        if (s > score[p]) score[p] = s;
      }
    });
    scMax = 0; for (let p = 0; p < n * n; p++) if (score[p] > scMax) scMax = score[p];
    /* peaks: local maxima, best first, no two closer than a particle radius */
    const cand = [];
    for (let z = 12; z < n - 12; z++) for (let x = 12; x < n - 12; x++) {
      const s = score[z * n + x]; if (s < 0.05) continue;
      if (s >= score[z * n + x - 1] && s >= score[z * n + x + 1] && s >= score[(z - 1) * n + x] && s >= score[(z + 1) * n + x]) cand.push([x, z, s]);
    }
    cand.sort((a, b) => b[2] - a[2]);
    peaks = [];
    const used = truth.map(() => false);
    for (let k = 0; k < cand.length && peaks.length < 30; k++) {
      const c = cand[k]; if (peaks.some(q => Math.hypot(q.x - c[0], q.z - c[1]) < 9)) continue;
      let hit = false;
      for (let t = 0; t < truth.length; t++) if (!used[t] && Math.hypot(truth[t][0] - c[0], truth[t][1] - c[1]) <= 4) { used[t] = true; hit = true; break; }
      peaks.push({ x: c[0], z: c[1], s: c[2], hit: hit });
    }
  }

  CX.widget('wp06-match', {
    primary: ['thr', 'truth', 'again'],
    title: 'Template matching: where are the ribosomes?',
    caption: 'Left: a reconstructed plane of a crowded cartoon cell, from noisy 1-D projections between \u221260\u00b0 and +60\u00b0 at 4 \u00b5m underfocus. It contains seven ribosome slabs in ' +
             'random in-plane orientations and four look-alikes. Middle: locally normalised correlation at every position. Circles mark peaks above the threshold. ' +
             'Set the threshold, then tick the box to see how many picks were right.',
    width: 880, height: 400,
    controls: [
      { id: 'dose', label: 'Dose in each tilt picture', min: 0.2, max: 6, step: 0.2, value: 3, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'thr', label: 'Correlation needed to count as a hit', min: 0.1, max: 1, step: 0.01, value: 0.28 },
      { id: 'truth', type: 'check', label: 'Show which picks are right', value: false },
      { id: 'again', type: 'button', label: 'Another cell' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!particle()) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (!tpls) makeTemplates();
      makeScene(v.again); makeTomo(Math.max(0.1, v.dose));
      const a = dens(api, [4, 2, 290, 330], tomo, n, 1.2, { title: 'One slice of the tomogram', xlabel: 'frame 256 nm wide \u00b7 beam runs down the picture' });
      const b = api.image([300, 2, 290, 330], score, n, n, { cmap: 'viridis', vmin: 0, vmax: Math.max(0.5, scMax), title: 'Match score at every position', xlabel: 'best of 24 orientations of the template' });
      const sc = a.side / n; let nPick = 0, nHit = 0;
      peaks.forEach(p => {
        if (p.s < v.thr) return;
        nPick++; if (p.hit) nHit++;
        const col = v.truth ? (p.hit ? T.ac3 : T.ac4) : T.ac2;
        S.circle(g, a.x + (p.x + 0.5) * sc, a.y + (p.z + 0.5) * sc, 7.5 * sc, { color: col, width: 2 });
        S.circle(g, b.x + (p.x + 0.5) * sc, b.y + (p.z + 0.5) * sc, 7.5 * sc, { color: v.truth ? col : T.ac2, width: 1.6 });
      });
      if (v.truth) truth.forEach(t => S.line(g, a.x + (t[0] + 0.5) * sc - 4, a.y + (t[1] + 0.5) * sc, a.x + (t[0] + 0.5) * sc + 4, a.y + (t[1] + 0.5) * sc, { color: T.ac3, width: 2 }));
      /* template and the ranked peaks */
      dens(api, [600, 2, 104, 124], tplShow, TS, 1.0, { title: 'Template' });
      S.text(g, 'a central slab of the\nribosome, 1.8 nm thick,\nat 2 nm pixels,\ntried every 15\u00b0', 716, 70, { size: 11.5, color: T.tx2 });
      const top = 1;
      const p = api.plot({ rect: [596, 132, 284, 264], xlim: [0, 31], ylim: [0, top], xlabel: 'peaks, best first', ylabel: 'match score', title: 'The 30 highest peaks',
        margin: { l: 46, r: 12, b: 42 }, nxticks: 4, nyticks: 5 });
      p.rect(0, v.thr, 31, top - v.thr, { fill: T.ac2, alpha: 0.1 });
      const xs = peaks.map((q, i) => i + 1);
      if (v.truth) {
        p.points(xs.filter((x, i) => peaks[i].hit), peaks.filter(q => q.hit).map(q => q.s), { color: T.ac3, size: 4, label: 'ribosome' });
        p.points(xs.filter((x, i) => !peaks[i].hit), peaks.filter(q => !q.hit).map(q => q.s), { color: T.ac4, size: 4, label: 'something else' });
        p.legend({ loc: 'tr' });
      } else p.points(xs, peaks.map(q => q.s), { color: T.ac2, size: 4 });
      p.hline(v.thr, { color: T.ac2, label: 'threshold' });
      api.readout('<span class="k">picks above the threshold</span> <b>' + nPick + '</b>' +
        (v.truth ? ' \u00b7 <span class="k">ribosomes found</span> <b>' + nHit + ' of ' + truth.length + '</b> \u00b7 <span class="k">false alarms</span> <b>' + (nPick - nHit) + '</b>'
                 : ' \u00b7 tick \u201cShow which picks are right\u201d to check them against the truth') +
        '<br>Roseman local normalisation: subtract the mean under the circular template mask and divide by both masked standard deviations. Scores are correlation coefficients from \u22121 to 1; constant patches are assigned zero. The mean and variance are computed by FFT, without a variance floor.' +
        '<br>Each 1-D detector row uses the 300 kV, 4 \u00b5m CTF and counting noise, with sign correction before reconstruction. The template receives the same wedge and transfer. Uniform defocus and independent rows are assumed; the chosen phase scale is ' + PEAK_PHASE + ' rad at the densest ray. ' +
        '<br><span class="k">' + CXV.provenance(PNAME) + ' \u00b7 central slab: 3 \u00d7 ' + particle().apix.toFixed(2) + ' \u00c5 \u2248 1.8 nm</span>');
    },
  });
})();

/* ====================================================================== */
/* 8. Subtomogram averaging fills the wedge                               */
/* ====================================================================== */
(function () {
  const n = 64, CUT = 0.25, LIST = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128];   /* chosen cutoff: 4 pixels = 2.4 nm */
  const TL = []; for (let a = -60; a <= 60; a += 3) TL.push(a);
  const PHI = []; { const r = CX.rng(606); for (let j = 0; j < 128; j++) PHI.push(Math.floor(r() * 360)); }
  let table = null, tmax = 0, ideal = null;
  let key = '', snaps = {}, cur = null, curN = 0;
  let oneKey = '', one = null, avg = new Float32Array(n * n), ftA = null, corr = 0, shownKey = '';
  function setup() {
    const P = particle(); table = [];
    for (let a = 0; a < 360; a++) { const p = projectInto(new Float32Array(n), P.img, n, a); table.push(p); tmax = Math.max(tmax, CX.minmax(p)[1]); }
    /* the best that could be had: every direction, no noise, the same low-pass filter */
    ideal = new Float32Array(n * n);
    for (let a = 0; a < 180; a++) smear(ideal, n, rampFilter(table[a], n, true, CUT), a, RAD);
    /* Compare with the same radial transfer, not an unfiltered object. The demo isolates
       wedge coverage and noise reduction; it does not invert CTF amplitudes or fill CTF zeros. */
    const re = Float64Array.from(ideal), im = new Float64Array(n * n);
    CX.fft2(re, im, n, false);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const k = Math.hypot(Math.min(x, n - x), Math.min(y, n - y)) / (n * P.apix);
      const t = Math.abs(CXV.ctf1(k, { defocus: DEFOCUS })), i = y * n + x;
      re[i] *= t; im[i] *= t;
    }
    CX.fft2(re, im, n, true);
    for (let i = 0; i < n * n; i++) ideal[i] = re[i];
  }
  /* Average of N copies. Each direction of Fourier space was measured only by the copies whose wedge did not
     cover it, so the sum is divided, direction by direction, by the number of copies that did measure it. */
  function normalise(sum, N, same, out) {
    const cov = new Float32Array(180);
    for (let j = 0; j < N; j++) {
      const phi = same ? 0 : PHI[j] % 180;
      for (let d = 0; d < 180; d++) { let q = Math.abs(d - phi) % 180; if (q > 90) q = 180 - q; if (q <= 61.5) cov[d]++; }
    }
    const re = Float64Array.from(sum), im = new Float64Array(n * n), h = n / 2;
    CX.fft2(re, im, n, false);
    for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
      const kx = x > h ? x - n : x, kz = z > h ? z - n : z, p = z * n + x;
      const c = (kx || kz) ? cov[((Math.round(Math.atan2(kz, kx) / RAD) % 180) + 180) % 180] : N;
      if (c > 0) { re[p] /= c; im[p] /= c; } else { re[p] = 0; im[p] = 0; }
    }
    CX.fft2(re, im, n, true);
    for (let i = 0; i < n * n; i++) out[i] = re[i];
  }
  /* the noisy, filtered tilt series of copy j */
  function series(j, n0, same) {
    const r = CX.rng(5000 + 37 * j), phi = same ? 0 : PHI[j], apix = particle().apix;
    return TL.map(a => {
      const p = table[((a + phi) % 360 + 360) % 360];
      const est = recordedProfile(p, PEAK_PHASE / tmax, apix, n0 / (apix * apix), r);
      return rampFilter(est, n, true, CUT);
    });
  }
  function sumTo(N, n0, same) {
    const k = n0 + '|' + same;
    if (k !== key) { key = k; snaps = {}; cur = new Float32Array(n * n); curN = 0; }
    if (snaps[N]) return snaps[N];
    if (N < curN) {
      let best = 0; LIST.forEach(m => { if (m < N && snaps[m]) best = m; });
      cur = best ? Float32Array.from(snaps[best]) : new Float32Array(n * n); curN = best;
    }
    for (let j = curN; j < N; j++) {
      const q = series(j, n0, same), phi = same ? 0 : PHI[j];
      /* back-project in the particle's own frame: this is the subtomogram after it has been rotated into register */
      TL.forEach((a, i) => smear(cur, n, q[i], a + phi, 3 * RAD));
    }
    curN = N;
    return (snaps[N] = Float32Array.from(cur));
  }

  CX.widget('wp06-average', {
    primary: ['k', 'go'],
    presets: [
      { label: '32 copies, varied directions', values: { k: 9, go: false, dose: 3, same: false } },
      { label: '32 copies, all the same direction', values: { k: 9, go: false, dose: 3, same: true } },
    ],
    title: 'Averaging subtomograms: less noise and complementary wedges',
    caption: 'Every copy of the molecule was reconstructed from noisy views between \u221260\u00b0 and +60\u00b0, so each is noisy and smeared along the beam. ' +
             'But each copy lay at a different angle in the cell. Rotate them all into the same orientation and average: press play and watch the noise fall and the wedge fill. ' +
             'Then tick the box to see what happens when all copies lie the same way.',
    width: 880, height: 300,
    controls: [
      { id: 'k', label: 'Copies averaged', min: 0, max: LIST.length - 1, step: 1, value: 0, fmt: x => String(LIST[CX.clamp(Math.round(x), 0, LIST.length - 1)]) },
      { id: 'go', type: 'play', label: 'Add more and more copies' },
      { id: 'dose', label: 'Dose in each tilt picture', min: 0.5, max: 8, step: 0.5, value: 3, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'same', type: 'check', label: 'All copies lie the same way', value: false },
    ],
    draw(g, v, api) {
      const T = CX.theme(), P = particle();
      if (!P) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (!table) setup();
      const ki = CX.clamp(Math.round(CXV.timeline(v, api, { play: 'go', pos: 'k', max: LIST.length - 1, period: 14 })), 0, LIST.length - 1);
      const N = LIST[ki], n0 = Math.max(0.1, v.dose) * P.apix * P.apix, same = !!v.same, sk = N + '|' + n0 + '|' + same;
      if (sk !== shownKey) {
        shownKey = sk;
        const sum = sumTo(N, n0, same);
        let sa = 0, st = 0, saa = 0, stt = 0, sat = 0, m = 0;
        normalise(sum, N, same, avg);
        for (let z = 0; z < n; z++) for (let x = 0; x < n; x++) {
          if (Math.hypot(x - n / 2, z - n / 2) > 28) continue;
          const a = avg[z * n + x], t = ideal[z * n + x]; sa += a; st += t; saa += a * a; stt += t * t; sat += a * t; m++;
        }
        corr = (sat - sa * st / m) / Math.sqrt((saa - sa * sa / m) * (stt - st * st / m) || 1);
        ftA = centralFT(avg, n, 22, 31);
        /* the newest copy as it sits in the tomogram: same data, back-projected in the frame of the microscope */
        const j = N - 1, q = series(j, n0, same);
        one = new Float32Array(n * n);
        TL.forEach((a, i) => smear(one, n, q[i], a, 3 * RAD));
        oneKey = (same ? 0 : PHI[j]) + '\u00b0';
      }
      const W = 212, X = [6, 226, 446, 666];
      dens(api, [X[0], 2, W, 252], ideal, n, 0.3, { title: 'Ribosome slab, transferred goal', xlabel: 'same CTF; 2.4 nm filter cutoff' });
      const b = dens(api, [X[1], 2, W, 252], one, n, 0.3, { title: 'Copy ' + N + ', cut from the tomogram', xlabel: 'it lies turned by ' + oneKey, });
      dens(api, [X[2], 2, W, 252], avg, n, 0.3, { title: 'Average of ' + N + (N === 1 ? ' copy' : ' copies'), xlabel: 'after rotating each into register' });
      four(api, [X[3], 2, W, 252], ftA, n, { title: 'Fourier transform of the average', xlabel: same ? 'the wedge stays empty' : N < 4 ? 'dark wedges: never measured' : 'the wedges fill in', vmin: -2.4, vmax: -0.1 });
      S.arrow(g, b.x + 10, b.y + 8, b.x + 10, b.y + 40, { color: T.ac, width: 1.8, head: 8 });
      S.text(g, 'beam', b.x + 18, b.y + 15, { size: 11, color: T.ac, box: true });
      S.text(g, 'Signal grows with the number of copies; noise only with its square root.', 440, 278, { align: 'center', size: 11.5, color: T.tx3 });
      api.readout('<span class="k">copies</span> <b>' + N + '</b> \u00b7 <span class="k">agreement of the average with the goal (correlation)</span> <b>' + corr.toFixed(2) +
        '</b> \u00b7 <span class="k">noise in the average</span> <b>about 1/\u221a' + N + ' = ' + (1 / Math.sqrt(N)).toFixed(2) + '</b> of one copy \u00b7 all pictures are smoothed to 2.4 nm' +
        (same ? '<br>All copies have their wedge in the same place, so averaging lowers the noise but the smear along the beam stays. This happens to molecules that all sit the same way up, for example in a flat membrane.'
              : '<br>The orientations of the copies are taken as known here. Finding them is the alignment step of subtomogram averaging, and it is done by the same cross-correlation as template matching.') +
        '<br>Central slab: 3 \u00d7 ' + P.apix.toFixed(2) + ' \u00c5 \u2248 1.8 nm. Each projection uses the 1-D 300 kV, 4 \u00b5m CTF and counting noise, with a chosen ' + PEAK_PHASE + ' rad peak phase. Only the CTF sign is corrected; the goal has the same transfer. Angular diversity fills wedges, not common CTF zeros. The 2.4 nm cutoff is approximately 4 pixels \u00d7 0.6 nm, not a measured resolution. Noise scaling assumes independent, equally informative copies.' +
        '<br><span class="k">' + CXV.provenance(PNAME) + '</span>');
    },
  });
})();

})();
