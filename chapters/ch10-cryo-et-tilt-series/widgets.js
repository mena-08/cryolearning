/* Chapter 10 widgets - cryo-ET: tilt series, missing wedge, reconstruction */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const DEG = '\u00b0';
const D2R = Math.PI / 180;

/* ================================================================== */
/*  shared helpers                                                     */
/* ================================================================== */

/* first CTF zero (w = 0.07), returns resolution in A; df in A, Cs in mm */
function firstZeroRes(lam, csMM, dfA) {
  const w = 0.07;
  const A = 0.5 * csMM * 1e7 * lam * lam * lam * Math.PI;
  const B = -Math.PI * lam * dfA;
  const C = Math.PI - Math.asin(w);
  const disc = B * B - 4 * A * C;
  if (!(disc > 0)) return NaN;
  const u = (-B - Math.sqrt(disc)) / (2 * A);
  if (!(u > 0)) return NaN;
  return 1 / Math.sqrt(u);
}

/* ================================================================== */
/*  1. live sinogram and back-projection                               */
/* ================================================================== */
const N = 96;                       /* phantom is N x N                */
const NU = 128;                     /* detector bins (power of two)    */
const RSUP = 45;                    /* support radius in px            */
const CC = (N - 1) / 2;

const PHANTOM = (function () {
  const f = new Float64Array(N * N);
  const put = (ix, iz, v) => {
    if (ix >= 0 && ix < N && iz >= 0 && iz < N) f[iz * N + ix] += v;
  };
  /* cytoplasm disc + plasma membrane ring */
  for (let iz = 0; iz < N; iz++) {
    for (let ix = 0; ix < N; ix++) {
      const dx = ix - CC, dz = iz - CC, r = Math.sqrt(dx * dx + dz * dz);
      if (r < 39.3) f[iz * N + ix] = 0.14;
      const m = Math.exp(-((r - 39.3) / 1.25) * ((r - 39.3) / 1.25));
      if (m > 0.02) f[iz * N + ix] = 0.14 + 0.81 * m;      /* membrane */
    }
  }
  /* an internal vesicle: ring with a hollow lumen */
  for (let iz = 0; iz < N; iz++) {
    for (let ix = 0; ix < N; ix++) {
      const dx = ix - 32, dz = iz - 58, r = Math.sqrt(dx * dx + dz * dz);
      if (r < 12.6) f[iz * N + ix] = 0.05;
      const m = Math.exp(-((r - 12.6) / 1.15) * ((r - 12.6) / 1.15));
      if (m > 0.02) f[iz * N + ix] = 0.05 + 0.85 * m;
    }
  }
  /* macromolecules: gaussian blobs at fixed, deterministic places */
  const blobs = [[62, 34, 3.4], [70, 46, 3.0], [55, 26, 2.6], [66, 62, 3.2],
                 [44, 30, 2.8], [76, 58, 2.4], [38, 40, 2.6], [58, 70, 3.0]];
  blobs.forEach(b => {
    for (let iz = -8; iz <= 8; iz++) for (let ix = -8; ix <= 8; ix++) {
      const g = Math.exp(-(ix * ix + iz * iz) / (2 * b[2] * b[2]));
      put(b[0] + ix, b[1] + iz, 0.75 * g);
    }
  });
  /* a filament running diagonally */
  for (let s = -16; s <= 16; s += 0.25) {
    const x = 46 + s * 0.94, z = 50 + s * 0.34;
    for (let d = -1; d <= 1; d++) put(Math.round(x), Math.round(z) + d, 0.09);
  }
  /* hard circular support so no ray exceeds NU/2 */
  for (let iz = 0; iz < N; iz++) for (let ix = 0; ix < N; ix++) {
    const dx = ix - CC, dz = iz - CC;
    if (dx * dx + dz * dz > RSUP * RSUP) f[iz * N + ix] = 0;
  }
  return f;
})();

let RCACHE = { key: null };

function radon(amax, dalpha, filt, noise) {
  const key = [amax, dalpha, filt, noise].join('|');
  if (RCACHE.key === key) return RCACHE.val;

  const angs = [];
  for (let a = -amax; a <= amax + 1e-9; a += dalpha) angs.push(a);
  if (!angs.length) angs.push(0);
  const M = angs.length, cu = NU / 2;

  /* ---- forward projection (linear splat) ---- */
  const sino = new Float64Array(M * NU);
  for (let m = 0; m < M; m++) {
    const ca = Math.cos(angs[m] * D2R), sa = Math.sin(angs[m] * D2R), row = m * NU;
    for (let iz = 0; iz < N; iz++) {
      const z = iz - CC, base = iz * N;
      for (let ix = 0; ix < N; ix++) {
        const v = PHANTOM[base + ix];
        if (v === 0) continue;
        const u = (ix - CC) * ca + z * sa + cu;
        const i0 = Math.floor(u), fr = u - i0;
        if (i0 >= 0 && i0 < NU - 1) { sino[row + i0] += v * (1 - fr); sino[row + i0 + 1] += v * fr; }
      }
    }
  }
  /* ---- shot-like noise, deterministic ---- */
  let smax = 0;
  for (let i = 0; i < sino.length; i++) if (sino[i] > smax) smax = sino[i];
  if (noise > 0) {
    const r = CX.rng(20251), s = noise * 0.30 * smax;
    for (let i = 0; i < sino.length; i++) sino[i] += s * CX.gaussian(r);
  }

  /* ---- radial weighting ---- */
  const dar = dalpha * D2R;
  const kc = CX.clamp(1 / (2 * RSUP * dar), 1.5 / NU, 0.5);   /* Crowther frequency, cyc/px */
  const W = new Float64Array(NU);
  for (let i = 0; i < NU; i++) {
    const fz = Math.abs(i <= NU / 2 ? i / NU : (i - NU) / NU);
    let w;
    if (filt === 'none') w = 1;
    else if (filt === 'ramp') w = fz / 0.5;
    else if (filt === 'exact') w = Math.min(fz, kc) / 0.5;
    else { /* R-weighting: ramp with a gaussian roll-off (IMOD defaults) */
      const cut = 0.35, fo = 0.05;
      w = (fz / 0.5) * (fz <= cut ? 1 : Math.exp(-((fz - cut) / fo) * ((fz - cut) / fo)));
    }
    W[i] = w;
  }
  const fil = new Float64Array(M * NU);
  const re = new Float64Array(NU), im = new Float64Array(NU);
  for (let m = 0; m < M; m++) {
    const row = m * NU;
    for (let i = 0; i < NU; i++) { re[i] = sino[row + i]; im[i] = 0; }
    CX.fft1(re, im, false);
    for (let i = 0; i < NU; i++) { re[i] *= W[i]; im[i] *= W[i]; }
    CX.fft1(re, im, true);
    for (let i = 0; i < NU; i++) fil[row + i] = re[i];
  }

  /* ---- back projection ---- */
  const rec = new Float64Array(N * N);
  const cosv = new Float64Array(M), sinv = new Float64Array(M);
  for (let m = 0; m < M; m++) { cosv[m] = Math.cos(angs[m] * D2R); sinv[m] = Math.sin(angs[m] * D2R); }
  for (let iz = 0; iz < N; iz++) {
    const z = iz - CC, base = iz * N;
    for (let ix = 0; ix < N; ix++) {
      const x = ix - CC;
      if (x * x + z * z > RSUP * RSUP) { rec[base + ix] = 0; continue; }
      let acc = 0;
      for (let m = 0; m < M; m++) {
        const u = x * cosv[m] + z * sinv[m] + cu;
        const i0 = u | 0, fr = u - i0;
        if (i0 >= 0 && i0 < NU - 1) acc += fil[m * NU + i0] * (1 - fr) + fil[m * NU + i0 + 1] * fr;
      }
      rec[base + ix] = acc * dar;
    }
  }

  /* ---- correlation with the truth, inside the support ---- */
  let sa2 = 0, sb = 0, n0 = 0;
  for (let i = 0; i < N * N; i++) if (rec[i] !== 0 || PHANTOM[i] !== 0) { sa2 += rec[i]; sb += PHANTOM[i]; n0++; }
  const ma = sa2 / n0, mb = sb / n0;
  let saa = 0, sbb = 0, sab = 0;
  for (let i = 0; i < N * N; i++) {
    if (rec[i] === 0 && PHANTOM[i] === 0) continue;
    const da = rec[i] - ma, db = PHANTOM[i] - mb;
    saa += da * da; sbb += db * db; sab += da * db;
  }
  const cc = sab / Math.sqrt(Math.max(1e-30, saa * sbb));

  const val = { sino: sino, rec: rec, M: M, angs: angs, kc: kc, cc: cc, NUu: NU };
  RCACHE = { key: key, val: val };
  return val;
}

CX.widget('w10-radon', {
  title: 'Sinogram, back-projection and the ramp filter',
  caption: 'The left panel is the truth: one x-z slice through a model cell. The middle panel is ' +
           'its Radon transform - every point traces a sinusoid, and the panel simply stops where ' +
           'the stage stopped. The right panel is what back-projection returns. Switch the filter ' +
           'to "none" to see the 1/r halo the ramp exists to remove; set the increment to 10 deg ' +
           'to see angular aliasing streaks; reduce the tilt range to watch everything smear along ' +
           'z while the correlation with the truth collapses.',
  width: 920, height: 362,
  controls: [
    { id: 'amax', label: 'Tilt range \u00b1', min: 20, max: 90, step: 5, value: 60, unit: DEG },
    { id: 'da', label: 'Increment \u0394\u03b1', min: 1, max: 10, step: 1, value: 3, unit: DEG },
    { id: 'filt', label: 'Radial weighting', type: 'select', value: 'ramp',
      options: [['none', 'none (plain BP)'], ['ramp', 'ramp |k|'],
                ['rweight', 'R-weighted ramp'], ['exact', 'exact weighting']] },
    { id: 'noise', label: 'Noise', min: 0, max: 1, step: 0.05, value: 0.15, unit: '' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const R = radon(v.amax, v.da, v.filt, v.noise);

    ctx.image([6, 8, 272, 346], PHANTOM, N, N, {
      cmap: 'emgray', title: 'object f(x,z)  -  the truth',
      xlabel: 'x horizontal, z (beam at 0' + DEG + ') vertical',
    });

    const p = ctx.plot({
      rect: [292, 8, 322, 346],
      xlim: [-NU / 2, NU / 2], ylim: [-v.amax, v.amax],
      xlabel: 'detector coordinate u (px)', ylabel: 'tilt angle \u03b1 (' + DEG + ')',
      title: 'sinogram  p(u, \u03b1)', grid: false,
      margin: { l: 50, r: 12, t: 26, b: 46 },
      yfmt: y => y.toFixed(0),
    });
    p.imshow(R.sino, NU, R.M, { cmap: 'inferno' });

    const lbl = { none: 'no filter', ramp: 'ramp |k|', rweight: 'R-weighted ramp', exact: 'exact weighting' }[v.filt];
    ctx.image([622, 8, 292, 346], R.rec, N, N, {
      cmap: 'emgray', percentile: 0.005,
      title: 'reconstruction  (' + lbl + ')',
      xlabel: R.M + ' projections',
    });

    const dCrow = 2 * RSUP * v.da * D2R;          /* Crowther resolution, px */
    const ar = v.amax * D2R;
    const sc = Math.sin(ar) * Math.cos(ar);
    const exz = ar - sc > 1e-9 ? Math.sqrt((ar + sc) / (ar - sc)) : Infinity;
    ctx.readout(
      '<b>' + R.M + '</b> projections over ' + (2 * v.amax) + DEG +
      ' &nbsp;\u00b7&nbsp; missing fraction <b>' + (1 - v.amax / 90).toFixed(3) + '</b>' +
      ' &nbsp;\u00b7&nbsp; elongation e<sub>xz</sub> = <b>' +
      (Number.isFinite(exz) ? exz.toFixed(2) : '\u221e') + '</b>' +
      '<br><span class="k">Crowther limit d = D\u00b7\u0394\u03b1 = </span><b>' + dCrow.toFixed(1) +
      ' px</b><span class="k"> (support D = ' + (2 * RSUP) + ' px), i.e. k_c = </span><b>' +
      R.kc.toFixed(3) + ' cyc/px</b><span class="k"> - exact weighting is the ramp below k_c and ' +
      'flat above it.</span>' +
      '<br>correlation of the reconstruction with the truth: <b>' + R.cc.toFixed(3) + '</b>' +
      (v.filt === 'none'
        ? ' <span class="k">- plain back-projection returns f &#8855; 1/r, so the correlation is ' +
          'dominated by the halo, not by the object.</span>'
        : '')
    );
  }
});

/* ================================================================== */
/*  2. missing-wedge explorer                                          */
/* ================================================================== */
const NW = 128, KMAX = 0.45;

const OBJ = (function () {
  const f = new Float64Array(NW * NW);
  const ring = (cx, cz, r, th, v) => {
    for (let iz = 0; iz < NW; iz++) for (let ix = 0; ix < NW; ix++) {
      const d = Math.sqrt((ix - cx) * (ix - cx) + (iz - cz) * (iz - cz));
      if (d > r - th / 2 && d < r + th / 2) f[iz * NW + ix] = v;
    }
  };
  const disc = (cx, cz, r, v) => {
    for (let iz = 0; iz < NW; iz++) for (let ix = 0; ix < NW; ix++) {
      const d = Math.sqrt((ix - cx) * (ix - cx) + (iz - cz) * (iz - cz));
      if (d < r) f[iz * NW + ix] = v;
    }
  };
  const bar = (x0, x1, z0, z1, v) => {
    for (let iz = z0; iz <= z1; iz++) for (let ix = x0; ix <= x1; ix++) f[iz * NW + ix] = v;
  };
  ring(42, 64, 27, 3.2, 1.0);                 /* vesicle */
  bar(78, 118, 26, 28, 1.0);                  /* membrane with its normal along z */
  bar(94, 96, 72, 112, 1.0);                  /* membrane with its normal along x */
  disc(80, 58, 4.2, 0.9);
  disc(112, 52, 4.2, 0.9);
  disc(96, 46, 2.4, 0.9);
  return f;
})();

let WCACHE = { key: null };

function wedge(amax, dual) {
  const key = amax + '|' + dual;
  if (WCACHE.key === key) return WCACHE.val;
  const t = Math.tan(CX.clamp(amax, 1, 89) * D2R);
  const K0 = 0.055;                              /* soft band limit used for the PSF panel */
  const ms = new Float64Array(NW * NW);          /* coverage fraction, DC at centre */
  const mPsf = new Float64Array(NW * NW);        /* coverage x gaussian band limit        */
  const mObj = new Float64Array(NW * NW);        /* coverage x raised-cosine band limit   */
  const mRef = new Float64Array(NW * NW);        /* band limit only, no wedge             */
  let volMiss = 0, volAll = 0, sxx = 0, szz = 0;
  for (let iz = 0; iz < NW; iz++) {
    const kz = (iz - NW / 2) / NW;
    for (let ix = 0; ix < NW; ix++) {
      const kx = (ix - NW / 2) / NW;
      const kr2 = kx * kx + kz * kz, kr = Math.sqrt(kr2);
      /* raised-cosine band limit, flat to 0.28 then down to zero at KMAX */
      const roll = kr <= 0.28 ? 1
                 : kr >= KMAX ? 0
                 : 0.5 * (1 + Math.cos(Math.PI * (kr - 0.28) / (KMAX - 0.28)));
      mRef[iz * NW + ix] = roll;
      if (kr2 > KMAX * KMAX) continue;
      const kym = Math.sqrt(KMAX * KMAX - kr2);   /* half-length of the k_y line */
      let fr;
      if (Math.abs(kz) <= t * Math.abs(kx)) fr = 1;
      else if (!dual) fr = 0;
      else { const need = Math.abs(kz) / t; fr = kym > need ? (kym - need) / kym : 0; }
      ms[iz * NW + ix] = fr;
      mObj[iz * NW + ix] = fr * roll;
      mPsf[iz * NW + ix] = fr * Math.exp(-kr2 / (K0 * K0));
      volAll += kym; volMiss += (1 - fr) * kym;
      sxx += fr * kym * kx * kx; szz += fr * kym * kz * kz;
    }
  }
  const missFrac = volMiss / volAll;
  const exz = szz > 1e-18 ? Math.sqrt(sxx / szz) : Infinity;

  /* point spread function: inverse transform of a softly band-limited coverage mask, so
     that the anisotropy of the core is visible rather than buried in ringing */
  const re = CX.fftshift2(mPsf, NW), im = new Float64Array(NW * NW);
  CX.fft2(re, im, NW, true);
  const psfFull = CX.fftshift2(re, NW);
  const CROP = 64, o = (NW - CROP) >> 1;
  const psf = new Float64Array(CROP * CROP);
  for (let j = 0; j < CROP; j++) for (let i = 0; i < CROP; i++)
    psf[j * CROP + i] = Math.abs(psfFull[(j + o) * NW + (i + o)]);
  let pm = 0; for (let i = 0; i < psf.length; i++) if (psf[i] > pm) pm = psf[i];
  for (let i = 0; i < psf.length; i++) psf[i] = Math.sqrt(psf[i] / (pm || 1));

  function filt(shiftedMask) {
    const mask = CX.fftshift2(shiftedMask, NW);
    const r2 = Float64Array.from(OBJ), i2 = new Float64Array(NW * NW);
    CX.fft2(r2, i2, NW, false);
    for (let i = 0; i < NW * NW; i++) { r2[i] *= mask[i]; i2[i] *= mask[i]; }
    CX.fft2(r2, i2, NW, true);
    return r2;
  }
  const val = { ms: ms, psf: psf, CROP: CROP, missFrac: missFrac, exz: exz,
                objW: filt(mObj), objF: filt(mRef) };
  WCACHE = { key: key, val: val };
  return val;
}

CX.widget('w10-wedge', {
  title: 'Missing-wedge explorer: Fourier coverage, point spread function and object',
  caption: 'Left: the measured region of the k_x-k_z plane (bright = measured). Middle: the ' +
           'resulting point spread function - the reconstruction is the object convolved with ' +
           'this. Right: a model slice after wedge filtering. Watch the horizontal membrane (its ' +
           'normal points along z, so all of its information sits inside the wedge) fade away ' +
           'while the vertical one stays sharp, and watch the three discs stretch along z by ' +
           'roughly the factor printed below (e_xz is a second-moment measure, not an exact ' +
           'stretch). Turn dual-axis on to replace the missing wedge by a ' +
           'missing pyramid.',
  width: 920, height: 368,
  controls: [
    { id: 'amax', label: 'Tilt range \u00b1', min: 20, max: 85, step: 5, value: 60, unit: DEG },
    { id: 'dual', label: 'Dual axis (two orthogonal series)', type: 'check', value: false },
    { id: 'apply', label: 'Apply the wedge to the object', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const W = wedge(v.amax, v.dual);

    const a = ctx.image([6, 8, 286, 352], W.ms, NW, NW, {
      cmap: 'viridis', vmin: 0, vmax: 1, smooth: false,
      title: 'Fourier coverage (k_x horizontal, k_z vertical)',
      xlabel: v.dual ? 'shade = fraction of the k_y line measured' : 'bright = measured, dark = missing',
    });
    /* wedge boundary lines through the origin, clipped to the panel */
    g.save();
    g.beginPath(); g.rect(a.x, a.y, a.side, a.side); g.clip();
    g.strokeStyle = T.ac2; g.lineWidth = 1.2; g.setLineDash([4, 4]);
    const cx0 = a.x + a.side / 2, cy0 = a.y + a.side / 2, L = a.side;
    [1, -1].forEach(s => {
      const dx = Math.cos(v.amax * D2R) * L, dy = s * Math.sin(v.amax * D2R) * L;
      g.beginPath(); g.moveTo(cx0 - dx, cy0 + dy); g.lineTo(cx0 + dx, cy0 - dy); g.stroke();
    });
    g.setLineDash([]);
    g.font = '11px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'middle';
    const tx = cx0, ty = a.y + 16, tw = g.measureText('missing wedge').width;
    g.fillStyle = T.pane; g.globalAlpha = 0.8;
    g.fillRect(tx - tw / 2 - 5, ty - 9, tw + 10, 18); g.globalAlpha = 1;
    g.fillStyle = T.ac2; g.fillText('missing wedge', tx, ty);
    const t2 = 'half-angle ' + (90 - v.amax) + DEG, w2 = g.measureText(t2).width;
    g.fillStyle = T.pane; g.globalAlpha = 0.8;
    g.fillRect(tx - w2 / 2 - 5, a.y + a.side - 25, w2 + 10, 18); g.globalAlpha = 1;
    g.fillStyle = T.ac2; g.fillText(t2, tx, a.y + a.side - 16);
    g.restore();

    ctx.image([300, 8, 286, 352], W.psf, W.CROP, W.CROP, {
      cmap: 'inferno', vmin: 0, vmax: 1, smooth: true,
      title: 'point spread function  |psf(x,z)|',
      xlabel: 'sqrt scaling; the core is stretched along z',
    });

    ctx.image([594, 8, 320, 352], v.apply ? W.objW : W.objF, NW, NW, {
      cmap: 'emgray', percentile: 0.01,
      title: v.apply ? 'object after wedge filtering' : 'object, band-limited only',
      xlabel: v.apply ? 'horizontal membrane gone, vertical membrane intact'
                      : 'reference: no missing wedge',
    });

    const ar = v.amax * D2R, sc = Math.sin(ar) * Math.cos(ar);
    const rad = Math.sqrt((ar + sc) / (ar - sc));
    ctx.readout(
      'missing fraction of Fourier space: <b>' + (100 * W.missFrac).toFixed(1) + ' %</b>' +
      (v.dual ? ' <span class="k">(missing pyramid)</span>'
              : ' <span class="k">(= 1 - \u03b1/90' + DEG + ' = ' + (1 - v.amax / 90).toFixed(3) + ')</span>') +
      ' &nbsp;\u00b7&nbsp; elongation along z: <b>e<sub>xz</sub> = ' + W.exz.toFixed(3) + '</b>' +
      (v.dual ? '' : ' <span class="k">; Radermacher closed form \u221a[(\u03b1+sin\u03b1cos\u03b1)/' +
                     '(\u03b1-sin\u03b1cos\u03b1)] = ' + rad.toFixed(3) + '</span>') +
      '<br><span class="k">If the in-plane resolution is 20 ' + ANG + ', the resolution along the ' +
      'beam is </span><b>' + (20 * W.exz).toFixed(0) + ' ' + ANG + '</b>' +
      '<span class="k">. Reaching e<sub>xz</sub> = 1 needs \u00b190' + DEG + ', which no stage ' +
      'and no slab geometry allows.</span>'
    );
  }
});

/* ================================================================== */
/*  3. defocus across a tilted field                                   */
/* ================================================================== */
CX.widget('w10-defocus', {
  title: 'Defocus across a tilted specimen, and how wide a CTF strip may be',
  caption: 'A tilted specimen has no single defocus. The left panel is the geometry drawn to ' +
           'scale: the tilt axis is at the centre, the beam comes down the page, and each probe ' +
           'ray meets the specimen at a different height. The right panel plots the true defocus ' +
           'against position across the field, together with the staircase of values a ' +
           'strip-based correction would actually apply and the +/- tolerance band for a quarter-' +
           'wave phase error at 10 A. Sign convention as in Section 4 (beam along -z): a positive ' +
           'tilt lowers the +u side of the specimen, and the side lowered away from the source is ' +
           'more underfocused, so the defocus is df0 + u tan(alpha). At 60 deg four strips just keep ' +
           'the true line inside the band; drop to three strips and watch it walk out.',
  width: 920, height: 404,
  controls: [
    { id: 'alpha', label: 'Tilt \u03b1', min: 0, max: 70, step: 1, value: 60, unit: DEG },
    { id: 'df0', label: 'Defocus on axis \u0394f<sub>0</sub>', min: 0.5, max: 6, step: 0.1, value: 3.0, unit: '\u00b5m' },
    { id: 'px', label: 'Pixel size', min: 0.5, max: 4, step: 0.1, value: 1.4, unit: ANG + '/px' },
    { id: 'nx', label: 'Field width', min: 1024, max: 8192, step: 512, value: 4096, unit: 'px' },
    { id: 'ns', label: 'Number of strips', min: 1, max: 32, step: 1, value: 4, unit: '' },
    { id: 'kv', label: 'Voltage', min: 80, max: 300, step: 20, value: 300, unit: 'kV' },
    { id: 't', label: 'Specimen thickness', min: 50, max: 400, step: 10, value: 150, unit: 'nm' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3);                 /* A */
    const ta = Math.tan(v.alpha * D2R);
    const half = v.nx / 2 * v.px / 1e4;               /* half field, microns */
    const swing = half * ta;                          /* +/- microns */

    /* ---------------- left: geometry, drawn to scale ---------------- */
    const CX0 = 196, CY0 = 206, LEN = 142;
    /* Section 4 convention: a positive tilt lowers the +u (right-hand) side, so the vertical
       canvas offset uses -sin(alpha) */
    const ca = Math.cos(v.alpha * D2R), sa = -Math.sin(v.alpha * D2R);
    g.save();
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.fillStyle = T.tx; g.textAlign = 'center'; g.textBaseline = 'top';
    g.font = '600 13.5px ui-sans-serif,system-ui,sans-serif';
    g.fillText('geometry at \u03b1 = ' + v.alpha + DEG, CX0, 12);
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';

    /* focal plane */
    g.strokeStyle = T.ac3; g.lineWidth = 1.3; g.setLineDash([6, 4]);
    g.beginPath(); g.moveTo(36, CY0); g.lineTo(366, CY0); g.stroke();
    g.setLineDash([]);
    g.fillStyle = T.ac3; g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillText('plane at nominal defocus \u0394f0', 38, CY0 + 24);

    /* specimen slab */
    const thPx = CX.clamp(v.t / 400 * 26, 3, 26);
    const ex = LEN * ca, ey = LEN * sa;
    const nxp = -sa * thPx / 2, nyp = -ca * thPx / 2;    /* slab normal offset */
    g.beginPath();
    g.moveTo(CX0 - ex + nxp, CY0 + ey + nyp);
    g.lineTo(CX0 + ex + nxp, CY0 - ey + nyp);
    g.lineTo(CX0 + ex - nxp, CY0 - ey - nyp);
    g.lineTo(CX0 - ex - nxp, CY0 + ey - nyp);
    g.closePath();
    g.fillStyle = T.ac; g.globalAlpha = 0.22; g.fill(); g.globalAlpha = 1;
    g.strokeStyle = T.ac; g.lineWidth = 1.4; g.stroke();

    /* beams and their defocus labels */
    const fr = [-1, -0.5, 0, 0.5, 1];
    g.textAlign = 'center';
    fr.forEach(s => {
      const bx = CX0 + s * LEN * ca;
      const by = CY0 - s * LEN * sa;
      g.strokeStyle = T.ac2; g.lineWidth = 1.1; g.globalAlpha = 0.75;
      g.beginPath(); g.moveTo(bx, 42); g.lineTo(bx, by); g.stroke();
      g.beginPath(); g.moveTo(bx, by); g.lineTo(bx - 3.5, by - 7); g.lineTo(bx + 3.5, by - 7);
      g.closePath(); g.fillStyle = T.ac2; g.fill();
      g.globalAlpha = 1;
      /* iso-defocus tick */
      g.strokeStyle = T.tx3; g.lineWidth = 0.9; g.setLineDash([2, 3]);
      g.beginPath(); g.moveTo(Math.min(bx, CX0) - 6, by); g.lineTo(Math.max(bx, CX0) + 6, by); g.stroke();
      g.setLineDash([]);
      const dfv = v.df0 + s * swing;              /* lowered side (s > 0) is more underfocused */
      g.fillStyle = T.tx2; g.textBaseline = 'bottom';
      g.fillText(dfv.toFixed(2), bx, by - 10);
    });
    g.fillStyle = T.tx3; g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('defocus (\u00b5m) where each ray meets the specimen', CX0, 384 - 40);
    g.fillText('tilt axis runs into the page at the centre', CX0, 384 - 24);
    g.restore();

    /* ---------------- right: defocus profile and strips -------------- */
    const ylo = v.df0 - Math.max(swing, 0.12) * 1.35;
    const yhi = v.df0 + Math.max(swing, 0.12) * 1.35;
    const p = ctx.plot({
      rect: [390, 8, 530, 390],
      xlim: [-half, half], ylim: [ylo, yhi],
      xlabel: 'position across the tilt axis, u (\u00b5m on the detector)',
      ylabel: 'defocus \u0394f (\u00b5m)',
      title: 'true defocus, the strip staircase and the \u03c0/4 tolerance',
      margin: { l: 62, r: 16, t: 26, b: 46 },
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(2),
    });

    /* tolerance band around the staircase, for a target of 10 A */
    const dTarget = 10;
    const dfTolUm = dTarget * dTarget / (4 * lam) / 1e4;      /* microns */
    const ns = Math.round(v.ns), wStrip = 2 * half / ns;
    const xs = CX.linspace(-half, half, 400);
    const stair = CX.map(xs, x => {
      let s = Math.floor((x + half) / wStrip); if (s >= ns) s = ns - 1;
      const cxs = -half + (s + 0.5) * wStrip;
      return v.df0 + cxs * ta;
    });
    p.fill(xs, CX.map(stair, y => y - dfTolUm), CX.map(stair, y => y + dfTolUm),
           { color: T.ac3, alpha: 0.16, label: '\u00b1 tolerance for 10 ' + ANG });
    p.line(xs, stair, { color: T.ac3, width: 1.5, dash: [5, 4], label: 'strip value used' });
    p.line(xs, CX.map(xs, x => v.df0 + x * ta), { color: T.ac, width: 2.2, label: 'true \u0394f(u)' });
    for (let s = 1; s < ns && ns <= 16; s++) p.vline(-half + s * wStrip, { color: T.line, dash: [2, 3] });
    p.hline(v.df0, { color: T.tx3, dash: [3, 4] });
    p.legend({ loc: 'tl' });

    /* ---------------- numbers ---------------- */
    const errUm = (wStrip / 2) * ta;                       /* worst defocus error in a strip */
    const dLim = 2 * Math.sqrt(lam * errUm * 1e4);         /* A */
    const dThick = 2 * Math.sqrt(lam * v.t * 10 / 2);      /* A, half-thickness as the error */
    const z1 = firstZeroRes(lam, 2.7, (v.df0 - swing) * 1e4);
    const z2 = firstZeroRes(lam, 2.7, (v.df0 + swing) * 1e4);
    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' ' + ANG + '</b> &nbsp;\u00b7&nbsp; half-field <b>' +
      half.toFixed(3) + ' \u00b5m</b> &nbsp;\u00b7&nbsp; defocus swing <b>\u00b1' + swing.toFixed(3) +
      ' \u00b5m</b> (total ' + (2 * swing).toFixed(3) + ' \u00b5m)' +
      ' &nbsp;\u00b7&nbsp; first CTF zero runs from <b>' +
      (Number.isFinite(z1) ? z1.toFixed(1) : '-') + '</b> to <b>' +
      (Number.isFinite(z2) ? z2.toFixed(1) : '-') + ' ' + ANG + '</b> across the field' +
      '<br>' + ns + ' strip' + (ns > 1 ? 's' : '') + ' of <b>' +
      (wStrip * 1e4 / v.px).toFixed(0) + ' px</b> (' + (wStrip * 1e4).toFixed(0) + ' ' + ANG +
      ') &rarr; worst in-strip defocus error <b>' + (errUm * 1e4).toFixed(0) + ' ' + ANG +
      '</b>, which keeps the phase error below \u03c0/4 only out to <b>' +
      (errUm > 0 ? dLim.toFixed(1) + ' ' + ANG : 'any resolution') + '</b>' +
      '<br><span class="k">The specimen itself contributes a defocus spread of its own thickness: ' +
      'assigning the mid-plane value to a ' + v.t + ' nm slab leaves an error of ' + (v.t * 10 / 2).toFixed(0) +
      ' ' + ANG + ', good only to </span><b>' + dThick.toFixed(1) + ' ' + ANG +
      '</b><span class="k"> - which is why high-resolution cryo-ET refines a defocus per particle ' +
      'rather than per strip.</span>'
    );
  }
});

/* ================================================================== */
/*  4. Acquiring the tilt series, live                                 */
/* ================================================================== */
const NA = 41;                                 /* tilts in the series    */

let _accKey = '', _acc = null;
function acquire(amax, noise) {
  const key = amax + '|' + noise;
  if (key === _accKey) return _acc;
  const angs = new Float64Array(NA), da = 2 * amax / (NA - 1), cu = NU / 2;
  for (let m = 0; m < NA; m++) angs[m] = -amax + m * da;

  const sino = new Float64Array(NA * NU);
  for (let m = 0; m < NA; m++) {
    const ca = Math.cos(angs[m] * D2R), sa = Math.sin(angs[m] * D2R), row = m * NU;
    for (let iz = 0; iz < N; iz++) {
      const z = iz - CC, base = iz * N;
      for (let ix = 0; ix < N; ix++) {
        const val = PHANTOM[base + ix];
        if (val === 0) continue;
        const u = (ix - CC) * ca + z * sa + cu;
        const i0 = Math.floor(u), fr = u - i0;
        if (i0 >= 0 && i0 < NU - 1) { sino[row + i0] += val * (1 - fr); sino[row + i0 + 1] += val * fr; }
      }
    }
  }
  let smax = 0;
  for (let i = 0; i < sino.length; i++) if (sino[i] > smax) smax = sino[i];
  if (noise > 0) {
    const r = CX.rng(770413), s = noise * 0.30 * smax;
    for (let i = 0; i < sino.length; i++) sino[i] += s * CX.gaussian(r);
  }
  /* ramp-filtered copy of every projection, computed once */
  const fil = new Float64Array(NA * NU);
  const re = new Float64Array(NU), im = new Float64Array(NU);
  const W = new Float64Array(NU);
  for (let i = 0; i < NU; i++) {
    const fz = Math.abs(i <= NU / 2 ? i / NU : (i - NU) / NU);
    W[i] = fz / 0.5;
  }
  for (let m = 0; m < NA; m++) {
    const row = m * NU;
    for (let i = 0; i < NU; i++) { re[i] = sino[row + i]; im[i] = 0; }
    CX.fft1(re, im, false);
    for (let i = 0; i < NU; i++) { re[i] *= W[i]; im[i] *= W[i]; }
    CX.fft1(re, im, true);
    for (let i = 0; i < NU; i++) fil[row + i] = re[i];
  }
  _acc = { angs: angs, da: da, sino: sino, fil: fil, smax: smax };
  _accKey = key;
  return _acc;
}
/* acquisition order: as the stage actually visits the tilts */
function visitOrder(scheme) {
  const o = [], mid = (NA - 1) / 2;
  if (scheme === 'seq') { for (let m = 0; m < NA; m++) o.push(m); return o; }
  o.push(mid);
  for (let d = 1; d <= mid; d++) { o.push(mid + d); o.push(mid - d); }
  return o;
}
function backproject(A, got, filtered) {
  const rec = new Float64Array(N * N), cu = NU / 2, dar = A.da * D2R;
  const src = filtered ? A.fil : A.sino;
  for (let q = 0; q < got.length; q++) {
    const m = got[q], ca = Math.cos(A.angs[m] * D2R), sa = Math.sin(A.angs[m] * D2R), row = m * NU;
    for (let iz = 0; iz < N; iz++) {
      const z = iz - CC, base = iz * N;
      for (let ix = 0; ix < N; ix++) {
        const x = ix - CC;
        if (x * x + z * z > RSUP * RSUP) continue;
        const u = x * ca + z * sa + cu, i0 = u | 0, fr = u - i0;
        if (i0 >= 0 && i0 < NU - 1) rec[base + ix] += src[row + i0] * (1 - fr) + src[row + i0 + 1] * fr;
      }
    }
  }
  for (let i = 0; i < N * N; i++) rec[i] *= dar;
  return rec;
}
function corrTruth(rec) {
  let sa = 0, sb = 0, n0 = 0;
  for (let i = 0; i < N * N; i++) if (rec[i] !== 0 || PHANTOM[i] !== 0) { sa += rec[i]; sb += PHANTOM[i]; n0++; }
  if (!n0) return 0;
  const ma = sa / n0, mb = sb / n0;
  let saa = 0, sbb = 0, sab = 0;
  for (let i = 0; i < N * N; i++) {
    if (rec[i] === 0 && PHANTOM[i] === 0) continue;
    const da = rec[i] - ma, db = PHANTOM[i] - mb;
    saa += da * da; sbb += db * db; sab += da * db;
  }
  return sab / Math.sqrt(Math.max(1e-30, saa * sbb));
}

CX.widget('w10-acquire', {
  title: 'Acquiring a tilt series: the sinogram fills and the tomogram builds',
  caption: 'Press play and the stage walks through the whole series, one tilt at a time. The ' +
           'top-left panel is the specimen at the tilt being recorded now, with the beam path ' +
           'through it; the bottom-left panel is the projection that tilt produces. Every ' +
           'projection is written into the sinogram as it arrives, so the third panel fills up ' +
           'row by row and simply stops where the stage stops - that blank band is the missing ' +
           'wedge, created in front of you. The two right-hand panels are the back-projection ' +
           'built from exactly the tilts acquired so far, with and without the ramp filter: the ' +
           'unfiltered one is the same object convolved with 1/r, and the blur it carries never ' +
           'goes away however many tilts you add. Pause at any tilt and compare them. Switch the ' +
           'order to dose-symmetric and play it again - the same 41 images arrive in a different ' +
           'order. In this model every image has equal noise and there is no thickness or damage, ' +
           'so the order only changes which directions arrive first: a partial series smears ' +
           'along an oblique direction in the sequential order and along z in the dose-symmetric one.',
  hint: 'press play',
  width: 920, height: 334,
  controls: [
    { id: 'go',   label: 'Run the acquisition', type: 'play', value: false },
    { id: 'step', label: 'Tilts acquired', min: 0, max: NA - 1, step: 1, value: NA - 1 },
    { id: 'amax', label: 'Tilt range \u00b1', min: 20, max: 70, step: 5, value: 60, unit: DEG },
    { id: 'ord',  label: 'Acquisition order', type: 'select', value: 'seq',
      options: [['seq', 'sequential, \u221260\u00b0 upwards'], ['sym', 'dose-symmetric, from 0\u00b0 out']] },
    { id: 'noise', label: 'Noise', min: 0, max: 1, step: 0.05, value: 0.15 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const i = CX.clamp(Math.round(CXV.timeline(v, ctx, {
      play: 'go', pos: 'step', max: NA - 1, period: 12,
    })), 0, NA - 1);
    const A = acquire(v.amax, v.noise);
    const order = visitOrder(v.ord);
    const got = order.slice(0, i + 1);
    const now = order[i];
    const aNow = A.angs[now];

    /* ---------- top left: the stage at this tilt ---------- */
    const GX = 98, GY = 76, HALF = 58, THK = 6;
    g.save();
    g.font = '600 12.5px ui-sans-serif,system-ui,sans-serif';
    g.fillStyle = T.tx; g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('stage at \u03b1 = ' + aNow.toFixed(1) + DEG, GX, 6);
    const ca = Math.cos(aNow * D2R), sa = Math.sin(aNow * D2R);
    /* beam */
    g.strokeStyle = T.ac; g.fillStyle = T.ac; g.lineWidth = 1.1; g.globalAlpha = 0.8;
    for (let b = -3; b <= 3; b++) {
      const bx = GX + b * 18;
      g.beginPath(); g.moveTo(bx, 24); g.lineTo(bx, 126); g.stroke();
      g.beginPath(); g.moveTo(bx, 130); g.lineTo(bx - 3.5, 123); g.lineTo(bx + 3.5, 123);
      g.closePath(); g.fill();
    }
    g.globalAlpha = 1;
    /* slab */
    const ex = HALF * ca, ey = -HALF * sa, nx = sa * THK, ny = ca * THK;
    g.beginPath();
    g.moveTo(GX - ex + nx, GY - ey + ny); g.lineTo(GX + ex + nx, GY + ey + ny);
    g.lineTo(GX + ex - nx, GY + ey - ny); g.lineTo(GX - ex - nx, GY - ey - ny);
    g.closePath();
    g.fillStyle = T.ac3; g.globalAlpha = 0.28; g.fill(); g.globalAlpha = 1;
    g.strokeStyle = T.ac3; g.lineWidth = 1.4; g.stroke();
    /* detector */
    g.fillStyle = T.tx3; g.fillRect(GX - 74, 134, 148, 5);
    g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    g.textBaseline = 'top'; g.fillStyle = T.tx3;
    g.textAlign = 'left'; g.fillStyle = T.ac2;
    g.fillText('path \u00d7 1/cos \u03b1 = ' + (1 / Math.max(Math.cos(aNow * D2R), 1e-3)).toFixed(2),
               6, 143);
    g.restore();

    /* ---------- bottom left: this projection ---------- */
    const us = CX.linspace(-NU / 2, NU / 2 - 1, NU);
    const pr = new Float64Array(NU);
    for (let q = 0; q < NU; q++) pr[q] = A.sino[now * NU + q];
    const pp = ctx.plot({
      rect: [0, 162, 196, 172], xlim: [-NU / 2, NU / 2],
      ylim: [-0.15 * A.smax, 1.15 * A.smax],
      xlabel: 'detector coordinate u (px)', ylabel: 'p(u)',
      margin: { l: 50, r: 10, t: 24, b: 44 }, nxticks: 4,
      title: 'projection ' + (i + 1) + ' of ' + NA,
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(0), nyticks: 4,
    });
    pp.hline(0, { dash: null, color: T.line });
    pp.line(us, pr, { color: T.ac2, width: 1.6 });

    /* ---------- sinogram, filling row by row ---------- */
    const show = new Float64Array(NA * NU);
    for (let q = 0; q < got.length; q++) {
      const m = got[q];
      for (let u = 0; u < NU; u++) show[m * NU + u] = A.sino[m * NU + u];
    }
    const ps = ctx.plot({
      rect: [200, 0, 212, 334], xlim: [-NU / 2, NU / 2], ylim: [-v.amax, v.amax],
      xlabel: 'u (px)', ylabel: 'tilt angle \u03b1 (' + DEG + ')',
      title: 'sinogram as recorded', grid: false,
      margin: { l: 48, r: 10, t: 26, b: 44 }, yfmt: y => y.toFixed(0), nxticks: 4,
    });
    ps.imshow(show, NU, NA, { cmap: 'inferno', vmin: 0, vmax: A.smax });
    ps.hline(aNow, { color: T.ac3, dash: null, width: 1.4 });

    /* ---------- the two reconstructions ---------- */
    const recF = backproject(A, got, true);
    const recU = backproject(A, got, false);
    ctx.image([416, 0, 252, 334], recF, N, N, {
      cmap: 'emgray', percentile: 0.005,
      title: 'back-projection, ramp filter',
      xlabel: (i + 1) + ' of ' + NA + ' tilts in',
    });
    ctx.image([668, 0, 252, 334], recU, N, N, {
      cmap: 'emgray', percentile: 0.005,
      title: 'back-projection, no filter',
      xlabel: 'the 1/r halo never clears',
    });

    /* ---------- numbers ---------- */
    let lo = 1e9, hi = -1e9;
    for (let q = 0; q < got.length; q++) {
      const a2 = A.angs[got[q]];
      if (a2 < lo) lo = a2;
      if (a2 > hi) hi = a2;
    }
    const span = hi - lo;
    const ar = Math.max(span / 2, 1e-6) * D2R;
    const sc = Math.sin(ar) * Math.cos(ar);
    const exz = ar - sc > 1e-9 ? Math.sqrt((ar + sc) / (ar - sc)) : Infinity;
    ctx.readout(
      'tilt <b>' + (i + 1) + '</b> of ' + NA + ' at <b>' + aNow.toFixed(1) + DEG +
      '</b> &nbsp;\u00b7&nbsp; increment <b>' + A.da.toFixed(1) + DEG +
      '</b> &nbsp;\u00b7&nbsp; angular span covered so far <b>' + lo.toFixed(0) + DEG +
      ' to ' + hi.toFixed(0) + DEG + '</b> (' + span.toFixed(0) + DEG + ')' +
      ' &nbsp;\u00b7&nbsp; elongation from that span <b>e<sub>xz</sub> = ' +
      (Number.isFinite(exz) ? exz.toFixed(2) : '\u221e') + '</b>' +
      '<br>correlation with the truth: ramp-filtered <b>' + corrTruth(recF).toFixed(3) +
      '</b>, unfiltered <b>' + corrTruth(recU).toFixed(3) + '</b>' +
      ' &nbsp;\u00b7&nbsp; Crowther limit from the ' + (i + 1) + ' tilts so far: <b>' +
      (2 * RSUP * (span > 0 ? span * D2R / Math.max(1, got.length - 1) : Math.PI)).toFixed(1) +
      ' px</b>' +
      '<br><span class="k">The dose-symmetric order collects the same 41 images in a different ' +
      'sequence. This model gives every image the same noise and has no thickness or damage, so ' +
      'the order changes only which directions arrive first; the real advantage (low tilts ' +
      'recorded first, with the least damage and the shortest path) is in Section 2.</span>'
    );
  }
});

})();
