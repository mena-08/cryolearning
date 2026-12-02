/* =======================================================================
   CXV - animation timeline + 3-D volume toolkit for the cryo course.
   Layered on top of CX (assets/cx.js); adds nothing to and changes
   nothing in the CX API. Documented in the repository README.
   ======================================================================= */
(function (global) {
"use strict";
const CX = global.CX;
if (!CX) { console.error('cxvol.js loaded before cx.js'); return; }

/* ===================================================== animation ====== */
/*  In a widget with   controls:[ {id:'go', type:'play', label:'Play'},
 *                                {id:'frame', min:0, max:40, step:1, value:0} ]
 *  call at the top of draw():
 *      const f = CXV.timeline(v, ctx, {play:'go', pos:'frame', max:40, period:5});
 *  While playing it advances `frame` and keeps the slider in sync; while
 *  paused it simply returns the slider value, so the reader can scrub.      */
function timeline(v, ctx, o) {
  const max = o.max, period = o.period || 6;
  if (v[o.play]) {
    let u = ((v.t || 0) % period) / period;
    if (o.pingpong) u = u < 0.5 ? 2 * u : 2 - 2 * u;
    if (o.ease) u = ease(u);
    const nv = (o.integer === false) ? (u * max) : Math.min(max, Math.floor(u * (max + 1)));
    if (nv !== v[o.pos]) { v[o.pos] = nv; if (ctx && ctx.set) ctx.set(o.pos, nv); }
  }
  return v[o.pos];
}
function ease(t) { return t < 0.5 ? 2 * t * t : 1 - Math.pow(-2 * t + 2, 2) / 2; }
function lerp(a, b, t) { return a + (b - a) * t; }
/* smooth 0->1 ramp that starts at time t0 and lasts dur seconds */
function ramp(t, t0, dur) { return CX.clamp((t - t0) / dur, 0, 1); }

/* ====================================================== 3-D FFT ======= */
/* in-place complex FFT on a cube of side n (n must be a power of two),
   index = (z*n + y)*n + x                                                */
function fft3(re, im, n, inv) {
  const lr = new Float64Array(n), li = new Float64Array(n);
  const n2 = n * n;
  for (let axis = 0; axis < 3; axis++) {
    for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) {
      let base, step;
      if (axis === 0) { base = a * n2 + b * n; step = 1; }
      else if (axis === 1) { base = a * n2 + b; step = n; }
      else { base = a * n + b; step = n2; }
      for (let i = 0; i < n; i++) { lr[i] = re[base + i * step]; li[i] = im[base + i * step]; }
      CX.fft1(lr, li, inv);
      for (let i = 0; i < n; i++) { re[base + i * step] = lr[i]; im[base + i * step] = li[i]; }
    }
  }
  return [re, im];
}
/* 2-D forward/inverse on an n x n image, same convention as CX.fft2 */
function lowpass2(img, n, apix, resA, opts) {
  opts = opts || {};
  const re = Float64Array.from(img), im = new Float64Array(n * n);
  CX.fft2(re, im, n, false);
  const kc = 1 / resA, dk = 1 / (n * apix);
  const soft = opts.soft == null ? 2 : opts.soft;      // cosine edge, in Fourier pixels
  const B = opts.bfactor || 0;
  for (let y = 0; y < n; y++) {
    const fy = (y > n / 2 ? y - n : y);
    for (let x = 0; x < n; x++) {
      const fx = (x > n / 2 ? x - n : x);
      const k = Math.sqrt(fx * fx + fy * fy) * dk;
      let w;
      if (soft <= 0) w = k <= kc ? 1 : 0;
      else {
        const e = soft * dk;
        w = k <= kc - e ? 1 : (k >= kc + e ? 0 : 0.5 * (1 + Math.cos(Math.PI * (k - kc + e) / (2 * e))));
      }
      if (B) w *= Math.exp(-B * k * k / 4);
      const p = y * n + x;
      re[p] *= w; im[p] *= w;
    }
  }
  CX.fft2(re, im, n, true);
  return re;
}

/* ====================================================== Volume ======== */
/*  v = new CXV.Volume(Uint8Array|Float32Array, n, apix, meta)
 *  All returned 2-D images are Float32Array of length n*n, row-major.      */
function Volume(data, n, apix, meta) {
  this.n = n; this.apix = apix; this.meta = meta || {};
  this.data = (data instanceof Float32Array) ? data : Float32Array.from(data);
  this._cache = {};
}
Volume.prototype.at = function (x, y, z) { return this.data[(z * this.n + y) * this.n + x]; };

/* real-space slice perpendicular to axis 0=x 1=y 2=z */
Volume.prototype.slice = function (axis, i) {
  const n = this.n, o = new Float32Array(n * n), d = this.data;
  i = CX.clamp(Math.round(i), 0, n - 1);
  for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) {
    o[a * n + b] = axis === 2 ? d[(i * n + a) * n + b]
                 : axis === 1 ? d[(a * n + i) * n + b]
                              : d[(a * n + b) * n + i];
  }
  return o;
};
/* line integral along axis - this is a true projection, so its 2-D Fourier
   transform is the central slice of the 3-D transform (Chapter 8)          */
Volume.prototype.project = function (axis) {
  const key = 'p' + axis;
  if (this._cache[key]) return this._cache[key];
  const n = this.n, o = new Float32Array(n * n), d = this.data;
  for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const val = d[(z * n + y) * n + x];
    if (axis === 2) o[y * n + x] += val;
    else if (axis === 1) o[z * n + x] += val;
    else o[z * n + y] += val;
  }
  return (this._cache[key] = o);
};
Volume.prototype.maxproj = function (axis) {
  const key = 'm' + axis;
  if (this._cache[key]) return this._cache[key];
  const n = this.n, o = new Float32Array(n * n), d = this.data;
  for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const val = d[(z * n + y) * n + x];
    const p = axis === 2 ? y * n + x : axis === 1 ? z * n + x : z * n + y;
    if (val > o[p]) o[p] = val;
  }
  return (this._cache[key] = o);
};

/* Projection along an arbitrary direction, by trilinear resampling.
   phi/theta/psi in DEGREES, ZYZ convention (as RELION uses).               */
Volume.prototype.rotproj = function (phi, theta, psi) {
  const key = 'r' + [phi | 0, theta | 0, psi | 0].join(',');
  if (this._cache[key]) return this._cache[key];
  const n = this.n, h = (n - 1) / 2, d = this.data, o = new Float32Array(n * n);
  const D = Math.PI / 180, a = phi * D, b = theta * D, c = psi * D;
  const ca = Math.cos(a), sa = Math.sin(a), cb = Math.cos(b), sb = Math.sin(b),
        cc = Math.cos(c), sc = Math.sin(c);
  /* R = Rz(phi) Ry(theta) Rz(psi) */
  const R = [
    ca * cb * cc - sa * sc, -ca * cb * sc - sa * cc, ca * sb,
    sa * cb * cc + ca * sc, -sa * cb * sc + ca * cc, sa * sb,
    -sb * cc,                sb * sc,                cb,
  ];
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const u = i - h, vv = j - h;
    let s = 0;
    for (let w = 0; w < n; w++) {
      const t = w - h;
      const x = R[0] * u + R[1] * vv + R[2] * t + h;
      const y = R[3] * u + R[4] * vv + R[5] * t + h;
      const z = R[6] * u + R[7] * vv + R[8] * t + h;
      if (x < 0 || y < 0 || z < 0 || x > n - 1.001 || y > n - 1.001 || z > n - 1.001) continue;
      const x0 = x | 0, y0 = y | 0, z0 = z | 0, fx = x - x0, fy = y - y0, fz = z - z0;
      const i000 = (z0 * n + y0) * n + x0;
      s += (1 - fz) * ((1 - fy) * ((1 - fx) * d[i000] + fx * d[i000 + 1])
                      + fy * ((1 - fx) * d[i000 + n] + fx * d[i000 + n + 1]))
         + fz * ((1 - fy) * ((1 - fx) * d[i000 + n * n] + fx * d[i000 + n * n + 1])
                + fy * ((1 - fx) * d[i000 + n * n + n] + fx * d[i000 + n * n + n + 1]));
    }
    o[j * n + i] = s;
  }
  return (this._cache[key] = o);
};

/* Isotropic 3-D low-pass to resolution resA (angstrom), optional B-factor.
   The forward transform is computed once and cached, so repeated calls with
   different cutoffs cost one inverse transform (~25 ms at n = 64).         */
Volume.prototype.lowpass = function (resA, B) {
  const key = 'lp' + resA.toFixed(2) + '_' + (B || 0);
  if (this._cache[key]) return this._cache[key];
  const n = this.n;
  if (!this._F) {
    const re = Float64Array.from(this.data), im = new Float64Array(n * n * n);
    fft3(re, im, n, false);
    this._F = [re, im];
  }
  const re = Float64Array.from(this._F[0]), im = Float64Array.from(this._F[1]);
  const dk = 1 / (n * this.apix), kc = 1 / resA, e = 2 * dk;
  for (let z = 0; z < n; z++) {
    const fz = (z > n / 2 ? z - n : z);
    for (let y = 0; y < n; y++) {
      const fy = (y > n / 2 ? y - n : y);
      for (let x = 0; x < n; x++) {
        const fx = (x > n / 2 ? x - n : x);
        const k = Math.sqrt(fx * fx + fy * fy + fz * fz) * dk;
        let w = k <= kc - e ? 1 : (k >= kc + e ? 0
              : 0.5 * (1 + Math.cos(Math.PI * (k - kc + e) / (2 * e))));
        if (B) w *= Math.exp(-B * k * k / 4);
        const p = (z * n + y) * n + x;
        re[p] *= w; im[p] *= w;
      }
    }
  }
  fft3(re, im, n, true);
  const out = new Volume(Float32Array.from(re), n, this.apix, this.meta);
  return (this._cache[key] = out);
};
/* Nyquist of this sampling, in angstrom */
Volume.prototype.nyquist = function () { return 2 * this.apix; };

/* ============================================== real map registry ===== */
/*  CXV.map('apoferritin_overview') -> Volume | null
 *  Volumes are decoded from the embedded asset on first request.          */
const DECODED = {};
function map(name) {
  if (DECODED[name]) return DECODED[name];
  const src = global.CXV_MAPS && global.CXV_MAPS[name];
  if (!src) return null;
  const bin = atob(src.data);
  const n = src.n, N = n * n * n;
  const u = new Uint8Array(N);
  for (let i = 0; i < N; i++) u[i] = bin.charCodeAt(i);
  const v = new Volume(u, n, src.apix, {
    emdb: src.emdb, title: src.title, deposited_res: src.res, contour: src.contour,
  });
  return (DECODED[name] = v);
}
function mapNames() { return global.CXV_MAPS ? Object.keys(global.CXV_MAPS) : []; }
/* one-line provenance string for a readout, e.g.
   "EMD-68809 - Human apoferritin - deposited 1.64 A - shown at 2.2 A/voxel" */
function provenance(name) {
  const v = map(name);
  if (!v) return 'map not available';
  const m = v.meta;
  return m.emdb + ' \u00b7 ' + m.title +
    (m.deposited_res ? ' \u00b7 deposited at ' + m.deposited_res + ' \u00c5' : '') +
    ' \u00b7 shown at ' + v.apix.toFixed(2) + ' \u00c5/voxel (Nyquist ' + v.nyquist().toFixed(1) + ' \u00c5)';
}

/* ============================================ image formation ========= */
/*  What a TEM records from a thin specimen, in the weak-phase, linear approximation
 *  used throughout the course (chapter 6): each spatial frequency of the specimen's
 *  phase is multiplied by the contrast transfer function and an envelope, and the
 *  result is recorded with counting (Poisson) noise.
 *
 *    img = CXV.expose(phase, n, apix, opts)        Float32Array, n x n, row-major
 *
 *  phase   projected phase shift in RADIANS, n x n with n a power of two; more matter = larger
 *          value. Only its variation matters: a uniform offset (the ice) is invisible.
 *  apix    pixel size in angstrom.
 *  opts    kv        accelerating voltage, kV                         (300)
 *          cs        spherical aberration, mm                         (2.7)
 *          defocus   micrometres, underfocus positive                 (1.5)
 *          astig     defocus difference between the two axes, um      (0)
 *          astigAngle  direction of the more defocused axis, radians  (0)
 *          w         amplitude-contrast fraction                      (0.07)
 *          phasePlate  phase shift of the scattered waves relative to the unscattered
 *                    beam, radians; positive adds to the specimen's own shift (pi/2 is
 *                    an ideal phase plate)                              (0)
 *          bfactor   envelope exp(-B k^2 / 4), B in square angstrom   (0 = no envelope)
 *          ctf       false -> perfect transfer of the phase as amplitude: the
 *                    "ideal microscope" that does not exist, for comparisons
 *          dose      electrons per square angstrom. Omitted: the noise-free image,
 *                    mean 1. Given: electron COUNTS per pixel, Poisson distributed.
 *          rng       a CX.rng(seed) generator for the noise (default: a fixed seed)
 *  With underfocus, protein comes out darker than its surroundings.                */
function ctfAt(kx, ky, lam, o) {
  const k2 = kx * kx + ky * ky;
  let df = (o.defocus == null ? 1.5 : o.defocus) * 1e4;
  if (o.astig) df += 0.5 * o.astig * 1e4 * Math.cos(2 * (Math.atan2(ky, kx) - (o.astigAngle || 0)));
  const chi = Math.PI * lam * k2 * (0.5 * (o.cs == null ? 2.7 : o.cs) * 1e7 * lam * lam * k2 - df);
  const w = o.w == null ? 0.07 : o.w;
  return -Math.sin(chi - Math.asin(w) - (o.phasePlate || 0)) * (o.bfactor ? Math.exp(-o.bfactor * k2 / 4) : 1);
}
function expose(phase, n, apix, opts) {
  const o = opts || {}, N = n * n, lam = CX.PH.lambda((o.kv || 300) * 1e3), dk = 1 / (n * apix);
  const re = Float64Array.from(phase), im = new Float64Array(N);
  let mean = 0; for (let i = 0; i < N; i++) mean += re[i]; mean /= N;
  for (let i = 0; i < N; i++) re[i] -= mean;
  if (o.ctf !== false) {
    CX.fft2(re, im, n, false);
    for (let y = 0; y < n; y++) {
      const ky = (y < n / 2 ? y : y - n) * dk;
      for (let x = 0; x < n; x++) {
        const t = ctfAt((x < n / 2 ? x : x - n) * dk, ky, lam, o), i = y * n + x;
        re[i] *= t; im[i] *= t;
      }
    }
    CX.fft2(re, im, n, true);
  }
  const out = new Float32Array(N);
  if (o.dose == null) { for (let i = 0; i < N; i++) out[i] = 1 - 2 * re[i]; return out; }
  const r = o.rng || CX.rng(20240), per = o.dose * apix * apix;
  for (let i = 0; i < N; i++) out[i] = CX.poisson(r, Math.max(0, per * (1 - 2 * re[i])));
  return out;
}
/* 1-D contrast transfer at spatial frequency k (1/angstrom), same options as expose() */
function ctf1(k, opts) { const o = opts || {}; return ctfAt(k, 0, CX.PH.lambda((o.kv || 300) * 1e3), o); }
/* Turn a projection of an EMDB map (arbitrary density units) into a phase map in radians:
   the solvent level (`floor`, as a fraction of the range) is removed and the densest
   pixel is given the user-chosen phase `peak`. This is an illustrative weak-phase scale,
   not a measurement of electrostatic potential or phase from the deposited density. */
function toPhase(proj, peak, floor) {
  const mm = CX.minmax(proj), f = floor == null ? 0.1 : floor, o = new Float32Array(proj.length);
  const span = (mm[1] - mm[0]) || 1;
  for (let i = 0; i < o.length; i++) o[i] = peak * Math.max(0, (proj[i] - mm[0]) / span - f) / (1 - f);
  return o;
}

global.CXV = {
  timeline: timeline, ease: ease, lerp: lerp, ramp: ramp,
  fft3: fft3, lowpass2: lowpass2,
  Volume: Volume, map: map, mapNames: mapNames, provenance: provenance,
  expose: expose, ctf1: ctf1, toPhase: toPhase,
};
})(window);
