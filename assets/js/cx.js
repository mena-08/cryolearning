/* =======================================================================
   CX - canvas plotting + widget toolkit for the cryo-EM/cryo-ET course.
   No dependencies. The authoring contract is in the repository README.
   ======================================================================= */
(function (global) {
"use strict";

const CSS = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const TH = () => ({
  bg:   CSS('--bg2')  || '#141a22',
  pane: CSS('--bg')   || '#0d1117',
  line: CSS('--line') || '#2a3340',
  tx:   CSS('--tx')   || '#c9d2dd',
  tx2:  CSS('--tx2')  || '#8b97a6',
  tx3:  CSS('--tx3')  || '#636e7d',
  ac:   CSS('--ac')   || '#4fc3f7',
  ac2:  CSS('--ac2')  || '#ffb86c',
  ac3:  CSS('--ac3')  || '#7ee787',
  ac4:  CSS('--ac4')  || '#ff7b8a',
  ac5:  CSS('--ac5')  || '#c4a7ff',
});
const CYCLE = () => { const t = TH(); return [t.ac, t.ac2, t.ac3, t.ac4, t.ac5, t.tx2]; };

/* ----------------------------------------------------------------- utils */
function linspace(a, b, n) { const o = new Float64Array(n); const d = (b - a) / (n - 1 || 1); for (let i = 0; i < n; i++) o[i] = a + d * i; return o; }
function zeros(n) { return new Float64Array(n); }
function map(arr, f) { const o = new Float64Array(arr.length); for (let i = 0; i < arr.length; i++) o[i] = f(arr[i], i); return o; }
function minmax(a) { let lo = Infinity, hi = -Infinity; for (let i = 0; i < a.length; i++) { const v = a[i]; if (Number.isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; } } return [lo, hi]; }
function clamp(v, a, b) { return v < a ? a : v > b ? b : v; }
function sup(n) { const m = { '-': '\u207b', '0': '\u2070', '1': '\u00b9', '2': '\u00b2', '3': '\u00b3', '4': '\u2074', '5': '\u2075', '6': '\u2076', '7': '\u2077', '8': '\u2078', '9': '\u2079' }; return String(n).split('').map(c => m[c] || c).join(''); }
function fmtSI(v, sig) {
  sig = sig || 3;
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e4 || a < 1e-3) {
    const e = Math.floor(Math.log10(a)), m = v / Math.pow(10, e);
    return m.toFixed(Math.max(0, sig - 1)) + '\u00d710' + sup(e);
  }
  return Number(v.toPrecision(sig)).toString();
}

/* ------------------------------------------------------------- colormaps */
const CMAPS = {
  gray:   [[0,0,0],[255,255,255]],
  viridis:[[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[109,205,89],[180,222,44],[253,231,37]],
  inferno:[[0,0,4],[31,12,72],[85,15,109],[136,34,106],[186,54,85],[227,89,51],[249,140,10],[249,201,50],[252,255,164]],
  magma:  [[0,0,4],[28,16,68],[79,18,123],[129,37,129],[181,54,122],[229,80,100],[251,135,97],[254,194,135],[252,253,191]],
  plasma: [[13,8,135],[84,2,163],[139,10,165],[185,50,137],[219,92,104],[244,136,73],[254,188,43],[240,249,33]],
  rdbu:   [[5,48,97],[33,102,172],[67,147,195],[146,197,222],[209,229,240],[247,247,247],[253,219,199],[244,165,130],[214,96,77],[178,24,43],[103,0,31]],
  coolwarm:[[59,76,192],[110,143,232],[173,200,247],[221,221,221],[246,186,158],[228,122,92],[180,4,38]],
  emgray: [[8,10,14],[240,243,247]],
};
function cmapLUT(name) {
  const stops = CMAPS[name] || CMAPS.gray, N = 256, lut = new Uint8Array(N * 3);
  for (let i = 0; i < N; i++) {
    const t = i / (N - 1) * (stops.length - 1), j = Math.min(stops.length - 2, Math.floor(t)), f = t - j;
    for (let c = 0; c < 3; c++) lut[i * 3 + c] = Math.round(stops[j][c] * (1 - f) + stops[j + 1][c] * f);
  }
  return lut;
}
const _lutCache = {};
function getLUT(n) { return _lutCache[n] || (_lutCache[n] = cmapLUT(n)); }

/* ------------------------------------------------------------------- FFT */
function fft1(re, im, inverse) {
  const n = re.length;
  if (n & (n - 1)) throw new Error('CX.fft: length must be a power of 2, got ' + n);
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (inverse ? 2 : -2) * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let k = 0; k < len / 2; k++) {
        const ur = re[i + k], ui = im[i + k];
        const vr = re[i + k + len / 2] * cr - im[i + k + len / 2] * ci;
        const vi = re[i + k + len / 2] * ci + im[i + k + len / 2] * cr;
        re[i + k] = ur + vr; im[i + k] = ui + vi;
        re[i + k + len / 2] = ur - vr; im[i + k + len / 2] = ui - vi;
        const ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
      }
    }
  }
  if (inverse) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
  return [re, im];
}
function fft2(re, im, n, inverse) {
  const rr = new Float64Array(n), ri = new Float64Array(n);
  for (let y = 0; y < n; y++) {
    for (let x = 0; x < n; x++) { rr[x] = re[y * n + x]; ri[x] = im[y * n + x]; }
    fft1(rr, ri, inverse);
    for (let x = 0; x < n; x++) { re[y * n + x] = rr[x]; im[y * n + x] = ri[x]; }
  }
  for (let x = 0; x < n; x++) {
    for (let y = 0; y < n; y++) { rr[y] = re[y * n + x]; ri[y] = im[y * n + x]; }
    fft1(rr, ri, inverse);
    for (let y = 0; y < n; y++) { re[y * n + x] = rr[y]; im[y * n + x] = ri[y]; }
  }
  return [re, im];
}
function fftshift2(a, n) {
  const o = new Float64Array(n * n), h = n >> 1;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++)
    o[((y + h) % n) * n + ((x + h) % n)] = a[y * n + x];
  return o;
}
function rng(seed) {
  let s = seed >>> 0 || 12345;
  return function () { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };
}
function gaussian(r) { let u = 0, v = 0; while (u === 0) u = r(); while (v === 0) v = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }
/* Log-factorials for the small candidates of the rejection sampler. */
const LOG_FACTORIAL = new Float64Array(256);
for (let i = 2; i < LOG_FACTORIAL.length; i++) LOG_FACTORIAL[i] = LOG_FACTORIAL[i - 1] + Math.log(i);
function logFactorial(k) {
  if (k < LOG_FACTORIAL.length) return LOG_FACTORIAL[k];
  const inv = 1 / k, inv2 = inv * inv;
  return (k + 0.5) * Math.log(k) - k + 0.9189385332046727 +
    inv * (1 / 12 - inv2 * (1 / 360 - inv2 / 1260));
}
function poisson(r, lam) {
  if (lam >= 10) {
    /* Hörmann's PTRS transformed rejection, not rounded Gaussian counts.
       Algorithm reference: NumPy random/src/distributions/distributions.c. */
    const b = 0.931 + 2.53 * Math.sqrt(lam), a = -0.059 + 0.02483 * b;
    const invAlpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2);
    const logLam = Math.log(lam);
    for (;;) {
      const u = r() - 0.5, v = r(), us = 0.5 - Math.abs(u);
      if (us === 0) continue;
      const k = Math.floor((2 * a / us + b) * u + lam + 0.43);
      if (us >= 0.07 && v <= vr) return k;
      if (k < 0 || (us < 0.013 && v > us)) continue;
      if (Math.log(v * invAlpha / (a / (us * us) + b)) <= -lam + k * logLam - logFactorial(k)) return k;
    }
  }
  const L = Math.exp(-lam); let k = 0, p = 1;
  do { k++; p *= r(); } while (p > L);
  return k - 1;
}

/* ============================================================== Plot ==== */
function Plot(canvas, o) {
  o = o || {};
  const ctx = canvas.getContext('2d');
  const dpr = canvas._dpr || 1;
  const t = TH();
  const R = o.rect || [0, 0, canvas.width / dpr, canvas.height / dpr];
  const m = Object.assign({ l: 62, r: 16, t: o.title ? 28 : 12, b: 46 }, o.margin || {});
  const self = {
    ctx: ctx, theme: t, rect: R, _series: [], _ci: 0,
    x0: R[0] + m.l, y0: R[1] + R[3] - m.b, x1: R[0] + R[2] - m.r, y1: R[1] + m.t,
  };
  self.W = self.x1 - self.x0; self.H = self.y0 - self.y1;
  const xlog = !!o.xlog, ylog = !!o.ylog;
  let xa = (o.xlim || [0, 1])[0], xb = (o.xlim || [0, 1])[1];
  let ya = (o.ylim || [0, 1])[0], yb = (o.ylim || [0, 1])[1];
  if (xlog) { xa = Math.log10(xa); xb = Math.log10(xb); }
  if (ylog) { ya = Math.log10(ya); yb = Math.log10(yb); }
  self.X = v => self.x0 + ((xlog ? Math.log10(v) : v) - xa) / (xb - xa) * self.W;
  self.Y = v => self.y0 - ((ylog ? Math.log10(v) : v) - ya) / (yb - ya) * self.H;
  self.xlim = o.xlim || [0, 1]; self.ylim = o.ylim || [0, 1];
  self.invX = px => { const u = (px - self.x0) / self.W * (xb - xa) + xa; return xlog ? Math.pow(10, u) : u; };
  self.invY = py => { const u = (self.y0 - py) / self.H * (yb - ya) + ya; return ylog ? Math.pow(10, u) : u; };

  function ticks(a, b, want) {
    const span = b - a, raw = span / (want || 6), p = Math.pow(10, Math.floor(Math.log10(raw))), n = raw / p;
    const step = (n < 1.5 ? 1 : n < 3 ? 2 : n < 7 ? 5 : 10) * p;
    const out = []; for (let v = Math.ceil(a / step) * step; v <= b + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return out;
  }
  function logTicks(la, lb) { const out = []; for (let e = Math.ceil(la); e <= Math.floor(lb); e++) out.push(Math.pow(10, e)); return out.length ? out : [Math.pow(10, la), Math.pow(10, lb)]; }

  self.frame = function () {
    ctx.save();
    ctx.fillStyle = o.facecolor || t.pane;
    ctx.fillRect(self.x0, self.y1, self.W, self.H);
    const xt = o.xticks || (xlog ? logTicks(xa, xb) : ticks(xa, xb, o.nxticks || 6));
    const yt = o.yticks || (ylog ? logTicks(ya, yb) : ticks(ya, yb, o.nyticks || 5));
    ctx.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    ctx.strokeStyle = t.line; ctx.lineWidth = 1;
    if (o.grid !== false) {
      ctx.save(); ctx.globalAlpha = .55; ctx.setLineDash([2, 4]);
      xt.forEach(v => { const px = Math.round(self.X(v)) + .5; ctx.beginPath(); ctx.moveTo(px, self.y1); ctx.lineTo(px, self.y0); ctx.stroke(); });
      yt.forEach(v => { const py = Math.round(self.Y(v)) + .5; ctx.beginPath(); ctx.moveTo(self.x0, py); ctx.lineTo(self.x1, py); ctx.stroke(); });
      ctx.restore();
    }
    ctx.strokeStyle = t.line; ctx.strokeRect(self.x0 + .5, self.y1 + .5, self.W, self.H);
    ctx.fillStyle = t.tx3; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    xt.forEach(v => ctx.fillText(o.xfmt ? o.xfmt(v) : fmtSI(v, 3), self.X(v), self.y0 + 7));
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    yt.forEach(v => ctx.fillText(o.yfmt ? o.yfmt(v) : fmtSI(v, 3), self.x0 - 8, self.Y(v)));
    ctx.fillStyle = t.tx2; ctx.font = '12.5px ui-sans-serif,system-ui,sans-serif';
    if (o.xlabel) { ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillText(o.xlabel, (self.x0 + self.x1) / 2, R[1] + R[3] - 5); }
    if (o.ylabel) { ctx.save(); ctx.translate(R[0] + 14, (self.y0 + self.y1) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillText(o.ylabel, 0, 0); ctx.restore(); }
    if (o.title) { ctx.fillStyle = t.tx; ctx.font = '600 13.5px ui-sans-serif,system-ui,sans-serif'; ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillText(o.title, (self.x0 + self.x1) / 2, R[1] + 6); }
    ctx.restore();
    return self;
  };

  self.nextColor = function () { const c = CYCLE(); return c[self._ci++ % c.length]; };
  function clipped(fn) { ctx.save(); ctx.beginPath(); ctx.rect(self.x0, self.y1, self.W, self.H); ctx.clip(); fn(); ctx.restore(); }

  self.line = function (xs, ys, s) {
    s = s || {}; const col = s.color || self.nextColor();
    clipped(() => {
      ctx.strokeStyle = col; ctx.lineWidth = s.width || 1.9; ctx.lineJoin = 'round';
      if (s.dash) ctx.setLineDash(s.dash); if (s.alpha != null) ctx.globalAlpha = s.alpha;
      ctx.beginPath(); let pen = false;
      for (let i = 0; i < xs.length; i++) {
        const vy = ys[i];
        if (!Number.isFinite(vy)) { pen = false; continue; }
        const px = self.X(xs[i]), py = self.Y(vy);
        if (!pen) { ctx.moveTo(px, py); pen = true; } else ctx.lineTo(px, py);
      }
      ctx.stroke();
    });
    if (s.label) self._series.push({ label: s.label, color: col, dash: s.dash });
    return self;
  };
  self.fill = function (xs, ylo, yhi, s) {
    s = s || {}; const col = s.color || self.nextColor();
    clipped(() => {
      ctx.globalAlpha = s.alpha == null ? .18 : s.alpha; ctx.fillStyle = col;
      ctx.beginPath(); ctx.moveTo(self.X(xs[0]), self.Y(ylo[0]));
      for (let i = 1; i < xs.length; i++) ctx.lineTo(self.X(xs[i]), self.Y(ylo[i]));
      for (let i = xs.length - 1; i >= 0; i--) ctx.lineTo(self.X(xs[i]), self.Y(yhi[i]));
      ctx.closePath(); ctx.fill();
    });
    if (s.label) self._series.push({ label: s.label, color: col });
    return self;
  };
  self.points = function (xs, ys, s) {
    s = s || {}; const col = s.color || self.nextColor(), r = s.size || 3;
    clipped(() => {
      ctx.fillStyle = col; if (s.alpha != null) ctx.globalAlpha = s.alpha;
      for (let i = 0; i < xs.length; i++) {
        if (!Number.isFinite(ys[i])) continue;
        ctx.beginPath(); ctx.arc(self.X(xs[i]), self.Y(ys[i]), r, 0, 6.2832); ctx.fill();
      }
    });
    if (s.label) self._series.push({ label: s.label, color: col, marker: true });
    return self;
  };
  self.bars = function (xs, ys, s) {
    s = s || {}; const col = s.color || self.nextColor();
    const w = s.width || Math.max(2, self.W / xs.length * .7);
    clipped(() => {
      ctx.fillStyle = col; if (s.alpha != null) ctx.globalAlpha = s.alpha;
      const base = self.Y(clamp(0, Math.min(self.ylim[0], self.ylim[1]), Math.max(self.ylim[0], self.ylim[1])));
      for (let i = 0; i < xs.length; i++) { const py = self.Y(ys[i]); ctx.fillRect(self.X(xs[i]) - w / 2, Math.min(py, base), w, Math.abs(base - py)); }
    });
    if (s.label) self._series.push({ label: s.label, color: col });
    return self;
  };
  self.rect = function (x, y, w, h, s) {
    s = s || {};
    clipped(() => {
      const px = self.X(x), py = self.Y(y + h), pw = self.X(x + w) - px, ph = self.Y(y) - py;
      if (s.fill) { ctx.fillStyle = s.fill; ctx.globalAlpha = s.alpha == null ? 1 : s.alpha; ctx.fillRect(px, py, pw, ph); ctx.globalAlpha = 1; }
      if (s.color) { ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.4; if (s.dash) ctx.setLineDash(s.dash); ctx.strokeRect(px, py, pw, ph); }
    });
    return self;
  };
  self.hline = function (y, s) { s = s || {}; ctx.save(); ctx.strokeStyle = s.color || TH().tx3; ctx.lineWidth = s.width || 1; ctx.setLineDash(s.dash === null ? [] : (s.dash || [4, 4])); const py = Math.round(self.Y(y)) + .5; ctx.beginPath(); ctx.moveTo(self.x0, py); ctx.lineTo(self.x1, py); ctx.stroke(); ctx.restore(); if (s.label) self.ann(self.invX(self.x1 - 5), y, s.label, { align: 'right', baseline: 'bottom', color: s.color }); return self; };
  self.vline = function (x, s) { s = s || {}; ctx.save(); ctx.strokeStyle = s.color || TH().tx3; ctx.lineWidth = s.width || 1; ctx.setLineDash(s.dash === null ? [] : (s.dash || [4, 4])); const px = Math.round(self.X(x)) + .5; ctx.beginPath(); ctx.moveTo(px, self.y1); ctx.lineTo(px, self.y0); ctx.stroke(); ctx.restore(); if (s.label) self.ann(x, self.invY(self.y1 + 5), ' ' + s.label, { align: 'left', baseline: 'top', color: s.color }); return self; };
  self.ann = function (x, y, txt, s) {
    s = s || {}; ctx.save();
    ctx.font = (s.font || '11.5px ui-sans-serif,system-ui,sans-serif');
    ctx.textAlign = s.align || 'left'; ctx.textBaseline = s.baseline || 'middle';
    const px = self.X(x) + (s.dx || 0), py = self.Y(y) + (s.dy || 0);
    if (s.box) { const w = ctx.measureText(txt).width; ctx.fillStyle = TH().bg; ctx.globalAlpha = .85; ctx.fillRect(px - 4, py - 9, w + 8, 18); ctx.globalAlpha = 1; }
    ctx.fillStyle = s.color || TH().tx2;
    ctx.fillText(txt, px, py); ctx.restore(); return self;
  };
  self.arrow = function (x1, y1, x2, y2, s) {
    s = s || {}; const X = self.X, Y = self.Y; ctx.save();
    ctx.strokeStyle = ctx.fillStyle = s.color || TH().ac2; ctx.lineWidth = s.width || 1.6;
    ctx.beginPath(); ctx.moveTo(X(x1), Y(y1)); ctx.lineTo(X(x2), Y(y2)); ctx.stroke();
    const a = Math.atan2(Y(y2) - Y(y1), X(x2) - X(x1)), h = s.head || 7;
    ctx.beginPath(); ctx.moveTo(X(x2), Y(y2));
    ctx.lineTo(X(x2) - h * Math.cos(a - .4), Y(y2) - h * Math.sin(a - .4));
    ctx.lineTo(X(x2) - h * Math.cos(a + .4), Y(y2) - h * Math.sin(a + .4));
    ctx.closePath(); ctx.fill(); ctx.restore(); return self;
  };
  self.legend = function (opt) {
    opt = opt || {}; if (!self._series.length) return self;
    const t2 = TH(); ctx.save(); ctx.font = '11.8px ui-sans-serif,system-ui,sans-serif';
    const pad = 7, lh = 16, sw = 20;
    const w = Math.max.apply(null, self._series.map(s => ctx.measureText(s.label).width)) + sw + pad * 2 + 6;
    const h = self._series.length * lh + pad * 2 - 2;
    const loc = opt.loc || 'tr';
    let bx = loc.indexOf('l') >= 0 ? self.x0 + 8 : self.x1 - w - 8;
    let by = loc.indexOf('b') >= 0 ? self.y0 - h - 8 : self.y1 + 8;
    if (opt.x != null) bx = opt.x; if (opt.y != null) by = opt.y;
    ctx.fillStyle = t2.bg; ctx.globalAlpha = opt.alpha == null ? .9 : opt.alpha; ctx.fillRect(bx, by, w, h);
    ctx.globalAlpha = 1; ctx.strokeStyle = t2.line; ctx.strokeRect(bx + .5, by + .5, w, h);
    self._series.forEach((s, i) => {
      const y = by + pad + i * lh + lh / 2 - 1;
      ctx.strokeStyle = ctx.fillStyle = s.color; ctx.lineWidth = 2;
      if (s.marker) { ctx.beginPath(); ctx.arc(bx + pad + sw / 2, y, 3, 0, 6.3); ctx.fill(); }
      else { ctx.setLineDash(s.dash || []); ctx.beginPath(); ctx.moveTo(bx + pad, y); ctx.lineTo(bx + pad + sw, y); ctx.stroke(); ctx.setLineDash([]); }
      ctx.fillStyle = t2.tx2; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
      ctx.fillText(s.label, bx + pad + sw + 6, y);
    });
    ctx.restore(); return self;
  };
  self.imshow = function (data, nx, ny, s) {
    s = s || {}; const lut = getLUT(s.cmap || 'viridis');
    let lo, hi;
    if (s.vmin != null && s.vmax != null) { lo = s.vmin; hi = s.vmax; } else { const mm = minmax(data); lo = mm[0]; hi = mm[1]; }
    if (s.sym) { const a = Math.max(Math.abs(lo), Math.abs(hi)); lo = -a; hi = a; }
    if (hi === lo) hi = lo + 1e-12;
    const img = ctx.createImageData(nx, ny), d = img.data;
    for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) {
      const v = data[(s.flip === false ? y : ny - 1 - y) * nx + x];
      const u = clamp(Math.round((v - lo) / (hi - lo) * 255), 0, 255), p = (y * nx + x) * 4;
      d[p] = lut[u * 3]; d[p + 1] = lut[u * 3 + 1]; d[p + 2] = lut[u * 3 + 2]; d[p + 3] = 255;
    }
    const off = document.createElement('canvas'); off.width = nx; off.height = ny;
    off.getContext('2d').putImageData(img, 0, 0);
    ctx.save(); ctx.imageSmoothingEnabled = s.smooth !== false;
    ctx.drawImage(off, self.x0, self.y1, self.W, self.H); ctx.restore();
    self._clim = [lo, hi];
    return self;
  };
  self.colorbar = function (s) {
    s = s || {}; const t2 = TH(), lut = getLUT(s.cmap || 'viridis');
    const cl = s.clim || self._clim || [0, 1], lo = cl[0], hi = cl[1];
    const w = 11, x = self.x1 + 10, h = self.H;
    const off = document.createElement('canvas'); off.width = 1; off.height = 256;
    const g = off.getContext('2d'), im = g.createImageData(1, 256);
    for (let i = 0; i < 256; i++) { const u = 255 - i, p = i * 4; im.data[p] = lut[u * 3]; im.data[p + 1] = lut[u * 3 + 1]; im.data[p + 2] = lut[u * 3 + 2]; im.data[p + 3] = 255; }
    g.putImageData(im, 0, 0);
    ctx.save(); ctx.drawImage(off, x, self.y1, w, h);
    ctx.strokeStyle = t2.line; ctx.strokeRect(x + .5, self.y1 + .5, w, h);
    ctx.fillStyle = t2.tx3; ctx.font = '10.5px ui-sans-serif,system-ui,sans-serif'; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    ctx.fillText(fmtSI(hi, 2), x + w + 4, self.y1 + 4); ctx.fillText(fmtSI(lo, 2), x + w + 4, self.y0 - 4);
    if (s.label) { ctx.save(); ctx.translate(x + w + 36, (self.y0 + self.y1) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.fillStyle = t2.tx2; ctx.fillText(s.label, 0, 0); ctx.restore(); }
    ctx.restore(); return self;
  };
  self.frame();
  return self;
}

/* --- square image panel with its own title, no numeric axes --- */
function imagePanel(canvas, rect, data, nx, ny, o) {
  o = o || {};
  const ctx = canvas.getContext('2d'), t = TH();
  const rx = rect[0], ry = rect[1], rw = rect[2], rh = rect[3];
  const top = o.title ? 20 : 0, bot = o.xlabel ? 18 : 0;
  const side = Math.max(4, Math.min(rw, rh - top - bot));
  const px = rx + (rw - side) / 2, py = ry + top + (rh - top - bot - side) / 2;
  const lut = getLUT(o.cmap || 'gray');
  let lo, hi;
  if (o.vmin != null && o.vmax != null) { lo = o.vmin; hi = o.vmax; }
  else if (o.percentile) {
    const s = Array.prototype.slice.call(data).filter(Number.isFinite).sort((a, b) => a - b);
    lo = s[Math.floor(s.length * o.percentile)]; hi = s[Math.min(s.length - 1, Math.floor(s.length * (1 - o.percentile)))];
  } else { const mm = minmax(data); lo = mm[0]; hi = mm[1]; }
  if (o.sym) { const a = Math.max(Math.abs(lo), Math.abs(hi)); lo = -a; hi = a; }
  if (hi === lo) hi = lo + 1e-12;
  const img = ctx.createImageData(nx, ny), d = img.data;
  for (let i = 0; i < nx * ny; i++) {
    const u = clamp(Math.round((data[i] - lo) / (hi - lo) * 255), 0, 255), p = i * 4;
    d[p] = lut[u * 3]; d[p + 1] = lut[u * 3 + 1]; d[p + 2] = lut[u * 3 + 2]; d[p + 3] = 255;
  }
  const off = document.createElement('canvas'); off.width = nx; off.height = ny;
  off.getContext('2d').putImageData(img, 0, 0);
  ctx.save(); ctx.imageSmoothingEnabled = o.smooth !== false;
  ctx.drawImage(off, px, py, side, side);
  ctx.imageSmoothingEnabled = true;
  ctx.strokeStyle = t.line; ctx.strokeRect(px + .5, py + .5, side, side);
  ctx.textAlign = 'center';
  if (o.title) { ctx.fillStyle = t.tx2; ctx.font = '12.5px ui-sans-serif,system-ui,sans-serif'; ctx.textBaseline = 'top'; ctx.fillText(o.title, rx + rw / 2, ry + 2); }
  if (o.xlabel) { ctx.fillStyle = t.tx3; ctx.font = '11px ui-sans-serif,system-ui,sans-serif'; ctx.textBaseline = 'bottom'; ctx.fillText(o.xlabel, rx + rw / 2, ry + rh - 2); }
  if (o.scalebar) {
    const L = side * (o.scalebar.frac || .25);
    ctx.fillStyle = '#fff'; ctx.fillRect(px + side - L - 10, py + side - 16, L, 3.5);
    ctx.font = '11px ui-sans-serif,system-ui,sans-serif'; ctx.textBaseline = 'bottom';
    ctx.fillText(o.scalebar.label, px + side - L / 2 - 10, py + side - 19);
  }
  ctx.restore();
  return { x: px, y: py, side: side, clim: [lo, hi] };
}

/* ============================================================ widgets === */
const REG = {};

function hidpi(canvas, w, h) {
  const dpr = Math.min(2, global.devicePixelRatio || 1);
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
  /* width is a preferred size only: CSS (max-width:100%) may shrink it, and the height follows the aspect ratio */
  canvas.style.width = w + 'px'; canvas.style.height = 'auto'; canvas.style.aspectRatio = w + ' / ' + h;
  canvas._dpr = dpr; canvas._w = w; canvas._h = h;
  const c = canvas.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0);
  return c;
}

/* Widgets paint lazily (first time they come near the viewport) and only
   animate while they are on screen. */
const REDUCED_MOTION = !!(global.matchMedia && global.matchMedia('(prefers-reduced-motion: reduce)').matches);
const VIS = ('IntersectionObserver' in global)
  ? new IntersectionObserver(es => es.forEach(e => { if (e.target._cx) e.target._cx.visible(e.isIntersecting); }), { rootMargin: '250px 0px' })
  : null;

/* CX.widget(id, spec)
 *   spec.title, .caption, .hint, .width, .height
 *   spec.controls : [{id, label, min, max, step, value, unit, fmt}            slider
 *                    {id, type:'check'|'select'|'button'|'play', ...}]
 *   spec.primary  : control ids shown in the primer; others live in an optional details panel
 *   spec.presets  : [{label, description?, values:{controlId:value}}] -> meaningful comparisons
 *   spec.animate  : true -> draw() is called every frame while on screen; v.t = seconds
 *   spec.steps    : [{title, text}] -> a Back/Next narration bar; v.step = index,
 *                   v.stepT = seconds since the step was entered
 *   spec.draw(g, v, api)
 *   spec.onmouse(x, y, v, api, kind)  kind = 'down'|'drag'|'move'|'leave' (mouse, pen or touch)
 *   spec.drag     : true -> touch drags on the canvas do not scroll the page            */
function widget(id, spec) {
  const host = document.getElementById(id);
  if (!host) { console.warn('CX.widget: no element #' + id); return; }
  REG[id] = spec;
  const W = spec.width || 880, H = spec.height || 400;
  const controls = spec.controls || [], steps = spec.steps || null;
  const guided = /^wp\d/.test(id);
  const primary = new Set(spec.primary || (guided ? controls.slice(0, 1).map(c => c.id) : controls.map(c => c.id)));
  const advanced = guided && controls.some(c => !primary.has(c.id));
  const presets = spec.presets || [];
  host.classList.add('widget');
  host.innerHTML =
    '<div class="whd"><span class="wtitle" id="' + id + '-title">' + (spec.title || 'Interactive') + '</span>' +
      '<span class="tagi">' + (spec.hint || (steps ? 'Step through' : spec.animate ? 'Watch & explore' : 'Try it')) + '</span>' +
      (spec.animate ? '<button type="button" class="wpause" title="Pause / resume the animation"></button>' : '') +
      '<button type="button" class="wfull" title="Enlarge / restore" aria-label="Enlarge">\u2922</button></div>' +
    (spec.caption ? '<div class="wcap">' + spec.caption + '</div>' : '') +
    (guided ? (presets.length ? '<div class="wpresets" role="group" aria-label="Compare examples"></div>' : '') + '<div class="wctl wprimary"></div>' : '') +
    '<div class="wcanvas-wrap"><canvas></canvas></div>' +
    '<div class="wsummary" aria-live="polite" aria-atomic="true" hidden></div>' +
    (steps ? '<div class="wsteps"><div class="wsbar"><button type="button" class="btn sprev">\u25C0 Back</button>' +
             '<div class="sdots"></div><button type="button" class="btn snext"></button></div><div class="stext"></div></div>' : '') +
    (guided
      ? (advanced ? '<details class="wadvanced"><summary>Adjust parameters</summary><div class="wctl"></div></details>' : '') +
        '<details class="wdetails" hidden><summary>How it works &amp; data</summary><div class="wout"></div></details>'
      : '<div class="wctl"></div><div class="wout" style="display:none"></div>');
  const canvas = host.querySelector('canvas');
  const ctl = host.querySelector('.wctl');
  const out = host.querySelector('.wout');
  const secondary = advanced ? host.querySelector('.wadvanced .wctl') : ctl;
  const details = guided ? host.querySelector('.wdetails') : null;
  const summary = host.querySelector('.wsummary');
  host.classList.toggle('guided', guided);
  host.setAttribute('role', 'group'); host.setAttribute('aria-labelledby', id + '-title');
  const g = hidpi(canvas, W, H);

  const v = { t: 0, step: 0, stepT: 0 }; const els = {};
  let visible = !VIS, painted = false, dirty = false, raf = 0, last = 0;
  let paused = !!spec.animate && REDUCED_MOTION;
  const playing = () => controls.some(c => c.type === 'play' && v[c.id]);
  const live = () => visible && ((spec.animate && !paused) || playing());

  controls.forEach(c => {
    const d = document.createElement('div'); d.className = 'ct';
    if (c.type === 'check') {
      d.className = 'ct chk'; v[c.id] = !!c.value;
      d.innerHTML = '<label><input type="checkbox"' + (c.value ? ' checked' : '') + '><span>' + c.label + '</span></label>';
      const i = d.querySelector('input'); i.onchange = () => { v[c.id] = i.checked; render(); };
    } else if (c.type === 'select') {
      v[c.id] = c.value != null ? c.value : c.options[0][0];
      d.innerHTML = '<label><span>' + c.label + '</span></label><select>' +
        c.options.map(o => '<option value="' + o[0] + '"' + (o[0] == v[c.id] ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select>';
      const s = d.querySelector('select');
      s.onchange = () => { const raw = s.value, n = Number(raw); v[c.id] = (raw !== '' && !isNaN(n)) ? n : raw; render(); };
    } else if (c.type === 'button') {
      v[c.id] = 0;
      d.innerHTML = '<label>&nbsp;</label><button type="button" class="btn">' + c.label + '</button>';
      d.querySelector('button').onclick = () => { v[c.id]++; render(); };
    } else if (c.type === 'play') {
      v[c.id] = !!c.value;
      d.className = 'ct chk';
      d.innerHTML = '<label><input type="checkbox"' + (c.value ? ' checked' : '') + '><span>' + c.label + '</span></label>';
      const i = d.querySelector('input');
      i.onchange = () => { v[c.id] = i.checked; if (i.checked && !spec.animate) v.t = 0; kick(); };
    } else {
      v[c.id] = c.value;
      const dec = c.step != null && String(c.step).indexOf('.') >= 0 ? String(c.step).split('.')[1].length : 0;
      const fmt = c.fmt || (x => dec ? x.toFixed(dec) : String(x));
      d.innerHTML = '<label><span>' + c.label + '</span><span class="v">' + fmt(c.value) + (c.unit ? ' ' + c.unit : '') + '</span></label>' +
        '<input type="range" min="' + c.min + '" max="' + c.max + '" step="' + (c.step || (c.max - c.min) / 100) + '" value="' + c.value + '">';
      const i = d.querySelector('input'), lab = d.querySelector('.v');
      i.setAttribute('aria-valuetext', lab.textContent);
      i.oninput = () => { v[c.id] = parseFloat(i.value); lab.textContent = fmt(v[c.id]) + (c.unit ? ' ' + c.unit : ''); i.setAttribute('aria-valuetext', lab.textContent); render(); };
      c._fmt = fmt;
    }
    d.setAttribute('data-control', c.id);
    const input = d.querySelector('input,select');
    if (input && c.type !== 'button') {
      input.id = id + '-' + c.id;
      input.setAttribute('aria-label', c.label || 'Play');
      d.querySelector('label').setAttribute('for', input.id);
    }
    els[c.id] = d; (primary.has(c.id) ? ctl : secondary).appendChild(d);
  });
  if (!controls.some(c => primary.has(c.id))) ctl.style.display = 'none';

  /* ---- enlarge: the widget fills the window (useful on a phone turned sideways) ---- */
  canvas.style.setProperty('--war', (W / H).toFixed(4));
  const fbtn = host.querySelector('.wfull');
  function setFull(on) {
    host.classList.toggle('full', on); document.documentElement.classList.toggle('wfull-open', on);
    fbtn.textContent = on ? '\u2715' : '\u2922'; fbtn.setAttribute('aria-label', on ? 'Restore' : 'Enlarge');
    if (!on) host.scrollIntoView({ block: 'nearest' });
  }
  fbtn.onclick = () => setFull(!host.classList.contains('full'));
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && host.classList.contains('full')) setFull(false); });

  /* ---- step-through narration ---- */
  function setStep(i) {
    v.step = clamp(i, 0, steps.length - 1); v.stepT = 0;
    const s = steps[v.step], bar = host.querySelector('.wsteps');
    bar.querySelectorAll('.sdots button').forEach((b, k) => { b.className = k === v.step ? 'on' : k < v.step ? 'seen' : ''; });
    bar.querySelector('.sprev').disabled = v.step === 0;
    bar.querySelector('.snext').textContent = v.step === steps.length - 1 ? '\u21BA Start over' : 'Next \u25B6';
    bar.querySelector('.stext').innerHTML = '<span class="sn">Step ' + (v.step + 1) + ' of ' + steps.length +
      (s.title ? ' \u00b7 ' + s.title : '') + '</span>' + (s.text || '');
    if (global.renderMathInElement) global.renderMathInElement(bar.querySelector('.stext'), {
      delimiters: [{ left: '\\(', right: '\\)', display: false }], throwOnError: false });
  }
  if (steps) {
    const bar = host.querySelector('.wsteps'), dots = bar.querySelector('.sdots');
    steps.forEach((s, k) => {
      const b = document.createElement('button'); b.type = 'button'; b.title = s.title || ('Step ' + (k + 1));
      b.onclick = () => { setStep(k); render(); kick(); }; dots.appendChild(b);
    });
    bar.querySelector('.sprev').onclick = () => { setStep(v.step - 1); render(); kick(); };
    bar.querySelector('.snext').onclick = () => { setStep(v.step === steps.length - 1 ? 0 : v.step + 1); render(); kick(); };
    setStep(0);
  }

  /* ---- animation loop: runs only while on screen and not paused ---- */
  function tick(ts) {
    raf = 0;
    if (!live()) return;
    const dt = last ? Math.min(0.1, (ts - last) / 1000) : 0; last = ts;
    v.t += dt; v.stepT += dt;
    paint();
    raf = requestAnimationFrame(tick);
  }
  function kick() { if (!raf && live()) { last = 0; raf = requestAnimationFrame(tick); } }
  const pbtn = host.querySelector('.wpause');
  if (pbtn) {
    const lab = () => { pbtn.textContent = paused ? '\u25B6 play' : '\u275A\u275A pause'; };
    pbtn.onclick = () => { paused = !paused; lab(); kick(); }; lab();
  }

  const api = {
    canvas: canvas, W: W, H: H, el: host,
    readout(html) {
      if (details) details.hidden = !html;
      out.style.display = html ? '' : 'none';
      if (out._h !== html) { out.innerHTML = html || ''; out._h = html; }
    },
    summary(html) {
      summary.hidden = !html;
      if (summary._h !== html) { summary.innerHTML = html || ''; summary._h = html; }
    },
    plot(o) { return Plot(canvas, o); },
    image(rect, data, nx, ny, o) { return imagePanel(canvas, rect, data, nx, ny, o); },
    set(id2, val) {
      const c = controls.find(cc => cc.id === id2); if (!c) return;
      v[id2] = val;
      const inp = els[id2].querySelector('input,select');
      if (inp) { if (inp.type === 'checkbox') inp.checked = !!val; else inp.value = val; }
      const lab = els[id2].querySelector('.v');
      if (lab) {
        lab.textContent = (c._fmt ? c._fmt(val) : val) + (c.unit ? ' ' + c.unit : '');
        if (inp && inp.type === 'range') inp.setAttribute('aria-valuetext', lab.textContent);
      }
    },
    step(i) { if (steps) { setStep(i); render(); kick(); } },
  };
  /* Presets change real controls; manual adjustments clear the selected example naturally. */
  const presetButtons = presets.map(preset => {
    const button = document.createElement('button'); button.type = 'button';
    const label = document.createElement('span'); label.textContent = preset.label; button.appendChild(label);
    if (preset.description) {
      const note = document.createElement('small'); note.textContent = preset.description; button.appendChild(note);
    }
    const values = Object.entries(preset.values);
    button.onclick = () => { values.forEach(([key, value]) => api.set(key, value)); render(); kick(); };
    host.querySelector('.wpresets').appendChild(button);
    return { button, values };
  });
  function syncPresets() {
    presetButtons.forEach(p => p.button.setAttribute('aria-pressed', String(p.values.every(([key, value]) => v[key] === value))));
  }
  syncPresets();
  function paint() {
    painted = true; dirty = false;
    g.setTransform(canvas._dpr, 0, 0, canvas._dpr, 0, 0);
    g.clearRect(0, 0, W, H);
    g.fillStyle = TH().bg; g.fillRect(0, 0, W, H);
    try { spec.draw(g, v, api); }
    catch (e) { g.fillStyle = '#ff7b8a'; g.font = '13px monospace'; g.fillText('widget error: ' + e.message, 16, 26); console.error('[' + id + ']', e); }
  }
  function render() { syncPresets(); if (visible) paint(); else dirty = true; }
  host._cx = {
    render: render, v: v, api: api, spec: spec,
    visible(on) { visible = on; if (on) { if (!painted || dirty) paint(); kick(); } },
  };
  if (spec.onmouse) {
    const pos = e => { const r = canvas.getBoundingClientRect(); return [(e.clientX - r.left) * W / r.width, (e.clientY - r.top) * H / r.height]; };
    let down = false;
    canvas.style.cursor = 'crosshair';
    canvas.style.touchAction = spec.drag ? 'none' : 'pan-y';
    canvas.addEventListener('pointerdown', e => {
      down = true; if (canvas.setPointerCapture) { try { canvas.setPointerCapture(e.pointerId); } catch (err) {} }
      const p = pos(e); spec.onmouse(p[0], p[1], v, api, 'down'); render();
    });
    canvas.addEventListener('pointermove', e => { const p = pos(e); if (spec.onmouse(p[0], p[1], v, api, down ? 'drag' : 'move') !== false) render(); });
    const up = () => { down = false; };
    canvas.addEventListener('pointerup', up); canvas.addEventListener('pointercancel', up);
    canvas.addEventListener('pointerleave', () => { if (down) return; spec.onmouse(-1, -1, v, api, 'leave'); render(); });
  }
  if (VIS) VIS.observe(host); else { paint(); kick(); }
  return api;
}
function rerenderAll() { Object.keys(REG).forEach(id => { const h = document.getElementById(id); if (h && h._cx) h._cx.render(); }); }

/* ------------------------------------------------------------- physics --- */
const PH = {
  h: 6.62607015e-34, hbar: 1.054571817e-34, e: 1.602176634e-19,
  me: 9.1093837015e-31, c: 299792458, eps0: 8.8541878128e-12, kB: 1.380649e-23, NA: 6.02214076e23,
  m0c2: 510998.95,  /* electron rest energy, eV */
  /* relativistic electron wavelength in angstrom; V in volts */
  lambda(V) {
    const h = 6.62607015e-34, m = 9.1093837015e-31, e = 1.602176634e-19, c = 299792458;
    return h / Math.sqrt(2 * m * e * V * (1 + e * V / (2 * m * c * c))) * 1e10;
  },
  gamma(V) { return 1 + V / 510998.95; },
  beta(V) { const g = PH.gamma(V); return Math.sqrt(1 - 1 / (g * g)); },
  /* interaction parameter sigma, rad/(V.A); V in volts (Kirkland eq. 5.6) */
  sigma(V) {
    const lam = PH.lambda(V), m0c2 = 510998.95;
    return (2 * Math.PI / (lam * V)) * ((m0c2 + V) / (2 * m0c2 + V));
  },
  /* aberration function chi(k), radians. k in 1/A, lam in A, Cs in mm, df in A (underfocus > 0) */
  chi(k, lam, Cs_mm, df_A) {
    const Cs = Cs_mm * 1e7;
    return Math.PI * lam * k * k * (0.5 * Cs * lam * lam * k * k - df_A);
  },
  /* CTF with amplitude-contrast fraction w and extra phase shift (rad) */
  ctf(k, lam, Cs_mm, df_A, w, phase) {
    const x = PH.chi(k, lam, Cs_mm, df_A) - (phase || 0);
    return -Math.sin(x - Math.asin(clamp(w || 0, 0, 1)));
  },
};

global.CX = {
  plot: Plot, imagePanel: imagePanel, widget: widget, rerenderAll: rerenderAll, hidpi: hidpi,
  linspace: linspace, zeros: zeros, map: map, minmax: minmax, clamp: clamp, fmtSI: fmtSI, sup: sup,
  fft1: fft1, fft2: fft2, fftshift2: fftshift2, rng: rng, gaussian: gaussian, poisson: poisson,
  cmaps: CMAPS, getLUT: getLUT, theme: TH, cycle: CYCLE, PH: PH,
};
})(window);
