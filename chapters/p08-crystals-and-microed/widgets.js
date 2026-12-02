/* Primer P8 - Crystals, helices and MicroED: interactives.
   Each CX.widget(...) below fills the <div id="wp08-..."> of the same name in index.html.

   Colour roles, the same in every widget of this chapter:
     ac  (cyan)   the real-space lattice, the crystal, the beam
     ac2 (amber)  the motif, and whatever is being measured at this instant
     ac3 (green)  spots and data that have been collected
     ac4 (red)    what is lost or cannot be measured
     ac5 (violet) the surface that samples reciprocal space: mask, section plane, Ewald sphere */
(function () {
"use strict";
const S = CXS, P = CX.PH, TAU = S.TAU, DEG = Math.PI / 180;

/* ====================================================================== */
/* shared: motifs, stamping, small painters                               */
/* ====================================================================== */
const TRP = CXV.map('trpv1_overview');
const APIX = TRP ? TRP.apix : 1.635;       /* angstrom per voxel of the map */
const BOX = 64 * APIX;                     /* 104.6 angstrom: the box that holds one molecule */

/* background to 0, brightest pixel to 1 */
function clean(o) {
  const mm = CX.minmax(o), lo = mm[0] + 0.08 * (mm[1] - mm[0]);
  for (let i = 0; i < o.length; i++) o[i] = Math.max(0, (o[i] - lo) / (mm[1] - lo));
  return o;
}
/* true projection of the map along `axis`, box-averaged by the factor f */
function projBin(vol, axis, f) {
  const n = vol.n, m = n / f, p = vol.project(axis), o = new Float32Array(m * m);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[((y / f) | 0) * m + ((x / f) | 0)] += p[y * n + x];
  return clean(o);
}
/* an invented molecule with no symmetry at all: a head, a curved tail and a foot */
function shape(m) {
  const BL = [[0.37, 0.35, 0.125, 1], [0.56, 0.49, 0.075, 0.9], [0.66, 0.62, 0.065, 0.85], [0.65, 0.77, 0.055, 0.8], [0.23, 0.6, 0.05, 0.75]];
  const o = new Float32Array(m * m);
  for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
    let s = 0;
    BL.forEach(b => { const dx = (x + 0.5) / m - b[0], dy = (y + 0.5) / m - b[1]; s += b[3] * Math.exp(-(dx * dx + dy * dy) / (2 * b[2] * b[2])); });
    o[y * m + x] = s;
  }
  return clean(o);
}
const MOT = {
  shape: { m32: shape(32), m16: shape(16), label: 'an invented shape, 105 \u00c5 box' },
};
MOT.trpv1 = TRP ? { m32: projBin(TRP, 2, 2), m16: projBin(TRP, 2, 4), label: 'TRPV1 seen from above, 105 \u00c5 box', real: true } : MOT.shape;
const MOTOPT = [['trpv1', 'TRPV1 ion channel (real density)'], ['shape', 'An asymmetric test shape']];
const PROV = () => '<br><span class="k">' + CXV.provenance('trpv1_overview') + '</span>';

/* add one copy of the m x m motif to the N x N image, centred on (cx, cy), with sub-pixel placement */
function stamp(out, N, mot, m, cx, cy, wrap) {
  const x0 = cx - m / 2, y0 = cy - m / 2, ix = Math.floor(x0), iy = Math.floor(y0), fx = x0 - ix, fy = y0 - iy;
  const w = [(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy];
  for (let j = 0; j < m; j++) for (let i = 0; i < m; i++) {
    const val = mot[j * m + i]; if (val === 0) continue;
    for (let q = 0; q < 4; q++) {
      let X = ix + i + (q & 1), Y = iy + j + (q >> 1);
      if (wrap) { X = ((X % N) + N) % N; Y = ((Y % N) + N) % N; }
      else if (X < 0 || Y < 0 || X >= N || Y >= N) continue;
      out[Y * N + X] += val * w[q];
    }
  }
}
/* all lattice points i*a + j*b that fall in (or just outside) an N x N field, nearest the centre first */
function latticePoints(N, ax, ay, bx, by, pad) {
  const out = [];
  for (let i = -16; i <= 16; i++) for (let j = -16; j <= 16; j++) {
    const x = N / 2 + i * ax + j * bx, y = N / 2 + i * ay + j * by;
    if (x > -pad && y > -pad && x < N + pad && y < N + pad) out.push({ x: x, y: y, i: i, j: j, d: Math.hypot(x - N / 2, y - N / 2) });
  }
  return out.sort((p, q) => p.d - q.d);
}
/* centred amplitude of an FFT, cropped to the central C x C samples, scaled to the value a0 and shown to the power gamma
   (a compressive scale like a logarithm, but gentler, so that the weak ripples of a window function stay dark) */
function ampCrop(re, im, N, C, a0, gamma) {
  const o = new Float32Array(C * C), h = C / 2;
  for (let v = -h; v < h; v++) for (let u = -h; u < h; u++) {
    const k = ((v + N) % N) * N + ((u + N) % N);
    o[(v + h) * C + (u + h)] = Math.pow(Math.hypot(re[k], im[k]) / a0, gamma);
  }
  return o;
}
function corr(a, b) {
  let ma = 0, mb = 0; const n = a.length;
  for (let i = 0; i < n; i++) { ma += a[i]; mb += b[i]; }
  ma /= n; mb /= n;
  let sab = 0, saa = 0, sbb = 0;
  for (let i = 0; i < n; i++) { const x = a[i] - ma, y = b[i] - mb; sab += x * y; saa += x * x; sbb += y * y; }
  return sab / Math.sqrt(saa * sbb + 1e-30);
}
function offscreen(n) { const c = document.createElement('canvas'); c.width = n; c.height = n; return c; }
/* an n x n RGB image (Uint8ClampedArray, 3 per pixel) drawn into a square, with the frame of api.image */
function paintRGB(g, x, y, side, rgb, n, cv) {
  const cg = cv.getContext('2d'), im = cg.createImageData(n, n), d = im.data;
  for (let i = 0; i < n * n; i++) { d[4 * i] = rgb[3 * i]; d[4 * i + 1] = rgb[3 * i + 1]; d[4 * i + 2] = rgb[3 * i + 2]; d[4 * i + 3] = 255; }
  cg.putImageData(im, 0, 0);
  g.save(); g.imageSmoothingEnabled = true; g.drawImage(cv, x, y, side, side);
  g.strokeStyle = CX.theme().line; g.lineWidth = 1; g.strokeRect(x + 0.5, y + 0.5, side, side); g.restore();
}
/* hue (0..1), value (0..1) -> rgb, written into arr at position p */
function hsv(arr, p, h, val) {
  const s = 0.9, i = Math.floor(h * 6), f = h * 6 - i, a = val * (1 - s), b = val * (1 - f * s), c = val * (1 - (1 - f) * s);
  const q = [[val, c, a], [b, val, a], [a, val, c], [a, b, val], [c, a, val], [val, a, b]][((i % 6) + 6) % 6];
  arr[p] = q[0] * 255; arr[p + 1] = q[1] * 255; arr[p + 2] = q[2] * 255;
}
const titleAt = (g, str, x, y, T) => S.text(g, str, x, y, { align: 'center', baseline: 'top', size: 12.5, color: T.tx2 });
const noteAt = (g, str, x, y, T) => S.text(g, str, x, y, { align: 'center', baseline: 'bottom', size: 11, color: T.tx3 });

/* ====================================================================== */
/* 1. Build a crystal: motif * lattice                                    */
/* ====================================================================== */
(function () {
  const N = 256, PX = 2 * APIX, FIELD = N * PX;          /* 3.27 angstrom per pixel, 837 angstrom field */
  const LX = 276, LY = 78, LS = 222;                    /* lattice panel */
  let key = '', pts = [], img = null, kDone = -1;

  CX.widget('wp08-build', {
    primary: ['gam'],
    title: 'A crystal is one motif placed on every point of a lattice', animate: true,
    caption: 'Left: one molecule. Middle: a lattice, which is nothing but a list of positions set by two arrows, <b>a</b> and <b>b</b>. ' +
             'Right: the crystal you get by putting a copy of the molecule on every position. Step through, then change the arrows.',
    width: 880, height: 376,
    controls: [
      { id: 'mot', type: 'select', label: 'Motif', value: 'trpv1', options: MOTOPT },
      { id: 'a', label: 'Length of a', min: 100, max: 200, step: 5, value: 125, unit: '\u00c5' },
      { id: 'b', label: 'Length of b', min: 100, max: 200, step: 5, value: 140, unit: '\u00c5' },
      { id: 'gam', label: 'Angle between a and b', min: 60, max: 120, step: 1, value: 78, unit: '\u00b0' },
    ],
    steps: [
      { title: 'The motif', text: 'Start with <b>one molecule</b>. Here it is a real membrane protein seen from above the membrane, or, if you prefer, an invented shape with no symmetry. Crystallographers call the thing that repeats the <b>motif</b>.' },
      { title: 'The lattice', text: 'A <b>lattice</b> is a set of points, not a set of molecules. Start anywhere, take any whole number of steps along <b>a</b> and any whole number along <b>b</b>, and you land on a lattice point. Two lengths and one angle describe it completely. Move the sliders.' },
      { title: 'A copy on every point', text: 'Now place a copy of the motif on each lattice point. In the language of <a href="../p03-waves-and-fourier/index.html">chapter P3</a> this is a <b>convolution</b>: the motif is smeared out by the lattice, exactly as an image is smeared out by a blur, only here the &ldquo;blur&rdquo; is a set of sharp points.' },
      { title: 'The unit cell', text: 'The outlined parallelogram is one <b>unit cell</b>: the tile, with edges <b>a</b> and <b>b</b>, that fills the plane when it is repeated. Everything there is to know about this crystal is the contents of one tile plus the two arrows. That economy is what the rest of the chapter exploits.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), M = MOT[v.mot] || MOT.shape, gam = v.gam * DEG;
      const ax = v.a / PX, ay = 0, bx = v.b / PX * Math.cos(gam), by = -v.b / PX * Math.sin(gam);
      const k = [v.mot, v.a, v.b, v.gam].join('|');
      if (k !== key) { key = k; pts = latticePoints(N, ax, ay, bx, by, 14); kDone = -1; }
      const n = pts.length;
      const K = v.step < 2 ? 1 : v.step === 2 ? Math.max(1, Math.round(n * S.ease(v.stepT / 5))) : n;
      if (K !== kDone) { img = new Float32Array(N * N); for (let i = 0; i < K; i++) stamp(img, N, M.m32, 32, pts[i].x, pts[i].y); kDone = K; }
      const aM = v.step === 1 ? 0.55 : 1, aL = v.step === 0 ? 0.45 : 1, aC = v.step < 2 ? 0.6 : 1;

      /* motif */
      titleAt(g, 'The motif: one molecule', 121, 60, T);
      noteAt(g, M.label, 121, 316, T);
      g.save(); g.globalAlpha = aM;
      api.image([10, LY, LS, LS], M.m32, 32, 32, { vmin: 0, vmax: 1.05 });
      g.restore();
      S.text(g, '\u2217', 254, LY + LS / 2, { align: 'center', size: 26, bold: true, color: T.tx });
      S.text(g, '=', 520, LY + LS / 2, { align: 'center', size: 26, bold: true, color: T.tx });

      /* lattice */
      titleAt(g, 'The lattice: where the copies go', LX + LS / 2, 60, T);
      noteAt(g, 'same scale as the crystal on the right', LX + LS / 2, 316, T);
      g.save(); g.globalAlpha = aL;
      S.rrect(g, LX, LY, LS, LS, 0, { fill: T.pane, color: T.line });
      g.beginPath(); g.rect(LX, LY, LS, LS); g.clip();
      const ls = LS / N, c0 = [LX + LS / 2, LY + LS / 2];
      pts.forEach((p, i) => {
        const placed = v.step >= 2 && i < K;
        S.circle(g, LX + p.x * ls, LY + p.y * ls, placed ? 3.4 : 2.6, { fill: placed ? T.ac2 : T.ac, alpha: placed ? 1 : 0.85 });
      });
      if (v.step === 2 && K < n) { const p = pts[K - 1]; S.glow(g, LX + p.x * ls, LY + p.y * ls, 13, T.ac2, 0.9); }
      S.arrow(g, c0[0], c0[1], c0[0] + ax * ls, c0[1] + ay * ls, { color: T.ac, width: 2.4, head: 9 });
      S.arrow(g, c0[0], c0[1], c0[0] + bx * ls, c0[1] + by * ls, { color: T.ac, width: 2.4, head: 9 });
      S.text(g, 'a', c0[0] + ax * ls * 0.62, c0[1] + 13, { bold: true, size: 14, color: T.ac, align: 'center', box: true });
      S.text(g, 'b', c0[0] + bx * ls * 0.62 - 13 * Math.sin(gam), c0[1] + by * ls * 0.62 - 13 * Math.cos(gam), { bold: true, size: 14, color: T.ac, align: 'center', box: true });
      g.strokeStyle = T.tx2; g.lineWidth = 1.2; g.beginPath(); g.arc(c0[0], c0[1], 17, -gam, 0); g.stroke();
      S.text(g, v.gam + '\u00b0', c0[0] + 34 * Math.cos(gam / 2), c0[1] - 34 * Math.sin(gam / 2), { size: 11, color: T.tx2, align: 'center', box: true });
      g.restore();

      /* crystal */
      titleAt(g, v.step < 2 ? 'The crystal: one copy so far' : v.step === 2 ? 'Placing copy ' + K + ' of ' + n : 'The crystal, with one unit cell outlined', 707, 6, T);
      noteAt(g, 'field of view ' + (FIELD / 10).toFixed(0) + ' nm', 707, 370, T);
      g.save(); g.globalAlpha = aC;
      const c = api.image([542, 24, 330, 330], img, N, N, { vmin: 0, vmax: 1.05 });
      g.restore();
      if (v.step === 3) {
        const cs = c.side / N, o = [c.x + (N / 2 - (ax + bx) / 2) * cs, c.y + (N / 2 - (ay + by) / 2) * cs];
        const A = [ax * cs, ay * cs], B = [bx * cs, by * cs];
        S.path(g, [o, [o[0] + A[0], o[1] + A[1]], [o[0] + A[0] + B[0], o[1] + A[1] + B[1]], [o[0] + B[0], o[1] + B[1]]],
          { close: true, fill: S.rgba(T.ac, 0.14), color: T.ac, width: 2 });
        S.text(g, 'a', o[0] + A[0] / 2, o[1] + 12, { bold: true, size: 14, color: T.ac, align: 'center', box: true });
        S.text(g, 'b', o[0] + B[0] / 2 - 13 * Math.sin(gam), o[1] + B[1] / 2 - 13 * Math.cos(gam), { bold: true, size: 14, color: T.ac, align: 'center', box: true });
      }
      const area = v.a * v.b * Math.sin(gam);
      api.readout('<span class="k">a</span> <b>' + v.a + ' \u00c5</b> \u00b7 <span class="k">b</span> <b>' + v.b + ' \u00c5</b> \u00b7 <span class="k">angle</span> <b>' + v.gam +
        '\u00b0</b> \u00b7 <span class="k">area of one unit cell</span> <b>' + (area / 100).toFixed(0) + ' nm\u00b2</b> \u00b7 <span class="k">molecules per square micrometre</span> <b>' +
        (Math.round(1e8 / area / 100) * 100).toLocaleString('en-US') + '</b> \u00b7 <span class="k">copies in this picture</span> <b>' + n + '</b>' + (M.real ? PROV() : ''));
    },
  });
})();

/* ====================================================================== */
/* 2. The transform of a crystal is a lattice of spots                    */
/* ====================================================================== */
(function () {
  const N = 256, PX = 4 * APIX, C = 128, V = 128, LO = 0.14, HI = 1, GAM = 0.3;     /* 6.54 angstrom per pixel; panels show the central V pixels and C samples */
  const WIN = new Float32Array(N * N);                 /* a round crystal patch with a soft edge, inside a wide empty field so that each spot covers several samples */
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    const r = Math.hypot(x - 127.5, y - 127.5), r0 = 30, r1 = 63;
    WIN[y * N + x] = r < r0 ? 1 : r > r1 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (r - r0) / (r1 - r0)));
  }
  const motFT = {};
  function motifFT(name) {
    if (motFT[name]) return motFT[name];
    const re = new Float64Array(N * N), im = new Float64Array(N * N);
    stamp(re, N, MOT[name].m16, 16, N / 2, N / 2);
    CX.fft2(re, im, N);
    return (motFT[name] = ampCrop(re, im, N, C, Math.hypot(re[0], im[0]), GAM));
  }
  let key = '', cur = null;
  function compute(v) {
    const g = v.gam * DEG, ph = v.rot * DEG;
    const ax = v.a / PX * Math.cos(ph), ay = -v.a / PX * Math.sin(ph), bx = v.b / PX * Math.cos(ph + g), by = -v.b / PX * Math.sin(ph + g);
    const img = new Float32Array(N * N), view = new Float32Array(V * V), o0 = (N - V) / 2;
    latticePoints(N, ax, ay, bx, by, 14).forEach(p => { if (p.d < 78) stamp(img, N, MOT[v.mot].m16, 16, p.x, p.y); });
    for (let i = 0; i < img.length; i++) img[i] *= WIN[i];
    for (let y = 0; y < V; y++) for (let x = 0; x < V; x++) view[y * V + x] = img[(y + o0) * N + x + o0];
    const re = Float64Array.from(img), im = new Float64Array(N * N);
    CX.fft2(re, im, N);
    const det = ax * by - ay * bx;
    return { view: view, L: ampCrop(re, im, N, C, Math.hypot(re[0], im[0]), GAM), a: [ax, ay], b: [bx, by],
             as: [N * by / det, -N * bx / det], bs: [-N * ay / det, N * ax / det] };       /* reciprocal vectors, in FFT samples */
  }

  CX.widget('wp08-transform', {
    primary: ['a', 'rot'],
    title: 'A crystal and its transform', hint: 'drag the sliders',
    caption: 'Left: a round patch of crystal. Middle: its Fourier transform, computed from the left-hand picture. Right: the transform of a single molecule. ' +
             'Stretch the lattice and the spots move together; rotate it and they rotate with it. Compare the brightness of each spot with the matching point on the right. Transform brightness is normalised amplitude to the power 0.3, not a logarithm.',
    width: 880, height: 342,
    controls: [
      { id: 'a', label: 'Length of a', min: 100, max: 200, step: 5, value: 125, unit: '\u00c5' },
      { id: 'b', label: 'Length of b', min: 100, max: 200, step: 5, value: 140, unit: '\u00c5' },
      { id: 'gam', label: 'Angle between a and b', min: 60, max: 120, step: 1, value: 78, unit: '\u00b0' },
      { id: 'rot', label: 'Rotate the whole crystal', min: 0, max: 90, step: 1, value: 0, unit: '\u00b0' },
      { id: 'mot', type: 'select', label: 'Motif', value: 'trpv1', options: MOTOPT },
      { id: 'marks', type: 'check', label: 'Mark the lattice on the right-hand transform', value: true },
    ],
    draw(g, v, api) {
      const T = CX.theme(), k = [v.mot, v.a, v.b, v.gam, v.rot].join('|');
      if (k !== key) { key = k; cur = compute(v); }
      const p1 = api.image([6, 4, 284, 330], cur.view, V, V, { title: 'A patch of crystal (real space)', xlabel: 'field of view ' + (V * PX / 10).toFixed(0) + ' nm', vmin: 0, vmax: 1.05 });
      const p2 = api.image([298, 4, 284, 330], cur.L, C, C, { title: 'Its Fourier transform', xlabel: 'edge of the panel: 1/26 \u00c5', vmin: LO, vmax: HI });
      const p3 = api.image([590, 4, 284, 330], motifFT(v.mot), C, C, { title: 'Transform of one molecule alone', xlabel: v.marks ? 'rings: where the lattice lets it through' : 'smooth: there is no lattice here', vmin: LO, vmax: HI });
      /* real-space arrows */
      const s1 = p1.side / V, c1 = [p1.x + p1.side / 2, p1.y + p1.side / 2];
      [['a', cur.a], ['b', cur.b]].forEach(e => {
        const tx = c1[0] + e[1][0] * s1, ty = c1[1] + e[1][1] * s1, L = Math.hypot(e[1][0], e[1][1]);
        S.arrow(g, c1[0], c1[1], tx, ty, { color: T.ac, width: 2.4, head: 9 });
        S.text(g, e[0], tx + 12 * e[1][0] / L, ty + 12 * e[1][1] / L, { bold: true, size: 14, color: T.ac, align: 'center', box: true });
      });
      /* reciprocal vectors */
      const s2 = p2.side / C, c2 = [p2.x + (C / 2 + 0.5) * s2, p2.y + (C / 2 + 0.5) * s2];
      [['a*', cur.as], ['b*', cur.bs]].forEach(e => {
        const L = Math.hypot(e[1][0], e[1][1]), x = c2[0] + e[1][0] * s2, y = c2[1] + e[1][1] * s2;
        S.arrow(g, c2[0], c2[1], x, y, { color: T.ac3, width: 2, head: 8 });
        S.text(g, e[0], x + 15 * e[1][0] / L, y + 15 * e[1][1] / L, { bold: true, size: 13, color: T.ac3, align: 'center', box: true });
      });
      if (v.marks) {
        const c3 = [p3.x + (C / 2 + 0.5) * s2, p3.y + (C / 2 + 0.5) * s2];
        g.save(); g.beginPath(); g.rect(p3.x, p3.y, p3.side, p3.side); g.clip();
        g.strokeStyle = T.ac3; g.lineWidth = 1.2; g.globalAlpha = 0.9; g.beginPath();
        for (let h = -20; h <= 20; h++) for (let q = -20; q <= 20; q++) {
          const u = h * cur.as[0] + q * cur.bs[0], w = h * cur.as[1] + q * cur.bs[1];
          if (Math.abs(u) > C / 2 || Math.abs(w) > C / 2) continue;
          const x = c3[0] + u * s2, y = c3[1] + w * s2;
          g.moveTo(x + 5.5, y); g.arc(x, y, 5.5, 0, TAU);
        }
        g.stroke(); g.restore();
      }
      const sg = Math.sin(v.gam * DEG), da = v.a * sg, db = v.b * sg;
      api.readout('<span class="k">rows of molecules along b are</span> <b>' + da.toFixed(0) + ' \u00c5</b> <span class="k">apart, so the spots along a* are</span> <b>1/' + da.toFixed(0) +
        ' \u00c5\u207b\u00b9</b> <span class="k">apart</span> \u00b7 <span class="k">rows along a:</span> <b>' + db.toFixed(0) + ' \u00c5</b> \u2192 <b>1/' + db.toFixed(0) + ' \u00c5\u207b\u00b9</b> <span class="k">along b*</span>' +
        '<br>a* is at right angles to b, and b* to a. Wider spacing in the crystal, closer spots in the transform. Each spot is a small copy of the transform of the round outline of the patch, faint rings included: a bigger crystal gives sharper spots.' +
        (MOT[v.mot].real ? PROV() : ''));
    },
  });
})();

/* ====================================================================== */
/* 3. Averaging in Fourier space: mask the spots                          */
/* ====================================================================== */
(function () {
  const N = 256, NN = N * N, C = 128, Z = 64, PX = 4 * APIX;     /* 6.54 angstrom per pixel; transform shown to C samples, result enlarged to Z pixels */
  const A = [16, 0], B = [8, 16], AS = [16, -8], BS = [0, 16], CELLS = 256, LO = -1.6, HI = -0.05;
  /* distance of every FFT sample from the nearest reciprocal-lattice point */
  const DIST = new Float32Array(NN);
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    const u = x < N / 2 ? x : x - N, w = y < N / 2 ? y : y - N;
    const h0 = Math.round((u * A[0] + w * A[1]) / N), k0 = Math.round((u * B[0] + w * B[1]) / N);
    let best = 1e9;
    for (let h = h0 - 1; h <= h0 + 1; h++) for (let k = k0 - 1; k <= k0 + 1; k++)
      best = Math.min(best, Math.hypot(u - h * AS[0] - k * BS[0], w - h * AS[1] - k * BS[1]));
    DIST[y * N + x] = best;
  }
  const truths = {};
  function truth(mot, bend) {
    const k = mot + (bend ? 1 : 0); if (truths[k]) return truths[k];
    const img = new Float64Array(NN), M = MOT[mot].m16;
    for (let i = 0; i < 16; i++) for (let j = 0; j < 16; j++) {
      let x = 8 + i * A[0] + j * B[0], y = 8 + i * A[1] + j * B[1];
      if (bend) { const x0 = x; x += 2 * Math.sin(TAU * y / N); y += 2 * Math.sin(TAU * x0 / N + 1); }
      stamp(img, N, M, 16, x, y, true);
    }
    const phase = CXV.toPhase(img, 0.2, 0);
    const ideal = CXV.expose(phase, N, PX, { defocus: 0.75 });
    let sd = 0;
    for (let i = 0; i < NN; i++) { ideal[i] -= 1; sd += ideal[i] * ideal[i]; }
    sd = Math.sqrt(sd / NN);
    const re = Float64Array.from(ideal), im = new Float64Array(NN); CX.fft2(re, im, N);
    let amax = 0; for (let i = 0; i < NN; i++) amax = Math.max(amax, Math.hypot(re[i], im[i]));
    return (truths[k] = { img: ideal, phase: phase, sd: sd, amax: amax });
  }
  const zoom = img => { const o = new Float32Array(Z * Z), o0 = (N - Z) / 2; for (let y = 0; y < Z; y++) for (let x = 0; x < Z; x++) o[y * Z + x] = img[(y + o0) * N + x + o0]; return o; };
  let key = '', cur = null;
  function compute(v) {
    const t = truth(v.mot, v.bend), per = v.dose * PX * PX, sg = 1 / Math.sqrt(per);
    const noisy = CXV.expose(t.phase, N, PX, { defocus: 0.75, dose: v.dose, rng: CX.rng(977 + v.again * 131) });
    for (let i = 0; i < NN; i++) noisy[i] = noisy[i] / per - 1;
    const nr = Float64Array.from(noisy), ni = new Float64Array(NN);
    CX.fft2(nr, ni, N);
    const re = new Float64Array(NN), im = new Float64Array(NN), L = new Float32Array(C * C), Lm = new Float32Array(C * C);
    let kept = 0;
    for (let i = 0; i < NN; i++) {
      const fr = nr[i], fi = ni[i], inside = DIST[i] <= v.rad;
      const x = i % N, y = (i / N) | 0, u = x < N / 2 ? x : x - N, w = y < N / 2 ? y : y - N;
      if (u >= -C / 2 && u < C / 2 && w >= -C / 2 && w < C / 2) {
        const p = (w + C / 2) * C + u + C / 2;
        L[p] = Math.log10(Math.hypot(fr, fi) / t.amax + 1e-3); Lm[p] = inside ? L[p] : LO - 1;
      }
      if (inside) { re[i] = fr; im[i] = fi; kept++; }
    }
    CX.fft2(re, im, N, true);
    const lim = 2.6 * Math.sqrt(t.sd * t.sd + sg * sg);
    return { t: t, noisy: noisy, lim: lim, L: L, Lm: Lm, zf: zoom(re), zt: zoom(t.img), kept: kept / NN, c0: corr(noisy, t.img), c1: corr(re, t.img) };
  }
  const blank = (g, x, T, str) => {
    S.rrect(g, x, 24, 284, 284, 0, { fill: T.pane, color: T.line, dash: [4, 4] });
    S.text(g, str, x + 142, 166, { align: 'center', size: 12.5, color: T.tx3 });
  };

  CX.widget('wp08-filter', {
    primary: ['dose', 'again'],
    title: 'Averaging a noisy crystal in Fourier space',
    caption: 'A crystal of ' + CELLS + ' unit cells, recorded with heavy noise. Step through: the transform still shows spots, a mask keeps only small discs around them, ' +
             'and the inverse transform averages the image. Lower the dose to increase counting noise. The transform uses log amplitude. The weak-phase image includes the CTF at 300 kV, 0.75 µm underfocus and Cs = 2.7 mm; the model peak phase is 0.2 rad.',
    width: 880, height: 332,
    controls: [
      { id: 'dose', label: 'Electron dose', min: 0.1, max: 40, step: 0.1, value: 1, unit: 'e−/Å²' },
      { id: 'rad', label: 'Radius of the mask discs', min: 0.5, max: 6, step: 0.5, value: 1.5, unit: 'samples' },
      { id: 'bend', type: 'check', label: 'Bend the lattice a little (a real crystal)', value: false },
      { id: 'truth', type: 'check', label: 'Last panel: show the noise-free crystal instead', value: false },
      { id: 'mot', type: 'select', label: 'Motif', value: 'trpv1', options: MOTOPT },
      { id: 'again', type: 'button', label: 'New noise' },
    ],
    steps: [
      { title: 'A crystal buried in noise', text: 'This model crystal contains ' + CELLS + ' unit cells. The detector counts electrons with Poisson statistics. Reduce the dose until individual motifs are hard to see.' },
      { title: 'Its transform still has spots', text: 'Take the Fourier transform. The crystal repeats, so <b>all</b> of its signal lands on the points of the reciprocal lattice. The noise does not repeat, so it is spread evenly over every sample. A spot therefore stands far above the noise around it, even when the picture itself looks hopeless.' },
      { title: 'Keep only the spots', text: 'Set everything to zero except a small disc around each lattice point. Almost all of the signal survives, and almost all of the noise is thrown away. The readout says how much of the transform, and so how much of the noise, is kept.' },
      { title: 'Transform back', text: 'The inverse transform averages the repeating image. Compare it with the noise-free image, which has the same CTF: filtering reduces noise but does not undo the lens transfer.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), k = [v.mot, v.bend, v.dose, v.again, v.rad].join('|');
      if (k !== key) { key = k; cur = compute(v); }
      const p1 = api.image([6, 4, 284, 324], cur.noisy, N, N, { title: 'The recorded image', xlabel: CELLS + ' unit cells, each ' + BOX.toFixed(0) + ' \u00c5 wide', vmin: -cur.lim, vmax: cur.lim });
      if (v.step >= 3) {
        const zs = p1.side * Z / N;
        S.rrect(g, p1.x + (p1.side - zs) / 2, p1.y + (p1.side - zs) / 2, zs, zs, 0, { color: T.ac2, width: 1.6 });
        S.text(g, 'enlarged on the right', p1.x + p1.side / 2, p1.y + (p1.side - zs) / 2 - 10, { align: 'center', size: 11, color: T.ac2, box: true });
      }
      if (v.step < 1) blank(g, 298, T, 'its Fourier transform\n(next step)');
      else {
        const p = api.image([298, 4, 284, 324], v.step >= 2 ? cur.Lm : cur.L, C, C, { title: v.step >= 2 ? 'Transform, masked' : 'Fourier transform of the image (centre)',
          xlabel: v.step >= 2 ? 'violet discs: what is kept' : 'the spots carry the crystal; the haze is noise', vmin: LO, vmax: HI });
        if (v.step >= 2) {
          const s = p.side / C, rr = Math.max(2.4, v.rad * s + 1.5);
          g.save(); g.beginPath(); g.rect(p.x, p.y, p.side, p.side); g.clip();
          g.strokeStyle = T.ac5; g.lineWidth = 1; g.globalAlpha = 0.85; g.beginPath();
          for (let h = -5; h <= 5; h++) for (let q = -7; q <= 7; q++) {
            const u = h * AS[0] + q * BS[0], w = h * AS[1] + q * BS[1];
            if (Math.abs(u) > C / 2 || Math.abs(w) > C / 2) continue;
            const x = p.x + (u + C / 2 + 0.5) * s, y = p.y + (w + C / 2 + 0.5) * s;
            g.moveTo(x + rr, y); g.arc(x, y, rr, 0, TAU);
          }
          g.stroke(); g.restore();
        }
      }
      if (v.step < 3) blank(g, 590, T, v.step < 2 ? 'the result\n(step 4)' : 'the inverse transform\n(next step)');
      else if (v.truth) api.image([590, 4, 284, 324], cur.zt, Z, Z, { title: 'The noise-free crystal, enlarged', xlabel: 'what was hidden in the first panel' });
      else api.image([590, 4, 284, 324], cur.zf, Z, Z, { title: 'Transformed back, enlarged', xlabel: '16 of the ' + CELLS + ' cells; each is now an average' });
      const snr = (cur.t.sd * cur.t.sd * v.dose * PX * PX).toFixed(3);
      api.readout('<span class="k">dose</span> <b>' + v.dose + ' e−/Å²</b> · <span class="k">expected signal/noise power</span> <b>' + snr + '</b> · <span class="k">correlation with the noise-free image</span> <b>' + (cur.c0 * 100).toFixed(0) + ' %</b>' +
        (v.step >= 2 ? '<br><span class="k">the mask keeps</span> <b>' + (cur.kept * 100).toFixed(1) + ' %</b> <span class="k">of the transform, and with it that share of the noise</span>' +
          (v.step >= 3 ? ' \u00b7 <span class="k">resemblance after filtering</span> <b>' + (cur.c1 * 100).toFixed(0) + ' %</b>' : '') : '') +
        (v.bend ? '<br>The lattice is bent by up to 13 \u00c5 along each axis. The spots far from the centre smear out, so very small discs now cut away real detail. Correcting the bend first is called <b>unbending</b>.' : '') +
        (MOT[v.mot].real ? PROV() : ''));
    },
  });
})();

/* ====================================================================== */
/* 4. Imaging mode and diffraction mode, with a drifting crystal          */
/* ====================================================================== */
(function () {
  const N = 64, NN = N * N, PX = 4 * APIX, HOLD = 1.6, EXPO = 4.4, LO = -2.1;
  const base = new Float64Array(NN);
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) stamp(base, N, MOT.trpv1.m16, 16, 8 + i * 16 + j * 8, 8 + j * 16, true);
  let mean = 0; for (let i = 0; i < NN; i++) mean += base[i]; mean /= NN;
  const F0r = new Float64Array(NN), F0i = new Float64Array(NN);
  for (let i = 0; i < NN; i++) F0r[i] = base[i] - mean;
  CX.fft2(F0r, F0i, N);
  let amax = 0; for (let i = 0; i < NN; i++) amax = Math.max(amax, Math.hypot(F0r[i], F0i[i]));
  const bmm = CX.minmax(base), VMIN = bmm[0] - mean, VMAX = bmm[1] - mean;
  const phaseScale = 0.2 / bmm[1];
  /* the diffraction pattern: intensities only. It never changes, so it is computed once. */
  const DIFF = new Float32Array(NN);
  for (let i = 0; i < NN; i++) {
    const x = i % N, y = (i / N) | 0, p = ((y + N / 2) % N) * N + ((x + N / 2) % N);
    DIFF[p] = Math.log10(F0r[i] * F0r[i] + F0i[i] * F0i[i] + 1e-30) / 2 - Math.log10(amax);    /* log of the square, halved: same scale as the amplitudes */
  }
  const r1 = new Float64Array(NN), i1 = new Float64Array(NN), r2 = new Float64Array(NN), i2 = new Float64Array(NN);
  const now = new Float32Array(NN), rec = new Float32Array(NN), rgb = new Uint8ClampedArray(NN * 3), grey = new Float32Array(NN);
  let cv = null;
  const XS = [8, 226, 444, 662], W = 210;
  const transfer = new Float64Array(NN);
  let lastDefocus = null;
  function updateTransfer(df) {
    if (df === lastDefocus) return;
    lastDefocus = df;
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++)
      transfer[y * N + x] = CXV.ctf1(Math.hypot(x < N / 2 ? x : x - N, y < N / 2 ? y : y - N) / (N * PX), { defocus: df });
  }

  CX.widget('wp08-modes', {
    primary: ['drift'],
    presets: [
      { label: 'No drift', values: { drift: 0 } },
      { label: 'Drifting crystal', values: { drift: 28 } },
    ],
    title: 'The same crystal, recorded as an image and as a diffraction pattern', animate: true,
    caption: 'During one exposure the crystal drifts (red arrow). The <b>image</b> smears along the drift, and in its transform the spots in that direction fade. ' +
             'Defocus modulates image-spot amplitudes and flips their phases across CTF zeros; the diffraction pattern changes with neither defocus nor drift. Colour is phase, brightness is clipped log amplitude (with a 0.7 display power in colour); diffraction uses half-log intensity. Noise is omitted to isolate lens transfer and drift.',
    width: 880, height: 338,
    controls: [
      { id: 'df', label: 'Underfocus', min: 0.5, max: 6, step: 0.1, value: 2.5, unit: 'µm' },
      { id: 'drift', label: 'Drift during the exposure', min: 0, max: 60, step: 2, value: 28, unit: '\u00c5' },
      { id: 'dir', label: 'Direction of the drift', min: 0, max: 180, step: 5, value: 25, unit: '\u00b0' },
      { id: 'col', type: 'check', label: 'Colour the image transform by phase', value: true },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      updateTransfer(v.df);
      if (!cv) cv = offscreen(N);
      const u = (v.t % (EXPO + HOLD)), prog = Math.min(1, u / EXPO);
      const D = v.drift / PX * prog, ux = Math.cos(v.dir * DEG), uy = -Math.sin(v.dir * DEG);
      for (let y = 0; y < N; y++) {
        const ky = y < N / 2 ? y : y - N;
        for (let x = 0; x < N; x++) {
          const kx = x < N / 2 ? x : x - N, i = y * N + x, q = (kx * ux + ky * uy) / N;
          /* where the crystal is now: a pure phase ramp */
          let a = -TAU * q * D, c = Math.cos(a), s = Math.sin(a);
          r1[i] = F0r[i] * c - F0i[i] * s; i1[i] = F0r[i] * s + F0i[i] * c;
          /* the average of every position visited so far: the same ramp at half the shift, times a sinc */
          const h = Math.PI * q * D, sinc = Math.abs(h) < 1e-9 ? 1 : Math.sin(h) / h;
          a = -h; c = Math.cos(a) * sinc; s = Math.sin(a) * sinc;
          r2[i] = F0r[i] * c - F0i[i] * s; i2[i] = F0r[i] * s + F0i[i] * c;
          /* Recorded weak-phase contrast: 1 - 2 CTF * phase; DC background omitted. */
          r2[i] *= -2 * phaseScale * transfer[i]; i2[i] *= -2 * phaseScale * transfer[i];
          const p = ((y + N / 2) % N) * N + ((x + N / 2) % N), amp = Math.hypot(r2[i], i2[i]);
          const val = CX.clamp((Math.log10(amp / (2 * phaseScale * amax) + 1e-4) - LO) / (-LO), 0, 1);
          grey[p] = val;
          if (v.col) hsv(rgb, 3 * p, (Math.atan2(i2[i], r2[i]) / TAU + 1) % 1, Math.pow(val, 0.7));
        }
      }
      CX.fft2(r1, i1, N, true); CX.fft2(r2, i2, N, true);
      for (let i = 0; i < NN; i++) { now[i] = r1[i]; rec[i] = r2[i]; }

      /* headers */
      const head = (str, x0, x1, col) => {
        S.line(g, x0, 19, x1, 19, { color: col, width: 1.5 });
        S.text(g, str, (x0 + x1) / 2, 9, { align: 'center', size: 11, bold: true, color: col });
      };
      head('THE SAMPLE', XS[0], XS[0] + W, T.tx3);
      head('IMAGING MODE: THE DETECTOR SEES THE PICTURE', XS[1], XS[2] + W, T.ac);
      head('DIFFRACTION MODE', XS[3], XS[3] + W, T.ac3);
      const o = { vmin: VMIN, vmax: VMAX };
      const a = api.image([XS[0], 24, W, 248], now, N, N, Object.assign({ title: 'The crystal at this instant', xlabel: 'field of view ' + (N * PX / 10).toFixed(0) + ' nm' }, o));
      api.image([XS[1], 24, W, 248], rec, N, N, { title: 'Image recorded so far', xlabel: 'CTF and drift; mean background removed', vmin: -0.25, vmax: 0.25 });
      if (v.col) {
        titleAt(g, 'Transform of that image', XS[2] + W / 2, 26, T);
        paintRGB(g, XS[2], 44, W, rgb, N, cv);
        noteAt(g, 'amplitudes and phases', XS[2] + W / 2, 270, T);
      } else api.image([XS[2], 24, W, 248], grey, N, N, { title: 'Transform of that image', xlabel: 'amplitudes (phases not shown)', vmin: 0, vmax: 1 });
      const d = api.image([XS[3], 24, W, 248], DIFF, N, N, { title: 'Diffraction pattern so far', xlabel: 'intensities only: the phases are lost', vmin: LO, vmax: 0 });
      /* beam stop */
      const dc = [d.x + (N / 2 + 0.5) * d.side / N, d.y + (N / 2 + 0.5) * d.side / N];
      S.line(g, dc[0], dc[1], dc[0], d.y + d.side - 1, { color: T.tx3, width: 3, cap: 'butt' });
      S.circle(g, dc[0], dc[1], 6, { fill: T.tx3 });
      S.text(g, 'beam stop', dc[0] + 8, d.y + d.side - 11, { size: 11, color: T.tx2, box: true });
      /* drift arrow on the sample */
      if (v.drift > 0) {
        const L = Math.max(30, v.drift / PX * a.side / N), cx = a.x + a.side / 2, cy = a.y + a.side / 2;
        S.arrow(g, cx - ux * L / 2, cy - uy * L / 2, cx + ux * L / 2, cy + uy * L / 2, { color: T.ac4, width: 3, head: 10 });
        S.text(g, 'drift', cx + ux * (L / 2 + 18), cy + uy * (L / 2 + 14), { size: 12, bold: true, color: T.ac4, align: 'center', box: true });
      }
      /* exposure clock */
      S.text(g, 'exposure', XS[0], 302, { size: 11.5, color: T.tx2 });
      S.rrect(g, XS[0] + 58, 295, 318, 14, 4, { fill: T.pane, color: T.line });
      S.rrect(g, XS[0] + 58, 295, 318 * prog, 14, 4, { fill: prog < 1 ? T.ac : T.ac3 });
      S.text(g, prog < 1 ? Math.round(prog * 100) + ' %' : 'done', XS[0] + 58 + 324, 302, { size: 11.5, color: T.tx2 });
      /* phase legend */
      if (v.col) {
        const lx = XS[2] + 18, ly = 302;
        for (let k = 0; k < 24; k++) {
          const c = [0, 0, 0]; hsv(c, 0, k / 24, 1);
          g.strokeStyle = 'rgb(' + Math.round(c[0]) + ',' + Math.round(c[1]) + ',' + Math.round(c[2]) + ')'; g.lineWidth = 5;
          g.beginPath(); g.arc(lx, ly, 10, k / 24 * TAU - 0.02, (k + 1) / 24 * TAU + 0.02); g.stroke();
        }
        S.text(g, 'colour = phase, 0\u00b0 to 360\u00b0', lx + 22, ly, { size: 11.5, color: T.tx2 });
      }
      S.text(g, 'unchanged by drift', XS[3] + W / 2, 302, { size: 12, color: T.ac3, align: 'center', bold: true });
      api.readout('<span class="k">drift so far</span> <b>' + (v.drift * prog).toFixed(0) + ' \u00c5</b> of <b>' + v.drift + ' \u00c5</b> \u00b7 ' +
        (v.drift > 0 ? 'Uniform drift multiplies the image transform by a sinc envelope.' : 'No drift: the CTF still modifies the image.') +
        '<br>300 kV · Cs 2.7 mm · amplitude contrast 0.07 · underfocus <b>' + v.df + ' µm</b> · model peak phase 0.2 rad. Set drift to zero and vary defocus: spot colours reverse by 180° when the transfer changes sign. The larger defocus settings bring zeros into this coarse image; practical 2-D crystal imaging often uses 0.5–0.75 µm (Chan et al., chapter 11). Diffraction intensities need no image-CTF correction.' + PROV());
    },
  });
})();

/* ====================================================================== */
/* 5. Lattice lines, tilting and the missing cone                         */
/* ====================================================================== */
(function () {
  const n = 64, HM = 8, NZ = 256, RAD = 8.6, SP = 19, ASTAR = 1 / BOX;     /* lattice spacing = the box, 104.6 angstrom */
  const CX0 = 428, CY0 = 216, LXC = 122, LYC = 196, MW = 38;
  const sideView = TRP ? clean(Float32Array.from(TRP.project(1))) : null;  /* image[z][x]: the sheet seen edge-on */
  /* F(h, z*): Fourier series along x at h/a, continuous transform along z (zero-padded FFT) */
  const G = []; let gmax = 0;
  if (sideView) {
    const cr = [], ci = [];
    for (let h = 0; h <= HM; h++) { cr.push(new Float64Array(NZ)); ci.push(new Float64Array(NZ)); }
    const rr = new Float64Array(n), ri = new Float64Array(n);
    for (let z = 0; z < n; z++) {
      for (let x = 0; x < n; x++) { rr[x] = sideView[z * n + x]; ri[x] = 0; }
      CX.fft1(rr, ri);
      for (let h = 0; h <= HM; h++) { cr[h][z] = rr[h]; ci[h][z] = ri[h]; }
    }
    for (let h = 0; h <= HM; h++) {
      CX.fft1(cr[h], ci[h]);
      const a = new Float32Array(NZ);
      for (let q = 0; q < NZ; q++) { a[q] = Math.hypot(cr[h][q], ci[h][q]); if (h > 0 && a[q] > gmax) gmax = a[q]; }
      G.push(a);
    }
  }
  /* amplitude on lattice line h at height z (in units of a*), z positive towards the top of the picture */
  function amp(h, z) {
    let hh = h, zz = -z; if (hh < 0) { hh = -hh; zz = -zz; }
    const q = zz * 4, q0 = Math.floor(q), f = q - q0, i0 = ((q0 % NZ) + NZ) % NZ, i1 = (i0 + 1) % NZ;
    return Math.min(1.25, (G[hh][i0] * (1 - f) + G[hh][i1] * f) / gmax);
  }
  const visited = new Uint8Array(181); let cleared = 0, lastT = null;
  const tints = {};
  function tinted(color) {
    if (tints[color]) return tints[color];
    const c = offscreen(n), cg = c.getContext('2d'), im = cg.createImageData(n, n), col = S.rgb(color);
    for (let i = 0; i < n * n; i++) { im.data[4 * i] = col[0]; im.data[4 * i + 1] = col[1]; im.data[4 * i + 2] = col[2]; im.data[4 * i + 3] = 255 * CX.clamp(sideView[i] * 1.5, 0, 1); }
    cg.putImageData(im, 0, 0);
    return (tints[color] = c);
  }

  CX.widget('wp08-tilt', {
    primary: ['tilt', 'go', 'clear'],
    title: 'Tilting a flat crystal: lattice lines and the missing cone', hint: 'drag to tilt', drag: true,
    caption: 'Left: a 2-D crystal seen edge-on in the beam. Middle: its transform, also from the side. Because the sheet does not repeat periodically across its thickness, each spot is stretched into a continuous <b>lattice line</b> ' +
             '(drawn wider where the amplitude is larger). One image measures only the horizontal plane. Drag either picture to tilt the crystal and watch the plane cut each line at a new height.',
    width: 880, height: 424,
    controls: [
      { id: 'tilt', label: 'Tilt of the crystal', min: -75, max: 75, step: 1, value: 20, unit: '\u00b0' },
      { id: 'tmax', label: 'Highest tilt the stage allows', min: 30, max: 75, step: 5, value: 60, unit: '\u00b0' },
      { id: 'h', label: 'Lattice line plotted on the right', min: 1, max: 6, step: 1, value: 2, fmt: x => 'h = ' + x },
      { id: 'go', type: 'play', label: 'Collect crystals at every tilt' },
      { id: 'clear', type: 'button', label: 'Clear the collected points' },
    ],
    onmouse(x, y, v, api, kind) {
      if (kind !== 'down' && kind !== 'drag') return false;
      let th;
      if (x < 240) { const dx = x - LXC, dy = LYC - y; if (Math.hypot(dx, dy) < 12) return false; th = dx >= 0 ? Math.atan2(dy, dx) : Math.atan2(-dy, -dx); }
      else if (x < 616) { const dx = x - CX0, dy = CY0 - y; if (Math.hypot(dx, dy) < 12) return false; th = dy >= 0 ? Math.atan2(-dx, dy) : Math.atan2(dx, -dy); }
      else return false;
      api.set('tilt', CX.clamp(Math.round(th / DEG), -v.tmax, v.tmax));
      return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (!sideView) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (v.clear !== cleared) { cleared = v.clear; visited.fill(0); }
      if (v.go) {
        const u = (v.t % 12) / 12, tri = u < 0.5 ? 4 * u - 1 : 3 - 4 * u, nt = Math.round(v.tmax * tri);
        if (lastT !== null && Math.abs(nt - lastT) <= 5) for (let a = Math.min(nt, lastT); a <= Math.max(nt, lastT); a++) visited[a + 90] = 1;
        if (nt !== v.tilt) api.set('tilt', nt);
        lastT = nt;
      } else lastT = null;
      if (Math.abs(v.tilt) > v.tmax) api.set('tilt', v.tmax * Math.sign(v.tilt));
      visited[v.tilt + 90] = 1;
      const hs = CX.clamp(Math.round(v.h), 1, HM), th = v.tilt * DEG, c = Math.cos(th), s = Math.sin(th), tm = v.tmax * DEG;

      /* ---------- real space, edge-on ---------- */
      S.panel(g, 8, 8, 228, 408, {});
      S.text(g, 'Real space, from the side', LXC, 24, { align: 'center', size: 12.5, color: T.tx2 });
      [-44, 0, 44].forEach(dx => S.arrow(g, LXC + dx, 40, LXC + dx, 72, { color: T.ac, width: 2, head: 8 }));
      S.text(g, 'electron beam', LXC, 83, { align: 'center', size: 11, color: T.ac });
      const yd = 338;
      for (let i = -2; i <= 2; i++) S.line(g, LXC + i * MW * c, LYC - i * MW * s, LXC + i * MW * c, yd, { color: T.tx3, width: 1, dash: [2, 4], alpha: 0.8 });
      g.save(); g.translate(LXC, LYC); g.rotate(-th);
      S.rrect(g, -2.5 * MW - 4, -MW / 2 - 2, 5 * MW + 8, MW + 4, 5, { fill: S.rgba(T.tx3, 0.14), color: T.line });
      const im = tinted(T.ac2);
      for (let i = -2; i <= 2; i++) g.drawImage(im, i * MW - MW / 2, -MW / 2, MW, MW);
      g.restore();
      S.circle(g, LXC, LYC, 3, { fill: T.tx });
      S.line(g, 22, yd, 222, yd, { color: T.ac3, width: 3, cap: 'butt' });
      for (let i = -2; i <= 2; i++) S.circle(g, LXC + i * MW * c, yd, 3.2, { fill: T.ac2 });
      S.text(g, 'detector', 24, yd + 13, { size: 11, color: T.ac3 });
      S.text(g, 'spacing seen along the beam:\n' + BOX.toFixed(0) + ' \u00c5 \u00d7 cos ' + Math.abs(v.tilt) + '\u00b0 = ' + (BOX * c).toFixed(0) + ' \u00c5', LXC, 384, { align: 'center', size: 11.5, color: T.tx2 });
      S.text(g, 'a sheet with no repeat\nthrough its thickness', LXC, 316, { align: 'center', size: 11, color: T.tx3, box: true });

      /* ---------- reciprocal space, lab frame: the lattice lines turn with the crystal ---------- */
      S.panel(g, 244, 8, 368, 408, {});
      S.text(g, 'Its transform, from the side', CX0, 24, { align: 'center', size: 12.5, color: T.tx2 });
      const R2 = (x, z) => [CX0 + SP * (x * c - z * s), CY0 - SP * (x * s + z * c)];
      g.save(); g.beginPath(); g.rect(246, 36, 364, 378); g.clip();
      /* the missing cone: everything steeper than the highest tilt */
      [1, -1].forEach(sg => {
        const pts = [R2(0, 0)];
        for (let a = tm; a <= Math.PI - tm + 1e-6; a += (Math.PI - 2 * tm) / 16) pts.push(R2(RAD * Math.cos(a) * sg, RAD * Math.sin(a) * sg));
        S.path(g, pts, { close: true, fill: S.rgba(T.ac4, 0.16), color: T.ac4, width: 1, dash: [4, 3] });
      });
      S.circle(g, CX0, CY0, RAD * SP, { color: T.tx3, width: 1, dash: [3, 4] });
      /* lattice lines as rods whose width follows the amplitude */
      for (let h = -HM; h <= HM; h++) {
        const zl = Math.sqrt(RAD * RAD - h * h), L = [], Rt = [];
        for (let k = 0; k <= 60; k++) {
          const z = -zl + 2 * zl * k / 60, w = (0.5 + 6.5 * Math.sqrt(Math.min(1, amp(h, z)))) / SP;
          L.push(R2(h - w, z)); Rt.push(R2(h + w, z));
        }
        const sel = h === hs;
        S.path(g, L.concat(Rt.reverse()), { close: true, fill: S.rgba(sel ? T.ac : T.tx2, sel ? 0.7 : 0.42), color: null });
      }
      /* collected points */
      g.fillStyle = T.ac3; g.beginPath(); let nvis = 0;
      for (let a = -v.tmax; a <= v.tmax; a++) {
        if (!visited[a + 90]) continue; nvis++;
        const tn = Math.tan(a * DEG);
        for (let h = -HM; h <= HM; h++) {
          const z = -h * tn; if (h === 0 || h * h + z * z > RAD * RAD) continue;
          const p = R2(h, z); g.moveTo(p[0] + 2.1, p[1]); g.arc(p[0], p[1], 2.1, 0, TAU);
        }
      }
      g.fill();
      /* the plane one image measures: always at right angles to the beam */
      S.line(g, CX0 - RAD * SP - 8, CY0, CX0 + RAD * SP + 8, CY0, { color: T.ac5, width: 2.4 });
      for (let h = -HM; h <= HM; h++) {
        const x = h / c; if (h === 0 || Math.abs(x) > RAD) continue;
        S.glow(g, CX0 + SP * x, CY0, 8, T.ac2, 1); S.circle(g, CX0 + SP * x, CY0, 2.6, { fill: T.ac2 });
      }
      S.circle(g, CX0, CY0, 3.2, { fill: T.tx });
      const zt = R2(0, RAD + 0.75);
      S.text(g, 'z*', zt[0], zt[1], { align: 'center', size: 12, bold: true, color: T.tx2, box: true });
      const mc = R2(0, RAD * 0.66), mc2 = R2(0, -RAD * 0.66);
      S.text(g, 'missing\ncone', mc[0], mc[1], { align: 'center', size: 11.5, color: T.ac4, box: true });
      S.text(g, 'missing\ncone', mc2[0], mc2[1], { align: 'center', size: 11.5, color: T.ac4, box: true });
      g.restore();
      S.text(g, 'one image measures this plane', 254, CY0 - 20, { size: 11, color: T.ac5, box: true });
      S.text(g, 'lattice lines turn with the crystal', CX0, 404, { align: 'center', size: 11, color: T.tx3 });

      /* ---------- one lattice line, as it would be plotted ---------- */
      const zr = RAD * ASTAR, zs = [], ys = []; let ymax = 0;
      for (let k = 0; k <= 160; k++) { const z = -RAD + 2 * RAD * k / 160, a = amp(hs, z); zs.push(z * ASTAR); ys.push(a); if (a > ymax) ymax = a; }
      ymax *= 1.18;
      const p = api.plot({ rect: [616, 8, 260, 270], xlim: [-zr, zr], ylim: [0, ymax], xlabel: 'height on the line, z* (1/\u00c5)', ylabel: 'amplitude', title: 'Lattice line h = ' + hs,
        yticks: [], nxticks: 4, xfmt: x => x.toFixed(2), margin: { l: 30, r: 12, b: 44 } });
      const zc = Math.min(hs * Math.tan(tm), Math.sqrt(RAD * RAD - hs * hs)) * ASTAR;
      p.rect(zc, 0, zr - zc, ymax, { fill: T.ac4, alpha: 0.16 }); p.rect(-zr, 0, zr - zc, ymax, { fill: T.ac4, alpha: 0.16 });
      p.line(zs, ys, { color: T.tx3, width: 1.4, dash: [4, 3] });
      const px = [], py = [];
      for (let a = -v.tmax; a <= v.tmax; a++) {
        if (!visited[a + 90]) continue;
        const z = -hs * Math.tan(a * DEG); if (hs * hs + z * z > RAD * RAD) continue;
        px.push(z * ASTAR); py.push(amp(hs, z));
      }
      p.points(px, py, { color: T.ac3, size: 2.6 });
      const zn = -hs * Math.tan(th);
      if (hs * hs + zn * zn <= RAD * RAD) p.points([zn * ASTAR], [amp(hs, zn)], { color: T.ac2, size: 5 });
      S.line(g, 624, 292, 646, 292, { color: T.tx3, width: 1.4, dash: [4, 3] }); S.text(g, 'true profile', 651, 292, { size: 11, color: T.tx2 });
      S.circle(g, 730, 292, 3, { fill: T.ac3 }); S.text(g, 'measured', 738, 292, { size: 11, color: T.tx2 });
      S.circle(g, 806, 292, 4.5, { fill: T.ac2 }); S.text(g, 'this tilt', 815, 292, { size: 11, color: T.tx2 });
      S.text(g, 'Every crystal, at its own tilt, adds\none dot to every lattice line. A curve\nfitted through the dots gives the line.\nThe red stretches can never be\nreached: they lie in the missing cone.', 624, 356, { size: 11.5, color: T.tx2 });

      api.readout('<span class="k">tilt</span> <b>' + v.tilt + '\u00b0</b> \u00b7 <span class="k">this image cuts line h = ' + hs + ' at z*</span> <b>' + (zn * ASTAR).toFixed(3) + ' \u00c5\u207b\u00b9</b> \u00b7 <span class="k">tilts collected</span> <b>' + nvis +
        '</b><br><span class="k">with tilts up to \u00b1' + v.tmax + '\u00b0 the missing cone holds</span> <b>' + ((1 - Math.sin(tm)) * 100).toFixed(0) + ' %</b> <span class="k">of the three-dimensional transform; it looks larger here because the picture is a slice through its axis</span> ' +
        '(a single-axis tomogram tilted to \u00b1' + v.tmax + '\u00b0 misses <b>' + ((1 - v.tmax / 90) * 100).toFixed(0) + ' %</b>) \u00b7 the central line, h = 0, lies entirely inside the cone.' + PROV());
    },
  });
})();

/* ====================================================================== */
/* 6. A helix and its layer lines                                         */
/* ====================================================================== */
(function () {
  const N = 128, PX = 4, RAD = 44, NOSE = 16, FIELD = N * PX;        /* picture: N pixels of PX angstrom; helix radius, length of the knob */
  const LONG = 512, CW = 64, CH = 256, LO = 0.05, HI = 0.7;          /* the transform uses a segment LONG pixels long, and is shown to 1/16 per angstrom both ways */
  const AXX = 150, AYC = 196, SC = 0.66, ELEV = 13 * DEG;
  function blob(o, H, x, y, sg, w) {
    const x0 = Math.round(x), y0 = Math.round(y), R = Math.ceil(3 * sg);
    for (let j = y0 - R; j <= y0 + R; j++) { if (j < 0 || j >= H) continue;
      for (let i = x0 - R; i <= x0 + R; i++) { if (i < 0 || i >= N) continue;
        o[j * N + i] += w * Math.exp(-((i - x) * (i - x) + (j - y) * (j - y)) / (2 * sg * sg)); } }
  }
  /* true projection of the model in the left-hand drawing, seen at right angles to the axis; N wide, H tall */
  function project(rise, upt, phi0, H) {
    const o = new Float32Array(N * H), J = Math.ceil(H * PX / 2 / rise) + 2;
    for (let j = -J; j <= J; j++) {
      const ph = j * TAU / upt + phi0, y = H / 2 - j * rise / PX, cs = Math.cos(ph);
      blob(o, H, N / 2 + RAD * cs / PX, y, 1.55, 1); blob(o, H, N / 2 + (RAD + NOSE) * cs / PX, y, 1.05, 0.6);
    }
    return o;
  }
  let key = '', L = null;
  /* FFT of a long segment (N wide, LONG tall): rows first, then only the columns that are shown */
  function transform(rise, upt) {
    const pr = project(rise, upt, 0, LONG), fr = new Float64Array(N * LONG), fi = new Float64Array(N * LONG);
    const rr = new Float64Array(N), ri = new Float64Array(N), cr = new Float64Array(LONG), ci = new Float64Array(LONG), o = new Float32Array(CW * CH);
    for (let y = 0; y < LONG; y++) {
      const e = Math.min(y, LONG - 1 - y), w = e >= 60 ? 1 : 0.5 * (1 - Math.cos(Math.PI * e / 60));     /* fade the two cut ends of the segment */
      for (let x = 0; x < N; x++) { rr[x] = pr[y * N + x] * w; ri[x] = 0; }
      CX.fft1(rr, ri);
      for (let x = 0; x < N; x++) { fr[y * N + x] = rr[x]; fi[y * N + x] = ri[x]; }
    }
    let a0 = 1;
    for (let u = -CW / 2; u < CW / 2; u++) {
      const x = (u + N) % N;
      for (let y = 0; y < LONG; y++) { cr[y] = fr[y * N + x]; ci[y] = fi[y * N + x]; }
      CX.fft1(cr, ci);
      if (u === 0) a0 = Math.hypot(cr[0], ci[0]);
      for (let w = -CH / 2; w < CH / 2; w++) { const q = (w + LONG) % LONG; o[(w + CH / 2) * CW + u + CW / 2] = Math.hypot(cr[q], ci[q]); }
    }
    for (let i = 0; i < o.length; i++) o[i] = Math.pow(o[i] / a0, 0.4);
    return o;
  }

  CX.widget('wp08-helix', {
    primary: ['rise'],
    title: 'A helix, its projection and its layer lines', animate: true,
    caption: 'Left: an invented helical tube built from identical subunits; one subunit is amber. Middle: its ideal density projection, not a microscope exposure (no CTF or noise). ' +
             'Right: the transform of that projection, displayed as normalised amplitude to the power 0.4, not a logarithm. Change rise and subunits per turn to move the layer lines.',
    width: 880, height: 392,
    controls: [
      { id: 'rise', label: 'Rise per subunit', min: 16, max: 48, step: 1, value: 27, unit: '\u00c5' },
      { id: 'upt', label: 'Subunits per turn', min: 2, max: 12, step: 0.1, value: 4.6 },
    ],
    draw(g, v, api) {
      const T = CX.theme(), k = v.rise + '|' + v.upt;
      if (k !== key) { key = k; L = transform(v.rise, v.upt); }
      const pitch = v.rise * v.upt, phi0 = v.t * 0.45, se = Math.sin(ELEV), ce = Math.cos(ELEV);

      /* ---------- the model ---------- */
      S.panel(g, 8, 8, 284, 376, {});
      S.text(g, 'A helical tube, turning', AXX, 24, { align: 'center', size: 12.5, color: T.tx2 });
      S.line(g, AXX, 40, AXX, 378, { color: T.tx3, width: 1, dash: [3, 5], alpha: 0.7 });
      g.save(); g.beginPath(); g.rect(10, 36, 280, 346); g.clip();
      const J = Math.ceil(FIELD / 2 / v.rise) + 1, sub = [];
      const pos = (t, rad) => { const ph = t * TAU / v.upt + phi0, d = rad * Math.sin(ph); return [AXX + SC * rad * Math.cos(ph), AYC - SC * (t * v.rise * ce - d * se), d]; };
      /* the strand that joins successive subunits */
      const nst = Math.min(900, Math.ceil(2 * J * 12 / Math.max(1, v.upt / 4)));
      let prev = pos(-J, RAD);
      for (let i = 1; i <= nst; i++) {
        const q = pos(-J + 2 * J * i / nst, RAD);
        S.line(g, prev[0], prev[1], q[0], q[1], { color: T.ac, width: 1.2, alpha: 0.2 + 0.4 * (q[2] / RAD + 1) / 2 });
        prev = q;
      }
      for (let j = -J; j <= J; j++) { const a = pos(j, RAD), b = pos(j, RAD + NOSE); sub.push([a[2], a, b, j]); }
      sub.sort((p, q) => p[0] - q[0]);
      sub.forEach(e => {
        const f = (e[0] / RAD + 1) / 2, col = e[3] === 0 ? T.ac2 : T.ac;
        S.circle(g, e[2][0], e[2][1], 3.6, { fill: S.mix(T.pane, T.tx, 0.3 + 0.7 * f) });
        S.circle(g, e[1][0], e[1][1], 7.5, { fill: S.mix(T.pane, col, 0.3 + 0.7 * f), color: S.mix(T.pane, T.tx, 0.15 + 0.35 * f), width: 1 });
      });
      /* pitch and rise */
      const yP = SC * pitch * ce;
      if (yP < 320) {
        S.arrow(g, 76, AYC + yP / 2, 76, AYC - yP / 2, { color: T.tx2, width: 1.3, both: true, head: 7 });
        S.text(g, 'pitch\n' + pitch.toFixed(0) + ' \u00c5', 68, AYC, { align: 'right', size: 11.5, color: T.tx2 });
      } else S.text(g, 'one turn is\nlonger than\nthe picture', 16, AYC, { size: 11, color: T.tx3 });
      const yR = SC * v.rise * ce;
      S.line(g, 224, AYC, 236, AYC, { color: T.tx2, width: 1.3 }); S.line(g, 224, AYC - yR, 236, AYC - yR, { color: T.tx2, width: 1.3 });
      S.line(g, 230, AYC, 230, AYC - yR, { color: T.tx2, width: 1.3 });
      S.text(g, 'rise\n' + v.rise + ' \u00c5', 242, AYC - yR / 2, { size: 11.5, color: T.tx2 });
      g.restore();

      /* ---------- projection and transform ---------- */
      api.image([300, 26, 284, 340], project(v.rise, v.upt, phi0, N), N, N, { title: 'Ideal density projection', xlabel: 'a segment ' + (FIELD / 10).toFixed(0) + ' nm long' });
      const p = api.image([598, 26, 262, 340], L, CW, CH, { title: 'Fourier transform of the projection', xlabel: 'from a segment four times as long as shown', vmin: LO, vmax: HI });
      const s = p.side / CH, cy = p.y + (CH / 2 + 0.5) * s, dl = LONG * PX / pitch * s, dm = LONG * PX / v.rise * s;
      if (dl >= 9) for (let nn = -6; nn <= 6; nn++) {
        const y = cy - nn * dl; if (y < p.y + 6 || y > p.y + p.side - 6) continue;
        S.line(g, p.x + p.side + 1, y, p.x + p.side + 8, y, { color: T.ac3, width: 2, cap: 'butt' });
        if (dl >= 13 || nn % 2 === 0) S.text(g, String(Math.abs(nn)), p.x + p.side + 11, y, { size: 11, color: T.ac3 });
      }
      [1, -1].forEach(sg => {
        if (dl >= 9) for (let nn = -2; nn <= 2; nn++) {
          const y = cy - sg * dm - nn * dl; if (!nn || y < p.y + 4 || y > p.y + p.side - 4) continue;
          S.line(g, p.x - 6, y, p.x - 1, y, { color: T.ac2, width: 1.5, cap: 'butt' });
        }
        const y = cy - sg * dm; if (y < p.y + 8 || y > p.y + p.side - 8) return;
        S.line(g, p.x - 10, y, p.x - 1, y, { color: T.ac2, width: 2.5, cap: 'butt' });
        S.text(g, '1/rise', p.x + 5, y, { size: 11, color: T.ac2, box: true });
      });
      api.readout('<span class="k">rise</span> <b>' + v.rise + ' \u00c5</b> \u00b7 <span class="k">subunits per turn</span> <b>' + v.upt.toFixed(1) + '</b> \u00b7 <span class="k">twist per subunit</span> <b>' + (360 / v.upt).toFixed(1) +
        '\u00b0</b> \u00b7 <span class="k">pitch = rise \u00d7 subunits per turn</span> <b>' + pitch.toFixed(0) + ' \u00c5</b><br>' +
        '<span class="k">the main ladder of layer lines (green ticks) has rungs</span> <b>1/' + pitch.toFixed(0) + ' \u00c5\u207b\u00b9</b> <span class="k">apart: one over the pitch</span> \u00b7 <span class="k">the spot on the vertical axis (long amber tick) is at</span> <b>1/' + v.rise +
        ' \u00c5\u207b\u00b9</b><span class="k">: one over the rise</span><br>The same ladder appears again around the 1/rise spot (short amber ticks). With a whole number of subunits per turn the two ladders fall on top of each other. ' +
        'The axis of the helix is vertical in all three pictures; turning the helix changes the phases on the layer lines but not where they are.');
    },
  });
})();

/* ====================================================================== */
/* 7. MicroED: a rotating reciprocal lattice and the Ewald sphere         */
/* ====================================================================== */
(function () {
  const CELL = [16, 20, 26], KMAX = 1 / 3, BF = 18, SPEED = 10, HOLD = 2.2;      /* cell edges (angstrom), resolution limit, B factor, deg/s on screen */
  const SCX = 262, SCY = 232, SC = 450, AL = 27 * DEG, EL = 9 * DEG;             /* scene centre, pixels per 1/angstrom, viewing angles */
  const DXC = 705, DYC = 196, RD = 150;
  const RADS = { e300: { lam: P.lambda(300e3), name: '300 keV electrons' }, x1: { lam: 1.5406, name: 'Copper Kα1 X-rays' } };
  /* a small invented molecule: 18 equal atoms at fixed random places in the unit cell */
  const r = CX.rng(2024), ATOMS = [];
  for (let i = 0; i < 18; i++) ATOMS.push([r(), r(), r()]);
  /* orientation of the crystal at zero tilt: c* close to the rotation axis (x), then turned a little so that nothing is exactly aligned */
  function rot3(p, ax, ang) {
    const c = Math.cos(ang), s = Math.sin(ang), a = (ax + 1) % 3, b = (ax + 2) % 3, q = p.slice();
    q[a] = p[a] * c - p[b] * s; q[b] = p[a] * s + p[b] * c; return q;
  }
  const orient = p => rot3(rot3(rot3(p, 0, 17 * DEG), 1, 9 * DEG), 2, 6 * DEG);
  const AXS = [orient([0, 1 / CELL[0], 0]), orient([0, 0, 1 / CELL[1]]), orient([1 / CELL[2], 0, 0])];
  const PTS = [];
  for (let h = -6; h <= 6; h++) for (let k = -7; k <= 7; k++) for (let l = -9; l <= 9; l++) {
    if (!h && !k && !l) continue;
    const x = h * AXS[0][0] + k * AXS[1][0] + l * AXS[2][0], y = h * AXS[0][1] + k * AXS[1][1] + l * AXS[2][1], z = h * AXS[0][2] + k * AXS[1][2] + l * AXS[2][2];
    const k2 = x * x + y * y + z * z; if (k2 > KMAX * KMAX) continue;
    let fr = 0, fi = 0;
    ATOMS.forEach(a => { const ph = TAU * (h * a[0] + k * a[1] + l * a[2]); fr += Math.cos(ph); fi += Math.sin(ph); });
    PTS.push({ x: x, y: y, z: z, I: (fr * fr + fi * fi) * Math.exp(-BF * k2 / 2) });
  }
  let imax = 0; PTS.forEach(p => { if (p.I > imax) imax = p.I; });
  PTS.forEach(p => { p.I /= imax; p.rad = 2.5 + 7 * Math.pow(p.I, 0.35); });
  const NP = PTS.length;
  /* the stage angles at which each lattice point passes through the Ewald sphere */
  const crossCache = {};
  function crossings(name) {
    if (crossCache[name]) return crossCache[name];
    const K = 1 / RADS[name].lam, c1 = new Float32Array(NP).fill(999), c2 = new Float32Array(NP).fill(999), prev = new Float64Array(NP);
    for (let a = -73; a <= 73.001; a += 0.25) {
      const c = Math.cos(a * DEG), s = Math.sin(a * DEG);
      for (let i = 0; i < NP; i++) {
        const p = PTS[i], y = p.y * c - p.z * s, z = p.y * s + p.z * c, e = Math.sqrt(p.x * p.x + y * y + (z - K) * (z - K)) - K;
        if (a > -73 && (e > 0) !== (prev[i] > 0)) { const at = a - 0.25 * e / (e - prev[i]); if (c1[i] === 999) c1[i] = at; else if (c2[i] === 999) c2[i] = at; }
        prev[i] = e;
      }
    }
    return (crossCache[name] = [c1, c2]);
  }
  /* Integral of sinc²(pi x), odd about zero. Its total integral is 1.
     Tabulated once; the far-tail expression averages the tiny oscillations. */
  const STEP = 0.002, LIMIT = 64, integral = new Float64Array(LIMIT / STEP + 1);
  const sinc2 = x => Math.abs(x) < 1e-8 ? 1 : (Math.sin(Math.PI * x) / (Math.PI * x)) ** 2;
  for (let j = 1; j < integral.length; j++)
    integral[j] = integral[j - 1] + STEP * (sinc2((j - 1) * STEP) + sinc2(j * STEP)) / 2;
  function primitive(x) {
    const a = Math.abs(x), j = Math.floor(a / STEP), f = a / STEP - j;
    return Math.sign(x) * (a >= LIMIT ? 0.5 - 1 / (2 * Math.PI ** 2 * a) : integral[j] * (1 - f) + integral[j + 1] * f);
  }
  function excitation(p, angle, K) {
    const c = Math.cos(angle * DEG), s = Math.sin(angle * DEG);
    const y = p.y * c - p.z * s, z = p.y * s + p.z * c;
    /* Distance along the beam to the sphere, avoiding cancellation for electrons. */
    const q2 = p.x * p.x + y * y;
    return z - q2 / (K + Math.sqrt(K * K - q2));
  }
  function rocking(p, start, end, K, thickness) {
    let sum = 0, a = thickness * excitation(p, start, K);
    /* Eight linear pieces resolve curvature; the primitive resolves arbitrarily narrow peaks. */
    for (let j = 1; j <= 8; j++) {
      const b = thickness * excitation(p, start + (end - start) * j / 8, K);
      sum += Math.abs(b - a) < 1e-7 ? sinc2((a + b) / 2) : (primitive(b) - primitive(a)) / (b - a);
      a = b;
    }
    return Math.max(0, sum / 8);
  }
  let frameKey = '', counts = new Float64Array(NP);
  const curveX = Float64Array.from({ length: 401 }, (_, j) => -2 + j / 100), curveY = new Float64Array(401);
  let curveThickness = null;
  function frame(v, index, start, end, K) {
    const key = [v.rad, v.thick, v.rng, v.wedge, index].join('|');
    if (key === frameKey) return;
    frameKey = key;
    if (curveThickness !== v.thick) {
      curveThickness = v.thick;
      for (let j = 0; j < curveX.length; j++) curveY[j] = sinc2(v.thick * Math.sin(curveX[j] * DEG));
    }
    const random = CX.rng(2024 + index), dose = 0.01 * (end - start) / 0.5;
    for (let i = 0; i < NP; i++) {
      const weight = rocking(PTS[i], start, end, K, v.thick * 10);
      /* Invented absolute scale: 3000 counts at exact Bragg for a 300 nm
         crystal and 0.02 e-/A²; all relative intensities follow the model. */
      counts[i] = CX.poisson(random, 3000 * dose / 0.02 * (v.thick / 300) ** 2 * PTS[i].I * weight);
    }
  }
  /* lab coordinates -> screen: x is the rotation axis, z points up towards the gun */
  const ca = Math.cos(AL), sa = Math.sin(AL), ce = Math.cos(EL), se = Math.sin(EL);
  const view = (x, y, z) => { const d = x * ca - y * sa; return [SCX + SC * (y * ca + x * sa), SCY - SC * (z * ce + d * se), d]; };

  CX.widget('wp08-microed', {
    primary: ['wedge', 'thick'],
    title: 'MicroED: rotate the crystal, film the spots', animate: true,
    caption: 'The violet surface is the Ewald sphere. A finite crystal gives each reciprocal point a beam-direction rod with intensity sinc²(πst), where s is excitation error and t is beam-path thickness. ' +
             'Each camera frame integrates that shape over its rotation wedge. Thin crystals have broader rocking curves: try a narrow wedge and reduce thickness. Amber marks detected counts; green marks centres that have crossed the sphere. ' +
             'The orthogonal cell (' + CELL.join(' × ') + ' Å) and its 18 equal scatterers are an invented small molecule, not a measured peptide. The animation runs at ' + SPEED + '°/s; model exposures use 0.5°/s.',
    width: 880, height: 620,
    controls: [
      { id: 'rng', label: 'Rotation range of the sweep', min: 20, max: 140, step: 10, value: 100, fmt: x => '\u2212' + x / 2 + '\u00b0 to +' + x / 2 + '\u00b0' },
      { id: 'wedge', label: 'Rotation during one movie frame', min: 0.1, max: 3, step: 0.1, value: 0.4, unit: '°' },
      { id: 'thick', label: 'Crystal beam-path thickness', min: 100, max: 500, step: 25, value: 300, unit: 'nm' },
      { id: 'rad', type: 'select', label: 'Radiation', value: 'e300', options: [['e300', '300 keV electrons (wavelength 0.0197 \u00c5)'], ['x1', 'X-rays from a copper source (1.54 \u00c5), for comparison']] },
    ],
    draw(g, v, api) {
      const T = CX.theme(), R = RADS[v.rad] || RADS.e300, K = 1 / R.lam, cr = crossings(RADS[v.rad] ? v.rad : 'e300'), c1 = cr[0], c2 = cr[1];
      const half = v.rng / 2, sweep = v.rng / SPEED, u = v.t % (sweep + HOLD), done = u >= sweep;
      const index = Math.min(Math.ceil(v.rng / v.wedge) - 1, Math.floor(Math.min(u, sweep) * SPEED / v.wedge));
      const start = -half + index * v.wedge, end = Math.min(half, start + v.wedge), ang = (start + end) / 2;
      frame(v, index, start, end, K);
      const c = Math.cos(ang * DEG), s = Math.sin(ang * DEG);

      /* ---------- scene ---------- */
      S.panel(g, 8, 8, 516, 436, {});
      g.save(); g.beginPath(); g.rect(10, 10, 512, 432); g.clip();
      S.circle(g, SCX, SCY, KMAX * SC, { color: T.tx3, width: 1, dash: [3, 5], alpha: 0.7 });
      /* rotation axis */
      const xa = view(-0.9, 0, 0), xb = view(0.9, 0, 0);
      S.line(g, xa[0], xa[1], xb[0], xb[1], { color: T.tx2, width: 1.2, dash: [6, 4] });
      /* lattice points */
      const hot = []; let nGot = 0, nAll = 0;
      for (let i = 0; i < NP; i++) {
        const p = PTS[i], y = p.y * c - p.z * s, z = p.y * s + p.z * c, q = view(p.x, y, z), dep = 0.45 + 0.55 * (q[2] / KMAX + 1) / 2;
        const a1 = c1[i], a2 = c2[i];
        const on = counts[i] > 0;
        const got = (a1 >= -half && a1 <= ang) || (a2 >= -half && a2 <= ang);
        if ((a1 >= -half && a1 <= half) || (a2 >= -half && a2 <= half)) nAll++;
        if (got) nGot++;
        if (on) { hot.push([q, p, y, z, counts[i]]); continue; }
        g.globalAlpha = dep * (got ? 1 : 0.8); g.fillStyle = got ? T.ac3 : T.tx2;
        if (got) g.fillRect(q[0] - 1.6, q[1] - 1.6, 3.2, 3.2); else g.fillRect(q[0] - 1.2, q[1] - 1.2, 2.4, 2.4);
      }
      g.globalAlpha = 1;
      /* Ewald sphere: the cap of a sphere of radius 1/wavelength that passes through the origin */
      const RC = Math.min(1.1 * KMAX, 0.98 * K), cap = (rr, a) => view(rr * Math.sin(a), rr * Math.cos(a), K - Math.sqrt(K * K - rr * rr));
      const rim = []; for (let i = 0; i <= 48; i++) rim.push(cap(RC, i / 48 * TAU));
      S.path(g, rim, { close: true, fill: S.rgba(T.ac5, 0.13), color: T.ac5, width: 1.5 });
      [1 / 3, 2 / 3].forEach(f => { const ring = []; for (let i = 0; i <= 48; i++) ring.push(cap(RC * f, i / 48 * TAU)); S.path(g, ring, { color: T.ac5, width: 1, alpha: 0.4 }); });
      for (let m = 0; m < 6; m++) { const sp = []; for (let i = 0; i <= 8; i++) sp.push(cap(RC * i / 8, m / 6 * TAU)); S.path(g, sp, { color: T.ac5, width: 1, alpha: 0.4 }); }
      const prof = []; for (let i = -16; i <= 16; i++) prof.push(cap(Math.abs(RC * i / 16), i < 0 ? AL + Math.PI : AL));      /* the cap in profile */
      S.path(g, prof, { color: T.ac5, width: 2.6 });
      hot.forEach(e => { S.glow(g, e[0][0], e[0][1], e[1].rad + 3, T.ac2, 1); S.circle(g, e[0][0], e[0][1], 2, { fill: T.ac2 }); });
      /* beam */
      S.arrow(g, SCX, 22, SCX, SCY - 5, { color: T.ac, width: 2, head: 9 });
      S.circle(g, SCX, SCY, 3.4, { fill: T.tx });
      g.restore();
      S.text(g, 'beam', SCX + 9, 34, { size: 11.5, color: T.ac });
      S.text(g, 'rotation\naxis', xb[0] + 6, xb[1] - 2, { size: 11, color: T.tx2 });
      const lr = cap(RC, TAU * 0.27);
      S.callout(g, 'Ewald sphere, radius 1/\u03bb = ' + (K >= 10 ? K.toFixed(0) : K.toFixed(2)) + ' \u00c5\u207b\u00b9' + (K > 10 ? ':\nat this scale it is a plane' : ':\nvisibly curved'), lr[0], lr[1], 300, 398, { color: T.ac5, size: 11.5 });
      S.text(g, 'reciprocal lattice of the crystal,\nout to 3 \u00c5 (dashed circle)', 22, 400, { size: 11, color: T.tx3 });
      /* the crystal itself, seen along the rotation axis */
      S.rrect(g, 16, 16, 140, 102, 6, { fill: T.bg, color: T.line });
      S.arrow(g, 86, 21, 86, 40, { color: T.ac, width: 1.6, head: 7 });
      g.save(); g.translate(86, 56); g.rotate(-ang * DEG);
      S.rrect(g, -22, -6, 44, 12, 2, { fill: S.rgba(T.ac, 0.35), color: T.ac });
      S.line(g, -32, 7.5, 32, 7.5, { color: T.tx3, width: 2 });
      g.restore();
      S.text(g, 'the crystal on its grid,\nstage at ' + (ang >= 0 ? '+' : '\u2212') + Math.abs(ang).toFixed(0) + '\u00b0', 86, 101, { align: 'center', size: 11, color: T.tx2 });

      /* ---------- camera ---------- */
      S.text(g, 'One frame of the diffraction movie', DXC, 18, { align: 'center', size: 12.5, color: T.tx2 });
      S.rrect(g, DXC - 165, DYC - 165, 330, 330, 0, { fill: T.pane, color: T.line });
      g.save(); g.beginPath(); g.rect(DXC - 165, DYC - 165, 330, 330); g.clip();
      S.line(g, DXC - 165, DYC, DXC + 165, DYC, { color: T.tx3, width: 1, dash: [6, 4], alpha: 0.6 });
      S.circle(g, DXC, DYC, RD, { color: T.tx3, width: 1, dash: [3, 5], alpha: 0.7 });
      hot.forEach(e => {
        const p = e[1], f = 1 / (1 - R.lam * e[3]), x = DXC + SC * p.x * f, y = DYC - SC * e[2] * f;
        const radius = Math.min(9, 1 + Math.sqrt(e[4]) / 2);
        S.glow(g, x, y, radius, T.ac2, Math.min(1, 0.2 + e[4] / 30)); S.circle(g, x, y, Math.min(2.4, radius / 3), { fill: T.ac2 });
      });
      S.line(g, DXC, DYC, DXC, DYC + 165, { color: T.tx3, width: 3, cap: 'butt' });
      S.circle(g, DXC, DYC, 7, { fill: T.tx3 });
      g.restore();
      S.text(g, 'beam stop', DXC + 12, DYC + 154, { size: 11, color: T.tx3 });
      S.text(g, '3 \u00c5', DXC + 109, DYC - 115, { size: 11, color: T.tx3 });
      S.text(g, 'rotation axis', DXC - 160, DYC - 9, { size: 11, color: T.tx3 });
      /* how much of the lattice has been recorded */
      const fNow = nGot / NP, fEnd = nAll / NP, bx = DXC - 165, bw = 330, by = 398;
      S.text(g, 'Reflection centres crossing the sphere', bx, by - 12, { size: 11.5, color: T.tx2 });
      S.rrect(g, bx, by, bw, 14, 3, { fill: S.rgba(T.ac4, 0.25), color: T.line });
      S.rrect(g, bx, by, bw * fEnd, 14, 3, { fill: S.rgba(T.ac3, 0.28) });
      S.rrect(g, bx, by, bw * fNow, 14, 3, { fill: T.ac3 });
      S.text(g, (fNow * 100).toFixed(0) + ' % so far' + (done ? ': sweep finished' : ''), bx, by + 28, { size: 11.5, color: T.ac3 });
      S.text(g, ((1 - fEnd) * 100).toFixed(0) + ' % never cross the sphere', bx + bw, by + 28, { size: 11.5, color: T.ac4, align: 'right' });

      const plot = api.plot({ rect: [16, 452, 848, 164], xlim: [-2, 2], ylim: [0, 1.05],
        title: 'Example rocking curve: a 10 Å reflection, beam-path thickness ' + v.thick + ' nm',
        xlabel: 'rotation from the Bragg condition (°)', ylabel: 'relative intensity', yticks: [0, 0.5, 1] });
      plot.rect(-v.wedge / 2, 0, v.wedge, 1, { fill: T.ac5, alpha: 0.14 });
      plot.line(curveX, curveY, { color: T.ac2, width: 2 });
      api.readout('<span class="k">' + R.name + ':</span> wavelength <b>' + R.lam.toFixed(4) + ' \u00c5</b> \u00b7 <span class="k">stage</span> <b>' + ang.toFixed(0) + '\u00b0</b> \u00b7 <span class="k">spots in this frame</span> <b>' + hot.length +
        '</b> \u00b7 <span class="k">a sweep of ' + v.rng + '\u00b0 records</span> <b>' + (fEnd * 100).toFixed(0) + ' %</b> <span class="k">of the ' + NP + ' reflections to 3 \u00c5</span>' +
        '<br><b>Kinematical intensities (single scattering)</b>; ' +
        (v.rad === 'e300' ? 'Poisson electron counts at 0.01 e−/Å²/s × ' + ((end - start) / 0.5).toFixed(2) + ' s = <b>' + (0.01 * (end - start) / 0.5).toFixed(3) + ' e−/Å² per frame</b>.' : 'Poisson photon counts on the same illustrative numerical scale, not a calibrated X-ray exposure.') +
        ' Absolute electron-count scale is illustrative: the strongest reflection at exact Bragg gives 3000 expected counts at 300 nm and 0.02 e−/Å²; counts scale with thickness squared and the integrated rocking curve. Spot glyph radius uses square-root counts, capped for display. No detector background, damage, mosaicity or multiple scattering.' +
        '<br>The shaded band is one frame centred on the example peak. The first zeros have |s| = 1/t, so reducing thickness broadens excitation. Thickness here means path along the beam, held fixed during rotation; an actual tilted plate also changes path length. The small finite lattice need not have exactly rotation-range/180° completeness.');
    },
  });
})();

})();
