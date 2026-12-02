/* Primer P1 - Why electrons?: interactives.
   Each CX.widget(...) below fills the <div id="wp01-..."> of the same name in index.html.
   Colours mean the same thing in every widget of this chapter:
   T.ac electrons, T.ac2 the specimen and what it scatters, T.ac3 visible light,
   T.ac4 radiation damage, T.ac5 X-rays; neutral greys for everything else. */
(function () {
"use strict";
const S = CXS, P = CX.PH, TAU = S.TAU;

/* ---------------------------------------------------------------------- */
/* local helpers                                                          */
/* ---------------------------------------------------------------------- */
/* a length given in nanometres, printed in the unit a biologist would use */
function fmtLen(nm, sig) {
  const f = x => String(Number(x.toPrecision(sig || 2)));
  if (nm >= 0.9995e6) return f(nm / 1e6) + ' mm';
  if (nm >= 999.5) return f(nm / 1e3) + ' \u00b5m';
  if (nm >= 0.9995) return f(nm) + ' nm';
  if (nm >= 0.09995) return f(nm * 10) + ' \u00c5';
  return f(nm * 1000) + ' pm';
}
const commas = x => Math.round(x).toLocaleString('en-US');
/* word-wrapped text; returns the y below the last line */
function wrapText(g, str, x, y, maxW, o) {
  o = o || {}; const size = o.size || 12.5, lh = size * 1.42, lines = [];
  g.save(); g.font = (o.bold ? '600 ' : '') + size + 'px ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif';
  String(str).split('\n').forEach(par => {
    let line = '';
    par.split(' ').forEach(w => { const t = line ? line + ' ' + w : w; if (line && g.measureText(t).width > maxW) { lines.push(line); line = w; } else line = t; });
    lines.push(line);
  });
  g.restore();
  lines.forEach((s, i) => S.text(g, s, x, y + i * lh, Object.assign({ baseline: 'top' }, o)));
  return y + lines.length * lh;
}
/* true while the reader (or a reduced-motion setting) has paused the widget's animation */
function isPaused(api) {
  const b = api.el && api.el.querySelector ? api.el.querySelector('.wpause') : null;
  return !!(b && /play/.test(b.textContent || ''));
}
/* Bessel function J1 (rational approximation, Numerical Recipes); needed for the Airy pattern */
function besselJ1(x) {
  const ax = Math.abs(x);
  if (ax < 8) {
    const y = x * x;
    return x * (72362614232.0 + y * (-7895059235.0 + y * (242396853.1 + y * (-2972611.439 + y * (15704.48260 + y * (-30.16036606)))))) /
      (144725228442.0 + y * (2300535178.0 + y * (18583304.74 + y * (99447.43394 + y * (376.9991397 + y)))));
  }
  const z = 8 / ax, y = z * z, xx = ax - 2.356194491;
  const a1 = 1 + y * (0.183105e-2 + y * (-0.3516396496e-4 + y * (0.2457520174e-5 + y * (-0.240337019e-6))));
  const a2 = 0.04687499995 + y * (-0.2002690873e-3 + y * (0.8449199096e-5 + y * (-0.88228987e-6 + y * 0.105787412e-6)));
  const ans = Math.sqrt(0.636619772 / ax) * (Math.cos(xx) * a1 - z * Math.sin(xx) * a2);
  return x < 0 ? -ans : ans;
}
/* image of a point through a perfect lens with a round opening; first dark ring at x = 3.8317 */
const airy = x => { if (x < 1e-6) return 1; const a = 2 * besselJ1(x) / x; return a * a; };
/* a deposited map with its noisy solvent background removed, so projections from any direction are clean */
function cleaned(name, thr, rad) {
  const v = CXV.map(name); if (!v) return null;
  const n = v.n, h = (n - 1) / 2, d = new Float32Array(n * n * n);
  for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = (z * n + y) * n + x, r = Math.hypot(x - h, y - h, z - h), val = v.data[i] - thr;
    if (val > 0 && r < rad) d[i] = val * Math.min(1, (rad - r) / 3);
  }
  return new CXV.Volume(d, n, v.apix, v.meta);
}
function unit(a) { const mm = CX.minmax(a), o = new Float32Array(a.length), s = 1 / ((mm[1] - mm[0]) || 1); for (let i = 0; i < a.length; i++) o[i] = (a[i] - mm[0]) * s; return o; }
/* an off-screen picture of an n x n array. {ink: colour} paints density as ink on a transparent sheet,
   {invert: true} gives a grey picture with dense regions dark, as on a detector */
function bitmap(data, n, o) {
  o = o || {};
  const c = document.createElement('canvas'); c.width = c.height = n;
  const x = c.getContext('2d'), im = x.createImageData(n, n), u = unit(data), ink = o.ink ? S.rgb(o.ink) : null;
  for (let i = 0; i < n * n; i++) {
    const p = i * 4;
    if (ink) { im.data[p] = ink[0]; im.data[p + 1] = ink[1]; im.data[p + 2] = ink[2]; im.data[p + 3] = Math.round(255 * Math.min(1, u[i] * 1.2)); }
    else { const q = Math.round(255 * (o.invert ? 1 - u[i] : u[i])); im.data[p] = im.data[p + 1] = im.data[p + 2] = q; im.data[p + 3] = 255; }
  }
  x.putImageData(im, 0, 0);
  return c;
}

/* ====================================================================== */
/* 1. Powers of ten: from a cell to an atom                               */
/* ====================================================================== */
(function () {
  const VW = 880, VH = 330, OX = 440, OY = 165, FOV0 = 40000;          /* the view is FOV0 / 10^u nanometres wide */
  const TARGET = [0.125, 1.125, 2.3, 3.125, 3.9, 4.4];
  const CELL = { x: -1500, y: 600, a: 6000, b: 4500 }, NUC = { x: -3900, y: 900, r: 1900 };
  /* mitochondria: centre x, y, length, width (nm), angle */
  const MITO = [[-800, 300, 1300, 550, -0.4], [900, -260, 1000, 450, 0.5], [-600, -2300, 1500, 600, 0.2], [2300, 1500, 1400, 560, -0.9],
    [-4300, -2000, 1300, 520, 1.1], [1300, -2300, 1200, 500, -0.3], [-2500, 3600, 1500, 560, 0.1], [600, 3300, 1100, 480, 0.8], [3000, -700, 1200, 520, 1.3]];
  const inMito = (x, y, pad) => MITO.some(m => {
    const c = Math.cos(m[4]), s = Math.sin(m[4]), dx = x - m[0], dy = y - m[1], u = dx * c + dy * s, w = -dx * s + dy * c;
    return Math.hypot(Math.max(0, Math.abs(u) - (m[2] - m[3]) / 2), w) < m[3] / 2 + pad;
  });
  const rnd = CX.rng(21);
  const RIBO = [[25, -7, 0.5], [-52, 11, 2.6], [67, 15, 4.1]];           /* ribosomes: x, y (nm), orientation */
  for (let k = 0; k < 9000 && RIBO.length < 640; k++) {
    const x = (rnd() * 2 - 1) * 1850, y = (rnd() * 2 - 1) * 760, a = rnd() * TAU;
    if (Math.hypot(x, y) < 95 || inMito(x, y, 25)) continue;
    let ok = true;
    for (let i = 0; i < RIBO.length && ok; i++) if (Math.abs(RIBO[i][0] - x) < 36 && Math.hypot(RIBO[i][0] - x, RIBO[i][1] - y) < 36) ok = false;
    if (ok) RIBO.push([x, y, a]);
  }
  const NEAR = RIBO.filter(q => Math.abs(q[0]) < 275 && Math.abs(q[1]) < 125), CROWD = [];   /* other proteins near the centre */
  for (let k = 0; k < 7000 && CROWD.length < 430; k++) {
    const x = (rnd() * 2 - 1) * 245, y = (rnd() * 2 - 1) * 98, rr = 2 + rnd() * 2.6, a = rnd() * TAU, lobe = 0.55 + rnd() * 0.4;
    if (Math.hypot(x, y) < 6.5 + rr) continue;
    if (NEAR.some(q => Math.hypot(q[0] - x, q[1] - y) < 14 + rr)) continue;
    if (CROWD.some(q => Math.abs(q[0] - x) < 9 && Math.hypot(q[0] - x, q[1] - y) < q[2] + rr + 0.8)) continue;
    CROWD.push([x, y, rr, a, lobe]);
  }
  /* the protein in the middle: seven helices (end points in nm) and the loops joining them */
  const HEL = [[-1.15, 0, 1.15, 0], [-2.7, -1.25, 0.5, -1.45], [-0.3, -2.75, 2.5, -2.3], [2.0, -1.2, 2.95, 1.1], [-3.0, -0.3, -2.3, 2.0], [-1.5, 1.35, 1.5, 1.45], [-0.8, 2.75, 2.0, 2.6]];
  const LOOPS = [[2.0, 2.6, 1.5, 1.45], [-1.5, 1.35, -2.3, 2.0], [-3.0, -0.3, -2.7, -1.25], [0.5, -1.45, -0.3, -2.75], [2.5, -2.3, 2.0, -1.2], [2.95, 1.1, 1.15, 0]];
  /* backbone atoms of the central helix: an ideal alpha-helix, 3.6 residues and 5.4 angstrom per turn.
     Screen x runs along the helix axis; d is the depth towards the viewer (all in nm). */
  const ATOMS = [], HB = [];
  (function () {
    const D = Math.PI / 180, first = {};
    const A = (r, th, z, el) => { ATOMS.push({ x: z, y: r * Math.sin(th), d: r * Math.cos(th), el: el, nb: [] });   /* right-handed */ return ATOMS.length - 1; };
    const bond = (i, j) => { ATOMS[i].nb.push(j); ATOMS[j].nb.push(i); };
    for (let i = -8; i <= 8; i++) {
      const th = 100 * D * i, z = 0.15 * i;
      const n = A(0.16, th - 28 * D, z - 0.09, 'N'), ca = A(0.23, th, z, 'C'), c = A(0.17, th + 28 * D, z + 0.10, 'C'),
        o = A(0.19, th + 33 * D, z + 0.22, 'O'), cb = A(0.33, th - 20 * D, z + 0.06, 'R');
      bond(n, ca); bond(ca, c); bond(c, o); bond(ca, cb);
      if (i > -8) bond(first[i - 1] + 2, n);                              /* peptide bond to the previous residue */
      first[i] = n;
    }
    for (let i = -8; i <= 4; i++) HB.push([first[i] + 3, first[i + 4]]);   /* C=O of residue i to N-H of residue i+4 */
  })();
  const ORDER = ATOMS.map((a, i) => i).sort((i, j) => ATOMS[i].d - ATOMS[j].d);
  const RANK = []; ORDER.forEach((i, k) => { RANK[i] = k; });
  /* the bond and the hydrogen bond that carry a label: those nearest the viewer and the centre */
  let BOND_A = 0, HB_A = 0;
  (function () {
    let best = -1e9;
    ATOMS.forEach((a, i) => { if (a.el === 'N' && Math.abs(a.x) < 0.3) { const sc = a.d + ATOMS[i + 1].d; if (sc > best) { best = sc; BOND_A = i; } } });
    best = -1e9;
    HB.forEach((h, k) => { const p = ATOMS[h[0]], q = ATOMS[h[1]], mx = (p.x + q.x) / 2; if (Math.abs(mx) < 0.45) { const sc = p.d + q.d + (p.y + q.y); if (sc > best) { best = sc; HB_A = k; } } });
  })();

  /* the instruments: finest detail (nm), largest view they are used for (nm) */
  const TOOLS = [
    { name: 'Naked eye', lim: 1e5, max: 1e12, from: 1e6, col: 'tx2', note: 'to 0.1 mm' },
    { name: 'Light microscope', lim: 200, max: 1e12, from: 1e6, col: 'ac3', note: 'to 200 nm' },
    { name: 'Super-resolution', lim: 20, max: 1e5, from: 1e5, col: 'ac3', note: 'to about 20 nm' },
    { name: 'Electron microscope', lim: 0.1, max: 1e12, from: 1e6, col: 'ac', note: 'to about 1 \u00c5' },
    { name: 'X-ray crystallography', lim: 0.1, max: 45, from: 40, col: 'ac5', note: 'to about 1 \u00c5', pre: 'crystals only' },
  ];
  const MARKS = [[10000, 'cell'], [1000, 'mitochondrion'], [25, 'ribosome'], [7, 'protein'], [0.54, 'helix turn'], [0.15, 'bond']];
  const SX0 = 150, PPD = 88.75, SX = d => SX0 + (6 - Math.log10(d)) * PPD;

  let lastStep = -1, from = 0, anim = false, cache = null, cached = false, lastKey = '';

  function helix(g, h, s, col, alpha, lw) {
    const x1 = OX + h[0] * s, y1 = OY + h[1] * s, x2 = OX + h[2] * s, y2 = OY + h[3] * s, pitch = 0.54 * s;
    const coil = S.seg(pitch, 20, 40);                                   /* a rod from afar, a coil close up */
    if (coil < 1) S.line(g, x1, y1, x2, y2, { color: col, width: Math.max(1.6, 0.9 * s), alpha: alpha * (1 - 0.8 * coil) });
    if (coil <= 0) return;
    alpha *= coil;
    const L = Math.hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / L, uy = (y2 - y1) / L, R = 0.23 * s, w = lw || Math.max(2, 0.13 * s);
    const pad = R + w, ph0 = TAU * h[0] / 0.54;
    if (Math.max(x1, x2) < -pad || Math.min(x1, x2) > VW + pad || Math.max(y1, y2) < -pad || Math.min(y1, y2) > VH + pad) return;
    /* only the part on screen, in steps of a twenty-fourth of a turn; back strands first, then the front ones */
    const n = Math.ceil(L / Math.max(1.5, pitch / 24)), back = [], front = [];
    let rb = null, rf = null;
    for (let i = 0; i <= n; i++) {
      const t = L * i / n, bx = x1 + ux * t, by = y1 + uy * t;
      if (bx < -pad || bx > VW + pad || by < -pad || by > VH + pad) { rb = rf = null; continue; }
      const ph = ph0 + TAU * t / pitch, off = R * Math.sin(ph), q = [bx - uy * off, by + ux * off];   /* right-handed, like the atoms */
      if (!rb) back.push(rb = []);
      rb.push(q);
      if (Math.cos(ph) > -0.05) { if (!rf) front.push(rf = []); rf.push(q); } else rf = null;
    }
    back.forEach(r => S.path(g, r, { color: col, width: w * 0.8, alpha: alpha * 0.4 }));
    front.forEach(r => S.path(g, r, { color: col, width: w, alpha: alpha }));
  }

  /* the picture itself, for a view `fov` nanometres wide */
  function scene(g, T, fov) {
    const s = VW / fov;
    const X = x => OX + x * s, Y = y => OY + y * s;
    const vis = (x, y, r) => X(x) + r * s > 0 && X(x) - r * s < VW && Y(y) + r * s > 0 && Y(y) - r * s < VH;
    /* a label is shown while the thing it names has a sensible size on screen */
    const band = (px, lo, hi) => S.clamp01((px - lo) / (lo * 0.4)) * S.clamp01((hi - px) / (hi * 0.3));

    g.save(); g.beginPath(); g.rect(0, 0, VW, VH); g.clip();
    g.fillStyle = T.pane; g.fillRect(0, 0, VW, VH);
    /* cell and nucleus */
    const cyto = S.rgba(T.ac2, 0.09);
    if (CELL.a * s > 30000) { g.fillStyle = cyto; g.fillRect(0, 0, VW, VH); }
    else {
      g.beginPath(); g.ellipse(X(CELL.x), Y(CELL.y), CELL.a * s, CELL.b * s, 0, 0, TAU);
      g.fillStyle = cyto; g.fill(); g.strokeStyle = T.ac2; g.lineWidth = Math.max(1.5, 8 * s); g.stroke();
    }
    if (NUC.r * s < 30000 && vis(NUC.x, NUC.y, NUC.r)) {
      S.circle(g, X(NUC.x), Y(NUC.y), NUC.r * s, { fill: S.rgba(T.tx3, 0.3), color: T.tx2, width: Math.max(1.2, 30 * s) });
      S.circle(g, X(NUC.x + 500), Y(NUC.y - 300), 520 * s, { fill: S.rgba(T.tx3, 0.35) });
      S.text(g, 'nucleus', X(NUC.x), Y(NUC.y + 700), { align: 'center', size: 12, color: T.tx2, alpha: band(NUC.r * s, 34, 900) });
    }
    /* mitochondria */
    MITO.forEach(m => {
      if (!vis(m[0], m[1], m[2] / 2) || m[2] * s > 20000) return;
      const L = m[2] * s, W = m[3] * s;
      g.save(); g.translate(X(m[0]), Y(m[1])); g.rotate(m[4]);
      S.rrect(g, -L / 2, -W / 2, L, W, W / 2, { fill: S.rgba(T.ac2, 0.28), color: T.ac2, width: Math.max(1, 7 * s) });
      if (W > 9) {
        const inset = 28 * s;
        S.rrect(g, -L / 2 + inset, -W / 2 + inset, L - 2 * inset, W - 2 * inset, W / 2 - inset, { color: T.ac2, width: Math.max(0.8, 7 * s) });
        const nc = Math.round(m[2] / 150);
        for (let k = 1; k < nc; k++) {
          const x = -L / 2 + k * L / nc, sd = k % 2 ? 1 : -1;
          S.line(g, x, sd * (W / 2 - inset), x, -sd * W * 0.18, { color: T.ac2, width: Math.max(0.8, 14 * s), alpha: 0.75 });
        }
      }
      g.restore();
    });
    const m0 = MITO[0];
    S.text(g, 'mitochondrion,\nabout 1 \u00b5m long', CX.clamp(X(m0[0]), 90, VW - 90), CX.clamp(Y(m0[1]) + m0[3] * s * 0.75 + 12, 30, VH - 70), { align: 'center', size: 12, color: T.ac2, box: true, alpha: band(m0[2] * s, 70, 1500) });
    S.text(g, 'one cell, 12 \u00b5m across', X(CELL.x), Y(CELL.y - CELL.b) + 20, { align: 'center', size: 12, color: T.ac2, alpha: band(CELL.a * s, 60, 600) });
    /* ribosomes */
    const rp = 12.5 * s, ra = S.seg(fov, 3700, 3000);
    if (rp > 0.45 && ra > 0 && rp < 5) {                                 /* far away: dots */
      const r = Math.max(0.8, rp);
      g.save(); g.globalAlpha = 0.85 * ra; g.fillStyle = T.tx2;
      RIBO.forEach(q => {
        if (!vis(q[0], q[1], 16)) return;
        if (r < 1.6) g.fillRect(X(q[0]) - r, Y(q[1]) - r, 2 * r, 2 * r);
        else { g.beginPath(); g.arc(X(q[0]), Y(q[1]), r, 0, TAU); g.fill(); }
      });
      g.restore();
    } else if (rp >= 5) RIBO.forEach(q => {                              /* close up: a large and a small subunit */
      if (!vis(q[0], q[1], 16)) return;
      g.save(); g.translate(X(q[0]), Y(q[1])); g.rotate(q[2]);
      g.fillStyle = S.rgba(T.tx2, 0.5); g.strokeStyle = T.tx2; g.lineWidth = Math.max(1, 0.5 * s);
      g.beginPath(); g.ellipse(0.52 * rp, 0, 0.42 * rp, 0.68 * rp, 0, 0, TAU); g.fill(); g.stroke();
      g.beginPath(); g.arc(-0.2 * rp, 0, 0.8 * rp, 0, TAU); g.fill(); g.stroke();
      g.restore();
    });
    const r0 = RIBO[0];
    if (band(rp, 9, 420) > 0) S.callout(g, 'ribosome, 25 nm', X(r0[0]) + rp * 0.3, Y(r0[1]) - rp * 0.75, X(r0[0]) + rp * 0.3 + 40, Math.max(18, Y(r0[1]) - rp - 26), { color: T.tx, size: 12, alpha: band(rp, 9, 420) });
    /* the crowd of other proteins */
    const ca = S.seg(fov, 470, 380);
    if (ca > 0) {
      g.fillStyle = S.rgba(T.tx2, 0.3 * ca);
      CROWD.forEach(q => {
        if (!vis(q[0], q[1], 8)) return;
        const x = X(q[0]), y = Y(q[1]), r = q[2] * s;
        g.beginPath(); g.arc(x, y, r, 0, TAU); g.arc(x + r * 0.75 * Math.cos(q[3]), y + r * 0.75 * Math.sin(q[3]), r * q[4], 0, TAU); g.fill();
      });
    }
    /* the protein in the middle */
    const pr = 3.6 * s, at = S.seg(s, 200, 320);
    if (pr > 1.2) {
      if (pr < 480) S.circle(g, OX, OY, pr, { fill: S.rgba(T.ac2, pr < 6 ? 0.9 : 0.14), color: S.rgba(T.ac2, 0.55), width: 1.2 });
      else { g.fillStyle = S.rgba(T.ac2, 0.14); g.fillRect(0, 0, VW, VH); }      /* the protein fills the whole view */
      if (pr >= 6) {
        const lw = Math.max(1.2, 0.12 * s);
        LOOPS.forEach(l => {
          const xa = X(l[0]), ya = Y(l[1]), xb = X(l[2]), yb = Y(l[3]);
          if (Math.max(xa, xb) < -lw || Math.min(xa, xb) > VW + lw || Math.max(ya, yb) < -lw || Math.min(ya, yb) > VH + lw) return;
          S.line(g, xa, ya, xb, yb, { color: T.ac2, width: lw, alpha: 0.55 });
        });
        HEL.forEach((h, i) => helix(g, h, s, T.ac2, i === 0 ? 1 - 0.75 * at : 0.85));
      }
      if (band(pr, 8, 360) > 0) S.callout(g, 'one protein, 7 nm', OX - pr * 0.6, OY - pr * 0.8, OX - pr * 0.6 - 46, Math.max(18, OY - pr - 22), { color: T.ac2, size: 12, align: 'right', alpha: band(pr, 8, 360) });
    }
    const tp = 0.54 * s, ta = band(tp, 30, 330) * (1 - at);
    if (ta > 0) {
      const yb = OY + 0.42 * s + 8;
      S.arrow(g, X(-0.27), yb, X(0.27), yb, { color: T.tx, both: true, width: 1.4, alpha: ta });
      S.text(g, 'one turn: 5.4 \u00c5', OX, yb + 14, { align: 'center', size: 12, color: T.tx, box: true, alpha: ta });
    }
    /* atoms of the central helix */
    if (at > 0) {
      g.save(); g.globalAlpha = at;
      HB.forEach(b => { const a = ATOMS[b[0]], c = ATOMS[b[1]]; S.line(g, X(a.x), Y(a.y), X(c.x), Y(c.y), { color: T.tx2, width: 1.6, dash: [3, 5] }); });
      const colOf = { C: T.tx2, N: T.ac, O: T.ac4, R: T.tx3 };
      ORDER.forEach(i => {                                              /* sticks first, back to front, then the balls */
        const a = ATOMS[i];
        a.nb.forEach(j => { if (RANK[j] < RANK[i]) S.line(g, X(ATOMS[j].x), Y(ATOMS[j].y), X(a.x), Y(a.y), { color: S.mix(T.pane, T.tx2, 0.75), width: Math.max(2, 0.028 * s), cap: 'butt' }); });
      });
      ORDER.forEach(i => {
        const a = ATOMS[i], x = X(a.x), y = Y(a.y);
        if (x < -80 || x > VW + 80) return;
        const r = 0.045 * s * (1 + 0.7 * a.d), shade = 0.55 + 0.45 * (a.d + 0.33) / 0.66;
        S.circle(g, x, y, r, { fill: S.mix(T.pane, colOf[a.el], shade), color: T.pane, width: 1.2 });
        if (r > 10) S.text(g, a.el, x, y + 0.5, { align: 'center', size: Math.min(20, r * 0.95), bold: true, color: T.pane });
      });
      if (s > 420) {
        const a = ATOMS[BOND_A], b = ATOMS[BOND_A + 1], mx = (X(a.x) + X(b.x)) / 2, my = (Y(a.y) + Y(b.y)) / 2;
        S.callout(g, 'one bond: 1.5 \u00c5', mx, my, mx + 30, my - 58, { color: T.tx, size: 12 });
        const p = ATOMS[HB[HB_A][0]], q = ATOMS[HB[HB_A][1]], hx = (X(p.x) + X(q.x)) / 2, hy = (Y(p.y) + Y(q.y)) / 2;
        S.callout(g, 'hydrogen bond, 3 \u00c5:\nholds one turn to the next', hx, hy, hx - 34, hy + 66, { color: T.tx, size: 12, align: 'center' });
      }
      g.restore();
    }
    /* scale bar */
    const want = fov * 0.2, e10 = Math.pow(10, Math.floor(Math.log10(want))), mant = want / e10, bar = (mant >= 5 ? 5 : mant >= 2 ? 2 : 1) * e10;
    S.rrect(g, 14, VH - 44, bar * s + 20, 34, 5, { fill: S.rgba(T.bg, 0.86) });
    S.line(g, 24, VH - 18, 24 + bar * s, VH - 18, { color: T.tx, width: 3, cap: 'butt' });
    S.text(g, fmtLen(bar, 1), 24 + bar * s / 2, VH - 31, { align: 'center', size: 12.5, bold: true, color: T.tx });
    g.restore();
    g.strokeStyle = T.line; g.lineWidth = 1; g.strokeRect(0.5, 0.5, VW - 1, VH - 1);
  }

  CX.widget('wp01-scale', {
    primary: ['u'],
    title: 'From a cell to an atom', animate: true,
    caption: 'One continuous zoom, drawn to scale: each step magnifies the centre of the previous picture. The strip underneath shows ' +
             'which instruments are sharp enough for the current view. Step through, or drag the zoom slider yourself.',
    width: 880, height: 500,
    controls: [
      { id: 'u', label: 'Zoom', min: 0, max: 4.5, step: 0.005, value: 0.125, fmt: x => 'view ' + fmtLen(FOV0 / Math.pow(10, x)) + ' wide' },
    ],
    steps: [
      { title: 'A cell', text: 'An animal cell is roughly <b>10 to 20 \u00b5m</b> across, several times thinner than a hair and too small for the naked eye. A light microscope shows it easily: the outline, the nucleus, and the mitochondria as small specks.' },
      { title: 'Organelles', text: 'A mitochondrion is about <b>1 \u00b5m</b> long and half as wide. The finest detail a light microscope can separate is about 200 nm, so it shows a mitochondrion as a blurred sausage only a few resolution spots wide. The grey specks filling the cytoplasm are ribosomes, and light cannot separate them at all.' },
      { title: 'Ribosomes', text: 'A ribosome, the machine that builds proteins, is <b>25 nm</b> across: about a tenth of the finest detail a light microscope can separate. Between the ribosomes the cell is packed with smaller proteins. Super-resolution light microscopy can locate a labelled molecule to about 20 nm, but it shows where the label is, not the shape of the machine.' },
      { title: 'One protein', text: 'A typical protein is <b>5 to 10 nm</b> across, a chain of a few hundred amino acids folded into a compact shape. This one is a bundle of seven rods. To see how it works you need to see how the chain is folded, and for that you need detail well below a nanometre.' },
      { title: 'An \u03b1-helix', text: 'Each rod is an <b>\u03b1-helix</b>: the chain coiled like a spring, one turn every <b>5.4 \u00c5</b> (0.54 nm). At a resolution of about 8 \u00c5 helices appear as rods; near 4 \u00c5 the turns and the side chains that stick out from them begin to show.' },
      { title: 'Atoms', text: 'Bonded atoms sit about <b>1.2 to 1.5 \u00c5</b> apart (grey carbon, blue nitrogen, red oxygen; R marks where a side chain starts; hydrogens are not drawn). From the first picture to this one is a factor of almost 20 000. Of the instruments in the strip below, only two reach this far: X-ray crystallography, and electron microscopy.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (v.step !== lastStep) {
        lastStep = v.step; from = v.u; anim = from !== TARGET[v.step];
        if (anim && isPaused(api)) { api.set('u', TARGET[v.step]); anim = false; }
      }
      if (anim) {
        const q = S.ease(S.seg(v.stepT, 0, 1.8));
        api.set('u', Math.round(S.lerp(from, TARGET[v.step], q) * 1000) / 1000);
        if (q >= 1) anim = false;
      }
      /* The picture changes only with the zoom. While the zoom moves it is drawn afresh; once it has
         stopped, the finished picture is copied aside and simply pasted back on every later frame. */
      const fov = FOV0 / Math.pow(10, v.u), dpr = api.canvas._dpr || 1, key = v.u + '|' + dpr + '|' + T.pane + T.tx + T.tx2 + T.ac + T.ac2 + T.ac4;
      if (key === lastKey && cached) g.drawImage(cache, 0, 0, VW, VH);
      else {
        scene(g, T, fov);
        cached = false;
        if (key === lastKey) {
          const w = Math.round(VW * dpr), h = Math.round(VH * dpr);
          if (!cache) cache = document.createElement('canvas');
          if (cache.width !== w || cache.height !== h) { cache.width = w; cache.height = h; }
          cache.getContext('2d').drawImage(api.canvas, 0, 0, w, h, 0, 0, w, h);
          cached = true;
        }
        lastKey = key;
      }

      /* ---- which instrument reaches this scale ---- */
      const need = fov / 10, xa = SX(fov), xb = SX(need);
      S.rrect(g, xa, 336, xb - xa, 148, 4, { fill: S.rgba(T.ac2, 0.09), color: S.rgba(T.ac2, 0.7), width: 1 });
      S.text(g, 'this view', (xa + xb) / 2, 492, { align: 'center', size: 11, color: T.ac2 });
      S.line(g, SX0, 362, 860, 362, { color: T.tx3, width: 1.2 });
      [[1e6, '1 mm'], [1e5, '100 \u00b5m'], [1e4, '10 \u00b5m'], [1e3, '1 \u00b5m'], [100, '100 nm'], [10, '10 nm'], [1, '1 nm'], [0.1, '1 \u00c5'], [0.01, '10 pm']].forEach(d => {
        S.line(g, SX(d[0]), 362, SX(d[0]), 367, { color: T.tx3, width: 1.2 });
        S.text(g, d[1], SX(d[0]), 375, { align: d[0] === 0.01 ? 'right' : 'center', size: 11, color: T.tx3 });
      });
      MARKS.forEach(m => {
        S.line(g, SX(m[0]), 355, SX(m[0]), 362, { color: T.tx2, width: 1.4 });
        S.text(g, m[1], SX(m[0]), 346, { align: 'center', size: 11, color: T.tx2 });
      });
      S.text(g, 'size of detail', 142, 362, { align: 'right', size: 11, color: T.tx3 });
      const sharp = [];
      TOOLS.forEach((t, i) => {
        const y = 394 + i * 19, on = t.lim <= need * 1.0001 && fov <= t.max;
        if (on) sharp.push(t.name.toLowerCase());
        S.text(g, t.name, 142, y, { align: 'right', size: 11.5, color: on ? T.tx : T.tx3, bold: on });
        S.rrect(g, SX(t.from), y - 6, SX(t.lim) - SX(t.from), 12, 3, { fill: T[t.col], alpha: on ? 0.95 : 0.3 });
        S.text(g, t.note, SX(t.lim) + 7, y, { size: 11, color: on ? T.tx2 : T.tx3 });
        if (t.pre) S.text(g, t.pre, SX(t.from) - 7, y, { align: 'right', size: 11, color: T.tx3 });
      });
      api.readout('<span class="k">view</span> <b>' + fmtLen(fov) + '</b> wide \u00b7 <span class="k">zoom since the first step</span> <b>\u00d7' +
        commas(Number((30000 / fov).toPrecision(2))) + '</b> \u00b7 <span class="k">detail you need to tell apart here (a tenth of the view)</span> <b>' + fmtLen(need) +
        '</b><br><span class="k">sharp enough:</span> ' + (sharp.length ? '<b>' + sharp.join('</b>, <b>') + '</b>' : 'nothing') +
        (fov < 45 && fov > 3 ? ' \u00b7 X-ray crystallography sees this only if the molecule can be grown into a crystal' : ''));
    },
  });
})();

/* ====================================================================== */
/* 2. Resolution: two points, one lens                                    */
/* ====================================================================== */
(function () {
  const NP = 96, img = new Float32Array(NP * NP), XS = CX.linspace(-2, 2, 401);
  const A1 = new Float64Array(401), A2 = new Float64Array(401), SUM = new Float64Array(401);
  const vol = cleaned('apoferritin_overview', 55, 31), n = 64, BOX = vol ? n * vol.apix : 135;
  const proj = vol ? unit(vol.project(2)) : null, Fr = new Float64Array(n * n), Fi = new Float64Array(n * n);
  if (proj) { for (let i = 0; i < n * n; i++) Fr[i] = proj[i]; CX.fft2(Fr, Fi, n, false); }
  let ckey = '', imax = 1, dip = 0, mol = null;
  /* the ruler: 2 um on the left to 1 pm on the right */
  const RX0 = 30, RW = 820, LHI = Math.log10(2000), RX = d => RX0 + (LHI - Math.log10(d)) / (LHI + 3) * RW;

  function compute(lam, NA, d) {
    const dR = 0.61 * lam / NA, dRe = Math.max(dR, 0.06 * d), vs = 3.8317 / dRe;      /* first dark ring at radius dRe */
    let mx = 0;
    for (let j = 0; j < NP; j++) for (let i = 0; i < NP; i++) {
      const x = (i + 0.5 - NP / 2) * 4 * d / NP, y = (j + 0.5 - NP / 2) * 4 * d / NP;
      const q = airy(vs * Math.hypot(x + d / 2, y)) + airy(vs * Math.hypot(x - d / 2, y));
      img[j * NP + i] = q; if (q > mx) mx = q;
    }
    imax = mx;
    let pk = 0;
    for (let i = 0; i < 401; i++) {
      A1[i] = airy(vs * Math.abs(XS[i] + 0.5) * d); A2[i] = airy(vs * Math.abs(XS[i] - 0.5) * d);
      SUM[i] = A1[i] + A2[i]; if (SUM[i] > pk) pk = SUM[i];
    }
    for (let i = 0; i < 401; i++) { A1[i] /= pk; A2[i] /= pk; SUM[i] /= pk; }
    dip = 1 - SUM[200];
    /* the molecule: every point of it blurred by the same lens (transfer function of a round opening) */
    if (proj) {
      const kc = 2 * NA / (lam * 10), dk = 1 / BOX, re = new Float64Array(n * n), im = new Float64Array(n * n);
      for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
        const fx = x > n / 2 ? x - n : x, fy = y > n / 2 ? y - n : y, rho = Math.hypot(fx, fy) * dk / kc, p = y * n + x;
        const H = rho >= 1 ? 0 : (2 / Math.PI) * (Math.acos(rho) - rho * Math.sqrt(1 - rho * rho));
        re[p] = Fr[p] * H; im[p] = Fi[p] * H;
      }
      CX.fft2(re, im, n, true); mol = re;
    }
  }
  function kindOf(lam) {                       /* name of the radiation with this wavelength (nm) */
    if (lam >= 620) return ['red light', 'ac3'];
    if (lam >= 570) return ['yellow light', 'ac3'];
    if (lam >= 495) return ['green light', 'ac3'];
    if (lam >= 450) return ['blue light', 'ac3'];
    if (lam >= 400) return ['violet light', 'ac3'];
    if (lam >= 10) return ['ultraviolet', 'tx2'];
    if (lam >= 0.2) return ['soft X-rays', 'ac5'];
    if (lam >= 0.0087) return ['hard X-rays', 'ac5'];
    const pc = 1.23984 / lam, kv = Math.sqrt(pc * pc + 510.999 * 510.999) - 510.999;
    return ['electrons at ' + Math.round(kv / 5) * 5 + ' kV', 'ac'];
  }

  CX.widget('wp01-rayleigh', {
    title: 'Why can electrons reveal smaller details?', hint: 'Compare, then explore',
    caption: 'Compare visible light with electrons. Bring the two points closer together and see when they merge. This is an ideal-lens comparison, not a prediction of microscope resolution.',
    primary: ['sep'],
    presets: [
      { label: 'Visible light', description: 'Green light · wide lens', values: { lam: 2.74, na: 1.4 } },
      { label: 'Electrons', description: '300 kV · narrow lens', values: { lam: -2.706, na: 0.01 } },
    ],
    width: 880, height: 400,
    controls: [
      { id: 'lam', label: 'Wavelength', min: -2.706, max: 2.854, step: 0.002, value: 2.74, fmt: x => fmtLen(Math.pow(10, x), 3) },
      { id: 'na', type: 'select', label: 'Lens opening', value: 1.4, options: [[1.4, 'Wide: the best glass objective (NA 1.4)'], [0.01, 'Narrow: an electron lens (10 mrad, NA 0.01)']] },
      { id: 'sep', label: 'Distance between the two points', min: -1, max: 3, step: 0.01, value: 2, fmt: x => fmtLen(Math.pow(10, x)) },
      { id: 'detail', type: 'check', label: 'Show the brightness profile and scale', value: false },
    ],
    draw(g, v, api) {
      const T = CX.theme(), lam = Math.pow(10, v.lam), NA = v.na, d = Math.pow(10, v.sep), dR = 0.61 * lam / NA;
      const key = v.lam + '|' + NA + '|' + v.sep;
      if (key !== ckey) { compute(lam, NA, d); ckey = key; }
      const kind = kindOf(lam), state = d >= dR ? 2 : dip > 0.02 ? 1 : 0;
      const ratio = d / dR;
      api.readout('<span class="k">wavelength \u03bb</span> <b>' + fmtLen(lam, 3) + '</b> (' + kind[0] + ') \u00b7 <span class="k">opening NA</span> <b>' + NA +
        '</b> \u00b7 <span class="k">finest detail 0.61 \u03bb / NA</span> <b>' + fmtLen(dR) + '</b> \u00b7 <span class="k">your points are</span> <b>' +
        (ratio >= 100 ? commas(ratio) : ratio.toPrecision(2)) + '\u00d7</b> that far apart: ' +
        ['<b>merged</b>. No amount of magnification will separate them.', '<b>not resolved</b>, though the spot is no longer round.', '<b>resolved</b>.'][state] + '<br>' +
        (NA > 1 && lam < 10 ? 'No lens with so wide an opening exists at this wavelength: glass barely bends X-rays. X-ray crystallography reaches this detail without a lens, by computing the image from the diffraction of a crystal. '
          : NA < 1 && lam > 0.01 ? 'An opening as narrow as an electron lens costs a factor of 140 in resolution. Electrons can afford it: slide the wavelength all the way down. '
          : NA < 1 ? 'Even through an opening this narrow, the electron wavelength is short enough to separate atoms. ' : '') +
        'Spots have a minimum display width so they stay visible; the stated resolution uses the analytical limit. ' +
        '<span class="k">' + CXV.provenance('apoferritin_overview') + '</span>');
      api.summary('<strong>' + ['The two points merge.', 'Nearly there: the points still overlap.', 'Two distinct points.'][state] + '</strong> ' +
        '<span>Ideal-lens resolution: <b>' + fmtLen(dR) + '</b>. ' +
        (state === 2 ? 'Bring the points closer to find the limit.' : 'Magnifying this blur cannot recover the missing detail.') + '</span>');
      if (!v.detail) {
        api.image([18, 8, 404, 380], img, NP, NP, { cmap: 'magma', vmin: 0, vmax: imax,
          title: 'Can you separate these two points?', xlabel: fmtLen(d) + ' apart · view ' + fmtLen(4 * d) + ' wide' });
        if (mol) api.image([458, 8, 404, 380], mol, n, n, { cmap: 'gray', vmin: 0, vmax: 1,
          title: 'What happens to a protein?', xlabel: 'apoferritin · 12 nm across', scalebar: { frac: 50 / BOX, label: '5 nm' } });
        else S.text(g, 'Density map not loaded', 490, 180, { color: T.ac4 });
        return;
      }
      /* two points */
      api.image([8, 4, 268, 284], img, NP, NP, { cmap: 'magma', vmin: 0, vmax: imax, title: 'Two points ' + fmtLen(d) + ' apart',
        xlabel: 'this window is ' + fmtLen(4 * d) + ' wide' });
      /* brightness along the line through both */
      const p = api.plot({ rect: [278, 0, 322, 288], xlim: [-2, 2], ylim: [0, 1.42], xticks: [-2, -1, 0, 1, 2], yticks: [],
        xfmt: x => x === 0 ? '0' : (x < 0 ? '\u2212' : '') + fmtLen(Math.abs(x) * d), xlabel: 'position along the line through both points',
        ylabel: 'brightness', title: 'Brightness across the picture', margin: { l: 34, r: 12, b: 46 } });
      p.line(XS, A1, { color: T.ac2, width: 1.3, dash: [4, 3] }); p.line(XS, A2, { color: T.ac2, width: 1.3, dash: [4, 3] });
      p.line(XS, SUM, { color: T.tx, width: 2.4 });
      [-0.5, 0.5].forEach(x => S.line(g, p.X(x), p.y0, p.X(x), p.y0 - 9, { color: T.ac2, width: 2.5, cap: 'butt' }));
      S.text(g, ['one featureless glow', 'a single spot with a slight waist', 'two separate spots'][state], (p.x0 + p.x1) / 2, p.y1 + 13, { align: 'center', size: 12.5, bold: true, color: T.tx });
      if (dR / d <= 1.45 && dR / d > 0.07) {
        const y = p.Y(0.5);
        S.arrow(g, p.X(-0.5), y, p.X(-0.5 + dR / d), y, { color: T.ac2, width: 1.4, both: true, head: 6 });
        S.text(g, 'blur radius', p.X(-0.5 + dR / d / 2), y - 13, { align: 'center', size: 11, color: T.ac2 });
      }
      S.line(g, p.x0 + 10, p.y1 + 32, p.x0 + 30, p.y1 + 32, { color: T.ac2, width: 1.3, dash: [4, 3] });
      S.text(g, 'each point alone', p.x0 + 35, p.y1 + 32, { size: 11, color: T.tx2 });
      S.line(g, p.x0 + 142, p.y1 + 32, p.x0 + 162, p.y1 + 32, { color: T.tx, width: 2.4 });
      S.text(g, 'both together', p.x0 + 167, p.y1 + 32, { size: 11, color: T.tx2 });
      /* the protein */
      if (mol) api.image([604, 4, 268, 284], mol, n, n, { cmap: 'gray', vmin: 0, vmax: 1, title: 'A real protein through the same lens',
        xlabel: 'apoferritin, 12 nm across', scalebar: { frac: 50 / BOX, label: '5 nm' } });
      else S.text(g, 'density map not loaded', 620, 140, { color: T.ac4 });

      /* ---- the ruler ---- */
      const ay = 344, xr = RX(Math.max(dR, 0.001)), xl = RX(lam), xd = RX(d);
      if (dR < 2000) {
        const x0 = Math.max(RX0, xr);
        S.rrect(g, x0, ay - 13, RX0 + RW - x0, 26, 3, { fill: S.rgba(T.ac4, 0.16) });
      }
      [[400, 700, 'ac3', 'visible light'], [0.01, 10, 'ac5', 'X-rays'], [0.00197, 0.0086, 'ac', 'electrons, 20\u2013300 kV']].forEach(b => {
        S.rrect(g, RX(b[1]), ay - 5, RX(b[0]) - RX(b[1]), 5, 1, { fill: T[b[2]], alpha: 0.9 });
      });
      S.line(g, RX0, ay, RX0 + RW, ay, { color: T.tx3, width: 1.2 });
      [[1000, '1 \u00b5m'], [100, '100 nm'], [10, '10 nm'], [1, '1 nm'], [0.1, '1 \u00c5'], [0.01, '10 pm'], [0.001, '1 pm']].forEach(t => {
        S.line(g, RX(t[0]), ay, RX(t[0]), ay + 5, { color: T.tx3, width: 1.2 });
        S.text(g, t[1], RX(t[0]), ay + 14, { align: t[0] === 0.001 ? 'right' : 'center', size: 11, color: T.tx3 });
      });
      [[25, 'ribosome'], [5, 'protein'], [0.54, 'helix turn'], [0.15, 'C\u2013C bond']].forEach(t => {
        S.line(g, RX(t[0]), ay, RX(t[0]), ay + 20, { color: T.tx2, width: 1.2, dash: [2, 3] });
        S.text(g, t[1], RX(t[0]), ay + 29, { align: 'center', size: 11, color: T.tx2 });
      });
      const side = x => x < 150 ? 'left' : x > 730 ? 'right' : 'center';
      S.line(g, xl, 306, xl, ay, { color: T[kind[1]], width: 2 });
      S.text(g, 'wavelength ' + fmtLen(lam, 3) + ' (' + kind[0] + ')', xl + (side(xl) === 'left' ? -3 : side(xl) === 'right' ? 3 : 0), 300, { align: side(xl), size: 11.5, color: T[kind[1]], bold: true });
      if (dR >= 0.001 && dR <= 2000) {
        S.line(g, xr, 322, xr, ay + 13, { color: T.ac4, width: 2 });
        S.text(g, xr > 470 ? 'finest detail ' + fmtLen(dR) + ': blurred away beyond here \u2192' : 'finest detail ' + fmtLen(dR) + ': everything to the right is blurred away \u2192',
          xr + (xr > 470 ? 4 : -3), 316, { align: xr > 470 ? 'right' : 'left', size: 11.5, color: T.ac4, bold: true });
      } else S.text(g, dR > 2000 ? 'finest detail ' + fmtLen(dR) + ': off the scale to the left, everything here is blurred away' : 'finest detail ' + fmtLen(dR) + ': finer than anything on this scale', RX0 + (dR > 2000 ? 0 : RW), 316,
        { align: dR > 2000 ? 'left' : 'right', size: 11.5, color: T.ac4, bold: true });
      S.path(g, [[xd, ay + 1], [xd - 7, ay + 13], [xd + 7, ay + 13]], { close: true, fill: T.ac2, color: T.ac2 });
      S.line(g, xd, ay + 13, xd, 384, { color: T.ac2, width: 1.4 });
      S.text(g, 'your two points: ' + fmtLen(d) + ' apart', xd + (side(xd) === 'left' ? -4 : side(xd) === 'right' ? 4 : 0), 391, { align: side(xd), size: 11.5, color: T.ac2, bold: true, box: true });

    },
  });
})();

/* ====================================================================== */
/* 3. Four probes                                                         */
/* ====================================================================== */
(function () {
  /* nm: reciprocal macroscopic cross sections. X-rays: NIST XCOM, H2O, 8 keV,
     density 1 g/cm3. Neutrons: NIST bound-atom cross sections, natural H/O,
     2200 m/s; water number density 3.343e22 cm^-3. Independent-event illustration:
     ignores angular distributions, molecular interference and secondary transport.
     bg is Compton / incoherent scattering, not useful coherent scattering. */
  const PR = {
    light: { name: 'Visible light', many: 'photons of visible light', sub: 'green, 550 nm', col: 'ac3', lam: 550, el: null, dm: null, bg: null, absorb: true, lens: 'glass lenses', per: null, perTxt: 'sample-dependent',
      say: 'Easy to focus, but too long a wavelength to resolve a protein. Tissue scattering and absorption depend on composition; no universal mean free path or damage ratio is assigned here.' },
    xray: { name: 'X-rays', many: 'X-ray photons', sub: '1.55 \u00c5, 8 keV', col: 'ac5', lam: 0.15498, el: 1e7 / 0.3102, dm: 1e7 / 9.919, bg: 1e7 / 0.1440, absorb: true, lens: 'specialised X-ray optics', per: 8000 * 9.919 / 0.3102, perTxt: '\u2248 256 keV',
      say: 'Water at 8 keV: 32 photoabsorptions per coherent scattering event. The energy bar counts photon energy absorbed, not energy retained by one molecule; secondary electrons can escape. Compton scattering is shown as background.' },
    neut: { name: 'Neutrons', many: 'neutrons', sub: '1.8 \u00c5, 2200 m/s', col: 'tx2', lam: 0.1798, el: 1e7 / (0.03343 * (2 * 1.7568 + 4.232)), dm: 1e7 / (0.03343 * (2 * 0.3326 + 0.000190)), bg: 1e7 / (0.03343 * 2 * 80.26), absorb: true, lens: 'not a molecular imaging lens', per: 1300 * 2 * 0.3326 / (2 * 1.7568 + 4.232), perTxt: '\u2248 112 eV',
      say: 'Bound-atom water model: 0.086 captures and 20.7 incoherent events per coherent event. Energy bar: hydrogen-capture recoil only, assuming gamma rays escape. Henderson gives 160 eV (not keV) for typical protein including nitrogen reactions, a different composition.' },
    elec: { name: 'Electrons', many: 'electrons', sub: '300 keV, 1.97 pm', col: 'ac', lam: 0.00197, el: 575, dm: 350, bg: null, absorb: false, lens: 'magnetic coils', per: 39 * 575 / 350, perTxt: '\u2248 64 eV',
      say: 'The chapter 4 ice model counts total elastic scattering: 575/350 = 1.64 inelastic events per elastic event. At the mean loss of about 39 eV per inelastic event measured in amorphous ice, that is about 64 eV per elastic event, close to Henderson\u2019s carbon-based estimate of 60 eV.' },
  };
  const KEYS = ['light', 'xray', 'neut', 'elec'];
  const rr = CX.rng(31), EL = [];
  for (let i = 0; i < 64; i++) EL.push({ u: (i + 0.15 + 0.7 * rr()) / 64, off: rr(), r1: rr(), r2: rr(), r3: rr(), r4: rr(), r5: rr(), r6: rr() });
  const nEvents = (u, mean) => { let k = 0, p = Math.exp(-mean), c = p; while (u > c && k < 6) { k++; p *= mean / k; c += p; } return k; };
  const what = t => t < 30 ? 'a single layer of protein molecules' : t < 400 ? 'the ice film of a cryo-EM grid' : t < 3000 ? 'a bacterium' : t < 4e4 ? 'an animal cell' :
    t < 5e5 ? 'a protein crystal' : t < 3e6 ? 'a grain of sand' : 'a pea';
  const Y0 = 22, YA = 160, YB = 214, Y1 = 352;

  CX.widget('wp01-probes', {
    primary: ['pr'],
    title: 'Four ways to probe a molecule', animate: true,
    caption: 'An independent-event slab model, not ray tracing: deflection angles are schematic. X-rays and neutrons use water cross sections; electrons use the course ice model. ' +
             'Grey includes incoherent scattering, which is not structural signal. Visible light is compared qualitatively. The derivations and limitations are below.',
    width: 880, height: 440,
    controls: [
      { id: 'pr', type: 'select', label: 'Probe', value: 'elec', options: KEYS.map(k => [k, PR[k].name + ' (' + PR[k].sub + ')']) },
      { id: 'lt', label: 'Sample thickness', min: 1, max: 7, step: 0.02, value: 2, fmt: x => fmtLen(Math.pow(10, x)) },
    ],
    draw(g, v, api) {
      const T = CX.theme(), pr = PR[v.pr], t = Math.pow(10, v.lt), mEl = pr.el ? t / pr.el : 0, mDm = pr.dm ? t / pr.dm : 0, mBg = pr.bg ? t / pr.bg : 0, col = T[pr.col];
      S.panel(g, 10, 8, 414, 424, {});
      /* the slab */
      S.rrect(g, 24, YA, 386, YB - YA, 4, { fill: S.rgba(T.ac2, 0.2), color: T.ac2 });
      S.text(g, 'sample: ' + fmtLen(t) + ' thick', 34, (YA + YB) / 2 - 9, { size: 12.5, bold: true, color: T.ac2 });
      S.text(g, 'about as thick as ' + what(t), 34, (YA + YB) / 2 + 9, { size: 11.5, color: T.ac2 });
      S.text(g, pr.many + ' arrive', 34, 22, { size: 11.5, color: col });
      if (!pr.el) wrapText(g, 'No universal probabilities for tissue.\nChange probe to see a quantified model.', 40, 80, 350, { color: T.tx2, size: 13 });
      /* the particles */
      EL.forEach(e => {
        if (!pr.el) return;
        const y = Y0 + S.loop(v.t * 0.24 + e.off, 1) * (Y1 - Y0), x0 = 40 + e.u * 354;
        const nEl = nEvents(e.r1, mEl), nDm = nEvents(e.r2, mDm), nBg = nEvents(e.r6, mBg), ye = YA + 4 + e.r3 * (YB - YA - 8);
        if (y < ye || (!nEl && !nDm && !nBg)) { S.glow(g, x0, y, 5.5, col, 0.95); return; }
        if (nDm) {
          const age = (y - ye) / 80;
          if (age < 1) { S.glow(g, x0, ye, 7 + 13 * age, T.ac4, 1 - age); S.circle(g, x0, ye, 2, { fill: T.ac4, alpha: 1 - age }); }
          if (pr.absorb) return;                                           /* photon or neutron absorbed */
        }
        const a = (e.r4 < 0.5 ? -1 : 1) * (0.16 + 0.5 * e.r5);
        let x = x0 + (nEl || nBg ? (y - ye) * Math.tan(a) : 0);
        if (nEl >= 2) { const y2 = ye + (YB + 6 - ye) * 0.8; if (y > y2) x = x0 + (y2 - ye) * Math.tan(a) - (y - y2) * Math.tan(a * 0.8); }
        S.glow(g, x, y, 5.5, nDm ? T.ac4 : nBg || nEl >= 2 ? T.tx3 : T.ac2, 0.95);
      });
      /* legend and the exact fractions */
      const p0 = Math.exp(-mEl - mDm - mBg), pSig = mEl * p0, pDm = 1 - Math.exp(-mDm), pMul = 1 - p0 - pSig - pDm;
      const leg = [[col, 'passed straight through', 24, 368], [T.ac2, 'one coherent event', 232, 368],
        [T.ac4, pr.absorb ? 'absorbed / captured' : 'lost energy: damage', 24, 386], [T.tx3, 'other / multiple scattering', 232, 386]];
      leg.forEach(l => { S.circle(g, l[2] + 4, l[3], 4, { fill: l[0] }); S.text(g, l[1], l[2] + 13, l[3], { size: 11, color: T.tx2 }); });
      let bx = 24; const BW = 386;
      if (pr.el) [[p0, col, 0.55], [pSig, T.ac2, 1], [pMul, T.tx3, 1], [pDm, T.ac4, 1]].forEach(b => { S.rrect(g, bx, 404, BW * b[0], 14, 0, { fill: b[1], alpha: b[2] }); bx += BW * b[0]; });
      S.rrect(g, 24, 404, BW, 14, 2, { color: T.line });

      /* ---- the comparison ---- */
      const xl = 524, xb = 532, bw = 208;
      const group = (y, title, lo, loTxt, hiTxt, val, txt) => {
        S.text(g, title, 440, y + 9, { size: 12, bold: true, color: T.tx });
        S.rrect(g, xb, y + 21, bw, 69, 2, { fill: T.pane });
        for (let k = 0; k <= 6; k++) S.line(g, xb + bw * k / 6, y + 21, xb + bw * k / 6, y + 90, { color: T.line, width: 1 });
        KEYS.forEach((k, i) => {
          const q = PR[k], yy = y + 30 + i * 17, on = k === v.pr, value = val(q), len = value == null ? 0 : CX.clamp((Math.log10(value) - lo) / 6, 0.012, 1) * bw;
          S.text(g, q.name, xl, yy, { align: 'right', size: 11.5, color: on ? T.tx : T.tx2, bold: on });
          if (len) S.rrect(g, xb, yy - 6, len, 12, 2, { fill: on ? T[q.col] : S.mix(T.pane, T[q.col], 0.5) });
          S.text(g, txt(q), xb + len + 6, yy, { size: 11, color: on ? T.tx : T.tx2, bold: on });
        });
        S.text(g, loTxt, xb, y + 98, { size: 11, color: T.tx3 }); S.text(g, hiTxt, xb + bw, y + 98, { size: 11, color: T.tx3, align: 'right' });
      };
      group(4, 'Wavelength: shorter can show finer detail', -3, '1 pm', '1 \u00b5m', q => q.lam, q => fmtLen(q.lam));
      const distance = q => q.el ? 1 / (1 / q.el + 1 / q.dm + (q.bg ? 1 / q.bg : 0)) : null;
      group(114, 'Mean distance before an interaction (model)', 2, '100 nm', '10 cm', distance, q => q.el ? fmtLen(distance(q), 2) : 'sample-dependent');
      group(224, 'Energy per coherent event (see qualifications)', 0, '1 eV', '1 MeV', q => q.per, q => q.perTxt);
      S.text(g, 'Can a lens focus it?', 440, 343, { size: 12, bold: true, color: T.tx });
      KEYS.forEach((k, i) => {
        const q = PR[k], yy = 364 + i * 17, on = k === v.pr;
        S.text(g, q.name, xl, yy, { align: 'right', size: 11.5, color: on ? T.tx : T.tx2, bold: on });
        S.circle(g, xb + 6, yy, 4.5, { fill: on ? T[q.col] : S.mix(T.pane, T[q.col], 0.5) });
        S.text(g, q.lens, xb + 17, yy, { size: 11.5, color: on ? T.tx : T.tx2, bold: on });
      });
      const M = 1e6, f = x => x * M < 0.5 ? 'fewer than 1' : x * M < 10 ? String(Number((x * M).toPrecision(1))) : commas(Number((x * M).toPrecision(2)));
      api.readout('<span class="k">' + pr.name + ' (' + pr.sub + '):</span> ' + pr.say + (pr.el ? '<br><span class="k">Model expectations per million through ' + fmtLen(t) + ':</span> <b>' +
        f(p0) + '</b> untouched \u00b7 <b>' + f(pSig) + '</b> one coherent event only \u00b7 <b>' + f(pMul) + '</b> other / multiple scattering \u00b7 <b>' + f(pDm) + '</b> ' +
        (pr.absorb ? 'absorbed or captured' : 'lose energy') : ''));
    },
  });
})();

/* ====================================================================== */
/* 4. The electron wavelength                                             */
/* ====================================================================== */
(function () {
  const PXPM = 620 / 154, XA = 130, XB = 750, YW = 118, SH = 232;          /* 4 px per picometre: one C-C bond spans 620 px */
  const KV = CX.linspace(20, 300, 141);
  const LAM = CX.map(KV, k => P.lambda(k * 1e3) * 100), BET = CX.map(KV, k => P.beta(k * 1e3) * 100), NEWT = CX.map(KV, k => Math.sqrt(2 * k * 1e3 / P.m0c2) * 100);
  function sine(g, y, lamPx, amp, phase, col, width) {
    g.save(); g.strokeStyle = col; g.lineWidth = width; g.lineJoin = 'round'; g.beginPath();
    const step = CX.clamp(lamPx / 12, 0.6, 3);
    for (let x = 0; x <= 880; x += step) { const yy = y + amp * Math.sin(TAU * x / lamPx - phase); if (x) g.lineTo(x, yy); else g.moveTo(x, yy); }
    g.stroke(); g.restore();
  }
  CX.widget('wp01-wave', {
    primary: ['kv'],
    title: 'The wavelength of an electron', animate: true,
    caption: 'Two carbon atoms joined by a bond, magnified a billion times. Across them runs the wave of an electron at the chosen voltage, drawn to the same scale; ' +
             'above it, for comparison, an X-ray of the kind used in crystallography. Lower the voltage and watch the electron wave stretch. It never comes close to the size of the bond.',
    width: 880, height: 430,
    controls: [
      { id: 'kv', label: 'Accelerating voltage', min: 20, max: 300, step: 5, value: 300, unit: 'kV' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), V = v.kv * 1e3, lam = P.lambda(V) * 100, beta = P.beta(V), lp = lam * PXPM;
      g.save(); g.beginPath(); g.rect(0, 0, 880, SH); g.clip();
      g.fillStyle = T.pane; g.fillRect(0, 0, 880, SH);
      [XA, XB].forEach(x => { S.glow(g, x, YW, 310, T.ac2, 0.3); });
      /* the X-ray for comparison: 1 angstrom */
      sine(g, 40, 100 * PXPM, 13, v.t * 0.9, T.ac5, 2);
      S.text(g, 'X-ray, wavelength 1 \u00c5 = 100 pm', 14, 14, { size: 11.5, color: T.ac5, box: true });
      /* the electron */
      sine(g, YW, lp, 22, v.t * 0.9 * beta * 100 * PXPM / lp, T.ac, 1.6);
      [XA, XB].forEach(x => { S.circle(g, x, YW, 6, { fill: T.ac2, color: T.pane, width: 2 }); S.text(g, 'C', x, YW - 38, { align: 'center', size: 14, bold: true, color: T.ac2, box: true }); });
      S.text(g, 'electron at ' + v.kv + ' kV, wavelength ' + lam.toFixed(2) + ' pm', 440, YW - 38, { align: 'center', size: 12, bold: true, color: T.ac, box: true });
      S.arrow(g, XA, 172, XB, 172, { color: T.ac2, both: true, width: 1.5 });
      S.text(g, 'one carbon\u2013carbon bond, 154 pm (1.54 \u00c5) = ' + Math.round(154 / lam) + ' electron wavelengths', 440, 186, { align: 'center', size: 12, color: T.ac2, box: true });
      S.arrow(g, XA, 208, XA + 120 * PXPM, 208, { color: T.tx2, both: true, width: 1.5 });
      S.text(g, 'a 2020 apoferritin reconstruction: about 1.2 \u00c5', XA + 60 * PXPM, 221, { align: 'center', size: 11.5, color: T.tx2, box: true });
      g.restore();
      g.strokeStyle = T.line; g.lineWidth = 1; g.strokeRect(0.5, 0.5, 879, SH - 1);

      const p = api.plot({ rect: [0, SH + 4, 440, 194], xlim: [20, 300], ylim: [0, 9.5], xlabel: 'accelerating voltage (kV)', ylabel: 'wavelength (pm)',
        title: 'More voltage, shorter wave', nyticks: 4, margin: { l: 56, b: 42 } });
      p.line(KV, LAM, { color: T.ac, width: 2.2 });
      [100, 200, 300].forEach(k => { const l = P.lambda(k * 1e3) * 100; p.points([k], [l], { color: T.tx3, size: 3 }); p.ann(k, l, k + ' kV: ' + l.toFixed(2) + ' pm', { align: k === 300 ? 'right' : 'left', dy: k === 300 ? 14 : -15, dx: k === 300 ? -8 : 2, color: T.tx2 }); });
      p.points([v.kv], [lam], { color: T.ac, size: 6 });
      const q = api.plot({ rect: [440, SH + 4, 440, 194], xlim: [20, 300], ylim: [0, 118], xlabel: 'accelerating voltage (kV)', ylabel: 'speed (% of light)',
        title: 'Faster, but never as fast as light', yticks: [0, 25, 50, 75, 100], margin: { l: 56, b: 42 } });
      q.hline(100, { color: T.tx2 }); q.ann(28, 100, 'speed of light', { dy: -9, color: T.tx2 });
      q.line(KV, NEWT, { color: T.tx3, width: 1.5, dash: [5, 4] }); q.ann(292, 34, 'dashed: what schoolbook mechanics predicts', { color: T.tx3, align: 'right' });
      q.line(KV, BET, { color: T.ac, width: 2.2 });
      q.points([v.kv], [beta * 100], { color: T.ac, size: 6 });
      q.ann(v.kv, beta * 100, (beta * 100).toFixed(0) + ' %', { align: v.kv > 250 ? 'right' : 'left', dx: v.kv > 250 ? -10 : 10, dy: 12, color: T.ac });
      api.readout('<span class="k">voltage</span> <b>' + v.kv + ' kV</b> \u00b7 <span class="k">wavelength</span> <b>' + lam.toFixed(2) + ' pm</b> = ' + (lam / 100).toFixed(4) +
        ' \u00c5 \u00b7 <span class="k">speed</span> <b>' + (beta * 100).toFixed(1) + ' %</b> of light, ' + commas(Math.round(beta * 299792.458 / 1000) * 1000) + ' km/s \u00b7 <span class="k">an atom is about</span> <b>' +
        Math.round(100 / lam) + '</b> wavelengths wide<br>At this magnification one wave of green light (550 nm) would be about half a kilometre long. ' +
        'An electron microscope never runs out of wavelength: its lenses, the damage to the sample and the noise set the limit instead.');
    },
  });
})();

/* ====================================================================== */
/* 5. The dose dilemma                                                    */
/* ====================================================================== */
(function () {
  const vol = cleaned('apoferritin_overview', 55, 31), n = 64, NN = n * n;
  const apix = vol ? vol.apix : 2.1, ph = vol ? CXV.toPhase(vol.project(2), 0.1, 0) : new Float32Array(NN);
  const optics = { kv: 300, defocus: 1.5, cs: 2.7, w: 0.07, bfactor: 0 };
  const ideal = CXV.expose(ph, n, apix, optics);
  let CON = 0;
  for (let i = 0; i < NN; i++) CON = Math.max(CON, Math.abs(ideal[i] - 1));
  const Fr = new Float64Array(NN), Fi = new Float64Array(NN);
  if (vol) { for (let i = 0; i < NN; i++) Fr[i] = ph[i]; CX.fft2(Fr, Fi, n, false); }
  /* critical exposure at spatial frequency k (1/angstrom), 300 kV: Grant & Grigorieff 2015 */
  const Ne = k => 0.245 * Math.pow(k, -1.665) + 2.81;
  /* fraction of a feature's signal that survives when it fades while the exposure accumulates to D */
  const kept = (D, k) => { const c = 2 * Ne(k); return c * (1 - Math.exp(-D / c)) / D; };
  function faded(D) {
    const re = new Float64Array(NN), im = new Float64Array(NN), dk = 1 / (n * apix);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x, fy = y > n / 2 ? y - n : y, k = Math.hypot(fx, fy) * dk, p = y * n + x, w = k > 0 ? kept(D, k) : 1;
      re[p] = Fr[p] * w; im[p] = Fi[p] * w;
    }
    CX.fft2(re, im, n, true); return re;
  }
  const DS = CX.linspace(0, 3, 121).map(x => Math.pow(10, x));
  const snr = d => CON * apix * Math.sqrt(d);
  const baseline = CX.map(DS, snr), fine = CX.map(DS, d => snr(d) * kept(d, 0.2));
  let ckey = '', out = null;
  CX.widget('wp01-dose', {
    primary: ['ld'],
    title: 'The dose dilemma',
    caption: 'Left: a noise-free model of apoferritin as a microscope records it at 1.5 \u00b5m underfocus (see chapter P4). ' +
             'Middle: the same optics with Poisson electron counts. Raise the dose and compare the outline with the noise-free view. ' +
             'The damage toggle adds frequency-dependent fading, not chemical destruction or bubbles.',
    width: 880, height: 370,
    controls: [
      { id: 'ld', label: 'Dose', min: 0, max: 3, step: 0.02, value: 1.48, fmt: x => { const d = Math.pow(10, x); return d < 10 ? d.toFixed(1) : String(Math.round(d)); }, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'dmg', type: 'check', label: 'Include radiation damage', value: false },
      { id: 'again', type: 'button', label: 'Take the picture again' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), D = Math.pow(10, v.ld), mean = D * apix * apix;
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const key = v.ld + '|' + v.dmg + '|' + v.again;
      if (key !== ckey) {
        ckey = key;
        const obj = v.dmg ? faded(D) : ph, r = CX.rng(1000 + v.again * 37 + Math.round(v.ld * 50));
        out = CXV.expose(obj, n, apix, Object.assign({}, optics, { dose: D, rng: r }));
      }
      api.image([6, 4, 286, 362], ideal, n, n, { cmap: 'gray', title: 'Noise-free, same microscope', xlabel: 'model phase peak 0.1 rad; 1.5 \u00b5m underfocus' });
      api.image([294, 4, 286, 362], out, n, n, { cmap: 'gray', percentile: 0.004, smooth: false, title: 'What you record at ' + (D < 10 ? D.toFixed(1) : Math.round(D)) + ' e\u207b/\u00c5\u00b2',
        xlabel: 'about ' + (mean < 10 ? mean.toFixed(1) : Math.round(mean)) + ' electrons in each pixel' });
      const p = api.plot({ rect: [584, 0, 296, 366], xlim: [1, 1000], ylim: [0.1, 12], xlog: true, ylog: true, xlabel: 'dose (e\u207b/\u00c5\u00b2)', ylabel: 'reference contrast \u00f7 counting noise',
        title: 'Clean pictures cost electrons', margin: { l: 52, r: 20, b: 44 } });
      p.rect(20, 0.1, 40, 12, { fill: T.ac, alpha: 0.2 });
      p.rect(60, 0.1, 90, 12, { fill: T.ac4, alpha: 0.1 });
      p.rect(150, 0.1, 850, 12, { fill: T.ac4, alpha: 0.24 });
      S.text(g, 'example\nexposure', p.X(34.6), p.y1 + 20, { align: 'center', size: 11, color: T.ac });
      S.text(g, 'sample destroyed\n(schematic)', p.X(390), p.y1 + 20, { align: 'center', size: 11, color: T.ac4 });
      p.hline(1, { color: T.tx3 }); p.ann(1.15, 1, 'signal = noise', { dy: -9, color: T.tx3 });
      p.line(DS, baseline, { color: T.tx, width: 2 });
      if (v.dmg) {
        p.line(DS, fine, { color: T.ac4, width: 2 });
        p.ann(1.25, 0.14, '5 \u00c5 fading, same initial contrast', { color: T.ac4 });
        p.ann(1.25, 0.56, 'no damage', { color: T.tx, dy: -4 });
      }
      S.line(g, p.X(D), p.y0, p.X(D), p.y1 + 40, { color: T.ac2, width: 1.5, cap: 'butt' });
      p.points([D], [snr(D)], { color: T.ac2, size: 5.5 });
      const zone = D < 20 ? 'few electrons; recognisability depends on particle size and contrast' : D <= 60 ? 'an illustrative practical exposure range; fine detail is fading'
        : D < 150 ? 'more counts do not restore detail already damaged' : 'the book places typical bubbling near 150 e\u207b/\u00c5\u00b2; this fading model does not simulate bubbles or molecular breakup';
      api.readout('<span class="k">dose</span> <b>' + (D < 10 ? D.toFixed(1) : Math.round(D)) + ' e\u207b/\u00c5\u00b2</b> \u00b7 <span class="k">electrons per pixel</span> <b>' + (mean < 10 ? mean.toFixed(1) : Math.round(mean)) +
        '</b> \u00b7 <span class="k">undamaged peak contrast / background counting noise</span> <b>' + snr(D).toFixed(2) + '</b>' +
        (v.dmg ? ' \u00b7 <span class="k">5 \u00c5 amplitude retained in the summed exposure</span> <b>' + Math.round(kept(D, 0.2) * 100) + ' %</b> (red: a reference feature with the same starting contrast, not measured 5 \u00c5 signal)' : '') +
        '<br><span class="k">where you are:</span> ' + zone + '.<br><span class="k">' + CXV.provenance('apoferritin_overview') +
        ' \u00b7 weak-phase model, peak 0.1 rad (chosen teaching input), 300 kV, Cs 2.7 mm, amplitude fraction 0.07, no envelope; ideal counting detector. Image greyscales are auto-scaled. Damage uses Grant &amp; Grigorieff (2015), extrapolated outside its measured frequency range.</span>');
    },
  });
})();

/* ====================================================================== */
/* 6. Two routes to three dimensions                                      */
/* ====================================================================== */
(function () {
  const ribo = cleaned('ribosome_insitu', 72, 29), chan = cleaned('trpv1_overview', 14, 31), ok = !!(ribo && chan);
  const N = 64, TILTS = []; for (let a = -60; a <= 60; a += 10) TILTS.push(a);
  const rnd = CX.rng(404), NPART = 16, F = 288, PART = [];
  for (let k = 0; k < NPART; k++) {
    const th = Math.round(Math.acos(2 * rnd() - 1) * 180 / Math.PI), phi = Math.floor(rnd() * 360), psi = Math.floor(rnd() * 360), D = Math.PI / 180;
    PART.push({ phi: phi, th: th, psi: psi, x: 36 + (k % 4) * 72 + Math.round((rnd() * 2 - 1) * 4), y: 36 + ((k / 4) | 0) * 72 + Math.round((rnd() * 2 - 1) * 4),
      dir: [Math.cos(phi * D) * Math.sin(th * D), Math.sin(phi * D) * Math.sin(th * D), Math.cos(th * D)] });
  }
  const TDIR = TILTS.map(a => [Math.sin(a * Math.PI / 180), 0, Math.cos(a * Math.PI / 180)]);
  const tproj = [], tbmp = [], pproj = [], pbmp = [], micro = new Float32Array(F * F);
  let nDone = 0, side = null, sideInk = null, sideCol = '';
  /* compute the projections a few at a time so that the first frame is not held up */
  function work(all) {
    let budget = all ? 99 : 2;
    const order = [6, 5, 7, 4, 8, 3, 9, 2, 10, 1, 11, 0, 12];
    for (let q = 0; q < 13 && budget > 0; q++) {
      const k = order[q];
      if (!tproj[k]) { tproj[k] = ribo.rotproj(0, TILTS[k], 0); tbmp[k] = bitmap(tproj[k], N, { invert: true }); budget--; nDone++; }
    }
    for (let k = 0; k < NPART && budget > 0; k++) if (!pproj[k]) {
      const pr = PART[k], a = chan.rotproj(pr.phi, pr.th, pr.psi); pproj[k] = a; pbmp[k] = bitmap(a, N, { invert: true }); budget--; nDone++;
      for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
        const x = pr.x - 32 + i, y = pr.y - 32 + j;
        if (x >= 0 && y >= 0 && x < F && y < F) micro[y * F + x] -= a[j * N + i];
      }
    }
  }
  /* the sphere of viewing directions, tipped towards the reader */
  function globe(g, cx, cy, R, dirs, count, T, wedge) {
    const el = 0.5, ce = Math.cos(el), se = Math.sin(el);
    S.circle(g, cx, cy, R, { fill: T.pane, color: T.tx3, width: 1.2 });
    g.save(); g.strokeStyle = T.line; g.lineWidth = 1;
    g.beginPath(); g.ellipse(cx, cy, R, R * se, 0, 0, TAU); g.stroke();
    g.beginPath(); g.ellipse(cx, cy, R * 0.02 + 0.5, R, 0, 0, TAU); g.stroke(); g.restore();
    const pt = d => [cx + R * d[0], cy - R * (d[2] * ce + d[1] * se), d[2] * se - d[1] * ce];
    if (wedge) [[60, 90], [-90, -60]].forEach(w => {
      const pts = []; for (let a = w[0]; a <= w[1]; a += 3) pts.push(pt([Math.sin(a * Math.PI / 180), 0, Math.cos(a * Math.PI / 180)]));
      S.path(g, pts, { color: T.ac4, width: 3, dash: [3, 4] });
    });
    S.line(g, cx, cy - R * ce, cx, cy - R * ce - 15, { color: T.ac, width: 1.5 });
    for (let i = 0; i < count; i++) { const q = pt(dirs[i]); S.circle(g, q[0], q[1], 3.6, { fill: T.ac2, alpha: q[2] >= 0 ? 1 : 0.4 }); }
  }

  CX.widget('wp01-routes', {
    primary: [],
    title: 'Two routes from flat pictures to a 3-D structure', animate: true,
    caption: 'Left: one object, turned in the beam. Right: many copies of one molecule, each lying in the ice at its own angle. ' +
             'Every amber dot on a globe marks a direction from which the object has been seen. Step through and watch the two globes fill.',
    width: 880, height: 470,
    steps: [
      { title: 'A picture is a shadow', text: 'An electron micrograph is a <b>projection</b>: everything the beam passes on its way through the object is added up onto one flat picture, and front cannot be told from back. To recover the third dimension you need views from many directions. There are two ways to get them.' },
      { title: 'Route 1: tilt the object', text: 'If the object is one of a kind, such as one particular cell, <b>tilt it</b> and take a picture at every angle. Here a single ribosome stands in for the cell and is tilted from \u221260\u00b0 to +60\u00b0 in 13 steps; a real tilt series has 40 to 60. This is <b>tomography</b>. The catch: all the pictures share the dose that one object can survive.' },
      { title: 'Route 2: use many copies', text: 'If you can purify thousands of identical copies of a molecule, nothing needs to tilt. The copies freeze in the ice in <b>random orientations</b>, so a single picture already holds many different views, and each copy receives a fresh dose. This is <b>single-particle analysis</b>. The catch: nobody tells you which way each copy was facing. The computer has to work that out.' },
      { title: 'One idea, two prices', text: 'Both routes gather projections from many directions and combine them in a computer. <b>Tomography</b> works on one-of-a-kind objects, but its pictures are very noisy and the directions beyond about \u00b160\u00b0 are never seen (red arcs). <b>Single-particle analysis</b> can cover every direction, if the copies do not all prefer one orientation, and can reach atomic detail, but only for things that can be purified in identical copies.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!ok) { S.text(g, 'density maps not loaded', 30, 40, { color: T.ac4 }); return; }
      if (nDone < 13 + NPART) work(isPaused(api));
      if (!side) side = ribo.project(1);
      if (sideCol !== T.tx) { sideCol = T.tx; sideInk = bitmap(side, N, { ink: T.tx }); }
      const st = v.step, tt = v.stepT;
      /* ---------- left: tomography ---------- */
      let k = 6, ang = 0, got = 0, expose = true;
      if (st === 1) {
        const u = tt % 12.4, slot = Math.min(12, Math.floor(u / 0.72)), w = u - slot * 0.72;
        k = slot; got = u >= 13 * 0.72 ? 13 : slot + (w > 0.42 ? 1 : 0);
        const prev = slot ? TILTS[slot - 1] : -60;
        ang = u >= 13 * 0.72 ? 60 : S.lerp(prev, TILTS[slot], S.ease(S.seg(w, 0, 0.3)));
        expose = u >= 13 * 0.72 ? false : w > 0.3;
      } else if (st >= 2) { got = 13; ang = st === 3 ? 60 * Math.sin(v.t * 0.45) : 0; k = CX.clamp(Math.round(ang / 10) + 6, 0, 12); }
      else got = 1;
      g.save(); g.globalAlpha = st === 2 ? 0.32 : 1;
      S.panel(g, 10, 8, 424, 454, {});
      S.text(g, 'One object, tilted: tomography', 24, 26, { size: 13, bold: true, color: T.tx });
      const cx = 132, cy = 136, R = 68;
      for (let i = -3; i <= 3; i++) {                                     /* the beam */
        const x = cx + i * 17;
        S.line(g, x, 44, x, 236, { color: T.ac, width: 1.2, alpha: expose ? 0.5 : 0.15 });
        if (expose) S.glow(g, x, 44 + S.loop(v.t * 0.9 + i * 0.37, 1) * 192, 4.5, T.ac, 0.9);
      }
      S.text(g, 'beam', cx + 62, 48, { size: 11, color: T.ac });
      g.save(); g.translate(cx, cy); g.rotate(ang * Math.PI / 180);
      S.line(g, -104, 0, 104, 0, { color: T.tx3, width: 3, cap: 'butt' });
      g.drawImage(sideInk, -R, -R, 2 * R, 2 * R);
      g.restore();
      S.text(g, 'tilt ' + (ang >= 0.5 ? '+' : ang <= -0.5 ? '\u2212' : '') + Math.abs(Math.round(ang)) + '\u00b0', 24, 214, { size: 12.5, bold: true, color: T.ac2 });
      S.line(g, cx - 66, 240, cx + 66, 240, { color: T.tx2, width: 4, cap: 'butt' });
      S.text(g, 'detector', cx + 74, 240, { size: 11, color: T.tx2 });
      const cur = st === 1 ? (got ? tbmp[got - 1] : null) : tbmp[k];
      S.rrect(g, cx - 56, 254, 112, 112, 2, { fill: T.pane, color: T.line });
      if (cur) g.drawImage(cur, cx - 56, 254, 112, 112);
      S.text(g, 'the picture\nit records', cx + 66, 300, { size: 11.5, color: T.tx2 });
      for (let i = 0; i < 13; i++) {                                      /* the tilt series so far */
        const x = 20 + i * 31.2, has = (st === 0 ? i === 6 : i < got) && tbmp[i];
        if (has) g.drawImage(tbmp[i], x, 392, 29, 29);
        S.rrect(g, x, 392, 29, 29, 1, { color: i === k && st !== 2 && st !== 0 ? T.ac2 : T.line, width: i === k && st !== 2 && st !== 0 ? 2 : 1, dash: has ? [] : [3, 3] });
        if (i % 3 === 0) S.text(g, (TILTS[i] > 0 ? '+' : TILTS[i] < 0 ? '\u2212' : '') + Math.abs(TILTS[i]) + '\u00b0', x + 14.5, 432, { align: 'center', size: 11, color: T.tx3 });
      }
      S.text(g, st === 0 ? 'one picture so far' : 'tilt series: ' + got + ' of 13 pictures', 24, 380, { size: 11.5, color: T.tx2 });
      const dirsT = st === 0 ? [TDIR[6]] : TDIR;
      globe(g, 344, 112, 54, dirsT, st === 0 ? 1 : got, T, st === 3);
      S.text(g, 'directions seen', 344, 182, { align: 'center', size: 11.5, color: T.ac2 });
      wrapText(g, st === 0 ? 'Everything along each path of the beam is added up. Depth is lost.' :
        st === 3 ? 'One object, 13 views. Nothing beyond \u00b160\u00b0: the \u201cmissing wedge\u201d.' : 'All views lie on one arc, because the object turns about one axis.',
        262, 204, 160, { size: 11.5, color: T.tx2 });
      g.restore();

      /* ---------- right: single particles ---------- */
      let shown = 0, curP = -1;
      if (st === 2) { const u = tt % 11.5; shown = Math.min(NPART, Math.floor(u / 0.5) + 1); curP = u < NPART * 0.5 ? shown - 1 : -1; }
      else if (st === 3) { shown = NPART; curP = Math.floor(v.t / 1.2) % NPART; }
      else if (st === 0) { shown = 1; curP = 0; }
      g.save(); g.globalAlpha = st === 1 ? 0.32 : 1;
      S.panel(g, 446, 8, 424, 454, {});
      S.text(g, 'Many copies, untilted: single particles', 460, 26, { size: 13, bold: true, color: T.tx });
      const im = api.image([456, 40, 292, 292], micro, F, F, { cmap: 'gray' }), sc = im.side / F;
      PART.forEach((pr, i) => {
        if (i >= shown || !pproj[i]) return;
        S.rrect(g, im.x + (pr.x - 30) * sc, im.y + (pr.y - 30) * sc, 60 * sc, 60 * sc, 2, { color: i === curP ? T.ac2 : S.rgba(T.ac2, 0.55), width: i === curP ? 2.2 : 1 });
      });
      S.text(g, 'one picture: 16 copies of an ion channel in a film of ice', im.x, im.y + im.side + 13, { size: 11.5, color: T.tx2 });
      globe(g, 812, 112, 46, PART.map(q => q.dir), st === 1 ? 0 : shown, T, false);
      S.text(g, 'directions seen', 812, 174, { align: 'center', size: 11.5, color: T.ac2 });
      if (curP >= 0 && pbmp[curP]) {
        g.drawImage(pbmp[curP], 766, 204, 92, 92);
        S.rrect(g, 766, 204, 92, 92, 2, { color: T.ac2, width: 2 });
        S.text(g, 'copy ' + (curP + 1) + ':\none view', 812, 316, { align: 'center', size: 11.5, color: T.ac2 });
      }
      wrapText(g, st === 0 ? 'A single copy, like a single tilt, gives only one view.' :
        st === 3 ? 'Sixteen copies give sixteen directions, scattered over the whole globe. A real data set has thousands to millions of copies.' :
        'Each boxed copy is a view from a different, unknown direction. Finding those directions is the job of the software.',
        460, 368, 396, { size: 11.5, color: T.tx2 });
      g.restore();
      api.readout('<span class="k">left:</span> ' + CXV.provenance('ribosome_insitu') + '<br><span class="k">right:</span> ' + CXV.provenance('trpv1_overview') +
        '<br>Projections are computed from the deposited maps and shown without noise; real pictures are far noisier (previous section).');
    },
  });
})();

/* ====================================================================== */
/* 7. Where cryo-EM sits among the methods                                */
/* ====================================================================== */
(function () {
  /* x/y box boundaries are illustrative teaching coordinates, not measured capability limits. */
  const M = [
    { id: 'md', name: 'Molecular dynamics simulation', lab: 'MD simulation', x: [1, 60], y: [0.055, 0.092], col: 'tx2', dash: [5, 4], la: ['c', 0, 'c', 0],
      looks: 'An atomistic computer model of a molecule or assembly.', detail: 'atoms represented in the model',
      best: 'Exploring how a proposed structure moves and testing interactions.', limit: 'Needs starting coordinates and an interaction model. Reachable times depend on system size and computing resources.' },
    { id: 'nmr', name: 'NMR spectroscopy', lab: 'NMR', x: [1, 5.5], y: [0.2, 0.62], col: 'tx2', la: ['l', 7, 'b', -12],
      looks: 'Proteins and other molecules in solution.', detail: 'atomic models and molecular motion',
      best: 'Studying conformations and interactions in solution.', limit: 'Larger molecules can give broader, more crowded signals. There is no universal molecular-mass cutoff.' },
    { id: 'xray', name: 'X-ray crystallography', lab: 'X-ray crystallography', x: [1.15, 40], y: [0.1, 0.35], col: 'ac5', la: ['l', 8, 't', 13],
      looks: 'Molecules arranged in a crystal.', detail: 'atomic models when diffraction permits',
      best: 'Determining structures from ordered crystals, including ligand-bound complexes.', limit: 'Requires a suitable crystal. Disorder and limited diffraction can obscure structural detail.' },
    { id: 'spa', name: 'Single-particle cryo-EM', lab: 'Single-particle cryo-EM', x: [4.5, 300], y: [0.12, 1], col: 'ac', la: ['r', -8, 'b', -15],
      looks: 'Many copies of a protein or complex frozen in thin ice.', detail: 'apoferritin: 1.22 \u00c5 in 2020 (Nakane et al.)',
      best: 'Studying complexes without crystallising them; separating sufficiently distinct conformations.', limit: 'Needs many alignable particle images. Size, flexibility, orientation coverage and image quality all matter.' },
    { id: 'et', name: 'Cryo-electron tomography', lab: 'Cryo-electron tomography', x: [30, 10000], y: [0.35, 5], col: 'ac', la: ['r', -10, 'b', -16], light: true,
      looks: 'Viruses, organelles and sufficiently thin regions of frozen cells.', detail: 'depends on the specimen and data; averaging repeated copies can improve it',
      best: 'Locating molecules in their cellular surroundings.', limit: 'All views share one dose. Thickness, noise and incomplete tilt coverage constrain the reconstruction.' },
    { id: 'lm', name: 'Light microscopy', lab: 'Light microscopy', x: [200, 100000], y: [20, 300], col: 'ac3', la: ['c', 0, 'c', 0],
      looks: 'Cells, tissues and fluorescent labels.', detail: '240 nm for 550 nm light at NA 1.4; localisation methods can go finer',
      best: 'Following labelled molecules over time in living cells.', limit: 'Diffraction limits conventional imaging. Fluorescent localisation is not a direct image of the labelled molecule; illumination can also cause damage.' },
  ];
  const byId = {}; M.forEach(m => { byId[m.id] = m; });
  let sel = 'spa', hov = null, lastM = 'spa', plot = null;
  function hit(x, y) {
    if (!plot || x < plot.x0 || x > plot.x1 || y < plot.y1 || y > plot.y0) return null;
    const xv = plot.invX(x), yv = plot.invY(y); let best = null, area = 1e9;
    M.forEach(m => {
      if (xv < m.x[0] || xv > m.x[1] || yv < m.y[0] || yv > m.y[1]) return;
      const a = Math.log(m.x[1] / m.x[0]) * Math.log(m.y[1] / m.y[0]);
      if (a < area) { area = a; best = m.id; }
    });
    return best;
  }
  CX.widget('wp01-continuum', {
    primary: ['m'],
    title: 'The structural biology continuum', hint: 'hover or click a method',
    caption: 'An illustrative map of specimen size and structural detail, following Jensen\u2019s introduction. Box edges are chosen teaching coordinates, not performance limits. ' +
             'Atomic models from NMR or simulation are not microscope resolution measurements. Pick a method to compare its uses and limitations.',
    width: 880, height: 440,
    controls: [
      { id: 'm', type: 'select', label: 'Method', value: 'spa', options: [['xray', 'X-ray crystallography'], ['nmr', 'NMR spectroscopy'], ['spa', 'Single-particle cryo-EM'], ['et', 'Cryo-electron tomography'], ['lm', 'Light microscopy'], ['md', 'Molecular dynamics simulation']] },
    ],
    onmouse(x, y, v, api, kind) {
      const h = kind === 'leave' ? null : hit(x, y);
      if (kind === 'down' && h) { sel = h; hov = h; lastM = h; api.set('m', h); return true; }
      if (h === hov) return false;
      hov = h; return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (v.m !== lastM) { lastM = v.m; sel = v.m; hov = null; }
      const show = byId[hov || sel] || byId.spa;
      const p = plot = api.plot({ rect: [0, 0, 600, 440], xlim: [0.8, 150000], ylim: [600, 0.04], xlog: true, ylog: true,
        xticks: [1, 10, 100, 1e3, 1e4, 1e5], xfmt: x => fmtLen(x, 1), yticks: [100, 10, 1, 0.1], yfmt: y => fmtLen(y, 1),
        xlabel: 'size of the thing you study', ylabel: 'finest detail you can see  (finer \u2191)', margin: { l: 66, r: 12, t: 12, b: 66 } });
      [[3, 'small protein'], [25, 'ribosome'], [100, 'virus'], [1500, 'bacterium'], [20000, 'animal cell']].forEach(t => {
        S.line(g, p.X(t[0]), p.y0, p.X(t[0]), p.y0 - 7, { color: T.ac2, width: 2 });
        S.text(g, t[1], p.X(t[0]), p.y0 + 31, { align: 'center', size: 11, color: T.ac2 });
      });
      [[0.15, 'separate atoms'], [0.33, 'side chains'], [0.8, 'helices as rods']].forEach(t => S.text(g, t[1] + ' \u2500', p.x1 - 4, p.Y(t[0]), { size: 11, color: T.tx3, align: 'right' }));
      [[3, 'shapes of molecules'], [60, 'large assemblies'], [300, 'organelles']].forEach(t => S.text(g, '\u2500 ' + t[1], p.x0 + 4, p.Y(t[0]), { size: 11, color: T.tx3 }));
      const box = m => { const x = p.X(m.x[0]), y = p.Y(m.y[0]); return [x, y, p.X(m.x[1]) - x, p.Y(m.y[1]) - y]; };
      M.slice().sort((a, b) => (a.id === show.id) - (b.id === show.id)).forEach(m => {       /* the chosen method on top */
        const on = m.id === show.id, c = T[m.col], r = box(m);
        S.rrect(g, r[0], r[1], r[2], r[3], 6, { fill: S.rgba(c, on ? 0.4 : m.light ? 0.1 : 0.18), color: c, width: on ? 2.6 : 1.2, dash: m.dash });
      });
      M.forEach(m => {
        const on = m.id === show.id, r = box(m), l = m.la;
        S.text(g, m.lab, (l[0] === 'l' ? r[0] : l[0] === 'r' ? r[0] + r[2] : r[0] + r[2] / 2) + l[1], (l[2] === 't' ? r[1] : l[2] === 'b' ? r[1] + r[3] : r[1] + r[3] / 2) + l[3],
          { align: l[0] === 'l' ? 'left' : l[0] === 'r' ? 'right' : 'center', size: 12, bold: on, color: on ? T.tx : T.tx2, box: m.id !== 'md' && m.id !== 'lm' });
      });
      /* the card */
      const c = T[show.col], cx = 612, cw = 256;
      S.rrect(g, cx, 10, cw, 420, 8, { fill: T.pane, color: c, width: 1.4 });
      let y = wrapText(g, show.name, cx + 14, 24, cw - 28, { size: 14, bold: true, color: T.tx });
      const block = (lbl, txt) => { S.text(g, lbl, cx + 14, y + 12, { size: 11, bold: true, color: c, baseline: 'top' }); y = wrapText(g, txt, cx + 14, y + 29, cw - 28, { size: 12, color: T.tx2 }); };
      block('LOOKS AT', show.looks); block('DETAIL / EXAMPLE', show.detail); block('USEFUL FOR', show.best); block('LIMITATIONS', show.limit);
      api.readout('<span class="k">' + show.name + ':</span> illustrative plotted size interval <b>' + fmtLen(show.x[0], 1) + '</b> to <b>' + fmtLen(show.x[1], 1) + '</b> \u00b7 <span class="k">detail / example</span> ' + show.detail +
        (show.id === 'spa' ? ' (<a href="#atomic-papers">verified 2020 paper</a>)' : '') +
        '<br>Neither the boxes nor the example object markers define universal limits. Structural biologists combine complementary methods.');
    },
  });
})();

/* ====================================================================== */
/* 8. A short history                                                     */
/* ====================================================================== */
(function () {
  const EV = [
    { y: 1924, lab: 'matter waves', lv: 0, title: 'Particles are also waves', who: 'Louis de Broglie',
      text: 'In his doctoral thesis de Broglie proposes that every moving particle has a wavelength, set by its momentum. Three years later Davisson and Germer, and separately G. P. Thomson, watch electrons diffract from crystals and thin metal foils. The wave is real.' },
    { y: 1926, lab: 'magnetic lens', lv: 1, title: 'A coil is a lens', who: 'Hans Busch',
      text: 'Busch shows that the field of a round coil focuses a beam of electrons in the way a glass lens focuses light. A wave with a tiny wavelength, and a lens to focus it: everything a microscope needs.' },
    { y: 1931, lab: 'first electron microscope', lv: 2, title: 'The first electron microscope', who: 'Max Knoll and Ernst Ruska, Berlin',
      text: 'Built in Knoll\u2019s group at the Technical University of Berlin. Within a few years it shows finer detail than a light microscope. Early specimens burn in the beam: radiation damage remains a central problem today. Ruska receives the Nobel Prize in Physics in 1986.' },
    { y: 1968, lab: '3-D from 2-D', lv: 0, title: 'Three dimensions from flat pictures', who: 'David DeRosier and Aaron Klug, Cambridge',
      text: 'They compute the 3-D structure of the tail of bacteriophage T4 from an electron micrograph. The tail is a helix, so one picture already shows the same unit from many directions. In the same years Hart and Hoppe start tilting the sample instead: the birth of tomography.' },
    { y: 1975, lab: '7 \u00c5, no stain', lv: 1, title: 'An unstained protein at 7 \u00c5', who: 'Richard Henderson and Nigel Unwin, Cambridge',
      text: 'Flat crystals of the membrane protein bacteriorhodopsin are photographed with a very low dose, and the crystal lattice is used to average thousands of molecules. Seven rods cross the membrane: \u03b1-helices, seen directly. In the same year Joachim Frank starts on the harder case of molecules that are not in a crystal.' },
    { y: 1981, lab: 'vitreous ice', lv: 2, title: 'Water frozen into glass', who: 'Jacques Dubochet and Alasdair McDowall, EMBL Heidelberg',
      text: 'Their paper reports vitrification of pure water. Rapid cooling avoids crystalline ice. The later development of plunge-freezing biological suspensions makes it possible to hold molecules in a thin, hydrated glass that survives the microscope vacuum.' },
    { y: 1990, lab: '3.5 \u00c5', lv: 0, title: 'An atomic model from electrons', who: 'Richard Henderson and colleagues',
      text: 'Bacteriorhodopsin reaches 3.5 \u00c5 parallel to the membrane plane, with poorer resolution perpendicular to it. Henderson and colleagues build an atomic model from electron images and diffraction of two-dimensional crystals. This is not yet a general method for isolated molecules.' },
    { y: 2013, lab: 'direct detectors', lv: 1, right: true, title: 'Counting electrons and correcting motion', who: 'Li and colleagues; Liao, Cao, Julius and Cheng',
      text: 'Li and colleagues demonstrate electron counting and beam-induced motion correction. Liao and colleagues determine the ion channel TRPV1 at 3.4 \u00c5 without crystals. These papers illustrate the advance in cameras and image processing, not a single invention date for direct detectors.' },
    { y: 2017, lab: 'Nobel Prize', lv: 2, right: true, title: 'Nobel Prize in Chemistry', who: 'Jacques Dubochet, Joachim Frank and Richard Henderson',
      text: 'Awarded for developing cryo-electron microscopy for the high-resolution structure determination of biomolecules in solution: the ice (Dubochet), the image processing for single particles (Frank) and the proof that atomic detail can be reached (Henderson).' },
    { y: 2020, lab: '1.2 \u00c5: atoms', lv: 0, right: true, title: 'Individual atoms', who: 'Two groups, in Cambridge and in G\u00f6ttingen',
      text: 'Nakane and colleagues report apoferritin at 1.22 \u00c5; Yip and colleagues report 1.25 \u00c5. Individual atoms are resolved and hydrogen density is detected. These are specific 2020 results, not a claim about the current resolution record.' },
  ];
  const refs = ['book-history', 'book-history', 'book-history', 'history-papers', 'history-papers', 'history-ice', 'history-papers', 'history-detectors', 'history-nobel', 'atomic-papers'];
  const AY = 112, XY = y => 50 + (y - 1920) * 7.45, LV = [28, 50, 72];
  let sel = 0, hov = -1, lastPrev = 0, lastNext = 0;
  function icon(g, k, cx, cy, T) {
    if (k === 0) { S.wave(g, cx - 62, cy, cx + 62, cy, { lambda: 17, amp: 20, color: T.ac, width: 2, env: u => Math.exp(-Math.pow((u - 0.5) / 0.24, 2)) }); S.circle(g, cx, cy, 5, { fill: T.ac }); }
    else if (k === 1) {
      S.lens(g, cx, cy - 8, { halfW: 32, coilW: 16, coilH: 24 });
      [-22, -11, 0, 11, 22].forEach(d => S.path(g, [[cx + d, cy - 58], [cx + d, cy - 8], [cx, cy + 56]], { color: T.ac, width: 1.4 }));
      S.circle(g, cx, cy + 56, 3.5, { fill: T.ac });
    } else if (k === 2) {
      S.rrect(g, cx - 24, cy - 60, 48, 120, 6, { color: T.tx2, fill: T.bg });
      S.path(g, [[cx - 6, cy - 54], [cx + 6, cy - 54], [cx, cy - 42]], { close: true, fill: T.ac4, color: T.ac4 });
      S.line(g, cx, cy - 42, cx, cy + 50, { color: T.ac, width: 1.5 });
      [-18, 14].forEach(d => S.lens(g, cx, cy + d, { halfW: 9, coilW: 9, coilH: 14 }));
      S.line(g, cx - 12, cy - 2, cx + 12, cy - 2, { color: T.ac2, width: 3, cap: 'butt' });
      S.line(g, cx - 18, cy + 51, cx + 18, cy + 51, { color: T.tx, width: 3, cap: 'butt' });
    } else if (k === 3) {
      S.wave(g, cx, cy - 58, cx, cy + 58, { lambda: 38, amp: 22, color: T.ac2, width: 7, alpha: 0.35, phase: Math.PI });
      S.wave(g, cx, cy - 58, cx, cy + 58, { lambda: 38, amp: 22, color: T.ac2, width: 7 });
    } else if (k === 4) {
      for (let j = -2; j <= 2; j++) for (let i = -2; i <= 2; i++) S.circle(g, cx + i * 24 + j * 12, cy + j * 21, 6.5, { fill: S.rgba(T.ac2, 0.85) });
    } else if (k === 5) {
      S.path(g, [[cx - 30, cy + 8], [cx - 30, cy + 56], [cx + 30, cy + 56], [cx + 30, cy + 8]], { color: T.tx2, width: 2 });
      S.rrect(g, cx - 28, cy + 22, 56, 33, 0, { fill: S.rgba(T.ac, 0.35) });
      S.line(g, cx - 4, cy - 60, cx - 1, cy - 20, { color: T.tx2, width: 2 }); S.line(g, cx + 4, cy - 60, cx + 1, cy - 20, { color: T.tx2, width: 2 });
      S.circle(g, cx, cy - 12, 9, { color: T.ac2, width: 2.5 });
      S.arrow(g, cx + 22, cy - 40, cx + 22, cy + 2, { color: T.tx, width: 1.6 });
    } else if (k === 6) {
      [[-28, -14], [-8, -28], [16, -24], [30, -4], [18, 18], [-6, 24], [-26, 10]].forEach(q => S.circle(g, cx + q[0], cy + q[1], 10.5, { fill: S.rgba(T.ac2, 0.35), color: T.ac2, width: 2 }));
    } else if (k === 7) {
      const r = CX.rng(9);
      for (let j = 0; j < 6; j++) for (let i = 0; i < 6; i++) S.rrect(g, cx - 51 + i * 17, cy - 51 + j * 17, 16, 16, 2, { fill: r() < 0.22 ? T.ac : S.rgba(T.tx3, 0.25) });
    } else if (k === 8) {
      S.path(g, [[cx - 16, cy - 58], [cx - 6, cy - 14], [cx + 6, cy - 14], [cx + 16, cy - 58]], { color: T.ac5, width: 5 });
      S.circle(g, cx, cy + 14, 32, { fill: S.rgba(T.ac2, 0.3), color: T.ac2, width: 3 });
      S.text(g, '2017', cx, cy + 15, { align: 'center', size: 15, bold: true, color: T.ac2 });
    } else {
      const pts = []; for (let i = 0; i < 6; i++) pts.push([cx + 30 * Math.cos(i * TAU / 6 + 0.52), cy + 4 + 30 * Math.sin(i * TAU / 6 + 0.52)]);
      S.path(g, pts, { close: true, color: T.tx2, width: 3 });
      S.line(g, pts[4][0], pts[4][1], pts[4][0], pts[4][1] - 30, { color: T.tx2, width: 3 });
      pts.forEach(q => S.circle(g, q[0], q[1], 8, { fill: T.tx2, color: T.pane }));
      S.circle(g, pts[4][0], pts[4][1] - 30, 8, { fill: T.ac4, color: T.pane });
    }
  }
  CX.widget('wp01-history', {
    primary: ['prev', 'next'],
    title: 'A century in ten steps', hint: 'click an event',
    caption: 'The time line is drawn to scale. Click a dot, or use the buttons, to read what happened. Notice the two long waits: ' +
             'from the first microscope to the first useful pictures of molecules, and from the first atomic model to the detectors that made it routine.',
    width: 880, height: 390,
    controls: [
      { id: 'prev', type: 'button', label: '\u25C0 Earlier' },
      { id: 'next', type: 'button', label: 'Later \u25B6' },
    ],
    onmouse(x, y, v, api, kind) {
      let h = -1, best = 16;
      if (kind !== 'leave' && y < 150) EV.forEach((e, i) => { const d = Math.abs(x - XY(e.y)); if (d < best) { best = d; h = i; } });
      if (kind === 'down' && h >= 0) { sel = h; hov = h; return true; }
      if (h === hov) return false;
      hov = h; return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (v.prev !== lastPrev) { lastPrev = v.prev; sel = Math.max(0, sel - 1); }
      if (v.next !== lastNext) { lastNext = v.next; sel = Math.min(EV.length - 1, sel + 1); }
      /* the axis */
      S.line(g, 30, AY, 856, AY, { color: T.tx3, width: 2 });
      for (let y = 1920; y <= 2020; y += 10) {
        S.line(g, XY(y), AY, XY(y), AY + (y % 20 ? 4 : 7), { color: T.tx3, width: 1.2 });
        if (y % 20 === 0) S.text(g, String(y), XY(y), AY + 17, { align: 'center', size: 11, color: T.tx3 });
      }
      [[1934, 1966, 'sample preparation develops'], [1992, 2010, 'imaging and computation improve']].forEach(q => {
        S.line(g, XY(q[0]), AY + 32, XY(q[1]), AY + 32, { color: T.tx3, width: 1, dash: [3, 4] });
        S.text(g, q[2], (XY(q[0]) + XY(q[1])) / 2, AY + 44, { align: 'center', size: 11, color: T.tx3 });
      });
      EV.forEach((e, i) => {
        const x = XY(e.y), on = i === sel, hv = i === hov, c = on ? T.ac2 : hv ? T.tx : T.tx2, ly = LV[e.lv];
        S.line(g, x, AY - 7, x, ly + 9, { color: c, width: 1, alpha: on ? 1 : 0.55 });
        S.text(g, e.y + ' \u00b7 ' + e.lab, x + (e.right ? 4 : -4), ly, { align: e.right ? 'right' : 'left', size: 11.5, bold: on, color: c });
        if (on) S.glow(g, x, AY, 15, T.ac2, 0.7);
        S.circle(g, x, AY, on ? 7 : 5.5, { fill: on ? T.ac2 : T.bg, color: c, width: 2 });
      });
      /* the card */
      const e = EV[sel];
      S.rrect(g, 16, 172, 848, 208, 8, { fill: T.pane, color: T.line });
      S.rrect(g, 28, 184, 150, 184, 6, { fill: T.bg, color: T.line });
      icon(g, sel, 103, 276, T);
      S.text(g, String(e.y), 198, 204, { size: 22, bold: true, color: T.ac2 });
      S.text(g, e.title, 264, 205, { size: 15.5, bold: true, color: T.tx });
      S.text(g, e.who, 198, 230, { size: 12, color: T.tx3 });
      wrapText(g, e.text, 198, 248, 644, { size: 13, color: T.tx2 });
      S.text(g, (sel + 1) + ' of ' + EV.length, 850, 366, { align: 'right', size: 11, color: T.tx3 });
      api.readout('Source for this event: <a href="#' + refs[sel] + '">' + (sel < 3 ? 'Plitzko &amp; Bollschweiler, section 1.2' : 'verified sources below') + '</a>.');
    },
  });
})();

})();
