/* =======================================================================
   CXS - scene-drawing helpers for animated explanations.
   Layered on CX (assets/js/cx.js). CX.plot draws charts; CXS draws
   pictures: rays, waves, lenses, labels. Every helper takes the 2-D
   context `g` that CX.widget passes to draw(), works in the widget's
   logical pixel coordinates, and takes colours from CX.theme() so both
   colour themes work. Documented in the repository README.
   ======================================================================= */
(function (global) {
"use strict";
const CX = global.CX;
if (!CX) { console.error('cxs.js loaded before cx.js'); return; }
const TAU = Math.PI * 2;
const SANS = 'ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif';
const MONO = 'ui-monospace,SFMono-Regular,Menlo,monospace';

/* ------------------------------------------------------------ timing --- */
function clamp01(x) { return x < 0 ? 0 : x > 1 ? 1 : x; }
function lerp(a, b, t) { return a + (b - a) * t; }
/* progress 0..1 of time t through the window [a, b] */
function seg(t, a, b) { return clamp01((t - a) / (b - a)); }
function ease(t) { t = clamp01(t); return t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2; }
function easeOut(t) { t = clamp01(t); return 1 - Math.pow(1 - t, 3); }
/* 0..1..0 once per period */
function pulse(t, period) { return 0.5 - 0.5 * Math.cos(TAU * t / period); }
/* sawtooth 0..1 once per period */
function loop(t, period) { const u = (t / period) % 1; return u < 0 ? u + 1 : u; }

/* ------------------------------------------------------------ colour --- */
function rgb(c) {
  c = String(c).trim();
  if (c[0] === '#') {
    if (c.length === 4) c = '#' + c[1] + c[1] + c[2] + c[2] + c[3] + c[3];
    return [parseInt(c.slice(1, 3), 16), parseInt(c.slice(3, 5), 16), parseInt(c.slice(5, 7), 16)];
  }
  const m = c.match(/[\d.]+/g);
  return m ? [+m[0], +m[1], +m[2]] : [128, 128, 128];
}
function rgba(c, a) { const v = rgb(c); return 'rgba(' + v[0] + ',' + v[1] + ',' + v[2] + ',' + a + ')'; }
function mix(c1, c2, t) {
  const a = rgb(c1), b = rgb(c2);
  return 'rgb(' + Math.round(lerp(a[0], b[0], t)) + ',' + Math.round(lerp(a[1], b[1], t)) + ',' + Math.round(lerp(a[2], b[2], t)) + ')';
}

/* -------------------------------------------------------- primitives --- */
function style(g, o, T) {
  g.strokeStyle = o.color || T.tx2; g.lineWidth = o.width || 1.6;
  g.setLineDash(o.dash || []); g.globalAlpha *= o.alpha == null ? 1 : o.alpha;   /* alpha composes with the caller's */
  g.lineCap = o.cap || 'round'; g.lineJoin = 'round';
}
function line(g, x1, y1, x2, y2, o) {
  o = o || {}; g.save(); style(g, o, CX.theme());
  g.beginPath(); g.moveTo(x1, y1); g.lineTo(x2, y2); g.stroke(); g.restore();
}
/* open polyline through [[x,y],...] */
function path(g, pts, o) {
  o = o || {}; if (!pts.length) return; g.save(); style(g, o, CX.theme());
  g.beginPath(); g.moveTo(pts[0][0], pts[0][1]);
  for (let i = 1; i < pts.length; i++) g.lineTo(pts[i][0], pts[i][1]);
  if (o.close) g.closePath();
  if (o.fill) { g.fillStyle = o.fill; g.fill(); }
  if (o.color !== null) g.stroke();
  g.restore();
}
function arrow(g, x1, y1, x2, y2, o) {
  o = o || {}; const T = CX.theme(), col = o.color || T.ac2, h = o.head || 8;
  g.save(); style(g, o, T); g.strokeStyle = g.fillStyle = col;
  const a = Math.atan2(y2 - y1, x2 - x1);
  g.beginPath(); g.moveTo(x1, y1); g.lineTo(x2 - Math.cos(a) * h * 0.6, y2 - Math.sin(a) * h * 0.6); g.stroke();
  g.setLineDash([]);
  const tip = (x, y, ang) => {
    g.beginPath(); g.moveTo(x, y);
    g.lineTo(x - h * Math.cos(ang - 0.42), y - h * Math.sin(ang - 0.42));
    g.lineTo(x - h * Math.cos(ang + 0.42), y - h * Math.sin(ang + 0.42));
    g.closePath(); g.fill();
  };
  tip(x2, y2, a); if (o.both) tip(x1, y1, a + Math.PI);
  g.restore();
}
function circle(g, x, y, r, o) {
  o = o || {}; g.save(); g.globalAlpha *= o.alpha == null ? 1 : o.alpha;
  g.beginPath(); g.arc(x, y, Math.max(0, r), 0, TAU);
  if (o.fill) { g.fillStyle = o.fill; g.fill(); }
  if (o.color) { g.strokeStyle = o.color; g.lineWidth = o.width || 1.5; g.setLineDash(o.dash || []); g.stroke(); }
  g.restore();
}
function rrect(g, x, y, w, h, r, o) {
  o = o || {}; r = Math.min(r || 0, Math.abs(w) / 2, Math.abs(h) / 2);
  g.save(); g.globalAlpha *= o.alpha == null ? 1 : o.alpha;
  g.beginPath();
  g.moveTo(x + r, y); g.lineTo(x + w - r, y); g.quadraticCurveTo(x + w, y, x + w, y + r);
  g.lineTo(x + w, y + h - r); g.quadraticCurveTo(x + w, y + h, x + w - r, y + h);
  g.lineTo(x + r, y + h); g.quadraticCurveTo(x, y + h, x, y + h - r);
  g.lineTo(x, y + r); g.quadraticCurveTo(x, y, x + r, y); g.closePath();
  if (o.fill) { g.fillStyle = o.fill; g.fill(); }
  if (o.color) { g.strokeStyle = o.color; g.lineWidth = o.width || 1.3; g.setLineDash(o.dash || []); g.stroke(); }
  g.restore();
}
/* soft glowing dot: an electron, a photon, a detector hit */
function glow(g, x, y, r, color, alpha) {
  const gr = g.createRadialGradient(x, y, 0, x, y, r);
  gr.addColorStop(0, rgba(color, alpha == null ? 1 : alpha));
  gr.addColorStop(0.35, rgba(color, (alpha == null ? 1 : alpha) * 0.55));
  gr.addColorStop(1, rgba(color, 0));
  g.save(); g.fillStyle = gr; g.beginPath(); g.arc(x, y, r, 0, TAU); g.fill(); g.restore();
}

/* text. o: {color,size,align,baseline,bold,italic,mono,box,alpha}
   box:true paints a theme-coloured plate behind the text so it stays legible over a drawing. */
function text(g, str, x, y, o) {
  o = o || {}; const T = CX.theme(), size = o.size || 12.5;
  g.save();
  g.font = (o.italic ? 'italic ' : '') + (o.bold ? '600 ' : '') + size + 'px ' + (o.mono ? MONO : SANS);
  g.textAlign = o.align || 'left'; g.textBaseline = o.baseline || 'middle';
  g.globalAlpha *= o.alpha == null ? 1 : o.alpha;
  const lines = String(str).split('\n'), lh = size * 1.32;
  const y0 = y - (g.textBaseline === 'middle' ? (lines.length - 1) * lh / 2 : g.textBaseline === 'bottom' ? (lines.length - 1) * lh : 0);
  if (o.box) {
    let w = 0; lines.forEach(s => { w = Math.max(w, g.measureText(s).width); });
    const bx = g.textAlign === 'center' ? x - w / 2 : g.textAlign === 'right' ? x - w : x;
    const by = y0 - (g.textBaseline === 'middle' ? lh / 2 : g.textBaseline === 'bottom' ? lh : 0);
    const a = g.globalAlpha; g.globalAlpha = a * 0.86; g.fillStyle = o.boxColor || T.bg;
    g.fillRect(bx - 5, by - 2, w + 10, lines.length * lh + 4); g.globalAlpha = a;
  }
  g.fillStyle = o.color || T.tx2;
  lines.forEach((s, i) => g.fillText(s, x, y0 + i * lh));
  g.restore();
}
/* a label at (tx,ty) with a thin leader line to the thing it names at (x,y) */
function callout(g, str, x, y, tx, ty, o) {
  o = o || {}; const T = CX.theme(), col = o.color || T.tx2;
  line(g, x, y, tx, ty, { color: col, width: 1, alpha: 0.6 * (o.alpha == null ? 1 : o.alpha) });
  circle(g, x, y, 2.2, { fill: col, alpha: o.alpha });
  text(g, str, tx + (o.align === 'right' ? -5 : o.align === 'center' ? 0 : 5), ty,
    Object.assign({ color: col, box: true }, o));
}

/* ------------------------------------------------------------- waves --- */
/* A sinusoid drawn along the segment (x1,y1)->(x2,y2).
   o: {lambda (px), amp (px), phase (rad at the start), color, width, alpha,
       env: u => 0..1 amplitude envelope along the segment}                              */
function wave(g, x1, y1, x2, y2, o) {
  o = o || {}; const T = CX.theme();
  const L = Math.hypot(x2 - x1, y2 - y1); if (L < 1) return;
  const ux = (x2 - x1) / L, uy = (y2 - y1) / L, nx = -uy, ny = ux;
  const lam = o.lambda || 30, A = o.amp == null ? 8 : o.amp, ph = o.phase || 0;
  g.save(); style(g, { color: o.color || T.ac, width: o.width || 1.8, alpha: o.alpha, dash: o.dash }, T);
  g.beginPath();
  const n = Math.max(8, Math.ceil(L / 2));
  for (let i = 0; i <= n; i++) {
    const s = L * i / n, a = A * (o.env ? o.env(i / n) : 1) * Math.sin(TAU * s / lam + ph);
    const px = x1 + ux * s + nx * a, py = y1 + uy * s + ny * a;
    if (i) g.lineTo(px, py); else g.moveTo(px, py);
  }
  g.stroke(); g.restore();
}
/* Plane-wave crests: parallel lines perpendicular to the direction (dx,dy),
   clipped to the rectangle [x,y,w,h]. phase in radians moves the crests along the direction. */
function wavefronts(g, x, y, w, h, o) {
  o = o || {}; const T = CX.theme();
  const lam = o.lambda || 24, ang = o.angle == null ? Math.PI / 2 : o.angle;   /* default: travelling down */
  const ux = Math.cos(ang), uy = Math.sin(ang), R = Math.hypot(w, h);
  const cx = x + w / 2, cy = y + h / 2, off = ((o.phase || 0) / TAU % 1) * lam;
  g.save(); g.beginPath(); g.rect(x, y, w, h); g.clip();
  style(g, { color: o.color || T.ac, width: o.width || 1.4, alpha: o.alpha == null ? 0.7 : o.alpha }, T);
  for (let s = -R; s <= R; s += lam) {
    const px = cx + ux * (s + off), py = cy + uy * (s + off);
    g.beginPath(); g.moveTo(px - uy * R, py + ux * R); g.lineTo(px + uy * R, py - ux * R); g.stroke();
  }
  g.restore();
}
/* Circular crests spreading from (x,y): a scattered (spherical) wave.
   o: {lambda, phase, rmax, color, a0 (start angle), a1 (end angle), fade}                */
function ripples(g, x, y, o) {
  o = o || {}; const T = CX.theme();
  const lam = o.lambda || 24, rmax = o.rmax || 150, off = ((o.phase || 0) / TAU % 1 + 1) % 1 * lam;
  g.save(); g.strokeStyle = o.color || T.ac2; g.lineWidth = o.width || 1.4;
  for (let r = off; r <= rmax; r += lam) {
    if (r < 1) continue;
    g.globalAlpha = (o.alpha == null ? 0.8 : o.alpha) * (o.fade === false ? 1 : 1 - r / rmax);
    g.beginPath(); g.arc(x, y, r, o.a0 == null ? 0 : o.a0, o.a1 == null ? TAU : o.a1); g.stroke();
  }
  g.restore();
}

/* -------------------------------------------------- microscope parts --- */
/* The optic axis runs vertically in every column drawing: electrons travel DOWN.

   A magnetic lens seen in cross-section: two coil blocks either side of the
   axis at (cx,cy), and a faint lens-shaped field between them.
   o: {halfW (px, bore half-width), coilW, coilH, color, label, strength 0..1 (field brightness)} */
function lens(g, cx, cy, o) {
  o = o || {}; const T = CX.theme(), col = o.color || T.ac5;
  const hw = o.halfW || 60, cw = o.coilW || 26, ch = o.coilH || 30, s = o.strength == null ? 0.6 : o.strength;
  g.save(); g.globalAlpha *= o.alpha == null ? 1 : o.alpha;
  [-1, 1].forEach(sd => {
    const x = sd < 0 ? cx - hw - cw : cx + hw;
    rrect(g, x, cy - ch / 2, cw, ch, 4, { fill: rgba(col, 0.16), color: col, width: 1.4 });
    g.strokeStyle = rgba(col, 0.7); g.lineWidth = 1;
    g.beginPath(); g.moveTo(x + 5, cy - ch / 2 + 5); g.lineTo(x + cw - 5, cy + ch / 2 - 5);
    g.moveTo(x + cw - 5, cy - ch / 2 + 5); g.lineTo(x + 5, cy + ch / 2 - 5); g.stroke();
  });
  g.fillStyle = rgba(col, 0.05 + 0.2 * s); g.strokeStyle = rgba(col, 0.25 + 0.4 * s); g.lineWidth = 1;
  g.beginPath(); g.ellipse(cx, cy, hw - 3, Math.max(3, ch * 0.22), 0, 0, TAU); g.fill(); g.stroke();
  g.restore();
  if (o.label) text(g, o.label, cx + hw + cw + 9, cy, { color: col, size: o.size || 12 });
}
/* An aperture: a plate across the column with a central hole of half-width `hole`. */
function aperture(g, cx, cy, o) {
  o = o || {}; const T = CX.theme(), col = o.color || T.tx2;
  const hw = o.halfW || 70, hole = o.hole == null ? 14 : o.hole, th = o.thick || 5;
  g.save(); g.fillStyle = col; g.globalAlpha = o.alpha == null ? 0.9 : o.alpha;
  g.fillRect(cx - hw, cy - th / 2, hw - hole, th); g.fillRect(cx + hole, cy - th / 2, hw - hole, th);
  g.restore();
  if (o.label) text(g, o.label, cx + hw + 9, cy, { color: col, size: o.size || 12 });
}
/* A framed sub-panel with a small title; returns the inner rectangle [x,y,w,h]. */
function panel(g, x, y, w, h, o) {
  o = o || {}; const T = CX.theme();
  rrect(g, x, y, w, h, 7, { fill: o.fill || T.pane, color: T.line, width: 1 });
  if (o.title) text(g, o.title, x + w / 2, y + 13, { align: 'center', size: 12, color: o.color || T.tx2, bold: true });
  return [x + 8, y + (o.title ? 26 : 8), w - 16, h - (o.title ? 34 : 16)];
}

global.CXS = {
  TAU: TAU, clamp01: clamp01, lerp: lerp, seg: seg, ease: ease, easeOut: easeOut, pulse: pulse, loop: loop,
  rgb: rgb, rgba: rgba, mix: mix,
  line: line, path: path, arrow: arrow, circle: circle, rrect: rrect, glow: glow, text: text, callout: callout,
  wave: wave, wavefronts: wavefronts, ripples: ripples,
  lens: lens, aperture: aperture, panel: panel,
};
})(window);
