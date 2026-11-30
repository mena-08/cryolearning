/* Chapter 14 widgets - the microscope session */
(function () {
"use strict";
const P  = CX.PH;
const AA = '\u00c5';
const UM = '\u00b5m';
const DEG = '\u00b0';
const LAM_EL = 575, LAM_IN = 350;                 /* nm, Chapter 5 Table 5.1 */
const LAM_TOT = 1 / (1 / LAM_EL + 1 / LAM_IN);    /* 217.6 nm               */
const LAM300 = P.lambda(300e3);                   /* 0.019687 A             */
const CS_A = 2.7e7;                               /* Cs = 2.7 mm in A       */

/* ---------- small numerics ------------------------------------------- */
function besselJ1(x) {
  const ax = Math.abs(x);
  if (ax < 1e-8) return 0.5 * x;
  if (ax < 12) {
    let t = x / 2, s = t;
    const q = -x * x / 4;
    for (let m = 0; m < 60; m++) {
      t *= q / ((m + 1) * (m + 2));
      s += t;
      if (Math.abs(t) < 1e-15 * (Math.abs(s) + 1e-300)) break;
    }
    return s;
  }
  const z = Math.sqrt(2 / (Math.PI * ax)) * Math.cos(ax - 3 * Math.PI / 4);
  return x < 0 ? -z : z;
}
/* group-averaged transfer for a uniform disc of beam tilts: 2 J1(a)/a */
function comaTransfer(a) {
  if (!Number.isFinite(a)) return 0;
  if (Math.abs(a) < 1e-6) return 1;
  return 2 * besselJ1(a) / a;
}
/* coma phase amplitude at spatial frequency k for beam tilt tau (rad) */
function comaPhase(k, tau) { return 2 * Math.PI * CS_A * LAM300 * LAM300 * k * k * k * tau; }
/* resolution (A) at which comaTransfer falls to 0.5 */
function comaCeiling(tau) {
  if (tau <= 0) return Infinity;
  const k = Math.pow(2.2151 / (2 * Math.PI * CS_A * LAM300 * LAM300 * tau), 1 / 3);
  return 1 / k;
}
function fmt(x, n) { return Number.isFinite(x) ? x.toFixed(n) : '--'; }

/* fast approximate Poisson: exact-ish for small means, Gaussian above 25 */
function noisy(mean, r) {
  if (mean <= 0) return 0;
  if (mean > 25) return Math.max(0, mean + Math.sqrt(mean) * CX.gaussian(r));
  return CX.poisson(r, mean);
}

/* ====================================================================== */
/* 1.  Ice-thickness judgement tool                                        */
/* ====================================================================== */
const ICE_T = [20, 45, 90, 160, 300];          /* nm, the calibration strip */
const SQ_N = 92;                                /* thumbnail pixels         */
const HOLE_N = 168;                             /* hole-level image pixels  */
const HOLE_APIX = 3.2;                          /* A per pixel at hole level */
const PARTS = { 125: 'apoferritin', 160: 'proteasome', 280: 'ribosome' };

/* --- square-level thumbnail: holey carbon with a radial ice gradient --- */
const sqCache = {};
function squareImage(tCentre, grad) {
  const key = tCentre.toFixed(1) + '|' + grad.toFixed(2);
  if (sqCache[key]) return sqCache[key];
  const n = SQ_N, img = new Float64Array(n * n);
  const r = CX.rng(20250714);
  /* contamination specks, fixed positions */
  const specks = [];
  for (let i = 0; i < 26; i++) specks.push([r() * n, r() * n, 0.8 + 2.4 * r()]);
  const pitch = n / 5.5, holeR = pitch * 0.46, cx = n / 2, cy = n / 2, R = n * 0.62;
  for (let y = 0; y < n; y++) {
    for (let x = 0; x < n; x++) {
      const dx = x - cx, dy = y - cy, rr = Math.sqrt(dx * dx + dy * dy) / R;
      /* square gradient: thinnest in the middle, thicker towards the bars */
      let t = tCentre * (1 + (grad - 1) * rr * rr);
      /* which hole are we in? */
      const hx = ((x + pitch / 2) % pitch) - pitch / 2;
      const hy = ((y + pitch / 2) % pitch) - pitch / 2;
      const hr = Math.sqrt(hx * hx + hy * hy);
      let tEff;
      if (hr < holeR) {
        /* inside a hole: thinner at its centre */
        tEff = t * (0.70 + 0.55 * (hr / holeR) * (hr / holeR));
      } else {
        /* on the carbon: 12 nm of carbon is about 26 nm of ice-equivalent */
        tEff = t + 26;
      }
      for (let s = 0; s < specks.length; s++) {
        const sx = x - specks[s][0], sy = y - specks[s][1], sr = specks[s][2];
        if (sx * sx + sy * sy < sr * sr) tEff += 120;
      }
      img[y * n + x] = Math.exp(-tEff / LAM_EL);
    }
  }
  sqCache[key] = img;
  return img;
}

/* --- particle phantom, from real EMDB density when it is available ----- */
let phantomCache = null, phantomIsReal = false;
function particleStamp() {
  if (phantomCache) return phantomCache;
  const vol = CXV && CXV.map ? CXV.map('apoferritin_overview') : null;
  if (vol) {
    const pr = vol.project(2);                    /* n x n line integral    */
    const n = vol.n, side = Math.round(n * vol.apix / HOLE_APIX);
    const out = new Float64Array(side * side);
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < pr.length; i++) { if (pr[i] < lo) lo = pr[i]; if (pr[i] > hi) hi = pr[i]; }
    const sc = hi > lo ? 1 / (hi - lo) : 1;
    for (let y = 0; y < side; y++) {
      for (let x = 0; x < side; x++) {
        const sx = Math.min(n - 1, Math.floor(x * n / side));
        const sy = Math.min(n - 1, Math.floor(y * n / side));
        out[y * side + x] = (pr[sy * n + sx] - lo) * sc;
      }
    }
    phantomIsReal = true;
    phantomCache = { d: out, n: side };
    return phantomCache;
  }
  /* fallback: a smooth disc */
  const side = 40, out = new Float64Array(side * side), rad = side * 0.42;
  for (let y = 0; y < side; y++) for (let x = 0; x < side; x++) {
    const dx = x - side / 2, dy = y - side / 2, rr = Math.sqrt(dx * dx + dy * dy);
    out[y * side + x] = rr < rad ? Math.sqrt(1 - (rr / rad) * (rr / rad)) : 0;
  }
  phantomIsReal = false;
  phantomCache = { d: out, n: side };
  return phantomCache;
}

function holeImage(tnm, dose, filt, diamA) {
  const n = HOLE_N, img = new Float64Array(n * n);
  const st = particleStamp();
  const scale = diamA / 125;                              /* stamp rescale  */
  const side = Math.max(6, Math.round(st.n * scale));
  const r = CX.rng(7717);
  const field = n * HOLE_APIX;                            /* A across       */
  const nPart = CX.clamp(
    Math.round(field * field / (2.4 * Math.PI * (diamA / 2) * (diamA / 2))), 2, 24);
  const cells = Math.max(2, Math.ceil(Math.sqrt(nPart)));
  const cw = (n - side) / cells;
  const C = 0.065;                               /* fractional contrast     */
  let placed = 0;
  for (let cy = 0; cy < cells && placed < nPart; cy++) {
    for (let cx = 0; cx < cells && placed < nPart; cx++) {
      const px = Math.round(cx * cw + r() * Math.max(1, cw - side * 0.1));
      const py = Math.round(cy * cw + r() * Math.max(1, cw - side * 0.1));
      if (px + side >= n || py + side >= n) continue;
      placed++;
      for (let y = 0; y < side; y++) {
        const sy = Math.min(st.n - 1, Math.floor(y / scale));
        for (let x = 0; x < side; x++) {
          const sx = Math.min(st.n - 1, Math.floor(x / scale));
          const i = (py + y) * n + px + x;
          img[i] = Math.max(img[i], st.d[sy * st.n + sx]);
        }
      }
    }
  }
  /* counts per pixel: aperture-limited, then zero-loss */
  const nAp = dose * HOLE_APIX * HOLE_APIX * Math.exp(-tnm / LAM_EL);
  const nZ = nAp * Math.exp(-tnm / LAM_IN);
  const base = filt ? nZ : nAp;
  const out = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) {
    /* underfocus phase contrast: particles dark on light (Chapter 6 sign) */
    const mean = base - nZ * C * img[i];
    out[i] = noisy(Math.max(0.1, mean), r);
  }
  /* mild 3x3 smoothing to stand in for the detector MTF */
  const sm = new Float64Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let s2 = 0, w = 0;
    for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
      const yy = y + dy, xx = x + dx;
      if (yy < 0 || yy >= n || xx < 0 || xx >= n) continue;
      s2 += out[yy * n + xx]; w++;
    }
    sm[y * n + x] = s2 / w;
  }
  return sm;
}

CX.widget('w14-ice', {
  title: 'Judging ice thickness by eye and by measurement',
  caption: 'Top row: the same grid square simulated at five thicknesses, exactly as it appears ' +
           'on a square-level map - this is the strip to calibrate your eye against. Bottom ' +
           'left: a hole at the thickness you select, with real apoferritin density as the ' +
           'particles. Bottom right: the signal-to-noise penalty. Pick a thickness, decide by ' +
           'eye whether you would collect there, then read the log-ratio measurement and the ' +
           'particle-count cost underneath.',
  width: 920, height: 500,
  controls: [
    { id:'t',    label:'Ice thickness t',   min:15, max:300, step:5, value:60, unit:'nm' },
    { id:'grad', label:'Square gradient',   min:1.0, max:4.0, step:0.1, value:2.0, unit:'x' },
    { id:'dose', label:'Total dose',        min:20, max:80, step:5, value:50, unit:'e/' + AA + '2' },
    { id:'part', label:'Particle', type:'select', value:125,
      options:[[125,'apoferritin, 125 ' + AA],[160,'proteasome, 160 ' + AA],[280,'ribosome, 280 ' + AA]] },
    { id:'filt', label:'Energy filter (zero-loss)', type:'check', value:true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const tnm = v.t, diam = +v.part;

    /* ---- calibration strip ---- */
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'alphabetic';
    g.fillStyle = T.tx2;
    g.fillText('Square-level appearance at five thicknesses (same gradient, same display scaling)', 10, 14);
    const tw = 168, gap = 14, y0 = 22;
    for (let i = 0; i < ICE_T.length; i++) {
      const x = 10 + i * (tw + gap);
      const im = squareImage(ICE_T[i], v.grad);
      ctx.image([x, y0, tw, tw + 20], im, SQ_N, SQ_N,
                { cmap:'gray', vmin:0, vmax:1, title:ICE_T[i] + ' nm' });
      const near = Math.abs(ICE_T[i] - tnm) < 25;
      if (near) {
        g.strokeStyle = T.ac; g.lineWidth = 2;
        g.strokeRect(x + 0.5, y0 + 20.5, tw - 1, tw - 1);
      }
    }

    /* ---- hole-level view ---- */
    const hy = y0 + tw + 42;
    const him = holeImage(tnm, v.dose, v.filt, diam);
    ctx.image([10, hy, 230, 230], him, HOLE_N, HOLE_N,
              { cmap:'gray', percentile:0.02, title:'one hole at ' + tnm + ' nm, ' +
                v.dose + ' e/' + AA + '2' + (v.filt ? ', filtered' : ', unfiltered'),
                scalebar:{ frac:0.3, label:Math.round(HOLE_N * HOLE_APIX * 0.3) + ' ' + AA } });

    /* ---- penalty curves ---- */
    const ts = CX.linspace(10, 320, 160);
    const snrF = CX.map(ts, x => Math.exp(-x / (2 * LAM_TOT)));
    const snrU = CX.map(ts, x => Math.exp(-x / (2 * LAM_EL) - x / LAM_IN));
    const p = ctx.plot({
      rect: [252, hy - 16, 668, 252],
      xlim: [10, 320], ylim: [0, 1.05],
      xlabel: 'ice thickness t (nm)', ylabel: 'relative SNR at fixed dose',
      margin: { l:62, r:118, t:26, b:44 },
      title: 'What thickness costs you',
    });
    p.line(ts, snrF, { color:T.ac3, width:2, label:'zero-loss filtered' });
    p.line(ts, snrU, { color:T.ac2, width:2, dash:[6,4], label:'unfiltered' });
    /* the band where the particle fits but the ice is still thin */
    const floor = diam / 10 + 10, ceil = diam / 10 + 45;
    p.rect(floor, 0, Math.min(320, ceil) - floor, 1.05, { fill:T.ac, alpha:0.10 });
    p.vline(floor, { color:T.ac, dash:[3,3] });
    p.ann((floor + Math.min(320, ceil)) / 2, 0.30, 'target band', { color:T.ac, align:'center' });
    p.vline(tnm, { color:T.ac4, dash:null, width:1.6 });
    const cur = v.filt ? Math.exp(-tnm / (2 * LAM_TOT))
                       : Math.exp(-tnm / (2 * LAM_EL) - tnm / LAM_IN);
    p.points([tnm], [cur], { color:T.ac4, size:5 });
    p.ann(tnm, Math.min(1.0, cur + 0.09), ' ' + tnm + ' nm', { color:T.ac4, align:'left', box:true });
    p.legend({ loc:'tr' });

    /* ---- the measurement ---- */
    const zl = Math.exp(-tnm / LAM_IN);
    const ratio = 1 / zl;                       /* I_unf / I_zlp            */
    const tlam = Math.log(ratio);
    const mult = 1 / (cur * cur);
    const gain = Math.exp(tnm / (2 * LAM_IN));
    const verdict = tnm < floor ? 'too thin - the particle does not fit, so you are selecting a biased subset'
      : tnm <= ceil ? 'in the target band for this particle'
      : tnm < 150 ? 'workable but costly; look for a thinner square first'
      : 'too thick for single particles; this is cryo-ET territory';
    ctx.readout(
      'Log-ratio measurement: I<sub>unf</sub>/I<sub>zlp</sub> = <b>' + fmt(ratio, 3) + '</b>' +
      ' &rarr; t/\u039b<sub>in</sub> = ' + fmt(tlam, 3) +
      ' &rarr; t = <b>' + fmt(tlam * LAM_IN, 0) + ' nm</b> (\u039b<sub>in</sub> = 350 nm)' +
      ' &nbsp;\u00b7&nbsp; zero-loss fraction <b>' + fmt(100 * zl, 1) + '%</b>' +
      '<br>Relative SNR <b>' + fmt(cur, 3) + '</b> &rarr; <b>' + fmt(mult, 2) +
      '\u00d7</b> the particles of a 20 nm reference; filtering is worth <b>' + fmt(gain, 2) +
      '\u00d7</b> in SNR here. <span class="k">' + verdict + '</span>' +
      '<br><span class="k">Particles: ' +
      (phantomIsReal ? CXV.provenance('apoferritin_overview') + ', projected and rescaled to ' +
        diam + ' ' + AA : 'synthetic disc (density asset unavailable)') +
      '. Everything else is simulated from \u039b<sub>el</sub> = 575 nm, \u039b<sub>in</sub> = 350 nm.</span>'
    );
  }
});

/* ====================================================================== */
/* 2.  Beam-image-shift aberration explorer                                */
/* ====================================================================== */
CX.widget('w14-bis', {
  title: 'Beam-image shift: throughput against coma',
  caption: 'Left: the holes reachable from one stage position, coloured by the beam tilt that ' +
           'reaching them induces, and partitioned into optics groups. Right: the group-averaged ' +
           'transfer 2J1(a)/a, which is what a spread of beam tilts does to an average. Turn ' +
           'AFIS on and off, then raise the number of optics groups and watch the ceiling move - ' +
           'it is the spread within a group that costs you, not the absolute shift.',
  width: 920, height: 400,
  controls: [
    { id:'smax', label:'Image-shift radius', min:0.5, max:10, step:0.25, value:4, unit:UM },
    { id:'beta', label:'Tilt per shift \u03b2', min:0.0, max:0.30, step:0.01, value:0.10, unit:'mrad/' + UM },
    { id:'afis', label:'AFIS compensation (\u03b2/10)', type:'check', value:false },
    { id:'ngrp', label:'Optics groups', min:1, max:36, step:1, value:1 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const beta = v.beta * (v.afis ? 0.1 : 1) * 1e-3;     /* rad per um      */
    const tauMax = beta * v.smax;
    const sEff = v.smax / Math.sqrt(Math.max(1, v.ngrp));
    const tauEff = beta * sEff;

    /* ---------- left: hole map ---------- */
    const cx = 128, cy = 196, R = 112, pitch = 1.3;      /* um hole spacing */
    const sc = R / Math.max(0.5, v.smax);
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'alphabetic';
    g.fillStyle = T.tx2;
    g.fillText('holes reachable from one stage position', 12, 20);
    g.fillText('(R1.2/1.3 foil, 1.3 ' + UM + ' pitch)', 12, 36);
    g.strokeStyle = T.line; g.lineWidth = 1;
    g.beginPath(); g.arc(cx, cy, R, 0, 2 * Math.PI); g.stroke();
    const rows = Math.ceil(v.smax / (pitch * 0.866)) + 1;
    const cols = Math.ceil(v.smax / pitch) + 1;
    let nHoles = 0;
    for (let j = -rows; j <= rows; j++) {
      for (let i = -cols; i <= cols; i++) {
        const hx = (i + (j % 2 ? 0.5 : 0)) * pitch, hy = j * pitch * 0.866;
        const s = Math.sqrt(hx * hx + hy * hy);
        if (s > v.smax) continue;
        nHoles++;
        const u = CX.clamp(s / Math.max(1e-9, v.smax), 0, 1);
        const lut = CX.getLUT('inferno');
        const idx = Math.round(0.12 + u * 0.82 * 255) * 3;
        g.beginPath(); g.arc(cx + hx * sc, cy - hy * sc, Math.max(2, 0.42 * pitch * sc), 0, 2 * Math.PI);
        g.fillStyle = 'rgb(' + lut[idx] + ',' + lut[idx + 1] + ',' + lut[idx + 2] + ')';
        g.fill();
        g.strokeStyle = T.bg; g.lineWidth = 0.8; g.stroke();
      }
    }
    /* optics-group partition drawn as sectors of equal area */
    if (v.ngrp > 1) {
      g.strokeStyle = T.tx; g.lineWidth = 0.9; g.globalAlpha = 0.55;
      const nAz = Math.max(1, Math.round(Math.sqrt(v.ngrp * 2)));
      const nRad = Math.max(1, Math.round(v.ngrp / nAz));
      for (let a = 0; a < nAz; a++) {
        const th = 2 * Math.PI * a / nAz;
        g.beginPath(); g.moveTo(cx, cy); g.lineTo(cx + R * Math.cos(th), cy - R * Math.sin(th)); g.stroke();
      }
      for (let rr = 1; rr < nRad; rr++) {
        const rad = R * Math.sqrt(rr / nRad);
        g.beginPath(); g.arc(cx, cy, rad, 0, 2 * Math.PI); g.stroke();
      }
      g.globalAlpha = 1;
    }
    g.fillStyle = T.tx3; g.textAlign = 'center';
    g.fillText(nHoles + ' holes, ' + v.ngrp + ' optics group' + (v.ngrp > 1 ? 's' : ''), cx, cy + R + 22);
    g.fillText('tilt 0 \u2192 ' + fmt(tauMax * 1e3, 3) + ' mrad (dark \u2192 bright)', cx, cy + R + 38);
    g.textAlign = 'left';

    /* ---------- right: transfer curves ---------- */
    const d = CX.linspace(1.4, 6.0, 240);
    const pooled = CX.map(d, dd => comaTransfer(comaPhase(1 / dd, tauMax)));
    const grouped = CX.map(d, dd => comaTransfer(comaPhase(1 / dd, tauEff)));
    const p = ctx.plot({
      rect: [262, 0, 658, 340],
      xlim: [1.4, 6.0], ylim: [-0.25, 1.1],
      xlabel: 'resolution d (' + AA + ')', ylabel: 'group-averaged transfer  2J1(a)/a',
      margin: { l:68, r:20, t:28, b:46 },
      title: 'What uncorrected coma does to the average',
      xfmt: x => x.toFixed(1),
    });
    p.hline(0, { dash:null, color:T.line });
    p.hline(0.5, { color:T.tx3, dash:[3,3] });
    p.line(d, pooled, { color:T.ac4, width:2, label:'all shifts in one group' });
    if (v.ngrp > 1) p.line(d, grouped, { color:T.ac3, width:2, label:v.ngrp + ' optics groups' });
    const d50p = comaCeiling(tauMax), d50g = comaCeiling(tauEff);
    if (Number.isFinite(d50p) && d50p > 1.4 && d50p < 6.0) {
      p.vline(d50p, { color:T.ac4, dash:[5,4] });
      p.ann(d50p, 1.03, ' ' + fmt(d50p, 2) + ' ' + AA, { color:T.ac4, align:'left' });
    }
    if (v.ngrp > 1 && Number.isFinite(d50g) && d50g > 1.4 && d50g < 6.0) {
      p.vline(d50g, { color:T.ac3, dash:[5,4] });
      p.ann(d50g, 0.90, ' ' + fmt(d50g, 2) + ' ' + AA, { color:T.ac3, align:'left' });
    }
    p.legend({ loc:'br' });

    /* ---------- throughput side of the trade ---------- */
    const tMovie = (1 + 3 + 1.5) + (6 + 12) / Math.max(1, nHoles) + 50 / 70;
    const rate = 3600 / tMovie;
    const astig = 10 * v.smax * v.smax;
    ctx.readout(
      'Beam tilt at the edge of the group: <b>' + fmt(tauMax * 1e3, 3) + ' mrad</b>' +
      (v.afis ? ' <span class="k">(AFIS on)</span>' : '') +
      ' &nbsp;\u00b7&nbsp; coma phase ' + fmt(comaPhase(1 / 3, tauMax), 2) + ' rad at 3 ' + AA +
      ', <b>' + fmt(comaPhase(1 / 2, tauMax), 2) + ' rad</b> at 2 ' + AA +
      '<br>Resolution ceiling (transfer = 0.5): pooled <b>' +
      (Number.isFinite(d50p) ? fmt(d50p, 2) + ' ' + AA : 'none') + '</b>' +
      (v.ngrp > 1 ? ', with ' + v.ngrp + ' optics groups <b>' + fmt(d50g, 2) + ' ' + AA + '</b>' : '') +
      ' &nbsp;\u00b7&nbsp; induced astigmatism \u2248 ' + fmt(astig, 0) + ' ' + AA +
      ' <span class="k">(even, fitted per micrograph, harmless)</span>' +
      '<br>Throughput with ' + nHoles + ' holes per stage position: <b>' + fmt(rate, 0) +
      ' movies/h</b> <span class="k">versus 149/h at one hole per stage move</span>'
    );
  }
});

/* ====================================================================== */
/* 3.  Animated acquisition sequence                                       */
/* ====================================================================== */
const T_STAGE = 6, T_AF = 12, T_SHIFT = 1.0, T_READ = 1.5, T_EUC = 30, T_MAP = 20;
const SESSION = 180;                                   /* seconds simulated */

const schedCache = {};
const SQ_EVERY_SHOWN = 2;            /* square change shown every 2 stage positions
                                        so that a 180 s window contains one; the
                                        throughput arithmetic uses the real 70   */
function schedule(n, texp, affreq) {
  const key = n + '|' + texp + '|' + affreq;
  if (schedCache[key]) return schedCache[key];
  const ev = [];
  let t = 0, pos = 0, movies = 0;
  while (t < SESSION + 60) {
    if (pos > 0 && pos % SQ_EVERY_SHOWN === 0) {
      ev.push({ t0:t, t1:t + T_MAP, k:'map', lab:'square map (new square)', pos:pos }); t += T_MAP;
      ev.push({ t0:t, t1:t + T_EUC, k:'euc', lab:'eucentric height', pos:pos }); t += T_EUC;
    }
    ev.push({ t0:t, t1:t + T_STAGE, k:'stage', lab:'stage move + settle', pos:pos }); t += T_STAGE;
    if (pos % affreq === 0) { ev.push({ t0:t, t1:t + T_AF, k:'af', lab:'autofocus', pos:pos }); t += T_AF; }
    for (let h = 0; h < n; h++) {
      ev.push({ t0:t, t1:t + T_SHIFT, k:'shift', lab:'image shift to hole ' + (h + 1),
                hole:h, pos:pos }); t += T_SHIFT;
      ev.push({ t0:t, t1:t + texp, k:'exp', lab:'EXPOSURE, hole ' + (h + 1) + ' of ' + n,
                hole:h, pos:pos }); t += texp;
      movies++;
      ev.push({ t0:t, t1:t + T_READ, k:'read', lab:'readout + save', hole:h, pos:pos, done:movies });
      t += T_READ;
    }
    pos++;
  }
  const steady = (T_SHIFT + texp + T_READ) + (T_STAGE + T_AF / affreq) / n + (T_EUC + T_MAP) / 70;
  schedCache[key] = { ev:ev, rate:3600 / steady, cycle:steady };
  return schedCache[key];
}
/* hole positions of a group of n, hex-packed around the stage position */
function groupHoles(n) {
  const out = [], pitch = 1.3;
  const ring = [[0,0]];
  for (let j = -3; j <= 3; j++) for (let i = -3; i <= 3; i++) {
    if (i === 0 && j === 0) continue;
    ring.push([(i + (j % 2 ? 0.5 : 0)) * pitch, j * pitch * 0.866]);
  }
  ring.sort((a, b) => (a[0]*a[0]+a[1]*a[1]) - (b[0]*b[0]+b[1]*b[1]));
  for (let i = 0; i < n && i < ring.length; i++) out.push(ring[i]);
  return out;
}
const KCOL = { map:'ac5', euc:'ac5', stage:'ac2', af:'ac4', shift:'tx3', exp:'ac3', read:'ac' };

CX.widget('w14-acquire', {
  title: 'One acquisition cycle, in real time',
  caption: 'Press play to run the schedule of Example 14.6 at wall-clock speed: square map and ' +
           'eucentric height when the square changes, then stage move, autofocus, and a burst of ' +
           'beam-image-shifted exposures. Only the green blocks produce data. Pause at any time ' +
           'and drag the clock to step through the cycle, or change the group size and watch the ' +
           'movies-per-hour counter respond.',
  width: 920, height: 412,
  controls: [
    { id:'go',   label:'Play', type:'play', value:false },
    { id:'tt',   label:'Session clock', min:0, max:SESSION, step:0.5, value:0, unit:'s' },
    { id:'n',    label:'Holes per stage position', min:1, max:12, step:1, value:9 },
    { id:'texp', label:'Exposure time', min:1, max:6, step:0.5, value:3, unit:'s' },
    { id:'af',   label:'Autofocus every N positions', min:1, max:6, step:1, value:1 },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const tt = CXV.timeline(v, ctx, { play:'go', pos:'tt', max:SESSION, period:18, integer:false });
    const S = schedule(v.n, v.texp, v.af);
    let cur = S.ev[0], done = 0, idx = 0;
    for (let i = 0; i < S.ev.length; i++) {
      const e = S.ev[i];
      if (e.k === 'read' && e.t1 <= tt) done = e.done;
      if (tt >= e.t0 && tt < e.t1) { cur = e; idx = i; }
    }
    const holes = groupHoles(v.n);

    /* ---------- left: the square and the group ---------- */
    const cx = 140, cy = 206, pitch = 1.3, sc = 25;
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'alphabetic';
    g.fillStyle = T.tx2;
    g.fillText('stage position ' + ((cur.pos || 0) + 1) + ': a group of ' + v.n +
               ' holes', 12, 20);
    g.fillStyle = T.tx3;
    g.fillText('reached by image shift, no stage motion', 12, 36);
    /* background lattice */
    for (let j = -4; j <= 4; j++) for (let i = -4; i <= 4; i++) {
      const hx = (i + (j % 2 ? 0.5 : 0)) * pitch, hy = j * pitch * 0.866;
      const X = cx + hx * sc, Y = cy - hy * sc;
      if (X < 24 || X > 256 || Y < 54 || Y > 356) continue;
      g.beginPath(); g.arc(X, Y, 0.42 * pitch * sc, 0, 2 * Math.PI);
      g.fillStyle = T.pane; g.fill();
      g.strokeStyle = T.line; g.lineWidth = 1; g.stroke();
    }
    /* group holes, filled as they are acquired */
    const curHole = (cur.hole == null) ? -1 : cur.hole;
    const nDoneHere = (cur.k === 'read') ? curHole + 1 : Math.max(0, curHole);
    for (let i = 0; i < holes.length; i++) {
      const X = cx + holes[i][0] * sc, Y = cy - holes[i][1] * sc;
      const acq = i < nDoneHere;
      g.beginPath(); g.arc(X, Y, 0.42 * pitch * sc, 0, 2 * Math.PI);
      g.fillStyle = acq ? T.ac3 : T.bg;
      g.globalAlpha = acq ? 0.40 : 1; g.fill(); g.globalAlpha = 1;
      g.strokeStyle = (i === curHole) ? T.ac3 : (acq ? T.ac3 : T.tx3);
      g.lineWidth = (i === curHole) ? 2.4 : 1.2; g.stroke();
      g.fillStyle = acq ? T.ac3 : T.tx3;
      g.font = '9px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText(String(i + 1), X, Y);
      g.textAlign = 'left'; g.textBaseline = 'alphabetic';
      g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    }
    /* the beam */
    let bx = cx, by = cy;
    if (curHole >= 0) {
      const target = holes[curHole];
      if (cur.k === 'shift' && curHole > 0) {
        const prev = holes[curHole - 1];
        const u = CXV.ease(CX.clamp((tt - cur.t0) / (cur.t1 - cur.t0), 0, 1));
        bx = cx + CXV.lerp(prev[0], target[0], u) * sc;
        by = cy - CXV.lerp(prev[1], target[1], u) * sc;
      } else { bx = cx + target[0] * sc; by = cy - target[1] * sc; }
      g.beginPath(); g.arc(bx, by, 0.42 * pitch * sc + 6, 0, 2 * Math.PI);
      g.strokeStyle = T.ac3; g.lineWidth = 1.6;
      g.globalAlpha = cur.k === 'exp' ? 0.35 + 0.5 * Math.abs(Math.sin(6 * tt)) : 0.28;
      g.stroke(); g.globalAlpha = 1;
    }
    /* status line for the non-exposing states */
    const STAT = { map:'acquiring the square map', euc:'measuring eucentric height',
                   stage:'stage moving to the next position', af:'autofocus on carbon',
                   shift:'deflectors moving the image', exp:'recording a movie',
                   read:'reading out and saving' };
    g.textAlign = 'center';
    g.fillStyle = (cur.k === 'exp') ? T.ac3 : (cur.k === 'af' ? T.ac4 : T.tx2);
    g.fillText(STAT[cur.k] || '', cx, 378);
    g.textAlign = 'left';

    /* ---------- right: gantt + counters ---------- */
    const gx = 300, gw = 606, gy = 60, gh = 150;
    const win = 60, t0w = Math.max(0, tt - win * 0.72), t1w = t0w + win;
    g.fillStyle = T.tx2;
    g.fillText('acquisition timeline (' + win + ' s window)', gx, 20);
    g.strokeStyle = T.line; g.lineWidth = 1;
    g.strokeRect(gx + 0.5, gy + 0.5, gw, gh);
    const KINDS = ['map','euc','stage','af','shift','exp','read'];
    const LABS  = { map:'square map', euc:'eucentric', stage:'stage move', af:'autofocus',
                    shift:'image shift', exp:'EXPOSURE', read:'readout/save' };
    const rowH = gh / KINDS.length;
    g.font = '10px ui-sans-serif,system-ui,sans-serif';
    for (let r = 0; r < KINDS.length; r++) {
      g.fillStyle = T.tx3; g.textAlign = 'right';
      g.fillText(LABS[KINDS[r]], gx - 6, gy + rowH * (r + 0.5) + 3.5);
      g.strokeStyle = T.line; g.globalAlpha = 0.4;
      g.beginPath(); g.moveTo(gx, gy + rowH * r); g.lineTo(gx + gw, gy + rowH * r); g.stroke();
      g.globalAlpha = 1;
    }
    g.textAlign = 'left';
    for (let i = 0; i < S.ev.length; i++) {
      const e = S.ev[i];
      if (e.t1 < t0w || e.t0 > t1w) continue;
      const r = KINDS.indexOf(e.k);
      const x0 = gx + (Math.max(e.t0, t0w) - t0w) / win * gw;
      const x1 = gx + (Math.min(e.t1, t1w) - t0w) / win * gw;
      g.fillStyle = T[KCOL[e.k]];
      g.globalAlpha = (e.t1 <= tt) ? 0.35 : (e.t0 <= tt ? 0.95 : 0.6);
      g.fillRect(x0, gy + rowH * r + 2, Math.max(1.5, x1 - x0), rowH - 4);
      g.globalAlpha = 1;
    }
    const px = gx + (tt - t0w) / win * gw;
    g.strokeStyle = T.tx; g.lineWidth = 1.6;
    g.beginPath(); g.moveTo(px, gy - 4); g.lineTo(px, gy + gh + 4); g.stroke();

    /* counters */
    const inst = tt > 1 ? 3600 * done / tt : 0;
    g.font = '13px ui-sans-serif,system-ui,sans-serif';
    g.fillStyle = T.tx;
    g.fillText('clock', gx, gy + gh + 36);
    g.fillText('movies', gx + 150, gy + gh + 36);
    g.fillText('this run', gx + 300, gy + gh + 36);
    g.fillText('steady state', gx + 450, gy + gh + 36);
    g.font = '22px ui-sans-serif,system-ui,sans-serif';
    g.fillStyle = T.ac;  g.fillText(fmt(tt, 1) + ' s', gx, gy + gh + 62);
    g.fillStyle = T.ac3; g.fillText(String(done), gx + 150, gy + gh + 62);
    g.fillStyle = T.ac3; g.fillText(fmt(inst, 0) + '/h', gx + 300, gy + gh + 62);
    g.fillStyle = T.ac2; g.fillText(fmt(S.rate, 0) + '/h', gx + 450, gy + gh + 62);
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.fillStyle = T.tx2;
    g.fillText('now: ' + cur.lab, gx, gy + gh + 86);
    g.fillStyle = T.tx3;
    g.fillText('a square change is drawn every ' + SQ_EVERY_SHOWN + ' stage positions so that one',
               gx, gy + gh + 104);
    g.fillText('fits in the window; the arithmetic uses the real 70 holes per square',
               gx, gy + gh + 120);

    const duty = v.texp / S.cycle;
    ctx.readout(
      'Steady-state cycle: ' + fmt(T_SHIFT + v.texp + T_READ, 1) + ' s per exposure + ' +
      fmt((T_STAGE + T_AF / v.af) / v.n, 2) + ' s share of the stage move and autofocus + ' +
      fmt((T_EUC + T_MAP) / 70, 2) + ' s share of the square overhead = <b>' +
      fmt(S.cycle, 2) + ' s per movie</b> \u2192 <b>' + fmt(S.rate, 0) + ' movies/h</b>' +
      '<br>Shutter duty cycle <b>' + fmt(100 * duty, 1) + '%</b>' +
      ' <span class="k">- the fraction of booked microscope time that is actually ' +
      'recording electrons. Raising the group size is the only lever that divides the stage ' +
      'move; raising the exposure time raises the numerator and the denominator together.</span>'
    );
  }
});

/* ====================================================================== */
/* 4.  Session planner                                                     */
/* ====================================================================== */
const D_REF = 2.90, N_REF = 80000;                /* Chapter 9, Example 9.10 */
function resolutionFor(nAsu, B) {
  const inv = 1 / (D_REF * D_REF) + (2 / B) * Math.log(Math.max(1, nAsu) / N_REF);
  return inv > 1 / 100 ? 1 / Math.sqrt(inv) : 10;
}
function rateFor(n, texp, affreq) {
  const cyc = (T_SHIFT + texp + T_READ) + (T_STAGE + T_AF / affreq) / n + (T_EUC + T_MAP) / 70;
  return 3600 / cyc;
}

CX.widget('w14-plan', {
  title: 'Session planner: particles in, hours and angstroms out',
  caption: 'Set the particle count you need and the collection strategy; the planner returns the ' +
           'movies, the hours and the resolution those particles should support, using the ' +
           'Rosenthal-Henderson relation of Chapter 9 anchored on its worked example (80 000 ' +
           'asymmetric units at 2.90 A, B = 86 A2). Watch what happens to the curve past the ' +
           'knee: beyond a point, more microscope time is the wrong intervention.',
  width: 920, height: 400,
  controls: [
    { id:'N',    label:'Particles needed', min:50000, max:1500000, step:25000, value:400000,
      fmt: x => (x / 1000) + 'k' },
    { id:'ppm',  label:'Useful particles per movie', min:10, max:400, step:10, value:100 },
    { id:'n',    label:'Holes per stage position', min:1, max:16, step:1, value:9 },
    { id:'texp', label:'Exposure time', min:1, max:6, step:0.5, value:3, unit:'s' },
    { id:'B',    label:'B-factor', min:40, max:200, step:2, value:86, unit:AA + '2' },
    { id:'sym',  label:'Symmetry', type:'select', value:1,
      options:[[1,'C1'],[2,'C2'],[4,'D2'],[7,'D7'],[24,'O (apoferritin)'],[60,'icosahedral']] },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const sym = +v.sym;
    const rate = rateFor(v.n, v.texp, 1);
    const movies = v.N / v.ppm;
    const hours = movies / rate;
    const dNow = resolutionFor(v.N * sym, v.B);

    /* ---------- resolution against microscope hours ---------- */
    const hs = CX.linspace(0.5, 48, 200);
    const ds = CX.map(hs, h => resolutionFor(h * rate * v.ppm * sym, v.B));
    const p = ctx.plot({
      rect: [0, 0, 560, 340],
      xlim: [0, 48], ylim: [Math.max(1.2, Math.min.apply(null, Array.prototype.slice.call(ds)) - 0.25), 5.0],
      xlabel: 'microscope hours of collection', ylabel: 'expected resolution d (' + AA + ')',
      margin: { l:66, r:18, t:28, b:46 },
      title: 'Diminishing returns',
      xticks: [0, 6, 12, 18, 24, 30, 36, 42, 48],
    });
    p.line(hs, ds, { color:T.ac, width:2, label:'this strategy' });
    const ds2 = CX.map(hs, h => resolutionFor(h * rateFor(1, v.texp, 1) * v.ppm * sym, v.B));
    p.line(hs, ds2, { color:T.tx3, width:1.4, dash:[5,4], label:'one hole per stage move' });
    for (let i = 1; i <= 2; i++) {
      p.vline(24 * i, { color:T.line, dash:[2,4] });
      p.ann(24 * i, p.ylim[0] + 0.07, ' day ' + i, { color:T.tx3, align:'left' });
    }
    if (hours <= 48) {
      p.points([hours], [dNow], { color:T.ac4, size:5.5 });
      p.ann(hours, dNow, '  ' + fmt(hours, 1) + ' h \u2192 ' + fmt(dNow, 2) + ' ' + AA,
            { color:T.ac4, align:'left', box:true, dy:-10 });
      p.vline(hours, { color:T.ac4, dash:[4,4] });
    }
    p.legend({ loc:'tr' });

    /* ---------- time budget bar ---------- */
    const cyc = (T_SHIFT + v.texp + T_READ) + (T_STAGE + T_AF) / v.n + (T_EUC + T_MAP) / 70;
    const parts = [
      ['exposure', v.texp, 'ac3'],
      ['readout/save', T_READ, 'ac'],
      ['image shift', T_SHIFT, 'tx3'],
      ['stage move', T_STAGE / v.n, 'ac2'],
      ['autofocus', T_AF / v.n, 'ac4'],
      ['square setup', (T_EUC + T_MAP) / 70, 'ac5'],
    ];
    const bx = 596, bw = 310, by = 56, bh = 26;
    g.font = '11.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'alphabetic';
    g.fillStyle = T.tx2;
    g.fillText('where ' + fmt(cyc, 2) + ' s per movie goes', bx, 32);
    let xx = bx;
    for (let i = 0; i < parts.length; i++) {
      const w = parts[i][1] / cyc * bw;
      g.fillStyle = T[parts[i][2]];
      g.fillRect(xx, by, Math.max(1, w), bh);
      xx += w;
    }
    g.strokeStyle = T.line; g.lineWidth = 1; g.strokeRect(bx + 0.5, by + 0.5, bw, bh);
    let ly = by + bh + 22;
    for (let i = 0; i < parts.length; i++) {
      g.fillStyle = T[parts[i][2]];
      g.fillRect(bx, ly - 8, 10, 10);
      g.fillStyle = T.tx2;
      g.fillText(parts[i][0] + '  ' + fmt(parts[i][1], 2) + ' s  (' +
                 fmt(100 * parts[i][1] / cyc, 0) + '%)', bx + 16, ly);
      ly += 17;
    }
    /* numbers block */
    ly += 10;
    g.font = '12px ui-sans-serif,system-ui,sans-serif';
    const lines = [
      ['movies to collect', Math.round(movies).toLocaleString()],
      ['throughput', fmt(rate, 0) + ' movies/h'],
      ['collection time', fmt(hours, 1) + ' h  (' + fmt(hours / 12, 1) + ' nights)'],
      ['realistic, at 78% of plan', fmt(hours / 0.78, 1) + ' h'],
      ['asymmetric units', (v.N * sym).toLocaleString()],
      ['expected resolution', fmt(dNow, 2) + ' ' + AA],
    ];
    for (let i = 0; i < lines.length; i++) {
      g.fillStyle = T.tx3; g.fillText(lines[i][0], bx, ly);
      g.fillStyle = i === lines.length - 1 ? T.ac3 : T.tx;
      g.textAlign = 'right'; g.fillText(lines[i][1], bx + bw, ly); g.textAlign = 'left';
      ly += 19;
    }

    const gain = resolutionFor(v.N * sym, v.B) - resolutionFor((v.N + rate * v.ppm) * sym, v.B);
    ctx.readout(
      '<b>' + Math.round(movies).toLocaleString() + ' movies</b> at ' + fmt(rate, 0) +
      '/h = <b>' + fmt(hours, 1) + ' h</b> of collection (budget ' + fmt(hours / 0.78, 1) +
      ' h for the real thing), giving ' + (v.N * sym).toLocaleString() +
      ' asymmetric units and about <b>' + fmt(dNow, 2) + ' ' + AA + '</b> at B = ' + v.B +
      ' ' + AA + '2.' +
      '<br>The next hour of collection adds ' + Math.round(rate * v.ppm).toLocaleString() +
      ' particles and buys <b>' + fmt(1000 * gain, 1) + ' m' + AA + '</b> of resolution. ' +
      '<span class="k">Anchored on Chapter 9, Example 9.10: ln N = c + (B/2)/d&#178; through ' +
      '80 000 asymmetric units at 2.90 ' + AA + '. The anchor is empirical, so treat the ' +
      'absolute number as an expectation with a factor-of-two uncertainty and the ' +
      '<em>shape</em> of the curve as the reliable part.</span>'
    );
  }
});
})();
