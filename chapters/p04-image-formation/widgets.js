/* Primer P4 - How an image forms: interactives.
   Each CX.widget(...) below fills the <div id="wp04-..."> of the same name in index.html.

   Conventions (the same as chapter 6 of the in-depth course):
     chi(k) = pi*lambda*k^2*(Cs*lambda^2*k^2/2 - df), defocus df > 0 for underfocus, so chi < 0 at underfocus;
     the scattered wave reaches the image turned by 90 deg - chi relative to the unscattered wave;
     "contrast transferred" T = -sin(chi) is positive when protein appears dark.
   A weak absorption (amplitude contrast W) adds to the phase contrast at underfocus: T = -sin(chi - asin W). */
(function () {
"use strict";
const S = CXS, P = CX.PH, TAU = S.TAU, DEG = Math.PI / 180;
const LAM = P.lambda(300e3);            /* 0.0197 angstrom at 300 kV */
const CS = 2.7, W = 0.07;               /* spherical aberration (mm); amplitude-contrast fraction */
const chi = (k, dfA, cs) => P.chi(k, LAM, cs == null ? CS : cs, dfA);
const transfer = (k, dfA, extra) => -Math.sin(chi(k, dfA) - Math.asin(W) - (extra || 0));

/* ====================================================================== */
/* 1. Three fates of an electron                                          */
/* ====================================================================== */
(function () {
  const LEL = 575, LIN = 350;           /* elastic / inelastic mean free path in vitreous ice at 300 kV, nm */
  const r = CX.rng(21), EL = [], ATOMS = [];
  for (let i = 0; i < 90; i++) EL.push({ x: 50 + r() * 470, r1: r(), r2: r(), ang: (r() < 0.5 ? -1 : 1) * (0.25 + 0.5 * r()), off: (i + r()) / 90 });
  for (let i = 0; i < 420; i++) ATOMS.push([r(), r()]);

  CX.widget('wp04-fates', {
    primary: ['th'],
    presets: [
      { label: 'Thin ice', values: { th: 50 } },
      { label: 'Thick ice', values: { th: 400 } },
    ],
    title: 'Three fates of an electron', animate: true,
    caption: 'Electrons rain down on a slab of vitreous ice at 300 kV. Cyan: passed straight through. Green: scattered elastically, ' +
             'direction changed, energy kept. Red: scattered inelastically, energy left behind in the sample (the flash). Make the slab thicker and watch the cyan ones run out.',
    width: 880, height: 400,
    controls: [
      { id: 'th', label: 'Sample thickness', min: 10, max: 600, step: 10, value: 50, unit: 'nm' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), t = v.th, pin = 1 - Math.exp(-t / LIN), pel = 1 - Math.exp(-t / LEL);
      const y0 = 130, h = 16 + t / 600 * 150, ym = y0 + h / 2;
      S.rrect(g, 30, y0, 510, h, 4, { fill: S.rgba(T.ac, 0.1), color: T.line });
      const na = Math.round(40 + 380 * t / 600);
      for (let i = 0; i < na; i++) S.circle(g, 36 + ATOMS[i][0] * 498, y0 + 3 + ATOMS[i][1] * (h - 6), 1.6, { fill: T.tx3, alpha: 0.7 });
      S.text(g, 'vitreous ice, ' + t + ' nm', 36, y0 - 10, { size: 11.5, color: T.tx3 });
      EL.forEach(e => {
        const fate = e.r1 < pin ? 2 : e.r2 < pel ? 1 : 0;                 /* 0 none, 1 elastic only, 2 inelastic */
        const y = 14 + S.loop(v.t * 0.22 + e.off, 1) * 380;
        let x = e.x, col = T.ac;
        if (y > ym && fate) {
          const slope = fate === 1 ? Math.tan(e.ang) : Math.tan(e.ang * 0.12);
          x = e.x + slope * (y - ym); col = fate === 1 ? T.ac3 : T.ac4;
          if (fate === 2) { const a = 1 - (y - ym) / 90; if (a > 0) S.glow(g, e.x, ym, 16, T.ac2, 0.9 * a); }
        }
        if (x > 26 && x < 544) S.glow(g, x, y, 5.5, col, 0.95);
      });
      /* tally */
      const f = [(1 - pin) * (1 - pel), (1 - pin) * pel, pin];
      const rows = [['unscattered', 'passes straight through', T.ac], ['elastic only', 'carries the image', T.ac3], ['inelastic', 'damage and fog', T.ac4]];
      S.text(g, 'Out of every 100 electrons', 580, 36, { size: 12.5, bold: true, color: T.tx });
      rows.forEach((row, i) => {
        const y = 70 + i * 92;
        S.text(g, row[0], 580, y, { size: 13, bold: true, color: row[2] });
        S.text(g, row[1], 580, y + 18, { size: 11.5, color: T.tx3 });
        S.rrect(g, 580, y + 32, 230, 16, 3, { fill: T.pane, color: T.line });
        S.rrect(g, 580, y + 32, 230 * f[i], 16, 3, { fill: row[2] });
        S.text(g, (f[i] * 100).toFixed(0), 820, y + 40, { size: 13, bold: true, color: row[2], mono: true });
      });
      S.text(g, '\u201cinelastic\u201d counts every electron that lost\nenergy at least once', 580, 352, { size: 11, color: T.tx3 });
      api.readout('<span class="k">on average an electron scatters every</span> <b>218 nm</b> <span class="k">of ice (elastic every ' + LEL + ' nm, inelastic every ' + LIN +
        ' nm)</span> \u00b7 <span class="k">scattering events in this sample, on average</span> <b>' + (t / 218).toFixed(2) + '</b>' +
        (t > 300 ? '<br>Beyond about 300 nm most electrons have lost energy, and many have scattered more than once: the image degrades quickly.' :
          t <= 60 ? '<br>A thin film: ' + (100 * f[0]).toFixed(0) + ' % pass without scattering in this independent-Poisson model.' : '') +
        '<br><span class="k">Illustrative ice mean free paths; derivation and assumptions: in-depth chapter 4.</span>');
    },
  });
})();

/* ====================================================================== */
/* 2. A phase object dents the wavefront                                  */
/* ====================================================================== */
(function () {
  const X0 = 40, X1 = 840, LAMPX = 27, SY = 150, SH = 38;
  const prof = x => Math.exp(-Math.pow((x - 290) / 62, 2)) + 0.62 * Math.exp(-Math.pow((x - 610) / 40, 2));
  CX.widget('wp04-phaseobject', {
    primary: ['ph'],
    title: 'The sample dents the wavefront', animate: true,
    caption: 'Each line is a crest of one electron wave, travelling down. Where it crosses protein (amber) the crest is pushed out of step with the rest. ' +
             'The effect is drawn much larger than life so that you can see it. The crests stay just as strong, so the detector at the bottom counts the same everywhere.',
    width: 880, height: 400,
    controls: [
      { id: 'ph', label: 'Phase shift caused by the protein', min: 0, max: 180, step: 5, value: 90, unit: '\u00b0' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      S.rrect(g, X0, SY, X1 - X0, SH, 4, { fill: S.rgba(T.ac, 0.1), color: T.line });
      g.save(); g.fillStyle = S.rgba(T.ac2, 0.45);
      g.beginPath(); g.ellipse(290, SY + SH / 2, 92, SH / 2 - 3, 0, 0, TAU); g.fill();
      g.beginPath(); g.ellipse(610, SY + SH / 2, 58, SH / 2 - 8, 0, 0, TAU); g.fill(); g.restore();
      S.text(g, 'ice', X0 + 8, SY + SH / 2, { size: 11.5, color: T.tx3 });
      S.text(g, 'protein', 290, SY + SH / 2, { size: 11.5, color: T.tx, align: 'center' });
      S.text(g, 'protein', 610, SY + SH / 2, { size: 11.5, color: T.tx, align: 'center' });
      S.text(g, 'flat wave arrives', X0, 16, { size: 11.5, color: T.ac });
      const top = 30, bot = 318, span = Math.ceil((bot - top) / LAMPX) * LAMPX;
      for (let n = 0; n * LAMPX < span; n++) {
        const yn = top + (v.t * 22 + n * LAMPX) % span;
        if (yn > bot) continue;
        const depth = S.clamp01((yn - SY) / SH);
        if (depth > 0 && v.ph > 0) S.line(g, X0, yn, X1, yn, { color: T.tx3, width: 1, dash: [2, 5], alpha: 0.5 });
        const pts = [];
        for (let x = X0; x <= X1; x += 6) pts.push([x, yn + depth * v.ph / 360 * LAMPX * prof(x)]);
        S.path(g, pts, { color: T.ac, width: 2.2, alpha: yn < top + 12 ? (yn - top) / 12 : 1 });
      }
      /* detector */
      S.rrect(g, X0, 374, X1 - X0, 12, 2, { fill: S.rgba(T.ac3, 0.35), color: T.ac3 });
      S.line(g, X0, 340, X1, 340, { color: T.ac2, width: 2.5 });
      S.text(g, 'electrons counted by the detector: the same everywhere', (X0 + X1) / 2, 356, { size: 11.5, color: T.ac2, align: 'center' });
      api.readout('<span class="k">shown</span> <b>' + v.ph + '\u00b0</b> = ' + (v.ph / 360).toFixed(2) + ' of a wavelength, or <b>' + (v.ph / 360 * LAM * 100).toFixed(2) +
        ' pm</b> at 300 kV \u00b7 <span class="k">calculated example:</span> 5 nm of protein replacing ice, with a 3.4 V potential difference, gives <b>6.4\u00b0</b>; not a calibrated measurement from the density map.');
    },
  });
})();

/* ====================================================================== */
/* 3. Adding two waves: arrows on a clock                                 */
/* ====================================================================== */
(function () {
  const PRESET = [0, 180, 90, null];
  let lastStep = -1;
  CX.widget('wp04-phasor', {
    primary: ['phi', 'spin'],
    title: 'Adding a small wave to a large one', animate: true,
    caption: 'Left: each wave as an arrow. Length is the height of the wave, direction is its phase. Right: the same waves drawn out. ' +
             'The detector responds only to the length of the green total, squared. The dashed circle marks the length of the large wave alone.',
    width: 880, height: 400,
    controls: [
      { id: 'phi', label: 'How far the small wave is out of step', min: 0, max: 360, step: 5, value: 0, unit: '\u00b0' },
      { id: 'a', label: 'Height of the small wave', min: 0.05, max: 0.5, step: 0.05, value: 0.15, fmt: x => (x * 100).toFixed(0), unit: '% of the large one' },
      { id: 'spin', type: 'check', label: 'Let time run (the whole picture turns; lengths do not change)', value: true },
    ],
    steps: [
      { title: 'In step', text: 'The small wave rises and falls together with the large one. The arrows point the same way, the total is <b>longer</b>, and the detector counts more electrons.' },
      { title: 'Exactly out of step', text: 'Half a cycle apart, the small wave is at its trough when the large one is at its crest. The arrows oppose, the total is <b>shorter</b>, and the detector counts fewer electrons.' },
      { title: 'A quarter cycle apart', text: 'At 90\u00b0 the small arrow sits at a right angle on the tip of the large one. The total is turned a little but is almost exactly <b>the same length</b>. The detector cannot tell that the small wave is there. This is what a phase object gives you.' },
      { title: 'Try it', text: 'Drag the first slider through a full turn and watch the count swing above and below 100. The small wave is always the same size; only its phase decides whether it shows. The whole of phase-contrast imaging is the art of <b>changing that phase</b>.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (v.step !== lastStep) { lastStep = v.step; if (PRESET[v.step] !== null) api.set('phi', PRESET[v.step]); }
      const R = 118, ox = 185, oy = 200, rot = v.spin ? v.t * 1.3 : 0, ph = v.phi * DEG;
      const ux = Math.cos(rot), uy = -Math.sin(rot), sx = v.a * Math.cos(rot + ph), sy = -v.a * Math.sin(rot + ph);
      const tot = Math.hypot(1 + v.a * Math.cos(ph), v.a * Math.sin(ph));
      S.line(g, ox - 172, oy, ox + 172, oy, { color: T.line, width: 1 }); S.line(g, ox, oy - 172, ox, oy + 172, { color: T.line, width: 1 });
      S.circle(g, ox, oy, R, { color: T.tx3, width: 1.2, dash: [4, 5] });
      S.arrow(g, ox, oy, ox + R * (ux + sx), oy + R * (uy + sy), { color: T.ac3, width: 4.5, head: 12 });
      S.arrow(g, ox, oy, ox + R * ux, oy + R * uy, { color: T.ac, width: 2.5, head: 10 });
      S.arrow(g, ox + R * ux, oy + R * uy, ox + R * (ux + sx), oy + R * (uy + sy), { color: T.ac2, width: 2.5, head: 9 });
      S.text(g, 'large wave (unscattered)', 20, 380, { size: 11.5, color: T.ac });
      S.text(g, 'small wave (scattered)', 190, 380, { size: 11.5, color: T.ac2 });
      S.text(g, 'total', 340, 380, { size: 11.5, color: T.ac3, bold: true });
      /* the waves themselves */
      const wx0 = 400, wx1 = 860, wy = 130, A = 62, pts = [[], [], []];
      S.line(g, wx0, wy, wx1, wy, { color: T.line, width: 1 });
      for (let x = wx0; x <= wx1; x += 3) {
        const th = (x - wx0) / 150 * TAU - rot;
        const a = Math.cos(th), b = v.a * Math.cos(th - ph);
        pts[0].push([x, wy - A * a]); pts[1].push([x, wy - A * b]); pts[2].push([x, wy - A * (a + b)]);
      }
      [[-1, T.tx3], [1, T.tx3]].forEach(s => S.line(g, wx0, wy + s[0] * A, wx1, wy + s[0] * A, { color: s[1], width: 1, dash: [4, 5] }));
      S.path(g, pts[0], { color: T.ac, width: 2 }); S.path(g, pts[1], { color: T.ac2, width: 2 }); S.path(g, pts[2], { color: T.ac3, width: 3.2 });
      /* what the detector counts */
      const c0 = 100, c1 = 100 * tot * tot, bw = 300 / 240;
      S.text(g, 'Electrons the detector counts', wx0, 252, { size: 12.5, bold: true, color: T.tx });
      S.rrect(g, wx0, 270, c0 * bw, 20, 3, { fill: S.rgba(T.ac, 0.75) }); S.text(g, 'large wave alone: 100', wx0 + c0 * bw + 10, 280, { size: 12, color: T.ac });
      S.rrect(g, wx0, 302, c1 * bw, 20, 3, { fill: T.ac3 }); S.text(g, 'both waves: ' + c1.toFixed(0), wx0 + c1 * bw + 10, 312, { size: 12, color: T.ac3, bold: true });
      const d = c1 - 100;
      const hidden = Math.abs(Math.cos(ph)) < 0.02;
      S.text(g, hidden ? 'changed by only ' + d.toFixed(1) + ' %: the small wave is hidden' : d > 0 ? 'brighter by ' + d.toFixed(0) + ' %' : 'darker by ' + (-d).toFixed(0) + ' %',
        wx0, 346, { size: 13, bold: true, color: hidden ? T.ac4 : T.tx });
      api.readout('<span class="k">out of step by</span> <b>' + v.phi + '\u00b0</b> \u00b7 <span class="k">length of the total</span> <b>' + tot.toFixed(3) +
        '</b> \u00b7 <span class="k">count = length\u00b2 \u00d7 100 =</span> <b>' + c1.toFixed(1) + '</b>');
    },
  });
})();

/* ====================================================================== */
/* 4. Let the wave travel: a focal series computed by Fresnel propagation */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview');
  const N = 256, NZ = 121, ZMAX = 3;                    /* samples across; rows; micrometres either side of the sample */
  const APIX = vol ? vol.apix : 2.107, L = N * APIX;
  const base = new Float64Array(N);                     /* phase profile, peak 1: a row of three molecules */
  if (vol) {
    const pr = vol.project(2), n = vol.n, row = new Float64Array(n);
    let lo = Infinity, hi = -Infinity;
    for (let x = 0; x < n; x++) { row[x] = (pr[(n / 2) * n + x] + pr[(n / 2 - 1) * n + x] + pr[(n / 2 + 1) * n + x]) / 3; lo = Math.min(lo, row[x]); hi = Math.max(hi, row[x]); }
    const sm = new Float64Array(n);                       /* smooth to about 8 angstrom so the two walls of the shell stand out */
    for (let x = 0; x < n; x++) { let s = 0, w = 0; for (let d = -4; d <= 4; d++) { const q = x + d; if (q < 0 || q >= n) continue; const g = Math.exp(-d * d / 4.5); s += g * (row[q] - lo); w += g; } sm[x] = s / w; }
    const top = CX.minmax(sm)[1];
    [16, 96, 176].forEach(o => { for (let x = 0; x < n; x++) base[o + x] = Math.max(0, sm[x] / top - 0.08) / 0.92; });
  }
  const K2 = new Float64Array(N); for (let j = 0; j < N; j++) { const f = (j < N / 2 ? j : j - N) / L; K2[j] = f * f; }
  let cacheKey = -1, I = null;
  function compute(phDeg) {                             /* I[z][x] for focus planes from +ZMAX (above) to -ZMAX (below) */
    const re0 = new Float64Array(N), im0 = new Float64Array(N), out = new Float32Array(NZ * N);
    for (let x = 0; x < N; x++) { const p = phDeg * DEG * base[x]; re0[x] = Math.cos(p); im0[x] = Math.sin(p); }
    CX.fft1(re0, im0, false);
    const re = new Float64Array(N), im = new Float64Array(N);
    for (let z = 0; z < NZ; z++) {
      const df = (ZMAX - 2 * ZMAX * z / (NZ - 1)) * 1e4;                      /* angstrom; > 0 = underfocus */
      for (let j = 0; j < N; j++) { const a = Math.PI * LAM * df * K2[j], c = Math.cos(a), s = Math.sin(a); re[j] = re0[j] * c - im0[j] * s; im[j] = re0[j] * s + im0[j] * c; }
      CX.fft1(re, im, true);
      for (let x = 0; x < N; x++) out[z * N + x] = re[x] * re[x] + im[x] * im[x];
    }
    return out;
  }
  const XS = CX.linspace(0, L / 10, N);

  CX.widget('wp04-propagate', {
    primary: ['z', 'go'],
    presets: [
      { label: 'In focus', values: { z: 0, go: false } },
      { label: 'Underfocus', values: { z: 1.2, go: false } },
      { label: 'Overfocus', values: { z: -1.2, go: false } },
    ],
    title: 'Contrast appears out of focus',
    caption: 'A real calculation. Top strip: the phase shift imposed by three apoferritin molecules side by side. Main picture: the brightness recorded when the microscope ' +
             'is focused on each plane above or below the sample. In focus (the middle line) there is nothing. Move the cursor away from focus and the molecules appear, ' +
             'dark above the sample and bright below it. Real protein shifts the phase by only a few degrees; the slider goes higher so that the fringes are easy to see.',
    width: 880, height: 470,
    controls: [
      { id: 'z', label: 'Plane in focus, relative to the sample', min: -3, max: 3, step: 0.05, value: 1.2,
        fmt: x => Math.abs(x) < 0.025 ? 'in focus' : Math.abs(x).toFixed(2) + (x > 0 ? ' \u00b5m above (underfocus)' : ' \u00b5m below (overfocus)') },
      { id: 'ph', label: 'Phase shift of the protein', min: 5, max: 60, step: 5, value: 20, unit: '\u00b0' },
      { id: 'go', type: 'play', label: 'Sweep through focus' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (v.go) { const z = Math.round(3 * Math.cos(v.t * 0.45) * 20) / 20; if (z !== v.z) api.set('z', z); }
      if (cacheKey !== v.ph) { I = compute(v.ph); cacheKey = v.ph; }
      const c = Math.min(0.9, 0.7 * v.ph * DEG);
      const p = api.plot({ rect: [0, 74, 590, 396], xlim: [0, L / 10], ylim: [-ZMAX, ZMAX], yticks: [-3, -2, -1, 0, 1, 2, 3], grid: false,
        yfmt: y => y === 0 ? 'sample' : Math.abs(y) + ' \u00b5m', xlabel: 'position across the sample (nm)', margin: { l: 66, r: 12, t: 6, b: 44 } });
      p.imshow(I, N, NZ, { cmap: 'gray', vmin: 1 - c, vmax: 1 + c, flip: false });
      p.hline(0, { color: T.ac2, dash: [3, 4] });
      p.hline(v.z, { color: T.ac, dash: null, width: 2 });
      p.ann(L / 10 - 0.4, 2.75, 'focused above the sample: underfocus', { align: 'right', color: '#fff', box: false });
      p.ann(L / 10 - 0.4, -2.75, 'focused below the sample: overfocus', { align: 'right', color: '#fff', box: false });
      /* the phase object, aligned with the picture */
      const pts = [[p.X(0), 66]];
      for (let x = 0; x < N; x++) pts.push([p.X(XS[x]), 66 - 46 * base[x]]);
      pts.push([p.X(L / 10), 66]);
      S.path(g, pts, { close: true, fill: S.rgba(T.ac2, 0.35), color: T.ac2, width: 1.5 });
      S.text(g, 'phase shift from the sample (peak ' + v.ph + '\u00b0)', p.X(0) + 4, 12, { size: 11.5, color: T.ac2 });
      /* brightness along the cursor */
      const zi = Math.round((ZMAX - v.z) / (2 * ZMAX) * (NZ - 1)), row = I.subarray(zi * N, zi * N + N), mm = CX.minmax(row);
      const q = api.plot({ rect: [590, 74, 290, 396], xlim: [0, L / 10], ylim: [1 - 1.15 * c, 1 + 1.15 * c], xlabel: 'position (nm)', ylabel: 'brightness',
        title: 'Along the blue line', margin: { l: 54, r: 10, t: 26, b: 44 }, nyticks: 4 });
      q.hline(1, { color: T.tx3 });
      q.line(XS, row, { color: T.ac, width: 2 });
      api.readout('<span class="k">focused</span> <b>' + (Math.abs(v.z) < 0.025 ? 'on the sample' : Math.abs(v.z).toFixed(2) + ' \u00b5m ' + (v.z > 0 ? 'above' : 'below') + ' the sample') +
        '</b> \u00b7 <span class="k">contrast (brightest minus darkest)</span> <b>' + ((mm[1] - mm[0]) * 100).toFixed(1) + ' %</b>' +
        ' \u00b7 <span class="k">the molecules appear</span> <b>' + (Math.abs(v.z) < 0.025 ? 'not at all' : v.z > 0 ? 'dark' : 'bright') + '</b><br><span class="k">' +
        CXV.provenance('apoferritin_overview') + ' \u00b7 300 kV, wave propagated mathematically (Fresnel propagation) with the full phase; no lens imperfections, no fading of fine detail</span>');
    },
  });
})();

/* ====================================================================== */
/* 5. The lens sorts the wave by angle (Abbe)                             */
/* ====================================================================== */
(function () {
  const AX = 330, YS = 56, YL = 186, F = 90, YB = YL + F, U = YL - YS, V = U * F / (U - F), YI = YL + V, M = V / U;
  CX.widget('wp04-abbe', {
    primary: ['d', 'ap'],
    title: 'The lens sorts the wave by angle', animate: true,
    caption: 'A sample with one regular spacing sends part of the wave straight on (cyan) and part off at an angle to either side (amber, violet). ' +
             'The lens gathers each direction into one spot in the back focal plane, then the three overlap again to rebuild the pattern, magnified. ' +
             'Make the spacing finer, then close the aperture until the image loses it.',
    width: 880, height: 530,
    controls: [
      { id: 'd', label: 'Spacing in the sample', min: 4, max: 40, step: 1, value: 12, unit: '\u00c5' },
      { id: 'ap', label: 'Objective aperture: finest detail let through', min: 8, max: 100, step: 2, value: 100, fmt: x => x >= 100 ? 'wide open' : (3.4 * F / x).toFixed(1) + ' \u00c5' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), s = 3.4 / v.d, spot = s * F, pass = spot <= v.ap, dpx = v.d * 2.4;
      S.line(g, AX, 20, AX, YI + 34, { color: T.tx3, width: 1, dash: [3, 5] });
      /* sample */
      for (let i = -Math.floor(96 / dpx); i * dpx <= 96; i++) S.circle(g, AX + i * dpx, YS, Math.min(4, dpx * 0.3), { fill: T.tx });
      S.text(g, 'sample: spacing ' + v.d + ' \u00c5', AX + 150, YS, { size: 12, color: T.tx });
      S.wavefronts(g, AX - 110, 14, 220, 32, { lambda: 9, phase: v.t * 6, color: T.ac, alpha: 0.45 });
      /* lens and planes */
      g.save(); g.fillStyle = S.rgba(T.ac5, 0.14); g.strokeStyle = T.ac5; g.lineWidth = 1.4;
      g.beginPath(); g.ellipse(AX, YL, 230, 13, 0, 0, TAU); g.fill(); g.stroke(); g.restore();
      S.text(g, 'objective lens', AX + 240, YL, { size: 12, color: T.ac5 });
      S.aperture(g, AX, YB, { halfW: 200, hole: v.ap >= 100 ? 150 : v.ap, thick: 5 });
      S.text(g, 'back focal plane:\none spot per spacing\n(the diffraction pattern)', AX + 212, YB + 4, { size: 12, color: T.tx2 });
      /* rays: three sample points, three directions */
      const dirs = [[0, T.ac], [s, T.ac2], [-s, T.ac5]];
      g.save(); g.lineDashOffset = -v.t * 26;
      dirs.forEach(dr => {
        const blocked = dr[0] !== 0 && !pass;
        [-34, 0, 34].forEach(x0 => {
          const xl = x0 + dr[0] * U, sl = dr[0] - xl / F;
          if (Math.abs(xl) > 226) return;
          const pts = [[AX + x0, YS], [AX + xl, YL], [AX + xl + sl * F, YB]];
          if (!blocked) pts.push([AX + xl + sl * V, YI]);
          S.path(g, pts, { color: dr[1], width: 1.5, dash: [9, 5], alpha: 0.9 });
        });
        S.glow(g, AX + dr[0] * F, YB, 9, dr[1], blocked ? 0.35 : 1);
      });
      g.restore();
      /* image */
      const iw = 150, strip = g.createLinearGradient(AX - iw, 0, AX + iw, 0), period = M * dpx, n = Math.max(2, Math.round(2 * iw / period * 8));
      for (let i = 0; i <= n; i++) {
        const x = -iw + 2 * iw * i / n, I = pass ? 0.5 + 0.5 * Math.cos(TAU * x / period) : 0.5;
        strip.addColorStop(i / n, S.mix(T.pane, T.ac3, 0.15 + 0.85 * I));
      }
      g.fillStyle = strip; g.fillRect(AX - iw, YI, 2 * iw, 22); g.strokeStyle = T.line; g.strokeRect(AX - iw + 0.5, YI + 0.5, 2 * iw, 22);
      S.text(g, pass ? 'image: the spacing is there, ' + M.toFixed(1) + '\u00d7 larger' : 'image: featureless. This spacing was\nstopped by the aperture', AX + 162, YI + 11, { size: 12, color: pass ? T.ac3 : T.ac4 });
      /* summary panel */
      S.panel(g, 628, 14, 240, 150, { title: 'The rule' });
      S.text(g, 'finer spacing\n\u2192 larger angle\n\u2192 spot further from the axis', 642, 78, { size: 12.5, color: T.tx });
      S.text(g, 'angle = wavelength \u00f7 spacing', 642, 136, { size: 12, color: T.ac2, mono: true });
      api.readout('<span class="k">spacing</span> <b>' + v.d + ' \u00c5</b> \u00b7 <span class="k">true scattering angle at 300 kV</span> <b>' + (LAM / v.d * 1000).toFixed(2) +
        ' mrad</b> (' + (LAM / v.d / DEG).toFixed(3) + '\u00b0; drawn about 170 times steeper) \u00b7 <span class="k">aperture passes detail down to</span> <b>' +
        (v.ap >= 100 ? 'everything shown' : (3.4 * F / v.ap).toFixed(1) + ' \u00c5') + '</b><br>An aperture in the back focal plane is a low-pass filter: it removes fine detail and leaves coarse detail untouched.');
    },
  });
})();

/* ====================================================================== */
/* 6. Building the CTF one spacing at a time                              */
/* ====================================================================== */
(function () {
  const KS = CX.linspace(0.002, 0.25, 500), KMAX = 0.25;
  CX.widget('wp04-build', {
    primary: ['k', 'go'],
    title: 'Each spacing gets its own turn of the arrow',
    caption: 'Choose a size of detail. Top left: its scattered wave takes a longer route than the unscattered wave when the microscope is out of focus. ' +
             'Bottom left: the extra route turns the amber arrow beyond its starting 90\u00b0. Right: how much of that detail therefore reaches the image. ' +
             'Press play to sweep from coarse to fine and draw the whole curve.',
    width: 880, height: 440,
    controls: [
      { id: 'k', label: 'Size of detail', min: 0.004, max: 0.25, step: 0.001, value: 0.03, fmt: x => (1 / x).toFixed(1), unit: '\u00c5' },
      { id: 'df', label: 'Defocus (underfocus)', min: 0.3, max: 3, step: 0.1, value: 1.0, unit: '\u00b5m' },
      { id: 'cs', type: 'check', label: 'Include the spherical aberration of the lens (2.7 mm)', value: true },
      { id: 'go', type: 'play', label: 'Sweep from coarse to fine' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), cs = v.cs ? CS : 0, dfA = v.df * 1e4;
      if (v.go) { const k = Math.round((0.004 + (KMAX - 0.004) * Math.pow(S.loop(v.t, 16), 1.5)) * 1000) / 1000; if (k !== v.k) api.set('k', k); }
      const x = chi(v.k, dfA, cs), extra = -x, extraDeg = extra / DEG, tr = -Math.sin(x);
      /* route sketch */
      const sx = 150, ys = 24, yl = 84, yd = 150, yf = yd + 10 + 9 * v.df, dx = 34 + 440 * v.k;
      S.text(g, 'sample', sx - 14, ys, { size: 11, align: 'right', color: T.tx2 }); S.circle(g, sx, ys, 4, { fill: T.tx });
      g.save(); g.fillStyle = S.rgba(T.ac5, 0.14); g.strokeStyle = T.ac5; g.beginPath(); g.ellipse(sx, yl, 148, 8, 0, 0, TAU); g.fill(); g.stroke(); g.restore();
      S.line(g, sx - 140, yd, sx + 140, yd, { color: T.ac3, width: 3, cap: 'butt' });
      S.text(g, 'plane recorded', sx - 140, yd + 13, { size: 11, color: T.ac3 });
      S.line(g, sx, ys, sx, yf, { color: T.ac, width: 2 });
      S.path(g, [[sx, ys], [sx + dx, yl], [sx, yf]], { color: T.ac2, width: 2 });
      S.circle(g, sx, yf, 3.5, { color: T.tx2, width: 1.5 }); S.text(g, 'where the lens\nbrings them together', sx + 10, yf + 8, { size: 10.5, color: T.tx3 });
      S.text(g, 'extra route:\n' + (extra / TAU).toFixed(2) + ' wavelengths', sx + dx + 8 > 236 ? 236 : sx + dx + 8, 40, { size: 11.5, color: T.ac2 });
      /* arrows */
      const ox = 96, oy = 314, R = 84, a = 34, ang = Math.PI / 2 + extra;
      S.line(g, ox - 80, oy, ox + R + 70, oy, { color: T.line, width: 1 });
      S.circle(g, ox, oy, R, { color: T.tx3, width: 1.2, dash: [4, 5] });
      S.arrow(g, ox, oy, ox + R + a * Math.cos(ang), oy - a * Math.sin(ang), { color: T.ac3, width: 4, head: 11 });
      S.arrow(g, ox, oy, ox + R, oy, { color: T.ac, width: 2.5, head: 10 });
      S.arrow(g, ox + R, oy, ox + R + a * Math.cos(ang), oy - a * Math.sin(ang), { color: T.ac2, width: 2.5, head: 9 });
      S.line(g, ox + R, oy, ox + R, oy - a - 8, { color: T.ac2, width: 1, dash: [2, 4], alpha: 0.7 });
      S.text(g, 'unscattered', ox + 6, oy + 14, { size: 11, color: T.ac });
      S.text(g, '90\u00b0 from scattering\n+ ' + (((extraDeg % 360) + 360) % 360).toFixed(0) + '\u00b0 from the route', 20, 202, { size: 11.5, color: T.ac2 });
      S.text(g, Math.abs(tr) < 0.12 ? 'total unchanged in length:\nthis detail is invisible' : tr > 0 ? 'total shorter:\nthis detail shows, dark' : 'total longer:\nthis detail shows, reversed',
        20, 436, { size: 11.5, color: Math.abs(tr) < 0.12 ? T.ac4 : T.ac3, baseline: 'bottom' });
      /* the curve */
      const p = api.plot({ rect: [300, 0, 580, 440], xlim: [0, KMAX], ylim: [-1.15, 1.15], xticks: [0.05, 0.1, 0.15, 0.2, 0.25], xfmt: k => (1 / k).toFixed(k > 0.14 ? 1 : 0) + ' \u00c5',
        xlabel: 'size of detail (coarse on the left, fine on the right)', ylabel: 'how much reaches the image', title: 'Contrast transferred', yticks: [-1, 0, 1],
        yfmt: y => y === 1 ? 'full' : y === -1 ? 'reversed' : 'none', margin: { l: 72, r: 14, t: 30, b: 46 } });
      const ys2 = CX.map(KS, k => -Math.sin(chi(k, dfA, cs)));
      p.hline(0, { color: T.tx3, dash: null });
      p.line(KS, ys2, { color: T.tx3, width: 1.2, alpha: 0.55 });
      let n = 0; while (n < KS.length && KS[n] <= v.k) n++;
      if (n > 1) p.line(KS.subarray(0, n), ys2.subarray(0, n), { color: T.ac3, width: 3 });
      p.vline(v.k, { color: T.ac2, dash: [3, 4] });
      p.points([v.k], [tr], { color: T.ac2, size: 6 });
      api.readout('<span class="k">detail of</span> <b>' + (1 / v.k).toFixed(1) + ' \u00c5</b> \u00b7 <span class="k">leaves the sample at</span> <b>' + (LAM * v.k * 1000).toFixed(2) +
        ' mrad</b> \u00b7 <span class="k">route longer by</span> <b>' + (extra / TAU).toFixed(2) + ' wavelengths</b> (' + (extra / TAU * LAM * 100).toFixed(2) + ' pm) \u00b7 <span class="k">transferred</span> <b>' +
        (tr * 100).toFixed(0) + ' %</b><br><span class="k">first detail lost completely (first zero) at</span> <b>' + firstZero(dfA, cs).toFixed(1) + ' \u00c5</b> \u00b7 more defocus moves it to coarser detail');
    },
  });
  function firstZero(dfA, cs) { for (let k = 0.003; k < 0.6; k += 0.0002) if (chi(k, dfA, cs) <= -Math.PI) return 1 / k; return NaN; }
})();

/* ====================================================================== */
/* 7. A simulated micrograph: image, power spectrum, CTF                  */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview');
  const N = 256, NN = N * N, APIX = vol ? vol.apix : 2.107, DK = 1 / (N * APIX), KNY = 0.5 / APIX;
  let Fre = null, Fim = null, Nre = null, Nim = null, noiseSeed = -1;
  function field() {                                   /* phase (radians): molecules + faint amorphous ice */
    const ph = new Float64Array(NN), n = vol.n, r = CX.rng(404);
    const views = [vol.project(2), vol.project(0), vol.rotproj(40, 55, 0)].map(pr => {
      const mm = CX.minmax(pr), o = new Float32Array(n * n);
      for (let i = 0; i < o.length; i++) { const y = (i / n | 0) - n / 2, x = i % n - n / 2, m = S.clamp01((30 - Math.hypot(x, y)) / 4); o[i] = m * Math.max(0, (pr[i] - mm[0]) / (mm[1] - mm[0]) - 0.1) / 0.9; }
      return o;
    });
    const placed = [];
    for (let tries = 0; tries < 400 && placed.length < 9; tries++) {
      const cx = 34 + r() * (N - 68), cy = 34 + r() * (N - 68);
      if (placed.some(q => Math.hypot(q[0] - cx, q[1] - cy) < 66)) continue;
      placed.push([cx, cy]);
      const pr = views[placed.length % 3], x0 = Math.round(cx - n / 2), y0 = Math.round(cy - n / 2);
      for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) ph[(y0 + y) * N + x0 + x] += 0.16 * pr[y * n + x];
    }
    for (let i = 0; i < NN; i++) ph[i] += 0.045 * CX.gaussian(r);
    return ph;
  }
  function init() { Fre = field(); Fim = new Float64Array(NN); CX.fft2(Fre, Fim, N, false); }
  function newNoise(seed) {
    const r = CX.rng(900 + seed * 31); Nre = new Float64Array(NN); Nim = new Float64Array(NN);
    for (let i = 0; i < NN; i++) Nre[i] = CX.gaussian(r);
    CX.fft2(Nre, Nim, N, false); noiseSeed = seed;
  }
  let key = '', img = null, ps = null, imgRange = null, psRange = null;
  function displayRange(data, fraction) {
    const sorted = Float64Array.from(data).sort();
    return [sorted[Math.floor(sorted.length * fraction)], sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * (1 - fraction)))]];
  }
  function compute(v) {
    const re = new Float64Array(NN), im = new Float64Array(NN), dfA = v.df * 1e4, asA = v.as * 1e4, sig = 1 / Math.sqrt(v.dose * APIX * APIX), pp = v.pp ? Math.PI / 2 : 0;
    ps = new Float64Array(NN);
    for (let y = 0; y < N; y++) {
      const fy = (y < N / 2 ? y : y - N) * DK;
      for (let x = 0; x < N; x++) {
        const fx = (x < N / 2 ? x : x - N) * DK, k = Math.hypot(fx, fy), i = y * N + x;
        const d = dfA + (asA ? asA * Math.cos(2 * (Math.atan2(fy, fx) - 0.6)) : 0);
        const t = -2 * transfer(k, d, pp) * Math.exp(-14 * k * k);                 /* image = 1 - 2 phase (*) ctf; mild envelope */
        re[i] = t * Fre[i] + sig * Nre[i]; im[i] = t * Fim[i] + sig * Nim[i];
        ps[i] = re[i] * re[i] + im[i] * im[i];
      }
    }
    ps[0] = ps[1]; ps = CX.fftshift2(ps, N);
    /* average neighbouring pixels (as a real program averages many periodograms), then take the logarithm */
    const tmp = new Float64Array(NN);
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { let s = 0; for (let d = -2; d <= 2; d++) s += ps[y * N + Math.min(N - 1, Math.max(0, x + d))]; tmp[y * N + x] = s; }
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { let s = 0; for (let d = -2; d <= 2; d++) s += tmp[Math.min(N - 1, Math.max(0, y + d)) * N + x]; ps[y * N + x] = Math.log(s); }
    CX.fft2(re, im, N, true); img = re;
    imgRange = displayRange(img, 0.004); psRange = displayRange(ps, 0.01);
  }
  const KS = CX.linspace(0.001, KNY, 400);

  CX.widget('wp04-ctf', {
    primary: ['df', 'again'],
    title: 'One exposure, three views',
    caption: 'Left: a simulated micrograph of apoferritin in ice. Centre: its power spectrum, coarse detail at the centre, fine detail at the edge; its bright and dark rings are the Thon rings, and the dark rings mark the zeros of the CTF. ' +
             'Right: the contrast transfer function that produced both. Start by sliding the defocus to zero, then up to 4 \u00b5m.',
    width: 880, height: 330,
    controls: [
      { id: 'df', label: 'Defocus (underfocus)', min: 0, max: 4, step: 0.05, value: 1.5, unit: '\u00b5m' },
      { id: 'dose', label: 'Electron dose', min: 5, max: 200, step: 5, value: 40, unit: 'e\u207b/\u00c5\u00b2' },
      { id: 'as', label: 'Astigmatism', min: 0, max: 0.6, step: 0.02, value: 0, unit: '\u00b5m' },
      { id: 'pp', type: 'check', label: 'Phase plate: turn the unscattered wave by 90\u00b0', value: false },
      { id: 'again', type: 'button', label: 'Another exposure (new noise)' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (!Fre) init();
      if (noiseSeed !== v.again) { newNoise(v.again); key = ''; }
      const k2 = [v.df, v.dose, v.as, v.pp].join('|');
      if (k2 !== key) { compute(v); key = k2; }
      api.image([4, 0, 292, 326], img, N, N, { cmap: 'gray', vmin: imgRange[0], vmax: imgRange[1], title: 'What the detector records', xlabel: (N * APIX / 10).toFixed(0) + ' nm across' });
      api.image([298, 0, 292, 326], ps, N, N, { cmap: 'gray', vmin: psRange[0], vmax: psRange[1], title: 'Power spectrum', xlabel: 'edge = ' + (2 * APIX).toFixed(1) + ' \u00c5 detail' });
      const dfA = v.df * 1e4, pp = v.pp ? Math.PI / 2 : 0;
      const p = api.plot({ rect: [592, 0, 288, 326], xlim: [0, KNY], ylim: [-1.1, 1.1], xticks: [0.05, 0.1, 0.15, 0.2], xfmt: k => (1 / k).toFixed(0) + ' \u00c5', yticks: [-1, 0, 1],
        title: 'Contrast transfer function', xlabel: 'size of detail', margin: { l: 34, r: 8, t: 26, b: 44 } });
      p.hline(0, { color: T.tx3, dash: null });
      p.line(KS, CX.map(KS, k => Math.exp(-14 * k * k)), { color: T.tx3, width: 1, dash: [4, 4] });
      p.line(KS, CX.map(KS, k => transfer(k, dfA, pp) * Math.exp(-14 * k * k)), { color: T.ac3, width: 2 });
      let z = NaN; for (let k = 0.004; k < KNY; k += 0.0005) if (transfer(k, dfA, pp) < 0) { z = 1 / k; break; }
      api.readout('<span class="k">defocus</span> <b>' + v.df.toFixed(2) + ' \u00b5m</b> \u00b7 <span class="k">first dark Thon ring (first zero) at</span> <b>' + (isNaN(z) ? 'none inside this picture' : z.toFixed(1) + ' \u00c5') +
        '</b> \u00b7 <span class="k">noise per pixel</span> <b>' + (100 / Math.sqrt(v.dose * APIX * APIX)).toFixed(0) + ' %</b> of the mean' +
        (v.df < 0.15 && !v.pp ? '<br>In focus: the molecules are still there, but nothing coarse enough for the eye to find is transferred. Only the finest detail gets through, weakly, through the spherical aberration.' : '') +
        '<br><span class="k">' + CXV.provenance('apoferritin_overview') + ' \u00b7 300 kV, C\u209b 2.7 mm, 7 % amplitude contrast</span>');
    },
  });
})();

/* ====================================================================== */
/* 8. Envelope: electrons that are not alike                              */
/* ====================================================================== */
(function () {
  const KM = 0.6, KS = CX.linspace(0.002, KM, 1100), NC = 26;
  const r = CX.rng(64), JIT = []; for (let i = 0; i < NC; i++) JIT.push(CX.gaussian(r));
  const curves = Array.from({ length: NC }, () => new Float64Array(KS.length));
  const upper = new Float64Array(KS.length), lower = new Float64Array(KS.length), average = new Float64Array(KS.length);
  let cachedDf = NaN, cachedFs = NaN;
  CX.widget('wp04-envelope', {
    primary: ['fs'],
    title: 'Why fine detail fades', animate: true,
    caption: 'Thin lines: the CTF seen by individual electrons, each focused at a slightly different height because of small differences in electron energy and tiny fluctuations of the lens current and high voltage. ' +
             'Thick line: what the picture records, their average. On the left the thin lines agree. On the right they disagree, and the average falls toward zero.',
    width: 880, height: 380,
    controls: [
      { id: 'fs', label: 'Spread of focus between electrons', min: 0, max: 300, step: 5, value: 65, unit: '\u00c5' },
      { id: 'df', label: 'Defocus', min: 0.3, max: 2, step: 0.1, value: 0.5, unit: '\u00b5m' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), dfA = v.df * 1e4, hot = Math.floor(v.t * 3) % NC;
      if (v.df !== cachedDf || v.fs !== cachedFs) {
        for (let j = 0; j < KS.length; j++) {
          const k = KS[j], env = Math.exp(-0.5 * Math.pow(Math.PI * LAM * v.fs * k * k, 2));
          upper[j] = env; lower[j] = -env; average[j] = -Math.sin(chi(k, dfA)) * env;
          for (let i = 0; i < NC; i++) curves[i][j] = -Math.sin(chi(k, dfA + JIT[i] * v.fs));
        }
        cachedDf = v.df; cachedFs = v.fs;
      }
      const p = api.plot({ rect: [0, 0, 880, 380], xlim: [0, KM], ylim: [-1.15, 1.15], xticks: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6], xfmt: k => (1 / k).toFixed(k > 0.25 ? 1 : 0) + ' \u00c5',
        yticks: [-1, 0, 1], xlabel: 'size of detail (coarse on the left, fine on the right)', ylabel: 'contrast transferred', margin: { l: 56, r: 16, t: 12, b: 46 } });
      p.hline(0, { color: T.tx3, dash: null });
      for (let i = 0; i < NC; i++) if (i !== hot) p.line(KS, curves[i], { color: T.ac, width: 1, alpha: 0.22 });
      p.line(KS, curves[hot], { color: T.ac2, width: 1.3, alpha: 0.9 });
      p.line(KS, upper, { color: T.tx2, width: 1.3, dash: [5, 4], label: 'envelope' });
      p.line(KS, lower, { color: T.tx2, width: 1.3, dash: [5, 4] });
      p.line(KS, average, { color: T.ac3, width: 2.6, label: 'recorded: the average over all electrons' });
      p.line([0, 0], [0, 0], { color: T.ac2, width: 1.3, label: 'one electron' });
      p.legend({ loc: 'tr', alpha: 1 });
      const lim = v.fs > 0 ? Math.sqrt(Math.PI * LAM * v.fs / 2) : 0;
      api.readout('<span class="k">focus spread</span> <b>' + v.fs + ' \u00c5</b> \u00b7 <span class="k">detail finer than about</span> <b>' + (v.fs > 0 ? lim.toFixed(2) + ' \u00c5' : '\u2014') +
        '</b> <span class="k">is attenuated below 14 %</span><br>Focus spread here is an rms width (the standard deviation of the focus heights), not a full width at half maximum (FWHM). ' +
        'For example, an energy spread of 0.7 eV FWHM, with a chromatic-aberration coefficient Cc = 2.7 mm at 300 kV, gives about 27 \u00c5 rms focus spread (Cc \u00d7 \u0394E / E, then divide by 2.355 to turn a FWHM into an rms width). ' +
        'Lens-current and high-voltage ripple of about 1 part per million (ppm) raise the total to about 65 \u00c5, the starting value here.');
    },
  });
})();

/* ====================================================================== */
/* 9. CTF correction, step by step                                        */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview');
  const N = 128, NN = N * N, APIX = vol ? vol.apix : 2.107, DK = 1 / (N * APIX), KNY = 0.5 / APIX;
  const DFS = [1.2e4, 1.9e4, 2.7e4], ENV = k => Math.exp(-14 * k * k);
  let Fre = null, Fim = null, obj = null;
  const imgs = {};
  function init() {
    const n = vol.n, pr = vol.project(2), mm = CX.minmax(pr), o = new Float64Array(NN);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const m = S.clamp01((30 - Math.hypot(x - n / 2, y - n / 2)) / 4);
      o[(y + (N - n) / 2) * N + x + (N - n) / 2] = -m * Math.max(0, (pr[y * n + x] - mm[0]) / (mm[1] - mm[0]) - 0.1);      /* protein dark */
    }
    obj = Float32Array.from(o); Fre = o; Fim = new Float64Array(NN); CX.fft2(Fre, Fim, N, false);
  }
  const TT = (k, i) => transfer(k, DFS[i]) * ENV(k);
  const GAIN = [
    k => 1,
    k => TT(k, 0),
    k => Math.abs(TT(k, 0)),
    k => (Math.abs(TT(k, 0)) + Math.abs(TT(k, 1)) + Math.abs(TT(k, 2))) / 3,
    k => { const s = TT(k, 0) * TT(k, 0) + TT(k, 1) * TT(k, 1) + TT(k, 2) * TT(k, 2); return s / (s + 0.06); },
  ];
  function image(step) {
    if (imgs[step]) return imgs[step];
    const re = new Float64Array(NN), im = new Float64Array(NN), G = GAIN[step];
    for (let y = 0; y < N; y++) { const fy = (y < N / 2 ? y : y - N) * DK; for (let x = 0; x < N; x++) { const fx = (x < N / 2 ? x : x - N) * DK, gk = G(Math.hypot(fx, fy)), i = y * N + x; re[i] = Fre[i] * gk; im[i] = Fim[i] * gk; } }
    CX.fft2(re, im, N, true);
    return (imgs[step] = Float32Array.from(re));
  }
  const KS = CX.linspace(0.001, KNY, 500);
  const NAMES = ['The true object', 'One raw picture', 'After phase flipping', 'Three pictures, flipped and added', 'Combined and rescaled'];

  CX.widget('wp04-correct', {
    primary: [],
    title: 'Putting the image right',
    caption: 'Left: how much of each size of detail is present at this stage. Right: the true molecule, and what the picture looks like at this stage. Step through the repair.',
    width: 880, height: 340,
    steps: [
      { title: 'The true object', text: 'This is what we want: every size of detail present at full strength and the right way round. The flat line at &ldquo;full&rdquo; is a perfect microscope.' },
      { title: 'What one picture records', text: 'A single exposure at 1.2 \u00b5m defocus. Bands of detail are <b>inverted</b> (curve below zero), some are <b>missing</b> (curve at zero) and the finest are faded by the envelope. The molecule gains a halo and its fine structure is wrong.' },
      { title: 'Phase flipping', text: 'Wherever the CTF is negative, multiply by \u22121. Every band is now the right way round, which is the most important fault repaired. But the <b>gaps at the zeros remain</b>: no arithmetic recovers what was never recorded.' },
      { title: 'More pictures at other defocus values', text: 'Two more exposures, at 1.9 and 2.7 \u00b5m, have their zeros in different places (thin lines). Flip each and add them, and one picture&rsquo;s gap is filled by another&rsquo;s peak. The thick line no longer touches zero.' },
      { title: 'Rescale: the Wiener filter', text: 'Finally, boost each size of detail by the amount it was weakened, but only where there was enough signal to trust. The result is close to the true object out to the limit set by the envelope. Reconstruction programs build this kind of weighting in.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (!Fre) init();
      const st = v.step;
      const p = api.plot({ rect: [0, 0, 452, 340], xlim: [0, KNY], ylim: [-1.15, 1.15], xticks: [0.05, 0.1, 0.15, 0.2], xfmt: k => (1 / k).toFixed(0) + ' \u00c5', yticks: [-1, 0, 1],
        yfmt: y => y === 1 ? 'full' : y === -1 ? 'reversed' : 'none', xlabel: 'size of detail', title: 'Detail present at this stage', margin: { l: 66, r: 10, t: 28, b: 44 } });
      p.hline(0, { color: T.tx3, dash: null });
      if (st >= 1) p.line(KS, CX.map(KS, ENV), { color: T.tx3, width: 1, dash: [4, 4] });
      if (st === 2) p.line(KS, CX.map(KS, k => TT(k, 0)), { color: T.tx3, width: 1.1, alpha: 0.7 });
      if (st === 3) [0, 1, 2].forEach(i => p.line(KS, CX.map(KS, k => Math.abs(TT(k, i))), { color: [T.ac, T.ac2, T.ac5][i], width: 1.1, alpha: 0.75 }));
      p.line(KS, CX.map(KS, GAIN[st]), { color: T.ac3, width: 2.6 });
      const show = (rect, data, title) => { const a = Math.max(Math.abs(CX.minmax(data)[0]), Math.abs(CX.minmax(data)[1])); api.image(rect, data, N, N, { cmap: 'gray', title: title, vmin: -a, vmax: 0.6 * a }); };
      show([452, 0, 214, 340], obj, 'True molecule');
      show([666, 0, 214, 340], image(st), NAMES[st]);
    },
  });
})();

})();
