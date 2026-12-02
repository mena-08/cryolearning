/* Primer P2 - Inside the microscope: interactives.
   Each CX.widget(...) below fills the <div id="wp02-..."> of the same name in index.html. */
(function () {
"use strict";
const S = CXS, P = CX.PH, TAU = S.TAU;

/* ====================================================================== */
/* 1. The column, top to bottom                                           */
/* ====================================================================== */
(function () {
  const AX = 440;                       /* x of the optic axis */
  /* signed half-width of the illuminating beam at height y; a sign change is a crossover */
  const KNOTS = [[50, 0], [140, 24], [166, 0], [196, -14], [322, -14], [352, 0], [424, 44], [456, 0], [484, -28], [506, 0], [604, 108]];
  function beamW(y) {
    for (let i = 1; i < KNOTS.length; i++) {
      const a = KNOTS[i - 1], b = KNOTS[i];
      if (y <= b[0]) return a[1] + (b[1] - a[1]) * (y - a[0]) / (b[0] - a[0]);
    }
    return KNOTS[KNOTS.length - 1][1];
  }
  const PARTS = [
    { y0: 24, y1: 106, name: 'Electron gun', job: 'makes electrons and accelerates\nthem to 300 keV', knob: 'Filament \u00b7 Extraction\nHigh tension' },
    { y0: 114, y1: 240, name: 'Condenser lenses', job: 'shape the beam that\nlights the sample', knob: 'Spot size (C1)\nIntensity (C2) \u00b7 C2 aperture' },
    { y0: 266, y1: 300, name: 'Specimen stage', job: 'holds, moves and tilts the frozen grid', knob: 'Stage X, Y, Z\nTilt' },
    { y0: 302, y1: 366, name: 'Objective lens', job: 'forms the first image;\nsets the resolution', knob: 'Focus (defocus)\nObjective stigmator \u00b7 aperture' },
    { y0: 394, y1: 514, name: 'Intermediate + projector lenses', job: 'magnify the first image\nup to ~100 000\u00d7', knob: 'Magnification' },
    { y0: 530, y1: 624, name: 'Energy filter + detector', job: 'remove electrons that lost energy,\nthen count each arrival', knob: 'Slit width\nExposure time \u00b7 Frames' },
  ];
  const r = CX.rng(11), EL = [];
  for (let i = 0; i < 60; i++) EL.push({ u: r() * 2 - 1, off: (i + r()) / 60, sc: r() < 0.32, a: (r() * 2 - 1) * 0.75 });

  CX.widget('wp02-column', {
    primary: [],
    title: 'The column, top to bottom', animate: true,
    caption: 'A schematic of a cryo-TEM, not to scale: the real column is about three metres tall. Cyan dots are electrons; ' +
             'amber dots are electrons that were scattered by the sample. Step through the parts.',
    width: 880, height: 640,
    steps: [
      { title: 'The whole column', text: 'Electrons are made at the top and fly <b>down</b>. Above the sample, lenses prepare the beam. Below it, lenses turn what the sample did to the beam into a magnified image. The right-hand labels are the names of the controls you will find on the microscope.' },
      { title: 'Electron gun', text: 'A sharp metal tip held at <b>\u2212300 000 V</b> releases electrons. A stack of plates at stepwise less negative voltage, ending at 0 V, accelerates them to 78 % of the speed of light. From here on their energy never changes, unless the sample takes some.' },
      { title: 'Condenser lenses', text: 'The first lens (C1) makes a small image of the source; the second (C2) spreads that into a <b>parallel</b> beam a micrometre or two wide on the sample (on a two-condenser microscope, at one particular C2 setting). The aperture below trims away the badly focused outer electrons.' },
      { title: 'Specimen stage', text: 'The grid, 3 mm across, sits in a holder (a side-entry rod on some microscopes, an autoloader cartridge on others) and is kept near <b>\u2212180 \u00b0C</b>. Most electrons pass straight through. A minority are scattered by the atoms of the sample (amber): those carry the information.' },
      { title: 'Objective lens', text: 'The most important lens. It gathers the scattered electrons leaving each point of the sample and brings them back together at one point of the first image. Electrons scattered too far hit the <b>objective aperture</b> and are removed.' },
      { title: 'Intermediate and projector lenses', text: 'Each lens takes the image made by the one above it and enlarges it again. Their currents are changed together by one control: <b>magnification</b>. Watch the beam get wider on the way down.' },
      { title: 'Energy filter and detector', text: 'A magnet sorts the electrons by energy and a slit keeps only those that lost little or no energy in the sample. The detector, a silicon chip, registers <b>each electron individually</b> (in counting mode). A picture is nothing more than the map of where they landed.' },
    ],
    draw(g, v) {
      const T = CX.theme(), act = v.step - 1;
      const A = i => (act < 0 || act === i) ? 1 : 0.3;
      S.rrect(g, AX - 124, 12, 248, 618, 12, { fill: T.pane, color: T.line });
      if (act >= 0) {
        const p = PARTS[act];
        S.rrect(g, AX - 132, p.y0, 264, p.y1 - p.y0, 9, { fill: S.rgba(T.ac, 0.09), color: T.ac, width: 1.3 });
      }
      /* beam envelope */
      g.save(); g.beginPath();
      KNOTS.forEach((k, i) => { const x = AX - Math.abs(k[1]); if (i) g.lineTo(x, k[0]); else g.moveTo(x, k[0]); });
      for (let i = KNOTS.length - 1; i >= 0; i--) g.lineTo(AX + Math.abs(KNOTS[i][1]), KNOTS[i][0]);
      g.closePath(); g.fillStyle = S.rgba(T.ac, 0.13); g.fill(); g.restore();
      S.line(g, AX, 20, AX, 622, { color: T.tx3, width: 1, dash: [3, 5], alpha: 0.6 });

      /* gun */
      let a = A(0);
      S.path(g, [[AX - 8, 30], [AX + 8, 30], [AX, 50]], { close: true, fill: T.ac4, color: T.ac4, alpha: a });
      S.aperture(g, AX, 62, { halfW: 34, hole: 5, thick: 4, alpha: a, color: T.ac4 });
      [76, 86, 96].forEach(y => S.aperture(g, AX, y, { halfW: 48, hole: 8, thick: 3, alpha: a * 0.9 }));
      S.text(g, '\u2212300 kV', AX + 16, 36, { size: 11, color: T.ac4, alpha: a });
      S.text(g, '0 V', AX + 56, 96, { size: 11, alpha: a });
      /* condenser */
      a = A(1);
      S.lens(g, AX, 140, { halfW: 56, alpha: a }); S.lens(g, AX, 196, { halfW: 56, alpha: a });
      S.text(g, 'C1', AX - 88, 140, { size: 11, align: 'right', color: T.ac5, alpha: a });
      S.text(g, 'C2', AX - 88, 196, { size: 11, align: 'right', color: T.ac5, alpha: a });
      S.aperture(g, AX, 228, { halfW: 56, hole: 15, alpha: a * 0.9 });
      /* specimen */
      a = A(2);
      S.rrect(g, AX + 30, 286, 116, 8, 3, { fill: T.tx3, alpha: a });
      S.line(g, AX - 30, 290, AX + 30, 290, { color: T.ac2, width: 4, alpha: a, cap: 'butt' });
      /* objective */
      a = A(3);
      S.lens(g, AX, 322, { halfW: 58, coilH: 46, coilW: 30, alpha: a, strength: 0.9 });
      S.aperture(g, AX, 352, { halfW: 58, hole: 10, alpha: a * 0.9 });
      /* intermediate / projector */
      a = A(4);
      S.lens(g, AX, 424, { halfW: 72, alpha: a }); S.lens(g, AX, 484, { halfW: 72, alpha: a });
      /* filter + detector */
      a = A(5);
      S.rrect(g, AX - 112, 538, 224, 34, 6, { color: T.ac5, dash: [5, 4], alpha: a });
      S.text(g, 'energy filter', AX - 106, 555, { size: 11, color: T.ac5, alpha: a });
      S.rrect(g, AX - 116, 604, 232, 13, 2, { fill: S.rgba(T.ac3, 0.35), color: T.ac3, alpha: a });

      /* electrons */
      EL.forEach(e => {
        const y = 50 + ((v.t * 0.15 + e.off) % 1) * 556;
        let x = AX + e.u * beamW(y), col = T.ac;
        if (e.sc && y > 290) {
          col = T.ac2;
          const xs = AX + e.u * beamW(290), xl = xs + e.a * 32, xi = AX + e.u * beamW(388);
          if (y <= 322) x = xs + e.a * (y - 290);
          else if (y <= 388) {
            if (Math.abs(xl + (xi - xl) * 30 / 66 - AX) > 10) {       /* stopped by the objective aperture */
              if (y > 352) return;
            }
            x = xl + (xi - xl) * (y - 322) / 66;
          } else if (Math.abs(xl + (xi - xl) * 30 / 66 - AX) > 10) return;
        }
        S.glow(g, x, y, 5.5, col, 0.95);
        if (y > 596) S.rrect(g, x - 3, 605, 6, 11, 1, { fill: col, alpha: (y - 596) / 10 });
      });

      /* labels: what it is (left), what you turn (right) */
      PARTS.forEach((p, i) => {
        const ym = (p.y0 + p.y1) / 2, on = act === i, al = A(i);
        S.text(g, p.name, AX - 142, ym - 13, { align: 'right', bold: true, size: 13, color: on ? T.ac : T.tx, alpha: al });
        S.text(g, p.job, AX - 142, ym + 12, { align: 'right', size: 11.5, color: T.tx2, alpha: al });
        S.text(g, p.knob, AX + (i === 2 ? 156 : 142), ym, { size: 11.5, color: on ? T.ac2 : T.tx3, alpha: al, mono: true });
      });
      S.text(g, 'WHAT IT IS', AX - 142, 8, { align: 'right', size: 10, color: T.tx3, baseline: 'top' });
      S.text(g, 'WHAT YOU TURN', AX + 142, 8, { size: 10, color: T.tx3, baseline: 'top' });
    },
  });
})();

/* ====================================================================== */
/* 2. The gun: four kinds of source                                       */
/* ====================================================================== */
(function () {
  /* Williams & Carter, Transmission Electron Microscopy, 2nd ed. (2009), table 5.1; values quoted at 100 kV */
  const SRC = {
    w:    { name: 'Tungsten hairpin', how: 'heated until electrons boil off', temp: '2700 K', dE: 3.0, size: 1e5, bright: 1,    spread: 0.55, col: 'ac4' },
    lab6: { name: 'LaB\u2086 crystal',  how: 'heated; lower barrier, sharper tip', temp: '1700 K', dE: 1.5, size: 1e4, bright: 50,   spread: 0.34, col: 'ac2' },
    sfeg: { name: 'Schottky FEG',     how: 'sharp tip, heated and pulled by a field', temp: '1700 K', dE: 0.7, size: 15,  bright: 500,  spread: 0.11, col: 'ac3' },
    cfeg: { name: 'Cold FEG',         how: 'sharp tip at room temperature, field only', temp: '300 K', dE: 0.3, size: 3,   bright: 1000, spread: 0.07, col: 'ac' },
  };
  const KEYS = ['w', 'lab6', 'sfeg', 'cfeg'];
  const r = CX.rng(5), EL = [];
  for (let i = 0; i < 70; i++) EL.push({ th: CX.gaussian(r), en: CX.gaussian(r), off: (i + r()) / 70 });
  const XS = CX.linspace(-4, 4, 240);

  CX.widget('wp02-gun', {
    primary: ['src'],
    title: 'The electron gun', animate: true,
    caption: 'Left: electrons leave the tip, are gathered by the first electrode and fall through the accelerator stack, gaining speed ' +
             'all the way. Colour shows energy relative to the average: red slower, blue faster, white exactly average. ' +
             'Right: how alike the electrons from each kind of source are.',
    width: 880, height: 440,
    controls: [
      { id: 'src', type: 'select', label: 'Electron source', value: 'sfeg', options: KEYS.map(k => [k, SRC[k].name]) },
      { id: 'kv', label: 'Accelerating voltage', min: 80, max: 300, step: 20, value: 300, unit: 'kV' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), s = SRC[v.src], gx = 228, feg = v.src === 'sfeg' || v.src === 'cfeg';
      S.panel(g, 12, 10, 432, 420, {});
      /* tip */
      if (v.src === 'w') S.path(g, [[gx - 26, 30], [gx - 4, 64], [gx, 70], [gx + 4, 64], [gx + 26, 30]], { color: T.ac4, width: 3 });
      else if (v.src === 'lab6') S.path(g, [[gx - 12, 30], [gx + 12, 30], [gx + 12, 52], [gx, 70], [gx - 12, 52]], { close: true, fill: S.rgba(T.ac2, 0.5), color: T.ac2 });
      else S.path(g, [[gx - 5, 28], [gx + 5, 28], [gx, 70]], { close: true, fill: S.rgba(T[s.col], 0.6), color: T[s.col] });
      if (s.temp !== '300 K') S.glow(g, gx, 62, 26, T.ac4, 0.35);
      S.text(g, '\u2212' + v.kv + ' kV', gx + 34, 44, { size: 12, color: T.ac4, bold: true });
      S.text(g, s.name, gx - 34, 44, { size: 12, align: 'right', color: T[s.col], bold: true });
      /* first electrode */
      S.aperture(g, gx, 100, { halfW: 64, hole: 10, thick: 5, color: T.ac4 });
      S.text(g, feg ? 'extraction anode:\npulls electrons out of the tip' : 'Wehnelt cap:\nsqueezes the spray together', gx + 74, 100, { size: 11, color: T.tx3 });
      /* accelerator stack */
      for (let k = 0; k < 8; k++) {
        const y = 144 + k * 30, volt = Math.round(v.kv * (1 - (k + 1) / 8));
        S.aperture(g, gx, y, { halfW: 88, hole: 16, thick: 3 });
        S.text(g, volt === 0 ? '0 V (ground)' : '\u2212' + volt + ' kV', gx + 98, y, { size: 11, color: T.tx3, mono: true });
      }
      S.text(g, 'accelerator\nstack: electrons\nspeed up', 44, 250, { size: 11.5, color: T.tx2 });
      S.arrow(g, 32, 150, 32, 350, { color: T.tx3, width: 1.2 });
      /* electrons: constant acceleration, so position goes as time squared */
      EL.forEach(e => {
        const u = (v.t * 0.33 + e.off) % 1, y = 70 + 350 * u * u;
        const open = Math.min(1, (y - 70) / 30), squeeze = 1 - 0.78 * S.seg(y, 100, 210);
        const x = gx + e.th * s.spread * 62 * open * squeeze;
        if (y > 98 && Math.abs(e.th * s.spread * 62) > 10) return;                /* hits the first electrode */
        const dev = CX.clamp(e.en * s.dE / 3, -1, 1);
        const col = dev > 0 ? S.mix(T.tx, '#3d8bff', dev) : S.mix(T.tx, '#ff4d4d', -dev);
        S.glow(g, x, y, 5.5, col, 0.95);
        S.circle(g, x, y, 1.6, { fill: col });
      });

      /* energy spread */
      const p = api.plot({ rect: [452, 6, 420, 218], xlim: [-4, 4], ylim: [0, 1.12], xlabel: 'energy relative to the average (eV)',
        ylabel: 'electrons', title: 'Energy spread: how alike in speed', nyticks: 3, margin: { l: 50, b: 42 } });
      KEYS.forEach(k => {
        const sg = SRC[k].dE / 2.355, on = k === v.src;
        p.line(XS, CX.map(XS, x => Math.exp(-x * x / (2 * sg * sg))), { color: T[SRC[k].col], width: on ? 3 : 1.2, alpha: on ? 1 : 0.45, label: SRC[k].name });
      });
      p.legend({ loc: 'tr' });
      /* source size, log scale */
      const q = api.plot({ rect: [452, 226, 420, 208], xlim: [-0.6, 3.6], ylim: [1, 3e5], ylog: true,
        yticks: [1, 10, 100, 1e3, 1e4, 1e5], yfmt: x => x >= 1e3 ? (x / 1e3) + ' \u00b5m' : x + ' nm',
        title: 'Source size: how alike in direction', xticks: [0, 1, 2, 3], xfmt: i => SRC[KEYS[i]].name.split(' ')[0], margin: { l: 62, b: 30 } });
      KEYS.forEach((k, i) => {
        const on = k === v.src;
        q.line([i, i], [1, SRC[k].size], { color: T[SRC[k].col], width: on ? 30 : 22, alpha: on ? 0.95 : 0.35 });
      });
      api.readout('<span class="k">' + s.name + ':</span> ' + s.how + ' \u00b7 tip at <b>' + s.temp + '</b> \u00b7 energy spread <b>' + s.dE +
        ' eV</b> \u00b7 source size <b>' + (v.src === 'w' ? 'over ' : '') + (s.size >= 1000 ? (s.size / 1000) + ' \u00b5m' : s.size + ' nm') + '</b> \u00b7 brightness <b>\u00d7' + s.bright +
        '</b> (tungsten = 1) \u00b7 <span class="k">values from Williams &amp; Carter, table 5.1</span><br><span class="k">at ' + v.kv + ' kV:</span> speed <b>' + (P.beta(v.kv * 1e3) * 100).toFixed(1) + ' %</b> of light \u00b7 wavelength <b>' +
        (P.lambda(v.kv * 1e3) * 100).toFixed(2) + ' pm</b> \u00b7 the voltage sets the wavelength, the source sets the coherence');
    },
  });
})();

/* ====================================================================== */
/* 3. A magnetic lens: electrons spiral inward                            */
/* ====================================================================== */
(function () {
  const N = 260, BELL = 0.22, NR = 8, AMP = 0.27;
  /* paraxial ray in the rotating (Larmor) frame: u'' = -k(z)^2 u, rotation theta' = k(z),
     with a bell-shaped field k(z) = K / (1 + (z/a)^2); z runs from -1 (source) to +1 */
  function solve(K) {
    const U = new Float64Array(N + 1), TH = new Float64Array(N + 1), dz = 2 / N;
    let u = 0, du = 1, th = 0, zf = null;
    const k = z => K / (1 + (z / BELL) * (z / BELL));
    for (let i = 0; i <= N; i++) {
      U[i] = u; TH[i] = th;
      const z = -1 + i * dz, k1 = k(z), k2 = k(z + dz / 2), k3 = k(z + dz);
      /* RK4 on (u, du) */
      const a1 = -k1 * k1 * u, b1 = du;
      const a2 = -k2 * k2 * (u + b1 * dz / 2), b2 = du + a1 * dz / 2;
      const a3 = -k2 * k2 * (u + b2 * dz / 2), b3 = du + a2 * dz / 2;
      const a4 = -k3 * k3 * (u + b3 * dz), b4 = du + a3 * dz;
      const un = u + dz * (b1 + 2 * b2 + 2 * b3 + b4) / 6;
      du += dz * (a1 + 2 * a2 + 2 * a3 + a4) / 6;
      if (zf === null && i > 4 && u > 0 && un <= 0) zf = z + dz * u / (u - un);
      u = un; th += dz * (k1 + 4 * k2 + k3) / 6;
    }
    return { U: U, TH: TH, zf: zf };
  }
  let cacheK = -1, sol = null;

  CX.widget('wp02-spiral', {
    primary: ['cur'],
    title: 'Why a coil focuses electrons', animate: true,
    caption: 'Eight electrons leave one point at the top and spread out. Inside the coil the magnetic field makes them swirl around the ' +
             'axis, and the swirl pushes them inward. Turn up the current and the point where they meet again moves up the column.',
    width: 880, height: 450,
    controls: [
      { id: 'cur', label: 'Lens current', min: 0, max: 100, step: 1, value: 64, unit: '%' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), K = v.cur / 100 * 5;
      if (K !== cacheK) { sol = solve(K); cacheK = K; }
      const U = sol.U, TH = sol.TH, zf = sol.zf;
      const cx = 290, Sx = 236, Y0 = 34, Sz = 190, SQ = 0.3;
      const PX = (x, y) => cx + x * Sx, PY = (y, z) => Y0 + (z + 1) * Sz + y * Sx * SQ;
      const coil = front => {
        g.save(); g.strokeStyle = T.ac5; g.lineWidth = 3;
        for (let j = -2; j <= 2; j++) {
          g.globalAlpha = front ? 0.9 : 0.4;
          g.beginPath(); g.ellipse(cx, Y0 + Sz + j * 9, 0.74 * Sx, 0.74 * Sx * SQ, 0, front ? 0 : Math.PI, front ? Math.PI : TAU); g.stroke();
        }
        g.restore();
      };
      coil(false);
      S.line(g, cx, Y0 - 8, cx, Y0 + 2 * Sz + 12, { color: T.tx3, width: 1, dash: [3, 5] });
      /* rays, back to front */
      const order = []; for (let j = 0; j < NR; j++) order.push(j);
      for (let pass = 0; pass < 2; pass++) order.forEach(j => {
        const ph = j / NR * TAU + 0.2, pts = [];
        for (let i = 0; i <= N; i++) {
          const a = ph + TH[i], x = AMP * U[i] * Math.cos(a), y = AMP * U[i] * Math.sin(a);
          pts.push([PX(x, y), PY(y, -1 + 2 * i / N), y]);
        }
        if (pass === 0) S.path(g, pts, { color: T.ac, width: 1.5, alpha: 0.75 });
        else {
          const i = Math.floor(S.loop(v.t * 0.3 + j / NR, 1) * N);
          S.glow(g, pts[i][0], pts[i][1], 6.5, T.ac2, 1); S.circle(g, pts[i][0], pts[i][1], 1.8, { fill: '#fff' });
        }
      });
      coil(true);
      S.circle(g, cx, Y0, 4, { fill: T.ac2 });
      S.text(g, 'electrons leave one point', cx + 12, Y0, { size: 11.5, color: T.ac2 });
      S.text(g, 'coil: the current\nruns round the axis', cx + 0.74 * Sx + 10, Y0 + Sz - 4, { size: 11.5, color: T.ac5 });
      if (zf !== null && zf < 1) {
        const yf = Y0 + (zf + 1) * Sz;
        S.circle(g, cx, yf, 5, { color: T.ac3, width: 2 });
        S.text(g, 'they meet again: the focus', cx + 14, yf, { size: 11.5, color: T.ac3, box: true });
      } else {
        S.text(g, K < 0.3 ? 'no current, no bending' : 'too weak to focus within the picture', cx + 14, Y0 + 2 * Sz - 4, { size: 11.5, color: T.tx3, box: true });
      }

      /* view down the axis */
      const ox = 725, oy = 226, R = 118, sc = R / 0.62;
      S.text(g, 'Looking down the column', ox, 34, { align: 'center', bold: true, size: 12.5, color: T.tx });
      S.circle(g, ox, oy, R, { color: T.ac5, width: 3, alpha: 0.7 });
      const iEnd = (zf !== null && zf < 1) ? Math.round((zf + 1) / 2 * N) : N;
      for (let j = 0; j < NR; j++) {
        const ph = j / NR * TAU + 0.2, pts = [];
        for (let i = 0; i <= iEnd; i++) { const a = ph + TH[i]; pts.push([ox + sc * AMP * U[i] * Math.cos(a), oy + sc * AMP * U[i] * Math.sin(a)]); }
        S.path(g, pts, { color: T.ac, width: 1.4, alpha: j === 0 ? 1 : 0.4 });
        const i = Math.min(iEnd, Math.floor(S.loop(v.t * 0.3 + j / NR, 1) * N)), a = ph + TH[i];
        if (i < iEnd) S.glow(g, ox + sc * AMP * U[i] * Math.cos(a), oy + sc * AMP * U[i] * Math.sin(a), 5.5, T.ac2, 1);
      }
      const rot = TH[iEnd] * 180 / Math.PI;
      S.text(g, 'each path turns by ' + rot.toFixed(0) + '\u00b0\non its way to the ' + (iEnd < N ? 'focus' : 'bottom'), ox, oy + R + 30, { align: 'center', size: 12, color: T.tx2 });
      S.text(g, 'this is why the image rotates', ox, oy + R + 62, { align: 'center', size: 11.5, color: T.ac2 });
      api.readout('<span class="k">lens current</span> <b>' + v.cur + ' %</b> \u00b7 <span class="k">focus</span> <b>' +
        (zf !== null && zf < 1 ? (zf < 0 ? 'inside the lens' : (zf * 100).toFixed(0) + ' % of the way from the lens to the bottom') : 'beyond the picture') +
        '</b> \u00b7 <span class="k">rotation</span> <b>' + rot.toFixed(0) + '\u00b0</b><br>' +
        'Strength grows as the <b>square</b> of the current, and faster electrons are harder to bend: for a weak lens the focal length scales roughly as accelerating voltage divided by current squared; at these speeds the exact voltage factor includes relativity.');
    },
  });
})();

/* ====================================================================== */
/* 4. One lens: where the image forms                                     */
/* ====================================================================== */
(function () {
  const LX = 360, AY = 185, DX = 780, H = 34;
  let U = 140;                                   /* object distance, px; changed by dragging */
  CX.widget('wp02-rays', {
    primary: ['cur'],
    title: 'One lens, one image', hint: 'drag the object', drag: true,
    caption: 'Three rays leave the tip of the object (amber arrow). Wherever they cross again is the image. The detector is fixed at the ' +
             'right: the picture is sharp only when the rays cross exactly there. Drag the object, or change the lens current.',
    width: 880, height: 370,
    controls: [
      { id: 'cur', label: 'Lens current (sets the focal length)', min: 60, max: 160, step: 1, value: 100, unit: '%' },
    ],
    onmouse(x, y, v, api, kind) {
      if (kind === 'down' || kind === 'drag') { U = CX.clamp(LX - x, 46, 330); return true; }
      return false;
    },
    draw(g, v, api) {
      const T = CX.theme(), f = 105e4 / (v.cur * v.cur), u = U;     /* lens strength grows as the square of the current */
      const xo = LX - u, yo = AY - H, real = u > f + 0.5;
      const vi = real ? 1 / (1 / f - 1 / u) : Infinity;
      S.line(g, 20, AY, 860, AY, { color: T.tx3, width: 1, dash: [3, 5] });
      /* lens */
      g.save(); g.fillStyle = S.rgba(T.ac5, 0.16); g.strokeStyle = T.ac5; g.lineWidth = 1.5;
      g.beginPath(); g.ellipse(LX, AY, 5 + 800 / f, 152, 0, 0, TAU); g.fill(); g.stroke(); g.restore();
      S.text(g, 'lens', LX, AY - 166, { align: 'center', color: T.ac5, size: 12 });
      [LX - f, LX + f].forEach(x => { S.circle(g, x, AY, 3, { fill: T.ac5 }); S.text(g, 'F', x, AY + 14, { align: 'center', size: 11, color: T.ac5 }); });
      /* detector */
      S.line(g, DX, AY - 150, DX, AY + 150, { color: T.ac3, width: 4, cap: 'butt' });
      S.text(g, 'detector', DX + 8, AY - 140, { color: T.ac3, size: 12 });
      /* rays from the tip */
      const hits = [];
      const ray = (ylens, slope, col) => {
        if (Math.abs(ylens - AY) > 150) return;
        const xe = 870, ye = ylens + slope * (xe - LX);
        S.path(g, [[xo, yo], [LX, ylens], [xe, ye]], { color: col, width: 1.6 });
        hits.push(ylens + slope * (DX - LX));
      };
      ray(yo, H / f, T.ac);                                   /* parallel in, through F out */
      ray(yo + u * H / u, H / u, T.ac3);                      /* through the centre, undeviated */
      if (Math.abs(u - f) > 2) ray(yo + u * H / (u - f), 0, T.ac4);  /* through F in, parallel out */
      /* object and image */
      S.arrow(g, xo, AY, xo, yo, { color: T.ac2, width: 3.5, head: 11 });
      S.text(g, 'object', xo, yo - 12, { align: 'center', color: T.ac2, size: 11.5 });
      if (real && LX + vi < 872) {
        const yi = AY + H * vi / u;
        if (Math.abs(yi - AY) < 175) S.arrow(g, LX + vi, AY, LX + vi, yi, { color: T.ac2, width: 3.5, head: 11, alpha: 0.75, dash: [6, 4] });
        S.text(g, 'image', LX + vi, AY - 12, { align: 'center', color: T.ac2, size: 11.5, box: true });
      }
      /* blur on the detector */
      const lo = Math.min.apply(null, hits), hi = Math.max.apply(null, hits), blur = hi - lo;
      S.line(g, DX, CX.clamp(lo, AY - 150, AY + 150), DX, CX.clamp(hi, AY - 150, AY + 150), { color: T.ac2, width: 9, cap: 'butt' });
      let status;
      if (!real) status = 'the object is inside the focal length: the rays spread apart after the lens and never meet, so there is no real image';
      else if (blur < 4) status = '<b>in focus</b>: all rays from one point of the object reach one point of the detector';
      else if (vi < DX - LX) status = 'the image forms <b>above</b> the detector: the lens is too strong (<b>overfocus</b>)';
      else status = 'the image would form <b>beyond</b> the detector: the lens is too weak (<b>underfocus</b>)';
      api.readout('<span class="k">object distance u</span> <b>' + u.toFixed(0) + '</b> \u00b7 <span class="k">focal length f</span> <b>' + f.toFixed(0) +
        '</b> \u00b7 <span class="k">image distance v</span> <b>' + (real ? vi.toFixed(0) : '\u2014') + '</b> \u00b7 <span class="k">magnification v/u</span> <b>' +
        (real ? (vi / u).toFixed(1) + '\u00d7' : '\u2014') + '</b> \u00b7 <span class="k">rule</span> 1/f = 1/u + 1/v<br>' + status);
    },
  });
})();

/* ====================================================================== */
/* 5. Magnification, pixel size and field of view                         */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview');
  const proj = vol ? vol.project(2) : null, BOX = vol ? vol.n * vol.apix : 135;   /* angstrom */
  const bins = {};
  function binned(n) {                             /* box-average the 64 x 64 projection down to n x n */
    if (bins[n]) return bins[n];
    const N = vol.n, o = new Float32Array(n * n), c = new Float32Array(n * n);
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      const k = Math.min(n - 1, Math.floor(y * n / N)) * n + Math.min(n - 1, Math.floor(x * n / N));
      o[k] += proj[y * N + x]; c[k]++;
    }
    for (let i = 0; i < o.length; i++) o[i] /= c[i] || 1;
    return (bins[n] = o);
  }
  const r = CX.rng(3), DOTS = [];
  for (let i = 0; i < 520; i++) { const a = r() * TAU, d = Math.sqrt(r()) * 0.6; DOTS.push([d * Math.cos(a), d * Math.sin(a)]); }  /* micrometres */
  const DET = { 5: [5760, 4092], 14: [4096, 4096] };

  CX.widget('wp02-mag', {
    primary: ['lm'],
    title: 'Magnification is really pixel size',
    caption: 'Left: one apoferritin molecule (12 nm across) as it lands on the detector pixels. Right: the patch of a 1.2 \u00b5m hole ' +
             'that the whole detector covers. More magnification gives finer pixels and a smaller patch.',
    width: 880, height: 400,
    controls: [
      { id: 'lm', label: 'Magnification at the detector', min: 3.6, max: 5.6, step: 0.02, value: 4.78,
        fmt: x => { const m = Math.pow(10, x); return (m >= 1e4 ? Math.round(m / 1000) * 1000 : Math.round(m / 100) * 100).toLocaleString('en-US'); }, unit: '\u00d7' },
      { id: 'det', type: 'select', label: 'Detector', value: 5, options: [[5, '5 \u00b5m pixels, 5760 \u00d7 4092'], [14, '14 \u00b5m pixels, 4096 \u00d7 4096']] },
    ],
    draw(g, v, api) {
      const T = CX.theme(), M = Math.pow(10, v.lm), apix = v.det * 1e4 / M;       /* angstrom per pixel */
      if (!proj) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const nRaw = BOX / apix, n = CX.clamp(Math.round(nRaw), 2, vol.n);
      api.image([16, 8, 400, 384], binned(n), n, n, { cmap: 'gray', smooth: false,
        title: 'One molecule: ' + (nRaw >= 1 ? Math.round(nRaw) : '<1') + ' pixels across',
        xlabel: nRaw > vol.n ? 'the real pixels are finer than this demonstration map can show' : 'each square is one detector pixel' });
      /* field of view */
      const ox = 660, oy = 205, sc = 300 / 1.2;                                     /* px per micrometre */
      S.text(g, 'What the detector covers', ox, 14, { align: 'center', size: 12.5, color: T.tx2 });
      g.save(); g.beginPath(); g.rect(450, 30, 420, 350); g.clip();
      S.circle(g, ox, oy, 0.6 * sc, { fill: T.pane, color: T.tx3, width: 2 });
      const fw = DET[v.det][0] * apix * 1e-4 * sc, fh = DET[v.det][1] * apix * 1e-4 * sc;
      let inside = 0;
      DOTS.forEach(d => {
        const x = d[0] * sc, y = d[1] * sc, on = Math.abs(x) < fw / 2 && Math.abs(y) < fh / 2;
        if (on) inside++;
        S.circle(g, ox + x, oy + y, 1.7, { fill: on ? T.ac2 : T.tx3, alpha: on ? 1 : 0.55 });
      });
      S.rrect(g, ox - fw / 2, oy - fh / 2, fw, fh, 2, { color: T.ac, width: 2, fill: S.rgba(T.ac, 0.08) });
      g.restore();
      S.text(g, 'hole in the support film, 1.2 \u00b5m', ox, 388, { align: 'center', size: 11, color: T.tx3 });
      const fovNm = DET[v.det][0] * apix / 10;
      api.readout('<span class="k">pixel size</span> <b>' + apix.toFixed(2) + ' \u00c5</b> \u00b7 <span class="k">finest detail that can be recorded (2 pixels)</span> <b>' +
        (2 * apix).toFixed(1) + ' \u00c5</b> \u00b7 <span class="k">field of view</span> <b>' + (fovNm >= 1000 ? (fovNm / 1000).toFixed(2) + ' \u00b5m' : fovNm.toFixed(0) + ' nm') +
        '</b> wide \u00b7 <span class="k">particles in this picture</span> <b>' + inside + '</b><br><span class="k">' + CXV.provenance('apoferritin_overview') + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 6. Align it yourself: deflectors and stigmator                         */
/* ====================================================================== */
(function () {
  let seed = -1, err = null;
  function errors(k) {
    const r = CX.rng(101 + k * 17), h = () => Math.round((r() * 2 - 1) * 14) / 2 || 2.5;
    return { ex: h(), ey: h(), ax: h(), ay: h() };
  }
  CX.widget('wp02-align', {
    primary: ['sx', 'sy', 'again'],
    title: 'Align the beam',
    caption: 'The spot is the beam as it appears on the fluorescent screen. Centre it with the deflectors, then make it round with the stigmator.',
    width: 880, height: 330,
    controls: [
      { id: 'sx', label: 'Beam shift X (deflectors)', min: -8, max: 8, step: 0.5, value: 0 },
      { id: 'sy', label: 'Beam shift Y (deflectors)', min: -8, max: 8, step: 0.5, value: 0 },
      { id: 'tx', label: 'Stigmator X', min: -8, max: 8, step: 0.5, value: 0 },
      { id: 'ty', label: 'Stigmator Y', min: -8, max: 8, step: 0.5, value: 0 },
      { id: 'again', type: 'button', label: 'Misalign it again' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (v.again !== seed) { seed = v.again; err = errors(seed); ['sx', 'sy', 'tx', 'ty'].forEach(k => api.set(k, 0)); }
      const px = (err.ex + v.sx) * 11, py = (err.ey + v.sy) * 11, Ax = err.ax + v.tx, Ay = err.ay + v.ty;
      const m = Math.hypot(Ax, Ay) / 10, ang = 0.5 * Math.atan2(Ay, Ax), cx = 200, cy = 152, R = 140;
      /* screen */
      S.circle(g, cx, cy, R, { fill: '#0c1a12', color: T.line, width: 2 });
      g.save(); g.beginPath(); g.arc(cx, cy, R - 1, 0, TAU); g.clip();
      S.line(g, cx - R, cy, cx + R, cy, { color: '#2f5a3f', width: 1 }); S.line(g, cx, cy - R, cx, cy + R, { color: '#2f5a3f', width: 1 });
      S.circle(g, cx, cy, 34, { color: '#2f5a3f', width: 1 });
      g.translate(cx + px, cy - py); g.rotate(-ang); g.scale(1 + 1.3 * m, 1 / (1 + 1.3 * m));
      const gr = g.createRadialGradient(0, 0, 0, 0, 0, 34);
      gr.addColorStop(0, 'rgba(190,255,200,1)'); gr.addColorStop(0.75, 'rgba(90,230,120,0.95)'); gr.addColorStop(1, 'rgba(90,230,120,0)');
      g.fillStyle = gr; g.beginPath(); g.arc(0, 0, 34, 0, TAU); g.fill();
      g.restore();
      S.text(g, 'fluorescent screen', cx, cy + R + 14, { align: 'center', size: 11.5, color: T.tx3 });
      /* what each control does */
      const okC = Math.hypot(px, py) < 3, okR = m < 0.03;
      const dx = 470, sx2 = 700, yy = 110;
      S.text(g, 'Deflectors push the whole beam', dx, 30, { size: 12.5, bold: true, color: T.tx });
      S.circle(g, dx + 70, yy + 20, 54, { color: T.line, width: 1.5 });
      [[-1, 0], [1, 0], [0, -1], [0, 1]].forEach(d => S.rrect(g, dx + 70 + d[0] * 66 - 7, yy + 20 + d[1] * 66 - 7, 14, 14, 3, { fill: S.rgba(T.ac5, 0.3), color: T.ac5 }));
      if (v.sx || v.sy) S.arrow(g, dx + 70, yy + 20, dx + 70 + v.sx * 5.5, yy + 20 - v.sy * 5.5, { color: T.ac, width: 2.5 });
      else S.circle(g, dx + 70, yy + 20, 3, { fill: T.ac });
      S.text(g, 'Stigmator squeezes it', sx2, 30, { size: 12.5, bold: true, color: T.tx });
      S.circle(g, sx2 + 60, yy + 20, 54, { color: T.line, width: 1.5 });
      for (let k = 0; k < 8; k++) { const a = k * TAU / 8 + TAU / 16; S.rrect(g, sx2 + 60 + 66 * Math.cos(a) - 6, yy + 20 + 66 * Math.sin(a) - 6, 12, 12, 3, { fill: S.rgba(k % 2 ? T.ac2 : T.ac5, 0.3), color: k % 2 ? T.ac2 : T.ac5 }); }
      const ms = Math.hypot(v.tx, v.ty) / 10, as = 0.5 * Math.atan2(v.ty, v.tx);
      g.save(); g.translate(sx2 + 60, yy + 20); g.rotate(-as); g.strokeStyle = T.ac2; g.lineWidth = 2.5;
      g.beginPath(); g.ellipse(0, 0, 26 * (1 + ms), 26 / (1 + ms), 0, 0, TAU); g.stroke(); g.restore();
      S.text(g, (okC ? '\u2713' : '\u2717') + '  beam centred', dx, 250, { size: 14, bold: true, color: okC ? T.ac3 : T.ac4 });
      S.text(g, (okR ? '\u2713' : '\u2717') + '  beam round', dx, 276, { size: 14, bold: true, color: okR ? T.ac3 : T.ac4 });
      if (okC && okR) S.text(g, 'Aligned. On a real microscope these settings are stored\nand recalled for each magnification.', dx, 306, { size: 11.5, color: T.tx2 });
    },
  });
})();

/* ====================================================================== */
/* 7. Eucentric height                                                    */
/* ====================================================================== */
(function () {
  CX.widget('wp02-stage', {
    primary: ['dz', 'go'],
    title: 'Tilting the sample: eucentric height',
    caption: 'Left: looking along the tilt axis, between the pole pieces of the objective lens. Right: what the camera sees. ' +
             'A feature that is not on the tilt axis swings sideways and changes height when the stage tilts. Set the height offset to zero and it stays put.',
    width: 880, height: 360,
    controls: [
      { id: 'tilt', label: 'Stage tilt', min: -70, max: 70, step: 1, value: 0, unit: '\u00b0' },
      { id: 'dz', label: 'Feature height above the tilt axis', min: -3, max: 3, step: 0.1, value: 1.8, unit: '\u00b5m' },
      { id: 'go', type: 'play', label: 'Rock the stage back and forth' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (v.go) { const a = Math.round(60 * Math.sin(v.t * 0.9)); if (a !== v.tilt) api.set('tilt', a); }
      const al = v.tilt * Math.PI / 180, cx = 240, cy = 180, k = 22, d = v.dz * k;
      /* pole pieces */
      [[-1, 'upper pole piece'], [1, 'lower pole piece']].forEach(s => {
        const y = cy + s[0] * 96;
        S.path(g, [[cx - 200, y + s[0] * 60], [cx - 200, y + s[0] * 34], [cx - 70, y], [cx - 22, y], [cx - 22, y + s[0] * 60]], { close: true, fill: S.rgba(T.ac5, 0.14), color: T.ac5 });
        S.path(g, [[cx + 200, y + s[0] * 60], [cx + 200, y + s[0] * 34], [cx + 70, y], [cx + 22, y], [cx + 22, y + s[0] * 60]], { close: true, fill: S.rgba(T.ac5, 0.14), color: T.ac5 });
        S.text(g, s[1], cx - 196, y + s[0] * 72, { size: 11, color: T.ac5 });
      });
      S.rrect(g, cx - 9, 20, 18, 320, 0, { fill: S.rgba(T.ac, 0.12) });
      S.text(g, 'beam', cx + 14, 30, { size: 11, color: T.ac });
      /* path the feature follows as the stage tilts */
      if (Math.abs(d) > 1) S.circle(g, cx, cy, Math.abs(d), { color: T.tx3, width: 1, dash: [3, 4] });
      /* grid: a line in the holder frame at height d above the axis, rotated by the tilt */
      const R = (x, y) => [cx + x * Math.cos(al) - y * Math.sin(al), cy + x * Math.sin(al) + y * Math.cos(al)];
      const a = R(-118, -d), b = R(118, -d), f = R(0, -d);
      S.line(g, a[0], a[1], b[0], b[1], { color: T.tx2, width: 5, cap: 'butt' });
      S.line(g, cx - 6, cy, cx + 6, cy, { color: T.ac3, width: 2 }); S.line(g, cx, cy - 6, cx, cy + 6, { color: T.ac3, width: 2 });
      S.text(g, 'tilt axis', cx + 10, cy + 12, { size: 11, color: T.ac3 });
      S.glow(g, f[0], f[1], 11, T.ac2, 1); S.circle(g, f[0], f[1], 3.5, { fill: T.ac2 });
      S.callout(g, 'your feature', f[0], f[1], f[0] + 70, f[1] - 34, { color: T.ac2, size: 11.5 });
      /* camera view */
      const vx = 520, vy = 26, vs = 300, shift = v.dz * Math.sin(al), dh = v.dz * (Math.cos(al) - 1);
      S.rrect(g, vx, vy, vs, vs, 4, { fill: T.pane, color: T.line });
      S.text(g, 'What the camera sees (6 \u00b5m across)', vx + vs / 2, 12, { align: 'center', size: 12, color: T.tx2 });
      g.save(); g.beginPath(); g.rect(vx, vy, vs, vs); g.clip();
      S.line(g, vx + vs / 2, vy, vx + vs / 2, vy + vs, { color: T.line, width: 1 }); S.line(g, vx, vy + vs / 2, vx + vs, vy + vs / 2, { color: T.line, width: 1 });
      const fx = vx + vs / 2 + shift * (vs / 6), fy = vy + vs / 2, blur = Math.abs(dh) * 14;
      S.glow(g, fx, fy, 30 + blur * 2.2, T.ac2, 0.9 / (1 + blur / 9));
      S.circle(g, fx, fy, 15 * Math.max(0.2, Math.cos(al)) + 3, { color: T.ac2, width: 2, alpha: 1 / (1 + blur / 5) });
      g.restore();
      const out = Math.abs(shift) > 3;
      api.readout('<span class="k">sideways shift</span> <b>' + shift.toFixed(2) + ' \u00b5m</b>' + (out ? ' (out of view)' : '') +
        ' \u00b7 <span class="k">change of height, and so of focus</span> <b>' + dh.toFixed(2) + ' \u00b5m</b>' +
        (Math.abs(v.dz) < 0.05 ? '<br><b>Eucentric</b>: the feature sits on the tilt axis, so tilting neither moves nor defocuses it.'
          : '<br>Both follow from simple geometry: shift = height \u00d7 sin(tilt), focus change = height \u00d7 (cos(tilt) \u2212 1).'));
    },
  });
})();

/* ====================================================================== */
/* 8. Energy filter                                                       */
/* ====================================================================== */
(function () {
  const MFP = 350;                          /* inelastic mean free path in vitreous ice at 300 kV, nm (approx.) */
  const EX = 120, EY = 104, R0 = 172, SLITX = 410, DISP = 230;   /* geometry; DISP = eV that would shrink the radius to zero */
  const r = CX.rng(8), EL = [];
  for (let i = 0; i < 80; i++) EL.push({ r1: r(), r2: r(), r3: r(), off: (i + r()) / 80, dx: (r() * 2 - 1) * 2.5 });
  /* number of inelastic events for an electron, from its fixed random number (Poisson quantile) */
  function nEvents(u, mean) { let k = 0, p = Math.exp(-mean), c = p; while (u > c && k < 8) { k++; p *= mean / k; c += p; } return k; }
  const lossOf = (e, mean) => { const n = nEvents(e.r1, mean); return n ? n * (15 + 14 * e.r2) + 70 * e.r3 * e.r3 * e.r3 : 0; };
  const XE = CX.linspace(0, 100, 300);
  /* a fixed large sample of electrons, used only to count the inelastic electrons that still pass the slit */
  const rs = CX.rng(81), SAMP = [];
  for (let i = 0; i < 4000; i++) SAMP.push({ r1: rs(), r2: rs(), r3: rs() });

  CX.widget('wp02-filter', {
    primary: ['th'],
    title: 'The energy filter', animate: true,
    caption: 'A magnet bends the beam through a quarter turn. Electrons that lost energy in the sample (amber to red) are slower and ' +
             'are bent more tightly, so they arrive at a different height. The slit blocks electrons outside its selected energy window, although a few electrons with small losses can still pass. Make the sample thicker and see how many are lost.',
    width: 880, height: 400,
    controls: [
      { id: 'th', label: 'Sample thickness', min: 20, max: 600, step: 10, value: 150, unit: 'nm' },
      { id: 'w', label: 'Slit width', min: 6, max: 60, step: 2, value: 20, unit: 'eV' },
      { id: 'slit', type: 'check', label: 'Slit inserted', value: true },
    ],
    draw(g, v, api) {
      const T = CX.theme(), mean = v.th / MFP, yz = EY + R0, half = v.w / 2 / DISP * R0;
      /* sample */
      S.line(g, EX - 34, 40, EX + 34, 40, { color: T.ac2, width: Math.max(2, v.th / 60), cap: 'butt' });
      S.text(g, 'sample', EX + 42, 40, { size: 11.5, color: T.ac2 });
      /* prism: an annular sector */
      g.save(); g.beginPath();
      for (let i = 0; i <= 30; i++) { const ph = i / 30 * Math.PI / 2, R = R0 + 46; g.lineTo(EX + R0 - R * Math.cos(ph), EY + R * Math.sin(ph)); }
      for (let i = 30; i >= 0; i--) { const ph = i / 30 * Math.PI / 2, R = R0 - 96; g.lineTo(EX + R0 - R * Math.cos(ph), EY + R * Math.sin(ph)); }
      g.closePath(); g.fillStyle = S.rgba(T.ac5, 0.12); g.strokeStyle = T.ac5; g.lineWidth = 1.3; g.fill(); g.stroke(); g.restore();
      S.text(g, 'magnetic prism', EX - 10, EY + R0 + 66, { size: 12, color: T.ac5 });
      /* slit */
      if (v.slit) {
        S.rrect(g, SLITX - 4, yz - 150, 8, 150 - half, 1, { fill: T.tx2 });
        S.rrect(g, SLITX - 4, yz + half, 8, 60 - half, 1, { fill: T.tx2 });
      }
      S.text(g, v.slit ? 'slit' : 'slit removed', SLITX, yz + 76, { align: 'center', size: 11.5, color: T.tx2 });
      S.arrow(g, SLITX + 30, yz - 20, SLITX + 30, yz - 120, { color: T.tx3, width: 1.2 });
      S.text(g, 'more energy lost', SLITX + 38, yz - 70, { size: 10.5, color: T.tx3 });
      S.rrect(g, 500, yz - 34, 22, 68, 3, { fill: S.rgba(T.ac3, 0.3), color: T.ac3 });
      S.text(g, 'to the\ncamera', 511, yz + 54, { align: 'center', size: 11, color: T.ac3 });
      /* electrons */
      let pass = 0;
      EL.forEach(e => {
        const loss = lossOf(e, mean), R = R0 * (1 - Math.min(0.55, loss / DISP));
        const ok = !v.slit || loss <= v.w / 2; if (ok) pass++;
        const col = loss === 0 ? T.ac : S.mix(T.ac2, T.ac4, Math.min(1, loss / 60));
        const L1 = EY - 20, La = Math.PI / 2 * R, L3 = 500 - (EX + R), dist = S.loop(v.t * 0.2 + e.off, 1) * (L1 + La + L3);
        let x, y;
        if (dist < L1) { x = EX + e.dx; y = 20 + dist; if (y < 40 && loss > 0) { S.glow(g, x, y, 5.5, T.ac, 0.95); return; } }
        else if (dist < L1 + La) { const ph = (dist - L1) / R; x = EX + R - (R - e.dx) * Math.cos(ph); y = EY + (R - e.dx) * Math.sin(ph); }
        else { x = EX + R + (dist - L1 - La); y = EY + R - e.dx; if (!ok && x > SLITX - 4) return; }
        S.glow(g, x, y, 5.5, col, 0.95);
      });
      /* spectrum */
      const p0 = Math.exp(-mean);
      const p = api.plot({ rect: [552, 6, 322, 250], xlim: [0, 100], ylim: [0, 0.03], xlabel: 'energy lost in the sample (eV)', ylabel: 'electrons',
        title: 'Energy-loss spectrum', yticks: [], margin: { l: 34, b: 42 } });
      const ys = CX.map(XE, x => {
        let s = 0, pk = p0;
        for (let k = 1; k <= 5; k++) { pk *= mean / k; const mu = 22 * k, sg = 7.5 * Math.sqrt(k); s += pk * Math.exp(-(x - mu) * (x - mu) / (2 * sg * sg)) / (sg * 2.5066); }
        return s + p0 * Math.exp(-x * x / 1.2);
      });
      if (v.slit) p.rect(0, 0, v.w / 2, 0.03, { fill: T.ac3, alpha: 0.2 });
      p.line(XE, ys, { color: T.ac2, width: 2 });
      p.ann(3, 0.0285, '\u2191 zero-loss peak (off scale)', { color: T.ac, baseline: 'top' });
      p.ann(26, CX.clamp(ys[66] + 0.0025, 0.003, 0.026), 'plasmon losses', { color: T.ac2 });
      /* tally */
      let nIn = 0;
      if (v.slit) SAMP.forEach(e => { const l = lossOf(e, mean); if (l > 0 && l <= v.w / 2) nIn++; });
      const pIn = nIn / SAMP.length, frac = v.slit ? p0 + pIn : 1;
      S.text(g, 'Reaching the camera', 562, 282, { size: 12, color: T.tx2, bold: true });
      S.rrect(g, 562, 296, 300, 20, 4, { color: T.line, fill: T.pane });
      S.rrect(g, 562, 296, 300 * p0, 20, 4, { fill: T.ac });
      if (!v.slit) S.rrect(g, 562 + 300 * p0, 296, 300 * (1 - p0), 20, 4, { fill: T.ac2 });
      else if (pIn > 0) S.rrect(g, 562 + 300 * p0, 296, 300 * pIn, 20, 4, { fill: T.ac2 });
      S.text(g, 'clean: lost no energy', 562, 330, { size: 11, color: T.ac });
      S.text(g, v.slit ? 'removed by the slit' : 'fog: lost energy', 862, 330, { size: 11, color: v.slit ? T.tx3 : T.ac2, align: 'right' });
      api.readout('<span class="k">sample</span> <b>' + v.th + ' nm</b> \u00b7 <span class="k">electrons that lose no energy</span> <b>' + (p0 * 100).toFixed(0) +
        ' %</b> \u00b7 <span class="k">reaching the camera</span> <b>' + (frac * 100).toFixed(0) + ' %</b>' +
        (v.slit ? (pIn >= 0.005 ? ', including <b>' + (pIn * 100).toFixed(0) + ' %</b> of all electrons that lost no more than ' + v.w / 2 + ' eV and still pass the centred slit' : ', all of them clean')
          : ', of which <b>' + ((1 - p0) * 100).toFixed(0) + ' %</b> are out-of-focus fog') +
        '<br>An electron crosses about <b>' + MFP + ' nm</b> of ice, on average, before it loses energy (teaching value). In a 60 nm single-particle film about 16 % of the electrons lose energy, so a filter helps less; in a 300 nm lamella of a cell about 58 % do, and a filter is needed.');
    },
  });
})();

/* ====================================================================== */
/* 9. Detector: integrating versus counting                               */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview'), n = vol ? vol.n : 64, NN = n * n;
  const truth = new Float32Array(NN), cum = new Float64Array(NN);
  if (vol) {
    const pr = vol.project(2), mm = CX.minmax(pr);
    let s = 0;
    for (let i = 0; i < NN; i++) { truth[i] = 0.35 + (pr[i] - mm[0]) / (mm[1] - mm[0]); s += truth[i]; cum[i] = s; }
    for (let i = 0; i < NN; i++) cum[i] /= s;
  }
  const KER = []; for (let dy = -3; dy <= 3; dy++) for (let dx = -3; dx <= 3; dx++) KER.push([dx, dy, Math.exp(-(dx * dx + dy * dy) / (2 * 1.5 * 1.5))]);
  let integ, count, total, lastT, lastReset = -1, hits = [];
  const rnd = CX.rng(77);
  function reset() { integ = new Float32Array(NN); count = new Float32Array(NN); total = 0; lastT = null; hits = []; }
  function pick() { const u = rnd(); let lo = 0, hi = NN - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (cum[m] < u) lo = m + 1; else hi = m; } return lo; }
  const MAXDOSE = 40;

  CX.widget('wp02-detector', {
    primary: ['rate', 'again'],
    title: 'Building an image one electron at a time', animate: true,
    caption: 'Electrons arrive at random, but more often where the sample lets more through. The same electrons are recorded two ways. ' +
             'Middle: each electron leaves a broad splash of random brightness, and the splashes are added up. Right: each electron is recognised and recorded as one count in one pixel.',
    width: 880, height: 360,
    controls: [
      { id: 'rate', label: 'Electrons per frame', min: 10, max: 600, step: 10, value: 120 },
      { id: 'again', type: 'button', label: 'Start a new exposure' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (v.again !== lastReset) { lastReset = v.again; reset(); }
      /* add electrons only when time has advanced */
      const done = total / NN >= MAXDOSE;
      if (lastT !== null && v.t > lastT && !done) {
        hits = [];
        for (let k = 0; k < v.rate; k++) {
          const i = pick(), x = i % n, y = (i / n) | 0;
          count[i] += 1;
          const gain = 0.25 - 1.1 * Math.log(1 - rnd() * 0.999);          /* splash brightness varies from electron to electron */
          for (let q = 0; q < KER.length; q++) {
            const xx = x + KER[q][0], yy = y + KER[q][1];
            if (xx >= 0 && yy >= 0 && xx < n && yy < n) integ[yy * n + xx] += gain * KER[q][2];
          }
          if (k < 60) hits.push([x, y, gain]);
        }
        total += v.rate;
      }
      lastT = v.t;
      const W = 270, y0 = 6, xs = [14, 305, 596];
      api.image([xs[0], y0, W, 330], truth, n, n, { cmap: 'gray', title: 'Where electrons are likely to land' });
      const a = api.image([xs[1], y0, W, 330], integ, n, n, { cmap: 'gray', title: 'Integrating camera: add up the splashes', smooth: false });
      const b = api.image([xs[2], y0, W, 330], count, n, n, { cmap: 'gray', title: 'Counting detector: one count each', smooth: false });
      if (!done) hits.forEach(h => {
        const s = a.side / n;
        S.glow(g, a.x + (h[0] + 0.5) * s, a.y + (h[1] + 0.5) * s, 4 + 5 * h[2], T.ac2, 0.8);
        S.circle(g, b.x + (h[0] + 0.5) * s, b.y + (h[1] + 0.5) * s, 2.2, { fill: T.ac });
      });
      api.readout('<span class="k">electrons so far</span> <b>' + total.toLocaleString('en-US') + '</b> \u00b7 <span class="k">average per pixel</span> <b>' +
        (total / NN).toFixed(1) + '</b>' + (done ? ' \u00b7 exposure finished: press \u201cStart a new exposure\u201d to watch again' : '') +
        '<br>A real cryo-EM exposure delivers only about 20 to 60 electrons per square \u00e5ngstr\u00f6m in total, so every picture stays this grainy. ' +
        'The remedy is not more electrons but more pictures (chapter P7).');
    },
  });
})();

})();
