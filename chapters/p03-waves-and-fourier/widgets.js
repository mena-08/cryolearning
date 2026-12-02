/* Primer P3 - Waves and Fourier transforms, by eye: interactives.
   Each CX.widget(...) below fills the <div id="wp03-..."> of the same name in index.html.
   Colour roles, the same in every widget of this chapter:
     T.ac   the signal in real space (a wave, a profile, the running sum)
     T.ac2  amplitudes, and whatever is chosen in Fourier space; kernels and templates
     T.ac3  the result of an operation (rebuilt, filtered, convolved, found)
     T.ac4  what is wrong or thrown away
     T.ac5  phase                                                                       */
(function () {
"use strict";
const S = CXS, TAU = S.TAU, DEG = 180 / Math.PI, clamp = CX.clamp;
const num = (x, d) => { const s = x.toFixed(d); return Number(s) === 0 ? (0).toFixed(d) : s; };   /* never "-0.0" */
const a1 = x => String(Number(x.toFixed(1)));                                   /* one decimal, no trailing ".0" */
const deg = rad => { let d = Math.round(rad * DEG); while (d > 180) d -= 360; while (d <= -180) d += 360; return d === 0 ? 0 : d; };

/* ====================================================================== */
/* 1. One wave: amplitude, spatial frequency, phase                       */
/* ====================================================================== */
(function () {
  const BOX = 100;                                      /* width of the strip of sample, angstrom */
  const PX = 132, CY = 170, R = 100, X0 = 300, X1 = 800, NP = 400, PERIOD = 10;
  const FRAC = { 0.25: '\u00bc', 0.5: '\u00bd', 0.75: '\u00be' };

  CX.widget('wp03-wave', {
    primary: ['n'],
    title: 'One wave, three numbers', animate: true,
    caption: 'Left: a clock hand that turns at a steady rate as you move along the sample. Right: the height of its tip, plotted against position, ' +
             'is a sine wave. The length of the hand is the <b>amplitude</b>, how often it turns is the <b>spatial frequency</b>, and the angle it starts ' +
             'from is the <b>phase</b>. Move one slider at a time and watch which part of the picture answers.',
    width: 880, height: 356,
    controls: [
      { id: 'amp', label: 'Amplitude', min: 0.1, max: 1, step: 0.05, value: 0.8 },
      { id: 'n', label: 'Spatial frequency: waves across the box', min: 1, max: 10, step: 0.5, value: 2 },
      { id: 'ph', label: 'Phase', min: 0, max: 360, step: 5, value: 45, unit: '\u00b0' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), A = v.amp * R, phi = v.ph / DEG, n = v.n;
      const u = S.loop(v.t, PERIOD), th = TAU * n * u + phi;
      const X = f => X0 + f * (X1 - X0), Hh = f => A * Math.sin(TAU * n * f + phi);
      S.text(g, 'A clock hand', PX, 18, { align: 'center', bold: true, size: 13, color: T.tx });
      S.text(g, 'The wave that its tip traces', (X0 + X1) / 2, 18, { align: 'center', bold: true, size: 13, color: T.tx });

      /* the clock face */
      S.circle(g, PX, CY, R, { fill: T.pane, color: T.line, width: 1.2 });
      S.line(g, PX - R, CY, PX + R, CY, { color: T.line, width: 1 });
      S.line(g, PX, CY - R, PX, CY + R, { color: T.line, width: 1 });
      S.circle(g, PX, CY, A, { color: T.ac2, width: 1.4, dash: [4, 4], alpha: 0.85 });
      /* amplitude: the two heights the tip can reach */
      [-1, 1].forEach(s => S.line(g, PX, CY - s * A, X1, CY - s * A, { color: T.ac2, width: 1, dash: [3, 5], alpha: 0.7 }));
      S.text(g, 'amplitude\n' + v.amp.toFixed(2), X1 + 9, CY - A, { size: 11.5, color: T.ac2 });

      /* the wave */
      S.line(g, X0, CY, X1, CY, { color: T.line, width: 1 });
      S.line(g, X0, CY - R - 4, X0, CY + R + 4, { color: T.tx3, width: 1 });
      S.line(g, X1, CY - R - 4, X1, CY + R + 4, { color: T.tx3, width: 1 });
      const full = [], done = [];
      for (let i = 0; i <= NP; i++) { const f = i / NP, p = [X(f), CY - Hh(f)]; full.push(p); if (f <= u) done.push(p); }
      done.push([X(u), CY - Hh(u)]);
      S.path(g, full, { color: T.ac, width: 1.5, alpha: 0.35 });
      S.path(g, done, { color: T.ac, width: 2.6 });

      /* phase: the angle the hand starts from, and the height the wave starts at */
      const sx = PX + A * Math.cos(phi), sy = CY - A * Math.sin(phi);
      if (v.ph > 0) { g.save(); g.strokeStyle = T.ac5; g.lineWidth = 2.5; g.beginPath(); g.arc(PX, CY, 26, 0, -phi, true); g.stroke(); g.restore(); }
      S.line(g, sx, sy, X0, CY - Hh(0), { color: T.ac5, width: 1, dash: [2, 4], alpha: 0.9 });
      S.line(g, PX, CY, sx, sy, { color: T.ac5, width: 2, dash: [5, 4] });
      S.circle(g, sx, sy, 4, { fill: T.ac5 });
      S.circle(g, X0, CY - Hh(0), 4, { fill: T.ac5 });

      /* the turning hand and the point it is drawing */
      const hx = PX + A * Math.cos(th), hy = CY - A * Math.sin(th), wx = X(u), wy = CY - Hh(u);
      S.line(g, hx, hy, wx, wy, { color: T.tx3, width: 1, dash: [3, 4] });
      S.arrow(g, PX, CY, hx, hy, { color: T.ac, width: 3, head: 10 });
      S.circle(g, PX, CY, 3, { fill: T.ac });
      S.glow(g, wx, wy, 10, T.ac, 0.9); S.circle(g, wx, wy, 3.2, { fill: T.ac });

      /* one wavelength, crest to crest */
      const lam = 1 / n; let x1 = (((0.25 - v.ph / 360) / n) % lam + lam) % lam;
      if (x1 + lam > 1.0001) x1 = 0;
      const yb = CY - A - 13;
      S.arrow(g, X(x1), yb, X(x1 + lam), yb, { color: T.tx, width: 1.4, head: 7, both: true });
      S.text(g, 'wavelength ' + a1(BOX / n) + ' \u00c5', clamp(X(x1 + lam / 2), X0 + 62, X1 - 62), yb - 13,
        { align: 'center', size: 11.5, color: T.tx, box: true });

      /* axis and the same wave as an image */
      S.text(g, '0', X0, CY + R + 16, { size: 11, color: T.tx2, align: 'center' });
      S.text(g, BOX + ' \u00c5', X1, CY + R + 16, { size: 11, color: T.tx2, align: 'center' });
      S.text(g, 'position along the sample', (X0 + X1) / 2, CY + R + 16, { size: 11, color: T.tx2, align: 'center' });
      const SY = CY + R + 30, SH = 24, NS = 250, sw = (X1 - X0) / NS;
      for (let i = 0; i < NS; i++) {
        const c = Math.round(127.5 + 127.5 * v.amp * Math.sin(TAU * n * (i + 0.5) / NS + phi));
        g.fillStyle = 'rgb(' + c + ',' + c + ',' + c + ')'; g.fillRect(X0 + i * sw, SY, sw + 0.6, SH);
      }
      S.rrect(g, X0, SY, X1 - X0, SH, 0, { color: T.line });
      S.line(g, wx, SY - 3, wx, SY + SH + 3, { color: T.ac, width: 2 });
      S.text(g, 'the same wave as grey levels: bright where the value is high', X0, SY + SH + 13, { size: 11, color: T.tx2 });

      /* what the hand shows */
      S.text(g, 'phase: the angle it starts from, ' + v.ph + '\u00b0', PX, CY + R + 22, { align: 'center', size: 11.5, color: T.ac5 });
      S.text(g, 'amplitude: its length', PX, CY + R + 40, { align: 'center', size: 11.5, color: T.ac2 });
      S.text(g, 'one full turn = one wavelength', PX, CY + R + 58, { align: 'center', size: 11.5, color: T.tx2 });

      const fr = (v.ph % 360) / 360, wl = BOX / n;
      api.readout('<span class="k">wavelength</span> <b>' + a1(wl) + ' \u00c5</b> \u00b7 <span class="k">spatial frequency = 1 \u00f7 wavelength</span> <b>' +
        (n / BOX).toFixed(3) + ' \u00c5\u207b\u00b9</b> (' + n + ' waves in ' + BOX + ' \u00c5) \u00b7 <span class="k">amplitude</span> <b>' + v.amp.toFixed(2) + '</b><br>' +
        '<span class="k">phase</span> <b>' + v.ph + '\u00b0</b>: ' + (fr === 0 ? 'the wave starts at zero, on its way up' + (v.ph === 360 ? '. A full turn changes nothing: only the angle counts' : '')
          : 'the whole pattern sits <b>' + (FRAC[fr] || String(Number(fr.toFixed(3)))) + '</b> of a wavelength (' + String(Number((fr * wl).toFixed(2))) + ' \u00c5) to the left of where it would be at 0\u00b0') + '.');
    },
  });
})();

/* ====================================================================== */
/* 2. Adding waves builds shapes                                          */
/* ====================================================================== */
(function () {
  const N = 256, NMAX = 20, BEAT = 1.2;
  const bump = (x, c, s) => { const d = ((x - c + 1.5) % 1) - 0.5; return Math.exp(-d * d / (2 * s * s)); };
  const SHAPES = {
    square: { name: 'Square wave', ylim: [-1.6, 2.2], f: x => (x === 0 || x === 0.5) ? 0 : x < 0.5 ? 1 : -1 },
    saw:    { name: 'Sawtooth', ylim: [-1.6, 2.2], f: x => x === 0 ? 0 : 1 - 2 * x },
    dens:   { name: 'A bumpy density profile', ylim: [-0.5, 1.7],
              f: x => 0.9 * bump(x, 0.2, 0.05) + 0.55 * bump(x, 0.4, 0.03) + 0.8 * bump(x, 0.66, 0.065) + 0.35 * bump(x, 0.87, 0.022) },
  };
  const XS = CX.linspace(0, 1, N + 1), ext = a => { const o = new Float64Array(N + 1); o.set(a); o[N] = a[0]; return o; };
  let cid = '', B = null, lastAuto = null;
  /* Fourier analysis of the sampled shape with the real FFT; wave m is a*cos + b*sin = amp*sin(2 pi m x + ph) */
  function build(key, shift) {
    const id = key + '/' + shift; if (id === cid) return B;
    const f = new Float64Array(N), re = new Float64Array(N), im = new Float64Array(N);
    for (let j = 0; j < N; j++) f[j] = SHAPES[key].f(((((j - shift) % N) + N) % N) / N);
    re.set(f); CX.fft1(re, im, false);
    const comp = [], cum = [], amp = new Float64Array(NMAX + 1), ph = new Float64Array(NMAX + 1);
    let run = new Float64Array(N + 1), mean = 0, v2 = 0;
    for (let m = 0; m <= NMAX; m++) {
      const c = new Float64Array(N + 1), a = (m ? 2 : 1) * re[m] / N, b = m ? -2 * im[m] / N : 0;
      for (let j = 0; j <= N; j++) c[j] = a * Math.cos(TAU * m * j / N) + b * Math.sin(TAU * m * j / N);
      amp[m] = Math.hypot(a, b); ph[m] = Math.atan2(a, b);
      run = run.map((x, j) => x + c[j]); comp.push(c); cum.push(run);
    }
    for (let j = 0; j < N; j++) mean += f[j] / N;
    for (let j = 0; j < N; j++) v2 += (f[j] - mean) * (f[j] - mean) / N;
    const amax = Math.max.apply(null, amp), eps = 0.004 * amax, seq = [];
    for (let m = 0; m <= NMAX; m++) if (amp[m] > eps) seq.push(m);
    cid = id;
    return (B = { f: ext(f), comp: comp, cum: cum, amp: amp, ph: ph, amax: amax, eps: eps, seq: seq, sd: Math.sqrt(v2) });
  }
  const ZERO = new Float64Array(N + 1);

  CX.widget('wp03-sum', {
    primary: ['n', 'go'],
    title: 'Adding waves builds a shape', hint: 'animated',
    caption: 'Left: the dashed target, the waves added so far (faint), the newest wave (amber) and their running sum (bold). Right: one bar per wave ' +
             'for its amplitude, and one small clock hand per wave for its phase. Let it play, then drag the slider yourself. ' +
             'Slide the shape sideways and see which of the two rows changes.',
    width: 880, height: 440,
    controls: [
      { id: 'shape', type: 'select', label: 'Shape to build', value: 'square', options: Object.keys(SHAPES).map(k => [k, SHAPES[k].name]) },
      { id: 'n', label: 'Highest wave included', min: 0, max: NMAX, step: 1, value: 1 },
      { id: 'shift', label: 'Slide the shape sideways', min: 0, max: 100, step: 1, value: 0, unit: '% of the box' },
      { id: 'go', type: 'play', label: 'Add one wave at a time', value: true },
    ],
    draw(g, v, api) {
      const T = CX.theme(), sh = Math.round(v.shift / 100 * N) % N, D = build(v.shape, sh);
      /* play: add the waves one at a time, skipping those whose amplitude is zero */
      let grow = 1;
      if (v.go) {
        if (lastAuto !== null && v.n !== lastAuto) { api.set('go', false); lastAuto = null; }      /* the reader took the slider */
        else {
          const k = Math.floor(v.t / BEAT) % (D.seq.length + 3), m = D.seq[Math.min(k, D.seq.length - 1)];
          if (k < D.seq.length) grow = S.ease(S.seg((v.t / BEAT) % 1, 0, 0.6));
          if (m !== v.n) api.set('n', m);
          lastAuto = m;
        }
      } else lastAuto = null;
      const n = v.n, live = D.amp[n] > D.eps, base = n > 0 ? D.cum[n - 1] : ZERO;
      const newest = live ? CX.map(D.comp[n], x => x * grow) : null;
      const sum = grow < 1 ? CX.map(base, (x, j) => x + D.comp[n][j] * grow) : D.cum[n];

      const p = api.plot({ rect: [0, 0, 470, 440], xlim: [0, 1], ylim: SHAPES[v.shape].ylim, xticks: [0, 0.25, 0.5, 0.75, 1],
        xlabel: 'position across the box (one repeat of the pattern)', ylabel: 'value', margin: { l: 52 } });
      p.hline(0, { color: T.line, dash: null });
      for (let m = 0; m < n; m++) if (D.amp[m] > D.eps) p.line(XS, D.comp[m], { color: T.ac, width: 1, alpha: 0.34 });
      p.line(XS, D.f, { color: T.tx2, width: 1.5, dash: [5, 4], label: 'the shape to build' });
      if (newest) p.line(XS, newest, { color: T.ac2, width: 2, label: 'the newest wave' });
      p.line(XS, sum, { color: T.ac, width: 2.8, label: 'sum of all waves so far' });
      p.legend({ loc: 'tr' });

      /* amplitudes */
      const q = api.plot({ rect: [470, 0, 410, 252], xlim: [-0.8, NMAX + 0.8], ylim: [0, D.amax * 1.15], nyticks: 4,
        xticks: [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20], xlabel: 'wave number: how many waves fit across the box',
        title: 'Amplitude: how much of each wave', margin: { l: 48, r: 14 } });
      const xu = [], yu = [], xn = [], yn = [];
      for (let m = 0; m <= NMAX; m++) {
        if (m < n) { xu.push(m); yu.push(D.amp[m]); } else if (m > n) { xn.push(m); yn.push(D.amp[m]); }
      }
      q.bars(xn, yn, { color: T.tx3, width: 9, alpha: 0.4 });
      q.bars(xu, yu, { color: T.ac2, width: 9, alpha: 0.6 });
      q.bars([n], [D.amp[n] * grow], { color: T.ac2, width: 9 });

      /* phases: one small clock hand per wave */
      const yd = 296, rd = 6.5;
      S.text(g, 'Phase: the angle each wave starts from', (q.x0 + q.x1) / 2, 268, { align: 'center', size: 12.5, bold: true, color: T.tx });
      for (let m = 0; m <= NMAX; m++) {
        const x = q.X(m), on = m <= n;
        if (m === 0 || D.amp[m] <= D.eps) { S.circle(g, x, yd, 1.6, { fill: T.tx3 }); continue; }
        S.circle(g, x, yd, rd, { color: on ? T.ac5 : T.tx3, width: 1, alpha: on ? 0.75 : 0.45 });
        S.line(g, x, yd, x + rd * Math.cos(D.ph[m]), yd - rd * Math.sin(D.ph[m]), { color: on ? T.ac5 : T.tx3, width: 2, alpha: on ? 1 : 0.6 });
      }
      /* the newest wave, large */
      const bx = q.x0 + 42, by = 376, br = 38;
      S.circle(g, bx, by, br, { fill: T.pane, color: T.line, width: 1.2 });
      S.line(g, bx - br, by, bx + br, by, { color: T.line, width: 1 }); S.line(g, bx, by - br, bx, by + br, { color: T.line, width: 1 });
      const tx = bx + br + 22;
      if (n === 0) {
        S.text(g, 'Wave 0 is flat', tx, by - 20, { size: 12.5, bold: true, color: T.ac2 });
        S.text(g, 'It has no phase. Its amplitude, ' + num(D.amp[0], 2) + ',\nis the average value of the shape.', tx, by + 8, { size: 11.5, color: T.tx2 });
      } else if (!live) {
        S.text(g, 'Wave ' + n + ': amplitude zero', tx, by - 20, { size: 12.5, bold: true, color: T.tx2 });
        S.text(g, 'This shape does not contain it,\nso it adds nothing.', tx, by + 8, { size: 11.5, color: T.tx2 });
      } else {
        const L = br * (0.35 + 0.65 * D.amp[n] / D.amax);
        S.arrow(g, bx, by, bx + L * Math.cos(D.ph[n]), by - L * Math.sin(D.ph[n]), { color: T.ac5, width: 3, head: 9 });
        S.text(g, 'Newest: wave ' + n, tx, by - 24, { size: 12.5, bold: true, color: T.tx });
        S.text(g, n + (n === 1 ? ' wave' : ' waves') + ' across the box', tx, by - 4, { size: 11.5, color: T.tx2 });
        S.text(g, 'amplitude ' + num(D.amp[n], 3), tx, by + 14, { size: 11.5, color: T.ac2 });
        S.text(g, 'phase ' + deg(D.ph[n]) + '\u00b0', tx, by + 32, { size: 11.5, color: T.ac5 });
      }

      let e2 = 0; for (let j = 0; j < N; j++) e2 += (sum[j] - D.f[j]) * (sum[j] - D.f[j]) / N;
      api.readout('<span class="k">waves included</span> <b>0 to ' + n + '</b> \u00b7 <span class="k">what is still missing (rms difference from the target)</span> <b>' +
        (100 * Math.sqrt(e2) / D.sd).toFixed(0) + ' %</b><br>' +
        (v.shift > 0 ? 'The shape has been slid by <b>' + v.shift + ' %</b> of the box. No bar changed height. Only the hands turned, and the hand of wave m turned m times as far as the hand of wave 1.'
          : 'Sharp corners need many waves; smooth bumps need few. The square wave never quite settles at its jumps, however many waves are added: that overshoot (the Gibbs phenomenon) is what any sum of a limited number of waves does at a sharp edge.'));
    },
  });
})();

/* ====================================================================== */
/* 3. Draw a profile, see its transform, cut it off                       */
/* ====================================================================== */
(function () {
  const N = 128, H = N / 2, OS = 4, M = N * OS, SPLIT = 290;
  const G = (i, c, s) => Math.exp(-(i - c) * (i - c) / (2 * s * s));
  const PRE = {
    bumps: { name: 'Four bumps', f: i => 0.1 + 0.62 * G(i, 30, 7) + 0.42 * G(i, 52, 4) + 0.75 * G(i, 84, 10) + 0.32 * G(i, 108, 3) },
    slab:  { name: 'A slab with sharp edges', f: i => (i >= 36 && i < 92) ? 0.8 : 0.15 },
    spike: { name: 'One sharp spike', f: i => i === 64 ? 1 : 0.05 },
    mix:   { name: 'A coarse wave plus a fine one', f: i => 0.5 + 0.28 * Math.sin(TAU * 3 * i / N) + 0.12 * Math.sin(TAU * 20 * i / N) },
  };
  const prof = new Float64Array(N), XI = CX.linspace(0, N - 1, N), XF = CX.linspace(0, N, M + 1);
  let ver = 0, aver = -1, F = null, rkey = '', RB = null, geom = null, mode = '', lastI = -1, lastV = 0, hover = null, curPre = '', cReset = 0;
  function load(k) { for (let i = 0; i < N; i++) prof[i] = PRE[k].f(i); ver++; }
  function analyse() {
    if (aver === ver) return F;
    const re = Float64Array.from(prof), im = new Float64Array(N); CX.fft1(re, im, false);
    const amp = new Float64Array(H + 1);
    for (let m = 0; m <= H; m++) amp[m] = ((m === 0 || m === H) ? 1 : 2) * Math.hypot(re[m], im[m]) / N;
    aver = ver;
    return (F = { re: re, im: im, amp: amp, amax: Math.max.apply(null, amp) });
  }
  /* the curve rebuilt from waves 0..n only, evaluated between the samples by zero-padding the transform */
  function rebuilt(n) {
    const key = ver + '/' + n; if (key === rkey) return RB;
    const gr = new Float64Array(M), gi = new Float64Array(M);
    gr[0] = F.re[0];
    for (let m = 1; m <= Math.min(n, H - 1); m++) { gr[m] = F.re[m]; gi[m] = F.im[m]; gr[M - m] = F.re[m]; gi[M - m] = -F.im[m]; }
    if (n >= H) { gr[H] = F.re[H] / 2; gr[M - H] = F.re[H] / 2; }
    CX.fft1(gr, gi, true);
    const o = new Float64Array(M + 1); for (let j = 0; j < M; j++) o[j] = gr[j] * OS; o[M] = o[0];
    rkey = key; return (RB = o);
  }
  const wl = m => m === 0 ? 'flat' : a1(N / m) + ' \u00c5';

  CX.widget('wp03-draw', {
    primary: ['n', 'reset'],
    title: 'Draw a profile and read its transform', hint: 'draw on the top panel', drag: true,
    caption: 'Top: a density profile along a line of 128 samples, 1 \u00c5 apart. Drag across it to draw your own. Bottom: its Fourier transform, ' +
             'one bar per wave. The green curve is rebuilt from only the waves left of the cutoff. Move the cutoff, draw something sharp, ' +
             'and point at any bar to see the wave it stands for.',
    width: 880, height: 530,
    controls: [
      { id: 'n', label: 'Cutoff: keep waves 0 to', min: 0, max: H, step: 1, value: 6 },
      { id: 'pre', type: 'select', label: 'Start from', value: 'bumps', options: Object.keys(PRE).map(k => [k, PRE[k].name]) },
      { id: 'reset', type: 'button', label: 'Erase my drawing' },
    ],
    onmouse(x, y, v, api, kind) {
      if (!geom) return false;
      const bar = () => clamp(Math.round(geom.bx(x)), 0, H);
      if (kind === 'down') mode = y < SPLIT ? 'draw' : 'pick';
      if (kind === 'down' || kind === 'drag') {
        if (mode === 'pick') { hover = bar(); return true; }
        if (mode !== 'draw') return false;
        const i = clamp(Math.round(geom.tx(x)), 0, N - 1), val = clamp(geom.ty(y), 0, 1);
        if (kind === 'down' || lastI < 0) prof[i] = val;
        else { const a = Math.min(i, lastI), b = Math.max(i, lastI); for (let j = a; j <= b; j++) prof[j] = b === a ? val : lastV + (val - lastV) * (j - lastI) / (i - lastI); }
        lastI = i; lastV = val; hover = null; ver++; return true;
      }
      const h = (kind === 'move' && y >= SPLIT) ? bar() : null;
      if (h === hover) return false;
      hover = h; return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (v.pre !== curPre || v.reset !== cReset) { curPre = v.pre; cReset = v.reset; load(v.pre); lastI = -1; }
      const A = analyse(), n = v.n, rb = rebuilt(n);
      const p = api.plot({ rect: [0, 0, 880, SPLIT], xlim: [0, N], ylim: [-0.2, 1.5], yticks: [0, 0.5, 1], xticks: [0, 16, 32, 48, 64, 80, 96, 112, 128],
        xlabel: 'position along the line (\u00c5)', ylabel: 'density' });
      const q = api.plot({ rect: [0, SPLIT, 880, 530 - SPLIT], xlim: [-1, H + 1], ylim: [0, Math.max(0.02, A.amax) * 1.18], nyticks: 4,
        xticks: [0, 8, 16, 24, 32, 40, 48, 56, 64], xfmt: m => m === 0 ? '0 (flat)' : m + ' (' + wl(m) + ')',
        xlabel: 'wave number (in brackets: its wavelength) \u00b7 wave 64 has only 2 samples per wave: the Nyquist limit', ylabel: 'amplitude',
        title: 'The Fourier transform of the profile: amplitude of each wave' });
      geom = { tx: p.invX, ty: p.invY, bx: q.invX };

      /* top: samples, the rebuilt curve, and the wave under the pointer */
      p.line(XI, prof, { color: T.ac, width: 1.2, alpha: 0.6, label: 'the profile: 128 samples' });
      p.points(XI, prof, { color: T.ac, size: 1.9 });
      if (hover !== null) {
        const m = hover, a = (m === 0 || m === H ? 1 : 2) * A.re[m] / N, b = (m === 0 || m === H) ? 0 : -2 * A.im[m] / N, mean = A.re[0] / N;
        p.line(XF, CX.map(XF, x => (m ? mean : 0) + a * Math.cos(TAU * m * x / N) + b * Math.sin(TAU * m * x / N)),
          { color: T.ac2, width: 1.8, label: 'wave ' + m + ' alone, drawn about the average' });
      }
      p.line(XF, rb, { color: T.ac3, width: 2.6, label: n === 0 ? 'rebuilt from wave 0 only: the average' : 'rebuilt from waves 0 to ' + n });
      p.legend({ loc: 'tr' });

      /* bottom: the spectrum, kept and thrown away */
      const top = Math.max(0.02, A.amax) * 1.18;
      q.rect(-1, 0, n + 1.5, top, { fill: T.ac2, alpha: 0.09 });
      const xk = [], yk = [], xr = [], yr = [];
      for (let m = 0; m <= H; m++) { if (m <= n) { xk.push(m); yk.push(A.amp[m]); } else { xr.push(m); yr.push(A.amp[m]); } }
      q.bars(xr, yr, { color: T.tx3, width: 7, alpha: 0.45 });
      q.bars(xk, yk, { color: T.ac2, width: 7 });
      if (hover !== null) q.rect(hover - 0.5, 0, 1, Math.max(A.amp[hover], A.amax * 0.04), { color: T.tx, width: 1.6 });
      q.vline(n + 0.5, { color: T.ac2, dash: [5, 3], width: 1.5 });
      const mid = n >= 9 && n <= 54;
      S.text(g, mid ? 'kept \u2190 cutoff \u2192 thrown away' : n < 9 ? 'cutoff \u2192 thrown away' : 'kept \u2190 cutoff',
        q.X(n + 0.5) + (mid ? 0 : n < 9 ? 8 : -8), q.Y(top * 0.93), { size: 11.5, color: T.ac2, align: mid ? 'center' : n < 9 ? 'left' : 'right', box: true });

      let e2 = 0, s1 = 0, s2 = 0;
      for (let j = 0; j < N; j++) { const d = rb[j * OS] - prof[j]; e2 += d * d; s1 += prof[j]; s2 += prof[j] * prof[j]; }
      const sd = Math.sqrt(Math.max(1e-12, s2 / N - s1 * s1 / (N * N)));
      const used = n === 0 ? 1 : n >= H ? N : 2 * n + 1;
      let line2;
      if (hover !== null) {
        const m = hover, ph = (m === 0 || m === H) ? null : Math.atan2(A.re[m], -A.im[m]);
        line2 = '<span class="k">wave ' + m + '</span> ' + (m === 0 ? 'is flat: its amplitude <b>' + num(A.amp[0], 3) + '</b> is the average density'
          : 'wavelength <b>' + wl(m) + '</b> \u00b7 amplitude <b>' + num(A.amp[m], 3) + '</b>' + (ph === null ? ' \u00b7 the finest wave 128 samples can hold' : ' \u00b7 phase <b>' + deg(ph) + '\u00b0</b>'));
      } else line2 = n >= H ? 'With every wave kept, the rebuilt curve passes through all 128 samples exactly: the transform has lost nothing. Between samples it is free to ripple, because the samples say nothing about what happens there.'
        : 'Point at a bar to see that wave alone. Every bar also has a phase, which the bar chart does not show.';
      api.readout('<span class="k">finest wave kept</span> <b>' + (n === 0 ? 'none' : wl(n)) + '</b>' + (n === 0 ? '' : ': this is the <b>resolution</b> of the green curve') +
        ' \u00b7 <span class="k">numbers used</span> <b>' + used + '</b> of 128 \u00b7 <span class="k">detail lost (rms)</span> <b>' + (100 * Math.sqrt(e2 / N) / sd).toFixed(0) + ' %</b><br>' + line2);
    },
  });
})();

/* ====================================================================== */
/* 4. Two dimensions: one wave is one pair of spots                       */
/* ====================================================================== */
(function () {
  const n = 64, CELL = 6, SIDE = 384, FX = 24, FY = 34, FCX = FX + SIDE / 2, FCY = FY + SIDE / 2, KMAX = 31, MAXS = 40;
  const FR = new Float64Array(n * n), FI = new Float64Array(n * n), img = new Float64Array(n * n);
  let spots = [{ h: 5, k: 2, ph: 0 }], act = 0, hover = null, grab = false, dirty = true, cClear = 0, cHex = 0, cDel = 0;
  /* put each wave into the transform as a spot and its mirror, then let the inverse FFT draw the picture */
  function build() {
    FR.fill(0); FI.fill(0);
    const c = n * n / 2;
    spots.forEach(s => {
      const i = ((s.k + n) % n) * n + (s.h + n) % n, j = ((n - s.k) % n) * n + (n - s.h) % n;
      FR[i] += c * Math.cos(s.ph); FI[i] += c * Math.sin(s.ph);
      FR[j] += c * Math.cos(s.ph); FI[j] -= c * Math.sin(s.ph);
    });
    CX.fft2(FR, FI, n, true); img.set(FR); dirty = false;
  }
  const cell = (x, y) => [clamp(Math.round((x - FCX) / CELL), -KMAX, KMAX), clamp(Math.round((y - FCY) / CELL), -KMAX, KMAX)];

  CX.widget('wp03-spots', {
    primary: ['ph', 'hex', 'del', 'clear'],
    title: 'A wave in two dimensions is a pair of spots', hint: 'click or drag on the left panel', drag: true,
    caption: 'Left: Fourier space. Right: the picture. Press anywhere on the left to add a wave and drag to move it: its direction follows the ' +
             'direction of the spot, and its stripes get finer as the spot moves away from the centre. Add several and watch a pattern build up. ' +
             'Each wave appears twice, as a spot and its mirror image through the centre.',
    width: 880, height: 448,
    controls: [
      { id: 'ph', label: 'Phase of the selected wave', min: -180, max: 180, step: 5, value: 0, unit: '\u00b0' },
      { id: 'hex', type: 'button', label: 'Three waves 60\u00b0 apart' },
      { id: 'del', type: 'button', label: 'Remove selected' },
      { id: 'clear', type: 'button', label: 'Clear' },
    ],
    onmouse(x, y, v, api, kind) {
      const inside = Math.abs(x - FCX) <= SIDE / 2 + 5 && Math.abs(y - FCY) <= SIDE / 2 + 5, c = cell(x, y), h = c[0], k = c[1];
      if (kind === 'down') {
        grab = inside && (h !== 0 || k !== 0);
        if (!grab) return false;
        let hit = -1, flip = false;
        spots.forEach((s, i) => {
          if (Math.abs(s.h - h) <= 1 && Math.abs(s.k - k) <= 1) { hit = i; flip = false; }
          else if (Math.abs(s.h + h) <= 1 && Math.abs(s.k + k) <= 1) { hit = i; flip = true; }
        });
        if (hit >= 0) { act = hit; if (flip) { const s = spots[hit]; s.h = -s.h; s.k = -s.k; s.ph = -s.ph; } }   /* the mirror spot is the same wave */
        else { if (spots.length >= MAXS) spots.shift(); spots.push({ h: h, k: k, ph: 0 }); act = spots.length - 1; }
        api.set('ph', deg(spots[act].ph)); hover = null; dirty = true; return true;
      }
      if (kind === 'drag') {
        if (!grab || act < 0 || (h === 0 && k === 0)) return false;
        const s = spots[act]; if (s.h === h && s.k === k) return false;
        s.h = h; s.k = k; dirty = true; return true;
      }
      const hv = (kind === 'move' && inside && (h !== 0 || k !== 0)) ? c : null;
      if ((hv === null && hover === null) || (hv && hover && hv[0] === hover[0] && hv[1] === hover[1])) return false;
      hover = hv; return true;
    },
    draw(g, v, api) {
      const T = CX.theme();
      if (v.clear !== cClear) { cClear = v.clear; spots = []; act = -1; dirty = true; }
      if (v.hex !== cHex) { cHex = v.hex; spots = [{ h: 8, k: 0, ph: 0 }, { h: 4, k: 7, ph: 0 }, { h: -4, k: 7, ph: 0 }]; act = 0; api.set('ph', 0); dirty = true; }
      if (v.del !== cDel) { cDel = v.del; if (act >= 0) { spots.splice(act, 1); act = spots.length - 1; if (act >= 0) api.set('ph', deg(spots[act].ph)); dirty = true; } }
      const a = act >= 0 ? spots[act] : null;
      if (a && Math.abs(a.ph - v.ph / DEG) > 1e-9) { a.ph = v.ph / DEG; dirty = true; }
      if (dirty) build();

      /* Fourier space */
      S.text(g, 'Fourier space: one spot (and its mirror) per wave', FCX, 16, { align: 'center', baseline: 'top', size: 12.5, color: T.tx2 });
      S.rrect(g, FX, FY, SIDE, SIDE, 0, { fill: T.pane, color: T.line });
      g.save(); g.beginPath(); g.rect(FX, FY, SIDE, SIDE); g.clip();
      S.line(g, FX, FCY, FX + SIDE, FCY, { color: T.line, width: 1 }); S.line(g, FCX, FY, FCX, FY + SIDE, { color: T.line, width: 1 });
      [[4, '16 \u00c5'], [8, '8 \u00c5'], [16, '4 \u00c5'], [24, '2.7 \u00c5']].forEach(r => {
        S.circle(g, FCX, FCY, r[0] * CELL, { color: T.tx3, width: 1, dash: [3, 4], alpha: 0.8 });
        S.text(g, r[1], FCX + 4, FCY - r[0] * CELL - 8, { size: 11, color: T.tx2 });
      });
      S.text(g, 'the edge: stripes 2 \u00c5 apart, two pixels per wave (Nyquist)', FCX, FY + SIDE - 11, { align: 'center', size: 11, color: T.tx2 });
      S.text(g, 'further from the centre\n= finer stripes', FX + 9, FY + 22, { size: 11, color: T.tx2 });
      S.circle(g, FCX, FCY, 2.5, { fill: T.tx3 });
      if (hover) [1, -1].forEach(s => S.circle(g, FCX + s * hover[0] * CELL, FCY + s * hover[1] * CELL, 6, { color: T.tx2, width: 1.2, dash: s < 0 ? [2, 2] : null }));
      spots.forEach((s, i) => {
        const x = FCX + s.h * CELL, y = FCY + s.k * CELL, mx = FCX - s.h * CELL, my = FCY - s.k * CELL, on = i === act;
        if (on) { S.line(g, mx, my, x, y, { color: T.ac2, width: 1.2, alpha: 0.6 }); S.glow(g, x, y, 15, T.ac2, 0.8); }
        S.circle(g, mx, my, on ? 5 : 4, { color: T.ac2, width: on ? 2 : 1.4, fill: S.rgba(T.ac2, 0.25) });
        S.circle(g, x, y, on ? 5.5 : 4, { fill: T.ac2, color: on ? T.tx : null, width: 1.5 });
      });
      g.restore();
      if (a) {
        const x = FCX + a.h * CELL, y = FCY + a.k * CELL, d = n / Math.hypot(a.h, a.k), left = a.h > 14;
        S.text(g, 'stripes ' + a1(d) + ' \u00c5 apart', x + (left ? -11 : 11), y + (a.k < -26 ? 14 : -13), { size: 11.5, color: T.ac2, box: true, align: left ? 'right' : 'left' });
      }

      /* between the panels */
      S.arrow(g, 414, FCY - 9, 448, FCY - 9, { color: T.tx3, width: 1.4, head: 7 });
      S.arrow(g, 448, FCY + 9, 414, FCY + 9, { color: T.tx3, width: 1.4, head: 7 });

      /* the picture */
      const P = api.image([452, 14, 392, 404], img, n, n, spots.length ? { cmap: 'gray', sym: true, title: 'The picture: ' + (spots.length === 1 ? 'one wave' : 'the sum of ' + spots.length + ' waves') }
        : { cmap: 'gray', vmin: -1, vmax: 1, title: 'The picture: no waves, so a flat grey' });
      if (a) {
        const kk = Math.hypot(a.h, a.k), ux = a.h / kk, uy = a.k / kk, one = P.side / kk, m = Math.max(1, Math.ceil(40 / one)), L = m * one;
        const cx = P.x + P.side / 2, cy = P.y + P.side / 2;
        S.arrow(g, cx - ux * L / 2, cy - uy * L / 2, cx + ux * L / 2, cy + uy * L / 2, { color: '#000', width: 6, head: 12, both: true, alpha: 0.55 });
        S.arrow(g, cx - ux * L / 2, cy - uy * L / 2, cx + ux * L / 2, cy + uy * L / 2, { color: T.ac2, width: 2.4, head: 9, both: true });
        const sg = ux > 0 ? 1 : -1, lx = cx + sg * uy * 26, ly = cy - sg * ux * 26;      /* beside the arrow, on its upper side */
        S.text(g, (m > 1 ? m + ' \u00d7 ' : '') + a1(n / kk) + ' \u00c5', lx, ly, { size: 11.5, color: T.ac2, box: true, align: 'center' });
      }

      if (!a) { api.readout('No waves yet. Press on the left panel to add one. The centre of that panel stands for a wave of zero frequency: the average grey of the whole picture.'); return; }
      const kk = Math.hypot(a.h, a.k);
      api.readout('<span class="k">selected wave</span> <b>' + Math.abs(a.h) + '</b> across the box and <b>' + Math.abs(a.k) + '</b> down it \u00b7 <span class="k">spacing of the stripes</span> <b>' +
        a1(n / kk) + ' \u00c5</b> \u00b7 <span class="k">spatial frequency</span> <b>' + (kk / n).toFixed(3) + ' \u00c5\u207b\u00b9</b> \u00b7 <span class="k">phase</span> <b>' + deg(a.ph) + '\u00b0</b><br>' +
        '<span class="k">in the picture</span> <b>' + spots.length + (spots.length === 1 ? ' wave' : ' waves') + '</b>, ' + 2 * spots.length + ' spots. The picture is 64 \u00d7 64 pixels of 1 \u00c5. ' +
        'Changing the phase slides the stripes sideways without moving the spot.');
    },
  });
})();

/* ====================================================================== */
/* 5. An image, its transform, and a mask                                 */
/* ====================================================================== */
(function () {
  const n = 64, h = n / 2;
  const SRC = {
    apo: { map: 'apoferritin_overview', label: 'Apoferritin', get: vol => vol.project(2) },
    trp: { map: 'trpv1_overview', label: 'TRPV1 ion channel, seen from the side', get: vol => vol.project(1) },
  };
  const rn = CX.rng(2024), NOISE = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) NOISE[i] = CX.gaussian(rn);
  const base = {};
  function source(key) {
    if (base[key]) return base[key];
    const vol = CXV.map(SRC[key].map); if (!vol) return null;
    const pr = SRC[key].get(vol), mm = CX.minmax(pr), o = new Float64Array(n * n);
    let s = 0, s2 = 0;
    for (let i = 0; i < n * n; i++) { o[i] = (pr[i] - mm[0]) / (mm[1] - mm[0]); s += o[i]; s2 += o[i] * o[i]; }
    return (base[key] = { img: o, sd: Math.sqrt(s2 / (n * n) - s * s / (n * n * n * n)), apix: vol.apix });
  }
  /* a circular mask with a cosine edge two Fourier pixels wide, as real filters have */
  const soft = (k, r) => k <= r - 1 ? 1 : k >= r + 1 ? 0 : 0.5 * (1 + Math.cos(Math.PI * (k - r + 1) / 2));
  const WEIGHT = {
    low: (k, r) => soft(k, r),
    high: (k, r) => 1 - soft(k, r),
    band: (k, r) => soft(k, r) * (1 - soft(k, r / 2)),
  };
  let ckey = '', C = null, apixNow = 2.107, lastMap = '';
  function compute(key, mode, r, noise) {
    const id = [key, mode, r, noise].join('/'); if (id === ckey) return C;
    const src = source(key), re = new Float64Array(n * n), im = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) re[i] = src.img[i] + noise * src.sd * NOISE[i];
    const noisy = Float64Array.from(re);
    CX.fft2(re, im, n, false);
    const la = new Float64Array(n * n), w = new Float64Array(n * n);
    let ref = 0, tot = 0, kept = 0;
    for (let i = 1; i < n * n; i++) ref = Math.max(ref, Math.hypot(re[i], im[i]));
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const i = y * n + x, fx = x > h ? x - n : x, fy = y > h ? y - n : y, a = Math.hypot(re[i], im[i]);
      w[i] = WEIGHT[mode](Math.hypot(fx, fy), r);
      la[i] = Math.log(1 + 400 * a / ref);
      if (i) { tot += a * a; kept += a * a * w[i] * w[i]; }
      re[i] *= w[i]; im[i] *= w[i];
    }
    CX.fft2(re, im, n, true);
    const ls = CX.fftshift2(la, n), ws = CX.fftshift2(w, n), top = Math.log(401);
    for (let i = 0; i < n * n; i++) ls[i] = Math.min(ls[i], top) * (0.22 + 0.78 * ws[i]);
    ckey = id;
    return (C = { noisy: noisy, spec: ls, top: top, out: re, kept: kept / tot });
  }
  const NAME = { low: 'Low-pass', high: 'High-pass', band: 'Band-pass' };

  CX.widget('wp03-filter', {
    primary: ['mode', 'r'],
    title: 'A picture, its transform, and a mask',
    caption: 'Left: a projection of a real cryo-EM map. Middle: its Fourier transform, bright where a wave is strong; the dimmed part is what the mask removes. ' +
             'Right: the picture rebuilt from what is left. Shrink a low-pass mask until only a blob remains, then switch to high-pass. ' +
             'Then add noise and find the cutoff that removes most of it without losing the molecule.',
    width: 880, height: 344,
    controls: [
      { id: 'map', type: 'select', label: 'Picture', value: 'apo', options: Object.keys(SRC).map(k => [k, SRC[k].label]) },
      { id: 'mode', type: 'select', label: 'Filter', value: 'low', options: [['low', 'Low-pass: keep the centre'], ['high', 'High-pass: remove the centre'], ['band', 'Band-pass: keep a ring']] },
      { id: 'r', label: 'Cutoff (radius of the mask)', min: 2, max: h, step: 1, value: 10, fmt: r => a1(n * apixNow / r) + ' \u00c5' },
      { id: 'noise', label: 'Added noise', min: 0, max: 3, step: 0.1, value: 0, unit: '\u00d7 signal' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), src = source(v.map);
      if (!src) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      if (v.map !== lastMap) { lastMap = v.map; apixNow = src.apix; api.set('r', v.r); }      /* refresh the slider label in angstrom */
      const r = Math.round(v.r), D = compute(v.map, v.mode, r, v.noise), box = n * src.apix, dA = box / r;
      const a = a1(dA) + ' \u00c5', b = a1(2 * dA) + ' \u00c5';
      api.image([8, 4, 284, 336], D.noisy, n, n, { cmap: 'gray', title: v.noise > 0 ? 'Picture, with noise added' : 'Picture',
        xlabel: '64 \u00d7 64 pixels of ' + src.apix.toFixed(2) + ' \u00c5' });
      const P = api.image([298, 4, 284, 336], D.spec, n, n, { cmap: 'inferno', vmin: 0, vmax: D.top, title: 'Its Fourier transform (amplitudes)',
        xlabel: 'centre: coarse \u00b7 edge: ' + a1(2 * src.apix) + ' \u00c5, the Nyquist limit' });
      api.image([588, 4, 284, 336], D.out, n, n, { cmap: 'gray', title: 'Rebuilt from what the mask kept',
        xlabel: v.mode === 'low' ? 'only detail coarser than ' + a : v.mode === 'high' ? 'only detail finer than ' + a : 'only detail between ' + a + ' and ' + b });
      /* the mask */
      const cx = P.x + P.side * (h + 0.5) / n, cy = P.y + P.side * (h + 0.5) / n, px = P.side / n;
      g.save(); g.beginPath(); g.rect(P.x, P.y, P.side, P.side); g.clip();
      S.circle(g, cx, cy, r * px, { color: T.ac2, width: 2 });
      if (v.mode === 'band') S.circle(g, cx, cy, r / 2 * px, { color: T.ac2, width: 2 });
      const lx = cx + Math.min(r * px * 0.707 + 6, P.side / 2 - 48), ly = cy - Math.min(r * px * 0.707 + 8, P.side / 2 - 12);
      S.text(g, a, lx, ly, { size: 11.5, color: T.ac2, box: true, boxColor: '#000' });
      g.restore();
      api.readout('<span class="k">' + NAME[v.mode] + '</span> ' + (v.mode === 'low' ? 'keeps every wave coarser than <b>' + a + '</b>' : v.mode === 'high' ? 'keeps every wave finer than <b>' + a + '</b>'
        : 'keeps waves with spacings between <b>' + a + '</b> and <b>' + b + '</b>') + ' \u00b7 <span class="k">cutoff</span> ' + r + ' waves across the ' + box.toFixed(0) +
        ' \u00c5 box \u00b7 <span class="k">share of the picture\u2019s contrast (power) that passes</span> <b>' + (100 * D.kept).toFixed(D.kept < 0.1 ? 1 : 0) + ' %</b>' +
        (v.noise > 0 ? '<br>Noise is spread evenly over the whole transform, while the molecule is concentrated near the centre. A low-pass mask therefore removes far more noise than molecule.'
          : '<br>The brightness of the middle panel is on a logarithmic scale; the strongest waves are thousands of times stronger than the weakest.') +
        '<br><span class="k">' + CXV.provenance(SRC[v.map].map) + '</span>');
    },
  });
})();

/* ====================================================================== */
/* 6. Phases carry the picture                                            */
/* ====================================================================== */
(function () {
  const n = 64;
  const SRC = {
    a: { map: 'apoferritin_overview', name: 'apoferritin', get: vol => vol.project(2) },
    t: { map: 'trpv1_overview', name: 'TRPV1, side view', get: vol => vol.project(1) },
    r: { map: 'ribosome_insitu', name: 'ribosome', get: vol => vol.project(2) },
  };
  /* one random phase per wave, with the mirror wave given the opposite phase so that the picture stays real */
  const PHR = new Float64Array(n * n), rr = CX.rng(28);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const i = y * n + x, j = ((n - y) % n) * n + (n - x) % n;
    if (i < j) { PHR[i] = (rr() * 2 - 1) * Math.PI; PHR[j] = -PHR[i]; }
  }
  const prep = {};
  function source(key) {
    if (prep[key]) return prep[key];
    const vol = CXV.map(SRC[key].map); if (!vol) return null;
    const pr = SRC[key].get(vol), re = new Float64Array(n * n), im = new Float64Array(n * n);
    let s = 0, s2 = 0;
    for (let i = 0; i < n * n; i++) { s += pr[i]; s2 += pr[i] * pr[i]; }
    const mean = s / (n * n), sd = Math.sqrt(s2 / (n * n) - mean * mean);
    for (let i = 0; i < n * n; i++) re[i] = (pr[i] - mean) / sd;
    const img = Float64Array.from(re);
    CX.fft2(re, im, n, false);
    const amp = new Float64Array(n * n), ph = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) { amp[i] = Math.hypot(re[i], im[i]); ph[i] = Math.atan2(im[i], re[i]); }
    return (prep[key] = { img: img, amp: amp, ph: ph });
  }
  function combine(amp, ph) {
    const re = new Float64Array(n * n), im = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) { const a = amp ? amp[i] : (i ? 1 : 0); re[i] = a * Math.cos(ph[i]); im[i] = a * Math.sin(ph[i]); }
    CX.fft2(re, im, n, true); return re;
  }
  function corr(a, b) {
    let sa = 0, sb = 0, ab = 0, aa = 0, bb = 0; const N = a.length;
    for (let i = 0; i < N; i++) { sa += a[i]; sb += b[i]; }
    sa /= N; sb /= N;
    for (let i = 0; i < N; i++) { ab += (a[i] - sa) * (b[i] - sb); aa += (a[i] - sa) * (a[i] - sa); bb += (b[i] - sb) * (b[i] - sb); }
    return ab / Math.sqrt(aa * bb || 1);
  }
  const cache = {};
  function make(pair, mode) {
    const id = pair + mode; if (cache[id]) return cache[id];
    const A = source(pair[0]), B = source(pair[1]);
    let h1, h2;
    if (mode === 'swap') { h1 = combine(A.amp, B.ph); h2 = combine(B.amp, A.ph); }
    else if (mode === 'flat') { h1 = combine(null, A.ph); h2 = combine(null, B.ph); }
    else { h1 = combine(A.amp, PHR); h2 = combine(B.amp, PHR); }
    return (cache[id] = { A: A, B: B, h1: h1, h2: h2, c: [corr(h1, A.img), corr(h1, B.img), corr(h2, A.img), corr(h2, B.img)] });
  }

  CX.widget('wp03-phase', {
    primary: ['mode'],
    title: 'Which half of the transform holds the picture?',
    caption: 'Two projections of real maps, A and B, and two pictures assembled from mixed ingredients. Each Fourier transform is split into its amplitudes ' +
             'and its phases, and the parts are recombined as labelled. Decide what each hybrid looks like before you read the verdict underneath, then try the other recipes.',
    width: 880, height: 316,
    controls: [
      { id: 'pair', type: 'select', label: 'Pictures A and B', value: 'tr', options: [['tr', 'TRPV1 and a ribosome'], ['ar', 'Apoferritin and a ribosome'], ['at', 'Apoferritin and TRPV1']] },
      { id: 'mode', type: 'select', label: 'Recipe for the hybrids', value: 'swap', options: [['swap', 'Amplitudes of one, phases of the other'],
        ['flat', 'Keep the phases, make all amplitudes equal'], ['rand', 'Keep the amplitudes, randomise the phases']] },
    ],
    draw(g, v, api) {
      const T = CX.theme(), pair = String(v.pair);
      if (!source(pair[0]) || !source(pair[1])) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const D = make(pair, v.mode), na = SRC[pair[0]].name, nb = SRC[pair[1]].name;
      const REC = {
        swap: [['amplitudes of A', 'phases of B', 'looks like B'], ['amplitudes of B', 'phases of A', 'looks like A']],
        flat: [['all amplitudes equal', 'phases of A', 'still recognisably A'], ['all amplitudes equal', 'phases of B', 'still recognisably B']],
        rand: [['amplitudes of A', 'random phases', 'nothing recognisable'], ['amplitudes of B', 'random phases', 'nothing recognisable']],
      }[v.mode];
      const panels = [
        { t: 'A: ' + na, d: D.A.img, l: ['its own amplitudes', 'its own phases', ''] },
        { t: 'B: ' + nb, d: D.B.img, l: ['its own amplitudes', 'its own phases', ''] },
        { t: 'Hybrid 1', d: D.h1, l: REC[0], pc: 0.004 }, { t: 'Hybrid 2', d: D.h2, l: REC[1], pc: 0.004 },
      ];
      panels.forEach((p, i) => {
        const x = 8 + i * 218 + (i > 1 ? 4 : 0);
        S.text(g, p.t, x + 104, 14, { align: 'center', bold: true, size: 13, color: T.tx });
        api.image([x, 26, 208, 208], p.d, n, n, { cmap: 'gray', percentile: p.pc });
        S.text(g, p.l[0], x + 104, 250, { align: 'center', size: 12, color: T.ac2 });
        S.text(g, p.l[1], x + 104, 268, { align: 'center', size: 12, color: T.ac5 });
        if (p.l[2]) S.text(g, '\u2192 ' + p.l[2], x + 104, 292, { align: 'center', size: 13, bold: true, color: T.ac3 });
      });
      S.line(g, 444, 10, 444, 300, { color: T.line, width: 1 });
      S.text(g, 'the two originals', 226, 292, { align: 'center', size: 11.5, color: T.tx3 });
      const c = D.c.map(x => num(x, 2));
      api.readout((v.mode === 'swap' ? '<span class="k">Hybrid 1</span> correlates <b>' + c[1] + '</b> with B, which gave its phases, and <b>' + c[0] + '</b> with A, which gave its amplitudes \u00b7 ' +
          '<span class="k">Hybrid 2</span> <b>' + c[2] + '</b> with A and <b>' + c[3] + '</b> with B.'
        : v.mode === 'flat' ? '<span class="k">Hybrid 1</span> correlates <b>' + c[0] + '</b> with A \u00b7 <span class="k">Hybrid 2</span> <b>' + c[3] + '</b> with B. ' +
          'With every wave equally strong the fine detail is exaggerated, but each feature is still in the right place.'
        : '<span class="k">Hybrid 1</span> correlates <b>' + c[0] + '</b> with A \u00b7 <span class="k">Hybrid 2</span> <b>' + c[3] + '</b> with B. ' +
          'Every wave has exactly the right strength, and the picture is gone.') +
        ' (1 = identical, 0 = unrelated.)<br><span class="k">A</span> ' + CXV.provenance(SRC[pair[0]].map) + '<br><span class="k">B</span> ' + CXV.provenance(SRC[pair[1]].map));
    },
  });
})();

/* ====================================================================== */
/* 7. Convolution: stamp a kernel on every point                          */
/* ====================================================================== */
(function () {
  const N = 256, KM = 64, CH = 500;
  const SPIKES = [[26, 1.0], [69, 0.6], [86, 0.9], [133, 0.8], [189, 0.55], [200, 0.55], [232, 0.35]];
  const sinc = x => x === 0 ? 1 : Math.sin(Math.PI * x) / (Math.PI * x);
  /* w is the full width of the kernel at half its height, in samples (1 sample = 1 angstrom) */
  const KER = {
    gauss:  { name: 'Smooth blur (Gaussian)', f: (d, w) => Math.exp(-d * d * 2.7726 / (w * w)) },
    box:    { name: 'Running average (box)', f: (d, w) => Math.abs(d) <= w / 2 ? 1 : 0 },
    ripple: { name: 'Blur with ripples', f: (d, w) => sinc(1.207 * d / w) * Math.exp(-d * d / (18 * w * w)) },
  };
  const sig = new Float64Array(N); SPIKES.forEach(s => { sig[s[0]] = s[1]; });
  const XS = CX.linspace(0, N - 1, N), XK = CX.linspace(0, KM, KM + 1);
  const spec = a => { const re = Float64Array.from(a), im = new Float64Array(N); CX.fft1(re, im, false); const o = new Float64Array(KM + 1); for (let m = 0; m <= KM; m++) o[m] = Math.hypot(re[m], im[m]); return o; };
  const FS = spec(sig);
  let ck = '', K = null;
  function kernel(kind, w) {
    const id = kind + w; if (id === ck) return K;
    const hc = new Float64Array(N); let sum = 0;                      /* kernel centred on sample 0, wrapped */
    for (let j = 0; j < N; j++) { const d = j < N / 2 ? j : j - N; hc[j] = KER[kind].f(d, w); sum += hc[j]; }
    for (let j = 0; j < N; j++) hc[j] /= sum;
    const out = new Float64Array(N);                                  /* the convolution, by stamping in real space */
    SPIKES.forEach(s => { for (let j = 0; j < N; j++) out[j] += s[1] * hc[(j - s[0] + N) % N]; });
    const HS = spec(hc), GS = spec(out), prod = new Float64Array(KM + 1);
    for (let m = 0; m <= KM; m++) prod[m] = FS[m] * HS[m];
    ck = id;
    return (K = { hc: hc, norm: 1 / sum, out: out, HS: HS, GS: GS, prod: prod, hmm: CX.minmax(hc), omm: CX.minmax(out) });
  }

  CX.widget('wp03-conv', {
    primary: ['w'],
    title: 'Convolution: put a copy of one shape on every point of another', animate: true,
    caption: 'A row of sharp points (top), a kernel (middle) and the result of convolving the two (bottom). Step through to see how the result is built, ' +
             'then change the width and shape of the kernel. Watch what happens to the two pairs of close neighbours.',
    width: 880, height: CH,
    controls: [
      { id: 'w', label: 'Width of the kernel (at half its height)', min: 2, max: 30, step: 1, value: 8, unit: '\u00c5' },
      { id: 'kind', type: 'select', label: 'Shape of the kernel', value: 'gauss', options: Object.keys(KER).map(k => [k, KER[k].name]) },
    ],
    steps: [
      { title: 'A signal made of sharp points', text: 'Seven points of different heights along a line 256 \u00c5 long: think of a row of atoms seen by a perfect instrument. Two pairs sit close together, 17 \u00c5 and 11 \u00c5 apart.' },
      { title: 'A kernel', text: 'No instrument records a point as a point. It spreads each one into a small shape. That shape is the <b>kernel</b>; for a microscope it is called the <b>point spread function</b>. Change its width and shape with the controls.' },
      { title: 'Slide and stamp', text: 'The kernel travels along the line. At every point of the signal it leaves a copy of itself, scaled by the height of that point (amber). Where copies overlap, they add. The total (green) is the <b>convolution</b> of signal and kernel. Widen the kernel until a close pair merges into one bump: resolution has been lost.' },
      { title: 'The same thing in Fourier space', text: 'Now look at the transforms on the right. The transform of the result (green line) is the transform of the signal <b>multiplied</b>, wave by wave, by the transform of the kernel (dots show that product). Convolving in real space is multiplying in Fourier space: this is the <b>convolution theorem</b>. A wide kernel has a narrow transform, so it removes the fine waves.' },
    ],
    draw(g, v, api) {
      const T = CX.theme(), D = kernel(v.kind, v.w), st = v.step, four = st === 3, W = four ? 548 : 880;
      const sc = st === 2 ? Math.min(1, S.loop(v.stepT, 11) * 1.3) : 1, sx = sc * (N + 20) - 10;      /* position of the travelling kernel, samples */
      const opt = (y, hh, o) => Object.assign({ rect: [0, y, W, hh], xlim: [0, N - 1], xticks: [], margin: { l: 50, r: 14, t: 26, b: 12 }, nyticks: 3 }, o);
      /* the signal */
      const p1 = api.plot(opt(0, 150, { ylim: [0, 1.2], title: 'Signal: sharp points', yticks: [0, 0.5, 1] }));
      SPIKES.forEach(s => {
        p1.line([s[0], s[0]], [0, s[1]], { color: T.ac, width: 2.4 });
        p1.points([s[0]], [s[1]], { color: T.ac, size: 3.4 });
        if (st === 2 && sx >= s[0] && sx - s[0] < 14) S.glow(g, p1.X(s[0]), p1.Y(s[1]), 16, T.ac2, 1 - (sx - s[0]) / 14);
      });
      /* the kernel, centred or travelling */
      const kc = (st === 2 && sc < 1) ? sx : N / 2, kmax = D.hmm[1], kmin = Math.min(0, D.hmm[0]);
      const p2 = api.plot(opt(150, 150, { ylim: [kmin * 1.25 - kmax * 0.04, kmax * 1.25], title: 'Kernel: the shape each point is spread into', yticks: [0] }));
      p2.line(XS, CX.map(XS, x => KER[v.kind].f(x - kc, v.w) * D.norm), { color: T.ac2, width: 2.4, alpha: st === 0 ? 0.35 : 1 });
      /* the result */
      const omax = D.omm[1], omin = Math.min(0, D.omm[0]);
      const p3 = api.plot(opt(300, CH - 300, { ylim: [omin * 1.2 - omax * 0.04, omax * 1.22], title: 'Result: the convolution of signal and kernel',
        xticks: [0, 50, 100, 150, 200, 250], xlabel: 'position along the line (\u00c5)', yticks: [0], margin: { l: 50, r: 14, t: 26, b: 44 } }));
      if (st < 2) S.text(g, st === 0 ? 'nothing here yet: go to the next step' : 'next step: the kernel meets the signal', (p3.x0 + p3.x1) / 2, (p3.y0 + p3.y1) / 2, { align: 'center', size: 12, color: T.tx3 });
      else {
        const part = new Float64Array(N);
        SPIKES.forEach(s => {
          if (sx < s[0]) return;
          const st1 = new Float64Array(N);
          for (let j = 0; j < N; j++) { st1[j] = s[1] * D.hc[(j - s[0] + N) % N]; part[j] += st1[j]; }
          p3.line(XS, st1, { color: T.ac2, width: 1.2, alpha: 0.75 });
        });
        p3.line(XS, part, { color: T.ac3, width: 2.8 });
      }
      if (st === 2 && sc < 1) [p1, p2, p3].forEach(p => p.vline(clamp(sx, 0, N - 1), { color: T.tx3, dash: [3, 4] }));

      if (four) {
        const fo = (y, hh, o) => Object.assign({ rect: [548, y, 332, hh], xlim: [0, KM], xticks: [], margin: { l: 46, r: 14, t: 26, b: 12 }, yticks: [0] }, o);
        const q1 = api.plot(fo(0, 150, { ylim: [0, FS[0] * 1.12], title: 'Transform of the signal' }));
        q1.line(XK, FS, { color: T.ac, width: 2 });
        const q2 = api.plot(fo(150, 150, { ylim: [0, 1.12], title: 'Transform of the kernel', yticks: [0, 1] }));
        q2.line(XK, D.HS, { color: T.ac2, width: 2.4 });
        const q3 = api.plot(fo(300, CH - 300, { ylim: [0, FS[0] * 1.12], title: 'Transform of the result', xticks: [0, 16, 32, 48, 64],
          xlabel: 'wave number (waves across the line)', margin: { l: 46, r: 14, t: 26, b: 44 } }));
        q3.line(XK, D.GS, { color: T.ac3, width: 2.4, label: 'transform of the green curve' });
        q3.points(XK, D.prod, { color: T.tx, size: 2.1, label: 'signal \u00d7 kernel, wave by wave' });
        q3.legend({ loc: 'tr' });
        S.text(g, '\u00d7', 571, 150, { align: 'center', size: 24, bold: true, color: T.tx });
        S.text(g, '=', 571, 301, { align: 'center', size: 24, bold: true, color: T.tx });
      }
      /* which close pairs are still seen as two? count the bumps in the result */
      let peaks = 0;
      for (let j = 0; j < N; j++) { const a = D.out[(j + N - 1) % N], b = D.out[j], c = D.out[(j + 1) % N]; if (b > a && b >= c && b > 0.12 * omax) peaks++; }
      api.readout('<span class="k">kernel</span> ' + KER[v.kind].name + ', width <b>' + v.w + ' \u00c5</b>' +
        (v.kind === 'gauss' ? ' \u00b7 <span class="k">separate bumps in the result</span> <b>' + peaks + '</b> from 7 points' : '') +
        '<br>' + (four ? 'Where the amber curve on the right is close to 1 a wave passes untouched; where it is close to 0 that wave is erased from the result, whatever the signal contained.'
          : 'The kernel always has the same area, so a wider kernel is also a lower one: it spreads the same amount of signal over more space. ' +
            'Two equal points blur into a single bump once a Gaussian kernel is about 1.2 times as wide as the distance between them.'));
    },
  });
})();

/* ====================================================================== */
/* 8. Cross-correlation: searching a picture for a template               */
/* ====================================================================== */
(function () {
  const vol = CXV.map('apoferritin_overview');
  const n = 128, t = 32, COPIES = 6, RNG = 30, PERIOD = 12, NB = 32;
  const tmpl = new Float64Array(t * t), t0 = new Float64Array(t * t), TR = new Float64Array(n * n), TI = new Float64Array(n * n);
  let tnorm = 1;
  if (vol) {
    const pr = vol.project(2), f = vol.n / t;
    for (let y = 0; y < t; y++) for (let x = 0; x < t; x++) {
      let s = 0; for (let dy = 0; dy < f; dy++) for (let dx = 0; dx < f; dx++) s += pr[(y * f + dy) * vol.n + x * f + dx];
      tmpl[y * t + x] = s;
    }
    const mm = CX.minmax(tmpl); let mean = 0;
    for (let i = 0; i < t * t; i++) { tmpl[i] = (tmpl[i] - mm[0]) / (mm[1] - mm[0]); mean += tmpl[i] / (t * t); }
    tnorm = 0;
    for (let y = 0; y < t; y++) for (let x = 0; x < t; x++) {
      const val = tmpl[y * t + x] - mean; t0[y * t + x] = val; tnorm += val * val;
      TR[((y - t / 2 + n) % n) * n + (x - t / 2 + n) % n] = val;         /* template centred on pixel (0,0), wrapped */
    }
    CX.fft2(TR, TI, n, false);
  }
  let fseed = -1, POS = [], clean = null, noise = null, ckey = '', D = null, pkey = '', PK = null;
  function field(seed) {
    if (seed === fseed) return;
    const r = CX.rng(4321 + seed * 97); POS = [[48 + Math.floor(r() * 32), 24 + Math.floor(r() * 80)]];
    for (let tries = 0; POS.length < COPIES && tries < 4000; tries++) {
      const x = 18 + Math.floor(r() * (n - 36)), y = 18 + Math.floor(r() * (n - 36));
      if (POS.every(p => Math.hypot(p[0] - x, p[1] - y) >= 35)) POS.push([x, y]);
    }
    clean = new Float64Array(n * n); noise = new Float64Array(n * n);
    POS.forEach(p => { for (let y = 0; y < t; y++) for (let x = 0; x < t; x++) clean[(p[1] - t / 2 + y) * n + p[0] - t / 2 + x] += tmpl[y * t + x]; });
    for (let i = 0; i < n * n; i++) noise[i] = CX.gaussian(r);
    fseed = seed; ckey = '';
  }
  /* score for every position at once: transform, multiply by the conjugate of the template's transform, transform back */
  function search(seed, sigma) {
    field(seed);
    const id = seed + '/' + sigma; if (id === ckey) return D;
    const img = new Float64Array(n * n), re = new Float64Array(n * n), im = new Float64Array(n * n);
    let mean = 0;
    for (let i = 0; i < n * n; i++) { img[i] = clean[i] + sigma * noise[i]; mean += img[i] / (n * n); }
    for (let i = 0; i < n * n; i++) re[i] = img[i] - mean;
    CX.fft2(re, im, n, false);
    for (let i = 0; i < n * n; i++) { const a = re[i], b = im[i]; re[i] = (a * TR[i] + b * TI[i]) / tnorm; im[i] = (b * TR[i] - a * TI[i]) / tnorm; }
    CX.fft2(re, im, n, true);
    ckey = id; pkey = '';
    return (D = { img: img, mean: mean, map: re, mm: CX.minmax(re), imm: CX.minmax(img) });
  }
  /* picks: the highest peaks above the threshold, each at least most of a particle diameter from the others */
  function pick(thr) {
    const id = ckey + '/' + thr; if (id === pkey) return PK;
    const c = D.map, cand = [], picks = [], hit = POS.map(() => false);
    for (let y = 1; y < n - 1; y++) for (let x = 1; x < n - 1; x++) {
      const s = c[y * n + x];
      if (s > thr && s >= c[y * n + x - 1] && s >= c[y * n + x + 1] && s >= c[(y - 1) * n + x] && s >= c[(y + 1) * n + x]) cand.push([x, y, s]);
    }
    cand.sort((a, b) => b[2] - a[2]);
    cand.forEach(q => { if (picks.every(p => Math.hypot(p[0] - q[0], p[1] - q[1]) >= 22)) picks.push(q); });
    picks.forEach(p => { p[3] = false; POS.forEach((q, i) => { if (!hit[i] && Math.hypot(p[0] - q[0], p[1] - q[1]) <= 4) { hit[i] = true; p[3] = true; } }); });
    pkey = id;
    return (PK = { picks: picks, hit: hit });
  }
  const wrap = i => ((i % n) + n) % n;

  CX.widget('wp03-xcorr', {
    primary: ['thr', 'again'],
    title: 'Cross-correlation: searching a picture for a known shape', animate: true,
    caption: 'A noisy picture containing six copies of one particle, and a clean template of that particle. Step through: first one position and its score, ' +
             'then every position, then the peaks. On the last step raise the noise, and move the threshold to see what it costs to catch every particle.',
    width: 880, height: 400,
    controls: [
      { id: 'noise', label: 'Noise in the picture', min: 0, max: 3, step: 0.1, value: 0.6, unit: '\u00d7 particle contrast' },
      { id: 'thr', label: 'Threshold: accept peaks that score above', min: 0.2, max: 1.2, step: 0.05, value: 0.5 },
      { id: 'again', type: 'button', label: 'New picture' },
    ],
    steps: [
      { title: 'One position, one score', text: 'Lay the template over one place in the picture (amber box). Multiply the two, pixel by pixel, and add up all the products. Where bright lies on bright and dark on dark, every product is positive and the total is large. Watch the score rise as the box slides into register with a particle and fall as it leaves.' },
      { title: 'Every position: a map of scores', text: 'Now do the same at every position. Each score is written at the place where the centre of the template was. The result is a new picture, the <b>cross-correlation map</b>.' },
      { title: 'Peaks mark the particles', text: 'Each copy of the particle gives a peak in the map, also when it is hard to make out in the noise. Circles mark every peak above the threshold. Raise the noise, then lower the threshold to catch the faint particles: false alarms come with them. A computer does not slide anything, by the way: thanks to the convolution theorem it gets the whole map from three Fourier transforms.' },
    ],
    draw(g, v, api) {
      const T = CX.theme();
      if (!vol) { S.text(g, 'density map not loaded', 30, 40, { color: T.ac4 }); return; }
      const R = search(v.again, v.noise), st = v.step;
      /* left column: the template */
      api.image([8, 6, 120, 142], tmpl, t, t, { cmap: 'gray', title: 'Template' });
      S.text(g, 'one clean view\nof apoferritin,\n32 \u00d7 32 pixels', 68, 172, { align: 'center', size: 11, color: T.tx2 });
      const I = api.image([136, 6, 364, 388], R.img, n, n, { cmap: 'gray', title: 'The picture: six particles in noise', xlabel: '128 \u00d7 128 pixels of ' + (vol.apix * vol.n / t).toFixed(1) + ' \u00c5' });
      const s = I.side / n, ix = x => I.x + (x + 0.5) * s, iy = y => I.y + (y + 0.5) * s;
      const frame = (x, y) => S.rrect(g, ix(x) - t * s / 2, iy(y) - t * s / 2, t * s, t * s, 2, { color: T.ac2, width: 2 });
      let info;

      if (st === 0) {
        /* slide through the first particle and show the arithmetic */
        const p0 = POS[0], off = Math.round(RNG * Math.sin(TAU * v.stepT / 9)), bx = p0[0] + off, by = p0[1];
        g.save(); g.beginPath(); g.rect(I.x, I.y, I.side, I.side); g.clip();
        S.line(g, ix(p0[0] - RNG), iy(by), ix(p0[0] + RNG), iy(by), { color: T.ac2, width: 1, dash: [3, 4] });
        frame(bx, by); g.restore();
        const patch = new Float64Array(t * t), prod = new Float64Array(t * t);
        for (let y = 0; y < t; y++) for (let x = 0; x < t; x++) {
          const val = R.img[wrap(by - t / 2 + y) * n + wrap(bx - t / 2 + x)];
          patch[y * t + x] = val; prod[y * t + x] = (val - R.mean) * t0[y * t + x];      /* the score uses the picture minus its average */
        }
        const score = R.map[by * n + wrap(bx)];
        api.image([512, 8, 100, 124], t0, t, t, { cmap: 'gray', title: 'template' });
        api.image([640, 8, 100, 124], patch, t, t, { cmap: 'gray', vmin: R.imm[0], vmax: R.imm[1], title: 'picture in the box' });
        api.image([768, 8, 100, 124], prod, t, t, { cmap: 'rdbu', sym: true, title: 'product' });
        S.text(g, '\u00d7', 626, 80, { align: 'center', size: 20, bold: true, color: T.tx });
        S.text(g, '=', 754, 80, { align: 'center', size: 20, bold: true, color: T.tx });
        S.text(g, 'red: both bright or both dark \u00b7 blue: they disagree', 868, 142, { align: 'right', size: 11, color: T.tx2 });
        /* the score as a bar, and along the path */
        const gx = 512, gw = 356, gy = 166, z = gx + gw * 0.25, one = gw * 0.6;
        S.text(g, 'Add up every pixel of the product: the score', gx, gy - 9, { size: 12, color: T.tx2 });
        S.rrect(g, gx, gy, gw, 16, 3, { fill: T.pane, color: T.line });
        S.rrect(g, Math.min(z, z + score * one), gy, Math.abs(score * one), 16, 2, { fill: score >= 0 ? T.ac3 : T.ac4 });
        S.line(g, z, gy - 2, z, gy + 18, { color: T.tx2, width: 1 }); S.line(g, z + one, gy - 2, z + one, gy + 18, { color: T.tx2, width: 1, dash: [2, 2] });
        S.text(g, '0', z, gy + 27, { align: 'center', size: 11, color: T.tx2 });
        S.text(g, 'dashed line: 1, a perfect noise-free match', gx + gw, gy + 27, { align: 'right', size: 11, color: T.tx2 });
        const xs = [], ys = [];
        for (let d = -RNG; d <= RNG; d++) { xs.push(d); ys.push(R.map[by * n + wrap(p0[0] + d)]); }
        const lim = CX.minmax(ys);
        const q = api.plot({ rect: [500, 204, 380, 196], xlim: [-RNG, RNG], ylim: [Math.min(-0.3, lim[0] - 0.1), Math.max(1.15, lim[1] + 0.15)], nyticks: 4,
          xlabel: 'how far the box is from the particle (pixels)', ylabel: 'score', margin: { l: 52, t: 10, b: 44 } });
        q.hline(0, { color: T.line, dash: null });
        q.line(xs, ys, { color: T.ac3, width: 2.2 });
        q.vline(off, { color: T.ac2, dash: [3, 3] });
        q.points([off], [score], { color: T.ac2, size: 5 });
        info = '<span class="k">box</span> ' + Math.abs(off) + ' pixels ' + (off < 0 ? 'left of' : off > 0 ? 'right of' : 'from') + ' the particle \u00b7 <span class="k">score</span> <b>' + num(score, 2) + '</b>';
      } else {
        /* the map, building up in step 1 and complete in step 2 */
        const tau = st === 1 ? S.loop(v.stepT, PERIOD) * PERIOD / (PERIOD - 3) : 2, band = Math.floor(tau * NB), bh = n / NB;
        const scanning = st === 1 && band < NB, fx = scanning ? Math.floor((tau * NB - band) * n) : n - 1;
        const M = api.image([508, 6, 364, 388], R.map, n, n, { cmap: 'inferno', vmin: Math.min(R.mm[0], -0.2), vmax: Math.max(R.mm[1], 0.5), title: 'Score map: bright = good match',
          xlabel: 'each pixel: the score with the template centred there' });
        const mx = x => M.x + (x + 0.5) * s, my = y => M.y + (y + 0.5) * s;
        if (scanning) {
          const yb = band * bh, yc = yb + bh / 2;
          g.fillStyle = T.pane;
          g.fillRect(M.x + (fx + 1) * s, M.y + yb * s, M.side - (fx + 1) * s, bh * s);
          g.fillRect(M.x, M.y + (yb + bh) * s, M.side, M.side - (yb + bh) * s);
          S.rrect(g, M.x, M.y, M.side, M.side, 0, { color: T.line });
          g.save(); g.beginPath(); g.rect(I.x, I.y, I.side, I.side); g.clip(); frame(fx, yc); g.restore();
          S.circle(g, ix(fx), iy(yc), 2.5, { fill: T.ac2 });
          S.glow(g, mx(fx), my(yc), 9, T.ac2, 1); S.circle(g, mx(fx), my(yc), 2.5, { fill: T.ac2 });
          S.text(g, 'not yet scored', M.x + M.side / 2, Math.min(M.y + M.side - 14, M.y + (yb + bh) * s + 22), { align: 'center', size: 11.5, color: T.tx3 });
          info = '<span class="k">scored so far</span> <b>' + Math.round(100 * (band * n + fx) / (NB * n)) + ' %</b> of the positions (the animation jumps four rows at a time)';
        } else {
          const rad = 13 * s, K = pick(v.thr);
          [[I, ix, iy, rad], [M, mx, my, 8]].forEach(q => {                       /* the picture, then the map */
            g.save(); g.beginPath(); g.rect(q[0].x, q[0].y, q[0].side, q[0].side); g.clip();
            K.picks.forEach(p => S.circle(g, q[1](p[0]), q[2](p[1]), q[3], { color: p[3] ? T.ac3 : T.ac4, width: 2.2 }));
            POS.forEach((p, i) => { if (!K.hit[i]) S.circle(g, q[1](p[0]), q[2](p[1]), q[3], { color: T.tx, width: 1.5, dash: [4, 4] }); });
            g.restore();
          });
          const found = K.hit.filter(Boolean).length, wrong = K.picks.length - found;
          [[T.ac3, 'found'], [T.ac4, 'false alarm'], [T.tx, 'missed']].forEach((e, i) => {
            S.circle(g, 22, 246 + i * 24, 7, { color: e[0], width: 2, dash: i === 2 ? [3, 3] : null });
            S.text(g, e[1], 36, 246 + i * 24, { size: 11.5, color: T.tx2 });
          });
          info = '<span class="k">found</span> <b>' + found + ' of ' + POS.length + '</b> \u00b7 <span class="k">false alarms</span> <b>' + wrong + '</b> \u00b7 <span class="k">highest score</span> <b>' + num(R.mm[1], 2) +
            '</b> \u00b7 <span class="k">threshold</span> ' + v.thr.toFixed(2);
        }
      }
      api.readout(info + ' \u00b7 <span class="k">noise</span> ' + v.noise.toFixed(1) + ' \u00d7 the particle\u2019s own contrast' +
        '<br>The template is shown with its average grey subtracted, and the product uses the picture minus its own average, so that a patch which is merely bright does not score well. Protein is shown bright here; in a raw micrograph it is dark.' +
        '<br><span class="k">' + CXV.provenance('apoferritin_overview') + '</span>, binned by 2');
    },
  });
})();

})();
