/* Chapter 00 widgets - orientation */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';

/* ================================================================== */
/* 1. Pipeline map                                                     */
/* ================================================================== */
const STAGES = [
  { c:0,  r:1, t:'Purify / culture', ch:'Ch 3',  b:'common',
    d:'Produce the specimen: a purified complex at 0.5-5 mg/mL for single-particle work, or cells grown directly on the grid for cryo-ET. Homogeneity here sets the ceiling on everything downstream.' },
  { c:1,  r:1, t:'Vitrify',          ch:'Ch 3',  b:'common',
    d:'Plunge-freeze into liquid ethane at around 1e5 K/s so the water solidifies amorphously. The ice must be thick enough to hold the particle and thin enough that most electrons scatter at most once.' },
  { c:2,  r:0, t:'FIB mill',         ch:'Ch 3',  b:'et',
    d:'For cells: thin a frozen cell several micrometres thick down to a 100-200 nm lamella with a focused ion beam (usually gallium). Without this step almost no electrons cross the specimen without scattering.' },
  { c:2,  r:2, t:'Screen grid',      ch:'Ch 3',  b:'spa',
    d:'Atlas and hole-level screening: find squares whose ice has the right thickness and whose particles have not adsorbed to the air-water interface in a single preferred orientation.' },
  { c:3,  r:1, t:'TEM column',       ch:'Ch 1',  b:'common',
    d:'Field-emission gun, condenser system, objective lens with its spherical and chromatic aberration, projector system. The objective lens forms the image, and its aberrations dominate image formation.' },
  { c:4,  r:1, t:'Detector',         ch:'Ch 2',  b:'common',
    d:'A counting CMOS direct electron detector, whose sensor is read out internally at 40-1500 frames per second depending on the model, records the exposure as a movie. DQE, MTF and coincidence loss all live here.' },
  { c:5,  r:0, t:'Tilt series',      ch:'Ch 10', b:'et',
    d:'Tilt the stage over roughly +/-60 degrees in a dose-symmetric order, one movie per tilt. Specimen thickness grows as 1/cos(alpha), so the highest tilts are by far the noisiest.' },
  { c:5,  r:2, t:'Many fields',      ch:'Ch 8',  b:'spa',
    d:'Thousands of independent fields of view, each holding hundreds of randomly oriented copies of the same complex. The random orientations are what make 3D reconstruction possible.' },
  { c:6,  r:1, t:'Motion correct',   ch:'Ch 7',  b:'common',
    d:'Align the movie frames against beam-induced motion, then dose-weight: downweight high frequencies in later frames because that information is already radiation-damaged.' },
  { c:7,  r:1, t:'Estimate CTF',     ch:'Ch 6',  b:'common',
    d:'Fit defocus, astigmatism and - for tilted specimens - the defocus gradient from the Thon rings in the power spectrum. Everything after this point depends on getting it right.' },
  { c:8,  r:2, t:'Pick + classify',  ch:'Ch 8',  b:'spa',
    d:'Extract particle boxes, then cluster them into 2D class averages to discard junk and get a first look at the projection views you actually collected.' },
  { c:9,  r:2, t:'3D refine',        ch:'Ch 8',  b:'spa',
    d:'Assign every particle an orientation and iterate. The central-slice theorem turns a set of aligned projections into a filled 3D Fourier volume.' },
  { c:8,  r:0, t:'Reconstruct',      ch:'Ch 10', b:'et',
    d:'Solve the tilt geometry with fiducials or patch tracking, then weighted back-projection or SIRT into a tomogram - with a missing wedge where the stage could not reach.' },
  { c:9,  r:0, t:'Subtomo avg',      ch:'Ch 11', b:'et',
    d:'Locate copies of a complex inside the tomogram and average them with missing-wedge-aware weighting. This is where in-situ structures come from.' },
  { c:10, r:1, t:'Validate',         ch:'Ch 9',  b:'common',
    d:'Gold-standard FSC, local resolution, sharpening, then atomic model building. The FSC threshold you quote is a convention, not a measurement.' },
];
const LINKS = [
  [0,1],[1,2],[1,3],[2,4],[3,4],[4,5],[5,6],[5,7],[6,8],[7,8],[8,9],
  [9,12],[9,10],[12,13],[10,11],[13,14],[11,14],
];
const MW = 920, MH = 250, COLW = 74, COLG = 8, ROWH = 56, BOXH = 44, MX0 = 10, MY0 = 36;

function boxes() {
  return STAGES.map(s => ({
    s: s, x: MX0 + s.c * (COLW + COLG), y: MY0 + s.r * ROWH, w: COLW, h: BOXH,
  }));
}

CX.widget('w00-map', {
  title: 'Map of the field: where every chapter sits',
  caption: 'Hover any stage for what physically happens there and which chapter covers it. ' +
           'The upper branch is cryo-ET, the lower branch is single-particle analysis. Seven ' +
           'of the fifteen stages are shared outright and the two branches contribute four ' +
           'each. The paths separate three times - at specimen thinning, at acquisition ' +
           '(tilt series versus many independent fields) and again after CTF estimation - ' +
           'rejoining in between and finally at validation.',
  hint: 'hover the boxes',
  width: MW, height: MH,
  controls: [
    { id:'branch', label:'Highlight', type:'select', value:'both',
      options:[['both','Both branches'],['spa','Single-particle only'],['et','Cryo-ET only']] },
  ],
  onmouse(mx, my, v) {
    const bs = boxes();
    let hit = -1;
    for (let i = 0; i < bs.length; i++) {
      const b = bs[i];
      if (mx >= b.x && mx <= b.x + b.w && my >= b.y && my <= b.y + b.h) { hit = i; break; }
    }
    if (hit === v._hover) return false;
    v._hover = hit;
    return true;
  },
  draw(g, v, ctx) {
    const T = CX.theme(), bs = boxes();
    const dim = s => v.branch !== 'both' && s.b !== 'common' && s.b !== v.branch;
    const col = s => s.b === 'et' ? T.ac2 : s.b === 'spa' ? T.ac3 : T.ac;

    g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'middle';
    g.fillStyle = T.ac2; g.fillText('CRYO-ET', MX0, MY0 - 20);
    g.fillStyle = T.ac3; g.fillText('SINGLE PARTICLE', MX0, MY0 + 2 * ROWH + BOXH + 16);

    g.lineWidth = 1.2;
    LINKS.forEach(pair => {
      const a = bs[pair[0]], b = bs[pair[1]];
      g.globalAlpha = (dim(a.s) || dim(b.s)) ? .12 : .45;
      g.strokeStyle = g.fillStyle = T.tx2;
      const x1 = a.x + a.w, y1 = a.y + a.h / 2, x2 = b.x, y2 = b.y + b.h / 2;
      g.beginPath();
      if (Math.abs(y1 - y2) < 1) { g.moveTo(x1, y1); g.lineTo(x2 - 4, y2); }
      else { const mp = (x1 + x2) / 2; g.moveTo(x1, y1); g.bezierCurveTo(mp, y1, mp, y2, x2 - 4, y2); }
      g.stroke();
      g.beginPath(); g.moveTo(x2 - 3, y2); g.lineTo(x2 - 9, y2 - 3); g.lineTo(x2 - 9, y2 + 3);
      g.closePath(); g.fill();
    });
    g.globalAlpha = 1;

    bs.forEach((b, i) => {
      const hovered = v._hover === i, faded = dim(b.s), c = col(b.s);
      g.globalAlpha = faded ? .2 : 1;
      const rr = 6, x = b.x, y = b.y, w = b.w, h = b.h;
      g.beginPath();
      g.moveTo(x + rr, y); g.arcTo(x + w, y, x + w, y + h, rr); g.arcTo(x + w, y + h, x, y + h, rr);
      g.arcTo(x, y + h, x, y, rr); g.arcTo(x, y, x + w, y, rr); g.closePath();
      g.fillStyle = hovered ? T.bg : T.pane; g.fill();
      g.strokeStyle = hovered ? c : T.line; g.lineWidth = hovered ? 2 : 1.1; g.stroke();

      g.fillStyle = hovered ? c : T.tx; g.textAlign = 'center'; g.textBaseline = 'middle';
      g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
      const words = b.s.t.split(' '), lines = []; let cur = '';
      words.forEach(wd => {
        const trial = cur ? cur + ' ' + wd : wd;
        if (g.measureText(trial).width > w - 8 && cur) { lines.push(cur); cur = wd; } else cur = trial;
      });
      lines.push(cur);
      lines.forEach((ln, j) => g.fillText(ln, x + w / 2, y + h / 2 - 5 + (j - (lines.length - 1) / 2) * 12));
      g.font = '9px ui-sans-serif,system-ui,sans-serif'; g.fillStyle = c;
      g.fillText(b.s.ch, x + w / 2, y + h - 9);
      g.globalAlpha = 1;
    });

    const h = v._hover;
    ctx.readout((h != null && h >= 0)
      ? '<b>' + STAGES[h].t + '</b> &nbsp;<span class="k">[' + STAGES[h].ch + ']</span><br>' + STAGES[h].d
      : '<span class="k">Hover a stage to read what happens there.</span>');
  }
});

/* ================================================================== */
/* 2. Scale / sampling converter                                       */
/* ================================================================== */
const FEATURES = [
  [1.54, 'C-C bond'], [2.3, 'Au lattice'], [2.8, 'water O-O'], [3.4, 'base stacking'],
  [4.8, 'beta-sheet'], [5.4, 'alpha-helix pitch'], [10, 'helix diameter'], [20, 'domain'],
  [37, 'lipid bilayer'], [110, 'nucleosome'], [250, 'ribosome'],
];

/* smallest k > 0 with chi(k) - asin(w) = -n*pi, i.e. the n-th CTF zero
   counting only the crossings beyond the central passband */
function ctfZero(n, lam, cs, dfA, w) {
  const target = -n * Math.PI + Math.asin(w);
  const Cs = cs * 1e7;
  /* chi/(pi lam) = k^2 (0.5 Cs lam^2 k^2 - df) ; solve for u = k^2 */
  /* A u^2 + B u + C = 0  with u = k^2 */
  const A = 0.5 * Cs * lam * lam, B = -dfA, C = -target / (Math.PI * lam);
  let u;
  if (Math.abs(A) < 1e-12) { u = -C / B; }
  else {
    const disc = B * B - 4 * A * C;
    if (disc < 0) return NaN;
    const r1 = (-B - Math.sqrt(disc)) / (2 * A), r2 = (-B + Math.sqrt(disc)) / (2 * A);
    const pos = [r1, r2].filter(r => r > 0);
    if (!pos.length) return NaN;
    u = Math.min.apply(null, pos);
  }
  return u > 0 ? Math.sqrt(u) : NaN;
}

CX.widget('w00-scale', {
  title: 'Resolution, spatial frequency and sampling converter',
  caption: 'Everything in cryo-EM is quoted either as a resolution d in angstroms or as a ' +
           'spatial frequency k = 1/d. Move the pixel size and watch the Nyquist limit sweep ' +
           'across the biological features you might hope to resolve; move the defocus and ' +
           'watch the first CTF zero - the first frequency at which information is lost - move ' +
           'the other way. The two together bracket the usable band of any data set.',
  width: 920, height: 420,
  controls: [
    { id:'a',  label:'Pixel size a',      min:0.3, max:3.0, step:0.01, value:1.00, unit:ANG + '/px' },
    { id:'kv', label:'Voltage',           min:80,  max:300, step:20,   value:300,  unit:'kV' },
    { id:'df', label:'Defocus \u0394f',   min:0.2, max:4.0, step:0.05, value:1.20, unit:'\u00b5m' },
    { id:'cs', label:'Cs',                min:0.0, max:4.0, step:0.1,  value:2.7,  unit:'mm' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3);
    const kNyq = 1 / (2 * v.a), dNyq = 2 * v.a, w = 0.07;

    /* ---------- panel 1: resolution ladder ---------- */
    const p = ctx.plot({
      rect: [0, 2, MWS(), 172], xlim: [1, 400], xlog: true, ylim: [0, 1], grid: false,
      xlabel: 'resolution d (' + ANG + ')   -   log scale', yticks: [],
      margin: { l: 44, r: 20, t: 26, b: 42 },
      title: 'What this pixel size can and cannot resolve',
    });
    p.rect(1, 0, dNyq - 1, 1, { fill: T.ac4, alpha: .13 });
    p.vline(dNyq, { color: T.ac4, dash: null, width: 2 });

    /* greedy, collision-free labelling over three rows */
    const rowsY = [0.70, 0.46, 0.22], rowEnd = [-1e9, -1e9, -1e9];
    g.font = '11px ui-sans-serif,system-ui,sans-serif';
    FEATURES.forEach(f => {
      const px = p.X(f[0]);
      if (px < p.x0 || px > p.x1) return;
      const tw = g.measureText(f[1]).width + 14;
      let row = rowsY.length - 1;
      for (let r = 0; r < rowsY.length; r++) if (px > rowEnd[r] + 8) { row = r; break; }
      rowEnd[row] = px + tw;
      const ok = f[0] >= dNyq;
      p.vline(f[0], { color: T.tx3, dash: [2, 3] });
      p.points([f[0]], [rowsY[row]], { color: ok ? T.ac3 : T.ac4, size: 3.2 });
      p.ann(f[0], rowsY[row], ' ' + f[1], { color: ok ? T.tx2 : T.tx3, align: 'left' });
    });
    p.ann(p.invX(p.x0 + 6), 0.93, 'finer than Nyquist: unrecoverable', { color: T.ac4, align: 'left' });
    p.ann(dNyq, 0.05, ' d_Nyq = ' + dNyq.toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });

    /* ---------- panel 2: CTF out to Nyquist ---------- */
    const kmax = Math.max(kNyq, 0.05);
    const k = CX.linspace(1e-4, kmax, 1200);
    const y = CX.map(k, kk => P.ctf(kk, lam, v.cs, v.df * 1e4, w));
    const q = ctx.plot({
      rect: [0, 182, MWS(), 238], xlim: [0, kmax], ylim: [-1.25, 1.35],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'CTF',
      margin: { l: 56, r: 20, t: 26, b: 44 },
      title: 'Contrast transfer function out to Nyquist (Chapter 6; w = 0.07)',
      xfmt: x => x.toFixed(2),
      yticks: [-1, -0.5, 0, 0.5, 1],
    });
    q.hline(0, { dash: null, color: T.line });
    q.line(k, y, { color: T.ac, width: 1.5 });

    const kz1 = ctfZero(1, lam, v.cs, v.df * 1e4, w);
    const kz2 = ctfZero(2, lam, v.cs, v.df * 1e4, w);
    const kz0 = ctfZero(0, lam, v.cs, v.df * 1e4, w);   /* high-frequency zero where Cs overtakes defocus and chi returns to asin(w) */
    if (Number.isFinite(kz0) && kz0 < kmax) {
      q.vline(kz0, { color: T.tx3, dash: [3, 3] });
      q.ann(kz0, -1.14, ' Cs-dominated zero', { color: T.tx3, align: 'left' });
    }
    if (Number.isFinite(kz1) && kz1 < kmax) {
      q.vline(kz1, { color: T.ac2, dash: [5, 4], width: 1.6 });
      q.ann(kz1, 1.17, ' first zero: ' + (1 / kz1).toFixed(2) + ' ' + ANG, { color: T.ac2, align: 'left' });
    }
    if (Number.isFinite(kz2) && kz2 < kmax) {
      q.vline(kz2, { color: T.ac5, dash: [3, 4] });
      q.ann(kz2, -1.14, ' second zero', { color: T.ac5, align: 'left' });
    }

    const scherzer = 1.2 * Math.sqrt(v.cs * 1e7 * lam) / 1e4;
    const deloc = 1e4 * v.df * lam * kNyq;       /* CTF delocalisation radius, A */
    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' ' + ANG + '</b> at ' + v.kv + ' kV' +
      ' &nbsp;\u00b7&nbsp; Nyquist <b>' + dNyq.toFixed(2) + ' ' + ANG + '</b> (k = ' + kNyq.toFixed(3) + ' /' + ANG + ')' +
      ' &nbsp;\u00b7&nbsp; first CTF zero <b>' +
      (Number.isFinite(kz1) ? (1 / kz1).toFixed(2) + ' ' + ANG : 'n/a') + '</b>' +
      (Number.isFinite(kz1) && kz1 > kNyq ? ' <span class="k">(beyond Nyquist - the whole band is in the first passband)</span>' : '') +
      '<br><span class="k">extended Scherzer defocus 1.2\u221a(Cs\u03bb) = </span><b>' + scherzer.toFixed(2) + ' \u00b5m</b>' +
      ' &nbsp;<span class="k">\u00b7 CTF delocalisation \u0394f\u00b7\u03bb\u00b7k_Nyq = </span><b>' + deloc.toFixed(0) + ' ' + ANG + '</b>' +
      '<span class="k">, so a 200 ' + ANG + ' particle needs a box of at least </span><b>' +
      (Math.ceil((200 + 2 * deloc) / v.a / 2) * 2) + ' px</b>'
    );
  }
});
function MWS() { return 920; }
})();
