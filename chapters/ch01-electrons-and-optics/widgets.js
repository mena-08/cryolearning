/* Chapter 01 widgets - electrons, waves and the TEM column */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';          /* angstrom */
const LAM = '\u03bb';
const ALPHA = '\u03b1';
const DF = '\u0394f';
const M0C2 = 510998.95;        /* electron rest energy, eV */
const QE = 1.602176634e-19;

/* non-relativistic wavelength, angstrom, V in volts */
function lamNR(V) { return 12.2642 / Math.sqrt(V); }
/* relativistically corrected accelerating voltage */
function vStar(V) { return V * (1 + V / (2 * M0C2)); }

/* Bessel J1, Abramowitz & Stegun 9.4.4 / 9.4.6 (|err| < 1e-7) */
function besselJ1(x) {
  const ax = Math.abs(x);
  let y;
  if (ax < 3.0) {
    const t = x / 3.0, t2 = t * t;
    y = x * (0.5 - 0.56249985 * t2 + 0.21093573 * t2 * t2
        - 0.03954289 * Math.pow(t2, 3) + 0.00443319 * Math.pow(t2, 4)
        - 0.00031761 * Math.pow(t2, 5) + 0.00001109 * Math.pow(t2, 6));
  } else {
    const t = 3.0 / ax;
    const f = 0.79788456 + 0.00000156 * t + 0.01659667 * t * t
            + 0.00017105 * Math.pow(t, 3) - 0.00249511 * Math.pow(t, 4)
            + 0.00113653 * Math.pow(t, 5) - 0.00020033 * Math.pow(t, 6);
    const th = ax - 2.35619449 + 0.12499612 * t + 0.00005650 * t * t
             - 0.00637879 * Math.pow(t, 3) + 0.00074348 * Math.pow(t, 4)
             + 0.00079824 * Math.pow(t, 5) - 0.00029166 * Math.pow(t, 6);
    y = f * Math.cos(th) / Math.sqrt(ax);
    if (x < 0) y = -y;
  }
  return y;
}
/* Boxed annotation whose background follows the text alignment.
   (p.ann's box: true always draws the panel to the right of the anchor.) */
function labelAt(p, x, y, txt, color, align, dx, dy) {
  const c = p.ctx, T = CX.theme();
  c.save();
  c.font = '11.5px ui-sans-serif,system-ui,sans-serif';
  const w = c.measureText(txt).width;
  const px = p.X(x) + (dx || 0), py = p.Y(y) + (dy || 0);
  const bx = align === 'right' ? px - w - 4 : align === 'center' ? px - w / 2 - 4 : px - 4;
  c.fillStyle = T.bg; c.globalAlpha = 0.88;
  c.fillRect(bx, py - 9, w + 8, 18);
  c.globalAlpha = 1;
  c.fillStyle = color; c.textAlign = align; c.textBaseline = 'middle';
  c.fillText(txt, px, py);
  c.restore();
}

/* 2 J1(u)/u, the van Cittert-Zernike degree of coherence for a uniform disc */
function airyMu(u) {
  if (Math.abs(u) < 1e-6) return 1;
  return 2 * besselJ1(u) / u;
}

/* ================================================================== */
/* 1. Wavelength, gamma and beta versus accelerating voltage           */
/* ================================================================== */
const KVMIN = 20, KVMAX = 400;
const VGRID = CX.linspace(KVMIN, KVMAX, 400);
const LAM_REL = CX.map(VGRID, kv => P.lambda(kv * 1e3) * 100);   /* pm */
const LAM_NR  = CX.map(VGRID, kv => lamNR(kv * 1e3) * 100);      /* pm */
const GAM     = CX.map(VGRID, kv => P.gamma(kv * 1e3));
const BET     = CX.map(VGRID, kv => P.beta(kv * 1e3));
const RATIO   = CX.map(VGRID, kv => lamNR(kv * 1e3) / P.lambda(kv * 1e3));
const STD_KV  = [100, 200, 300];

CX.widget('w01-wave', {
  title: 'Relativistic electron wavelength, \u03b3 and \u03b2 versus accelerating voltage',
  caption: 'Left: the true wavelength against the non-relativistic h/sqrt(2 m0 e V). They are ' +
           'within 1 % of each other below about 20 kV and 13.7 % apart at 300 kV. Right: the Lorentz ' +
           'factor, the speed as a fraction of c, and the ratio of the two wavelengths - which ' +
           'is exactly sqrt(1 + eV/2m0c^2). Drag the voltage and watch the readout: the point ' +
           'to take away is that lambda/2 is at most a few hundredths of an angstrom over this whole ' +
           'range, so the wavelength never limits anything.',
  width: 920, height: 390,
  controls: [
    { id: 'kv',   label: 'Accelerating voltage', min: KVMIN, max: KVMAX, step: 5, value: 300, unit: 'kV' },
    { id: 'nr',   label: 'Show non-relativistic curve', type: 'check', value: true },
    { id: 'logy', label: 'Log wavelength axis', type: 'check', value: false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const V = v.kv * 1e3;
    const lam = P.lambda(V), lnr = lamNR(V), gam = P.gamma(V), bet = P.beta(V);

    /* ---------------- panel 1: wavelength ---------------- */
    const ylo = v.logy ? 1.4 : 0, yhi = v.logy ? 10 : 9.2;
    const p = ctx.plot({
      rect: [0, 0, 464, 390], xlim: [KVMIN, KVMAX], ylim: [ylo, yhi], ylog: !!v.logy,
      xlabel: 'accelerating voltage (kV)', ylabel: 'wavelength (pm)',
      title: 'Electron wavelength', margin: { l: 58, r: 16, t: 28, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(y < 10 ? 1 : 0),
    });
    if (v.nr) p.line(VGRID, LAM_NR, { color: T.ac4, width: 1.8, dash: [6, 4],
                                      label: 'non-relativistic' });
    p.line(VGRID, LAM_REL, { color: T.ac, width: 2.2, label: 'relativistic' });
    STD_KV.forEach(kv => {
      p.vline(kv, { color: T.tx3, dash: [2, 4] });
      p.ann(kv, ylo + (v.logy ? 0 : 0.30), ' ' + kv, { color: T.tx3, align: 'left',
            baseline: 'bottom', dy: v.logy ? -6 : 0 });
    });
    p.points([v.kv], [lam * 100], { color: T.ac2, size: 5 });
    p.vline(v.kv, { color: T.ac2, dash: null, width: 1.3 });
    const rightSide = v.kv > 300;
    labelAt(p, v.kv, lam * 100, (lam * 100).toFixed(3) + ' pm', T.ac2,
            rightSide ? 'right' : 'left', rightSide ? -10 : 10, -14);
    p.legend({ loc: 'tr' });

    /* ---------------- panel 2: gamma, beta, ratio ---------------- */
    const q = ctx.plot({
      rect: [470, 0, 450, 390], xlim: [KVMIN, KVMAX], ylim: [0, 2],
      xlabel: 'accelerating voltage (kV)', ylabel: 'dimensionless',
      title: 'Relativistic factors', margin: { l: 54, r: 16, t: 28, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => y.toFixed(1),
    });
    q.hline(1, { color: T.line, dash: [3, 4] });
    q.line(VGRID, GAM,   { color: T.ac5, width: 2.1, label: '\u03b3 = 1 + eV/m0c\u00b2' });
    q.line(VGRID, BET,   { color: T.ac3, width: 2.1, label: '\u03b2 = v/c' });
    q.line(VGRID, RATIO, { color: T.ac4, width: 1.8, dash: [6, 4], label: '\u03bb_nr / \u03bb_rel' });
    q.vline(v.kv, { color: T.ac2, dash: null, width: 1.3 });
    q.points([v.kv, v.kv, v.kv], [gam, bet, lnr / lam], { color: T.ac2, size: 4 });
    q.legend({ loc: 'tl' });

    /* ---------------- readout ---------------- */
    const pc = Math.sqrt(V * (V + 2 * M0C2));      /* eV */
    ctx.readout(
      '<b>' + v.kv + ' kV</b> &nbsp;\u00b7&nbsp; ' +
      '\u03bb = <b>' + (lam * 100).toFixed(4) + ' pm</b> = ' + lam.toFixed(5) + ' ' + ANG +
      ' &nbsp;\u00b7&nbsp; \u03b3 = <b>' + gam.toFixed(4) + '</b>' +
      ' &nbsp;\u00b7&nbsp; \u03b2 = <b>' + bet.toFixed(4) + '</b>' +
      ' &nbsp;\u00b7&nbsp; v = ' + (bet * 2.99792458e8 / 1e6).toFixed(1) + ' \u00d7 10\u2076 m/s' +
      '<br><span class="k">non-relativistic \u03bb = </span>' + (lnr * 100).toFixed(4) + ' pm' +
      '<span class="k">, too long by </span><b>' + ((lnr / lam - 1) * 100).toFixed(1) + ' %</b>' +
      ' &nbsp;\u00b7&nbsp; <span class="k">momentum pc = </span>' + (pc / 1e3).toFixed(1) + ' keV' +
      ' &nbsp;\u00b7&nbsp; <span class="k">V* = </span>' + (vStar(V) / 1e3).toFixed(1) + ' kV' +
      '<br><span class="k">wavelength-limited resolution \u03bb/2 = </span><b>' +
      (lam / 2).toFixed(5) + ' ' + ANG + '</b>' +
      '<span class="k">, i.e. ' + Math.round(1.2 / (lam / 2)) +
      '\u00d7 finer than the best published single-particle maps (\u22481.2 ' + ANG +
      '). Diffraction is never the limit.</span>'
    );
  }
});

/* ================================================================== */
/* 2. Coherence and brightness explorer                                */
/* ================================================================== */
const SOURCES = {
  wfil:     { n: 'W hairpin',        br: 1e4, dE: 2.00 },
  lab6:     { n: 'LaB6',             br: 1e6, dE: 1.50 },
  schottky: { n: 'Schottky XFEG',    br: 2e7, dE: 0.70 },
  cfeg:     { n: 'Cold FEG',         br: 2e8, dE: 0.30 },
  mono:     { n: 'Monochromated',    br: 2e6, dE: 0.10 },
};
const CS_A = 2.7e7;    /* Cs = 2.7 mm, in angstrom */
const CC_A = 2.7e7;    /* Cc = 2.7 mm, in angstrom */
const KMAXC = 1.0;
const KGRID = CX.linspace(1e-4, KMAXC, 700);

CX.widget('w01-coh', {
  title: 'Brightness, coherence and the envelopes they impose',
  caption: 'Cc is fixed at 2.7 mm and Cs at 2.7 mm. Left: the temporal envelope (set by the ' +
           'focal spread, hence by energy spread and supply ripple) and the spatial envelope ' +
           '(set by the illumination angle and the defocus). Their product is what actually ' +
           'attenuates your data; the dashed vertical line is the information limit where it ' +
           'reaches 1/e^2. Right: the van Cittert-Zernike degree of coherence against separation. ' +
           'What must stay coherent is not the particle diameter but the delocalisation ' +
           'R(k) = lambda k |df - Cs lambda^2 k^2| between each scattered wave and the unscattered ' +
           'wave; the readout gives R at 3 A. Shrink the illumination angle and watch the coherence ' +
           'width and the spatial envelope grow - then look at the brightness-limited exposure ' +
           'rate in the readout and see what it cost. Model caveat: the spatial envelope treats ' +
           'alpha as the 1/e half-width of a Gaussian source, the van Cittert-Zernike panel as the ' +
           'hard semi-angle of a uniform disc, so the two panels are not one quantitatively ' +
           'self-consistent source model.',
  width: 920, height: 420,
  controls: [
    { id: 'src',  label: 'Source', type: 'select', value: 'schottky', options: [
        ['wfil', 'W hairpin (2.0 eV)'], ['lab6', 'LaB6 (1.5 eV)'],
        ['schottky', 'Schottky XFEG (0.7 eV)'], ['cfeg', 'Cold FEG (0.3 eV)'],
        ['mono', 'Monochromated (0.1 eV)']] },
    { id: 'kv',   label: 'Voltage',              min: 80,    max: 300, step: 20,    value: 300,  unit: 'kV' },
    { id: 'al',   label: 'Illumination \u03b1',  min: 0.005, max: 0.5, step: 0.005, value: 0.05, unit: 'mrad' },
    { id: 'df',   label: 'Defocus \u0394f',      min: 0.1,   max: 4.0, step: 0.05,  value: 1.00, unit: '\u00b5m' },
    { id: 'rip',  label: 'Supply ripple',        min: 0.1,   max: 3.0, step: 0.1,   value: 1.0,  unit: 'ppm' },
    { id: 'dp',   label: 'Separation \u0394r',     min: 50,    max: 500, step: 10,    value: 200,  unit: ANG },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const S = SOURCES[v.src] || SOURCES.schottky;
    const V = v.kv * 1e3, lam = P.lambda(V);
    const alpha = v.al * 1e-3;                 /* rad */
    const dfA = v.df * 1e4;                    /* angstrom */
    const sigE = S.dE / 2.3548;
    const rel = sigE / V, rip = v.rip * 1e-6;
    const spread = CC_A * Math.sqrt(rel * rel + 4 * rip * rip + rip * rip);  /* angstrom */
    const dinfo = Math.sqrt(Math.PI * lam * spread / 2);

    const Et = k => Math.exp(-0.5 * Math.pow(Math.PI * lam * spread, 2) * Math.pow(k, 4));
    const Es = k => {
      const a = (Math.PI * alpha / lam) * (CS_A * lam * lam * lam * k * k * k - dfA * lam * k);
      return Math.exp(-a * a);
    };
    const yt = CX.map(KGRID, Et), ys = CX.map(KGRID, Es);
    const yp = CX.map(KGRID, (k, i) => yt[i] * ys[i]);

    /* information limit of the product: where it first falls below 1/e^2 */
    const THR = Math.exp(-2);
    let kInfo = NaN;
    for (let i = 1; i < KGRID.length; i++) {
      if (yp[i] < THR && yp[i - 1] >= THR) {
        const f = (yp[i - 1] - THR) / (yp[i - 1] - yp[i]);
        kInfo = KGRID[i - 1] + f * (KGRID[i] - KGRID[i - 1]);
        break;
      }
    }

    const p = ctx.plot({
      rect: [0, 0, 524, 420], xlim: [0, KMAXC], ylim: [0, 1.08],
      xlabel: 'spatial frequency k (1/' + ANG + ')', ylabel: 'envelope',
      title: 'Partial-coherence envelopes', margin: { l: 56, r: 14, t: 28, b: 46 },
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(1),
    });
    p.line(KGRID, yt, { color: T.ac5, width: 1.8, label: 'E_t  temporal' });
    p.line(KGRID, ys, { color: T.ac3, width: 1.8, label: 'E_s  spatial' });
    p.line(KGRID, yp, { color: T.ac,  width: 2.4, label: 'product' });
    p.hline(THR, { color: T.tx3, dash: [3, 4] });
    p.ann(KMAXC * 0.99, THR, '1/e\u00b2 ', { color: T.tx3, align: 'right', baseline: 'bottom' });
    if (Number.isFinite(kInfo)) {
      p.vline(kInfo, { color: T.ac2, dash: [5, 4], width: 1.6 });
      const rt = kInfo > 0.55 * KMAXC;
      labelAt(p, kInfo, 0.46, 'info limit ' + (1 / kInfo).toFixed(2) + ' ' + ANG,
              T.ac2, rt ? 'right' : 'left', rt ? -5 : 5, 0);
    }
    /* stationary point of chi: where Cs lam^2 k^2 = df, the delocalisation vanishes and E_s returns to 1 */
    const kAch = Math.sqrt(dfA / (CS_A * lam * lam));
    if (kAch < KMAXC * 0.985) {
      p.points([kAch], [1.0], { color: T.ac3, size: 4 });
      p.vline(kAch, { color: T.ac3, dash: [2, 5] });
      const rtA = kAch > 0.5 * KMAXC;
      labelAt(p, kAch, 0.22, 'E_s = 1 (\u2202\u03c7/\u2202k = 0)', T.ac3,
              rtA ? 'right' : 'left', rtA ? -6 : 6, 0);
    }
    [[1 / 3, '3 ' + ANG], [1 / 2, '2 ' + ANG], [1 / 1.5, '1.5 ' + ANG]].forEach(m => {
      p.vline(m[0], { color: T.tx3, dash: [1, 4] });
      p.ann(m[0], 0.035, ' ' + m[1], { color: T.tx3, align: 'left' });
    });
    p.legend({ loc: 'tr' });

    /* ---------------- panel 2: degree of coherence ---------------- */
    const z1 = 0.61 * lam / alpha;                      /* first zero, angstrom */
    const xc = lam / (2 * alpha);
    const rmax = Math.max(2.6 * z1, 1.3 * v.dp);
    const rr = CX.linspace(0, rmax, 400);
    const mu = CX.map(rr, r => Math.abs(airyMu(2 * Math.PI * alpha * r / lam)));

    const q = ctx.plot({
      rect: [530, 0, 390, 420], xlim: [0, rmax], ylim: [0, 1.08],
      xlabel: 'separation in the specimen \u0394r (' + ANG + ')',
      ylabel: '| degree of coherence |',
      title: 'van Cittert\u2013Zernike', margin: { l: 56, r: 16, t: 28, b: 46 },
      xfmt: x => (rmax > 900 ? (x / 1000).toFixed(1) + 'k' : x.toFixed(0)),
      yfmt: y => y.toFixed(1),
    });
    q.fill(rr, CX.map(rr, () => 0), mu, { color: T.ac, alpha: 0.12 });
    q.line(rr, mu, { color: T.ac, width: 2.2 });
    q.vline(xc, { color: T.ac3, dash: [5, 4], width: 1.6 });
    labelAt(q, xc, 0.95,
            'x_c = ' + (xc < 1000 ? xc.toFixed(0) : (xc / 1000).toFixed(2) + 'k') + ' ' + ANG,
            T.ac3, xc > 0.6 * rmax ? 'right' : 'left', xc > 0.6 * rmax ? -5 : 5, 0);
    q.vline(v.dp, { color: T.ac2, dash: null, width: 1.6 });
    labelAt(q, v.dp, 0.72, '\u0394r = ' + v.dp + ' ' + ANG, T.ac2,
            v.dp > 0.6 * rmax ? 'right' : 'left', v.dp > 0.6 * rmax ? -5 : 5, 0);
    const muP = Math.abs(airyMu(2 * Math.PI * alpha * v.dp / lam));
    q.points([v.dp], [muP], { color: T.ac2, size: 4.5 });

    /* ---------------- readout ---------------- */
    const Vst = vStar(V);
    const doseMax = S.br * Vst * Math.PI * alpha * alpha / QE * 1e-20;
    const R3 = lam * (1 / 3) * Math.abs(dfA - CS_A * lam * lam / 9);   /* delocalisation at 3 A */
    const Es3 = Math.exp(-Math.pow(Math.PI * alpha * R3 / lam, 2));
    const verdict = muP > 0.5
      ? '<span class="k">points this far apart still interfere strongly.</span>'
      : '<span class="k">points this far apart interfere only weakly; a smaller source image (higher spot-size or gun-lens setting) reduces \u03b1.</span>';
    ctx.readout(
      '<b>' + S.n + '</b> at ' + v.kv + ' kV &nbsp;\u00b7&nbsp; B_r = ' +
      CX.fmtSI(S.br, 2) + ' A m\u207b\u00b2 sr\u207b\u00b9 V\u207b\u00b9' +
      ' &nbsp;\u00b7&nbsp; \u0394E = ' + S.dE.toFixed(2) + ' eV FWHM' +
      ' &nbsp;\u00b7&nbsp; focal spread \u0394 = <b>' + (spread / 10).toFixed(1) + ' nm</b>' +
      ' &nbsp;\u00b7&nbsp; d_info(temporal) = <b>' + dinfo.toFixed(2) + ' ' + ANG + '</b>' +
      '<br>coherence width x_c = \u03bb/2\u03b1 = <b>' + xc.toFixed(0) + ' ' + ANG +
      '</b> <span class="k">(first zero of \u03bc at ' + z1.toFixed(0) + ' ' + ANG + ')</span>' +
      ' &nbsp;\u00b7&nbsp; \u03bc at \u0394r = ' + v.dp + ' ' + ANG + ' is <b>' + muP.toFixed(2) + '</b> \u2014 ' + verdict +
      '<br>delocalisation at 3 ' + ANG + ': R = \u03bbk|\u0394f \u2212 Cs\u03bb\u00b2k\u00b2| = <b>' + R3.toFixed(0) + ' ' + ANG +
      '</b>, so E_s(3 ' + ANG + ') = <b>' + Es3.toFixed(2) + '</b>' +
      '<br><span class="k">brightness-limited exposure rate B_r V*\u03c0\u03b1\u00b2/e = </span><b>' +
      CX.fmtSI(doseMax, 2) + ' e\u207b/' + ANG + '\u00b2/s</b>' +
      '<span class="k"> (a session uses 10\u201320). Product J\u00b7x_c\u00b2 is fixed by the gun: ' +
      'halving \u03b1 doubles x_c and quarters the flux.</span>'
    );
  }
});

/* ================================================================== */
/* 3. Ray diagram: spherical aberration, defocus, least confusion      */
/* ================================================================== */
/* geometric blur radius at defocus dfA for an aperture amax, Cs in angstrom */
function blurGeo(CsA, amax, dfA) {
  const end = Math.abs(CsA * amax * amax * amax - dfA * amax);
  if (CsA <= 0) return Math.abs(dfA) * amax;
  if (dfA <= 0) return end;
  const astar = Math.sqrt(dfA / (3 * CsA));
  if (astar >= amax) return end;
  const inner = (2 / 3) * dfA * astar;
  return Math.max(end, inner);
}

CX.widget('w01-rays', {
  title: 'Spherical aberration, defocus and the disc of least confusion',
  caption: 'Top left: a ray fan through the objective. Rays through the rim of the aperture are ' +
           'bent too strongly and cross the axis before the paraxial rays - that is positive Cs, ' +
           'and Scherzer proved you cannot make it negative with a round lens. Bottom left: the ' +
           'same bundle plotted against the defocus of the recording plane, so the caustic and ' +
           'its waist are visible; the green line and band are your chosen defocus and the blur ' +
           'it produces, and the dashed orange line marks the disc of least confusion. Right: the ' +
           'aperture trade-off. Geometric blur grows as alpha^3, diffraction falls as 1/alpha, and ' +
           'the optimum of their quadrature sum sits near where they cross.',
  width: 920, height: 450,
  controls: [
    { id: 'cs',   label: 'Cs',             min: 0,    max: 3.0, step: 0.05, value: 2.70, unit: 'mm' },
    { id: 'amax', label: 'Aperture \u03b1max', min: 1, max: 15,  step: 0.5,  value: 6.0,  unit: 'mrad' },
    { id: 'df',   label: 'Defocus \u0394f', min: -100, max: 400, step: 2,    value: 72,   unit: 'nm' },
    { id: 'kv',   label: 'Voltage',        min: 80,   max: 300, step: 20,   value: 300,  unit: 'kV' },
    { id: 'diff', label: 'Include diffraction', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3);
    const CsA = v.cs * 1e7;                 /* angstrom */
    const amax = v.amax * 1e-3;             /* rad */
    const dfA = v.df * 10;                  /* nm -> angstrom */
    const dfLC = 0.75 * CsA * amax * amax;  /* angstrom */
    const rLC = 0.25 * CsA * Math.pow(amax, 3);

    /* ---------------- panel A: schematic ray fan ---------------- */
    const A = ctx.plot({
      rect: [0, 0, 486, 212], xlim: [0, 1], ylim: [-1.42, 1.42], grid: false,
      xticks: [], yticks: [], margin: { l: 10, r: 10, t: 24, b: 8 },
      title: 'Ray fan through the objective (schematic)',
    });
    const gx = A.ctx;
    const XL = 0.24, XO = 0.025, XG = 0.80, XR = 0.995, HAP = 0.70;
    const SPREAD = 0.30 * (v.cs / 3.0);           /* how far the caustic stretches */
    const xlc = XG - SPREAD * 0.75;
    gx.save();
    /* everything in this panel is clipped to the panel box */
    gx.beginPath(); gx.rect(A.x0, A.y1, A.W, A.H); gx.clip();
    /* optic axis */
    gx.strokeStyle = T.line; gx.lineWidth = 1; gx.setLineDash([5, 5]);
    gx.beginPath(); gx.moveTo(A.X(0), A.Y(0)); gx.lineTo(A.X(1), A.Y(0)); gx.stroke();
    gx.setLineDash([]);
    /* rays */
    const NR = 8;
    for (let i = -NR; i <= NR; i++) {
      if (i === 0) continue;
      const u = i / NR;                            /* normalised aperture coordinate */
      const h = u * HAP;
      const xc = XG - SPREAD * u * u;              /* marginal rays cross earlier */
      const slope = -h / (xc - XL);
      const yR = h + slope * (XR - XL);
      const edge = Math.abs(u) > 0.87;
      gx.strokeStyle = edge ? T.ac2 : T.ac;
      gx.globalAlpha = edge ? 0.95 : 0.45;
      gx.lineWidth = edge ? 1.8 : 1.0;
      gx.beginPath();
      gx.moveTo(A.X(XO), A.Y(0)); gx.lineTo(A.X(XL), A.Y(h));
      gx.lineTo(A.X(XR), A.Y(yR));
      gx.stroke();
    }
    gx.globalAlpha = 1;
    /* lens pole pieces: a tapered pair above and below the gap */
    const polePath = (sgn) => {
      gx.beginPath();
      gx.moveTo(A.X(XL - 0.055), A.Y(sgn * 1.12));
      gx.lineTo(A.X(XL + 0.055), A.Y(sgn * 1.12));
      gx.lineTo(A.X(XL + 0.018), A.Y(sgn * 0.80));
      gx.lineTo(A.X(XL - 0.018), A.Y(sgn * 0.80));
      gx.closePath();
    };
    [1, -1].forEach(s => {
      polePath(s);
      gx.fillStyle = T.ac5; gx.globalAlpha = 0.28; gx.fill(); gx.globalAlpha = 1;
      gx.strokeStyle = T.ac5; gx.lineWidth = 1.3; gx.stroke();
    });
    /* aperture blades, just upstream of the lens */
    gx.fillStyle = T.tx3;
    const ax0 = A.X(XL - 0.105), aw = A.X(XL - 0.088) - A.X(XL - 0.105);
    gx.fillRect(ax0, A.Y(1.12), aw, A.Y(HAP + 0.02) - A.Y(1.12));
    gx.fillRect(ax0, A.Y(-HAP - 0.02), aw, A.Y(-1.12) - A.Y(-HAP - 0.02));
    /* object point */
    gx.fillStyle = T.tx; gx.beginPath(); gx.arc(A.X(XO), A.Y(0), 3.2, 0, 6.2832); gx.fill();
    /* focus markers */
    gx.strokeStyle = T.tx2; gx.setLineDash([4, 3]); gx.lineWidth = 1.1;
    gx.beginPath(); gx.moveTo(A.X(XG), A.Y(-0.78)); gx.lineTo(A.X(XG), A.Y(0.78)); gx.stroke();
    gx.strokeStyle = T.ac2; gx.setLineDash([]); gx.lineWidth = 1.8;
    gx.beginPath(); gx.moveTo(A.X(xlc), A.Y(-0.70)); gx.lineTo(A.X(xlc), A.Y(0.70)); gx.stroke();
    gx.restore();
    A.ann(XO + 0.008, -0.26, 'object', { color: T.tx2, align: 'left' });
    labelAt(A, XL, 1.28, 'objective lens', T.ac5, 'center', 0, 0);
    labelAt(A, XL - 0.115, -1.28, 'aperture', T.tx3, 'right', 0, 0);
    labelAt(A, XG, 1.28, 'Gaussian focus', T.tx2, 'center', 0, 0);
    labelAt(A, xlc, -1.28, 'disc of least confusion', T.ac2,
            xlc < 0.33 ? 'left' : 'center', 0, 0);

    /* ---------------- panel B: caustic against defocus ---------------- */
    const zmax = Math.max(1.45 * dfLC / 10, 1.25 * v.df, 40);   /* nm */
    const zmin = Math.min(-0.12 * zmax, 1.15 * v.df);
    const zNM = CX.linspace(zmin, zmax, 160);
    const ymaxA = Math.max(1.3 * Math.abs(CsA * Math.pow(amax, 3) - zmin * 10 * amax),
                           1.3 * blurGeo(CsA, amax, dfA), 0.5);
    const B = ctx.plot({
      rect: [0, 216, 486, 234], xlim: [zmin, zmax], ylim: [-ymaxA, ymaxA],
      xlabel: 'defocus of the recording plane \u0394f (nm), underfocus positive',
      ylabel: 'ray height (' + ANG + ')',
      title: 'Caustic: ray height versus defocus',
      margin: { l: 62, r: 14, t: 24, b: 46 },
      xfmt: x => x.toFixed(zmax < 20 ? 1 : 0),
      yfmt: y => (Math.abs(y) >= 100 ? y.toFixed(0) : y.toFixed(1)),
    });
    B.hline(0, { color: T.line, dash: null });
    for (let i = -8; i <= 8; i++) {
      if (i === 0) continue;
      const a = (i / 8) * amax;
      const ys = CX.map(zNM, z => CsA * a * a * a - (z * 10) * a);
      const edge = Math.abs(i) > 6;
      B.line(zNM, ys, { color: edge ? T.ac2 : T.ac, width: edge ? 1.5 : 0.9,
                        alpha: edge ? 0.95 : 0.45 });
    }
    const rNow = blurGeo(CsA, amax, dfA);
    B.rect(v.df - (zmax - zmin) * 0.006, -rNow, (zmax - zmin) * 0.012, 2 * rNow,
           { fill: T.ac3, alpha: 0.35 });
    B.vline(v.df, { color: T.ac3, dash: null, width: 1.6 });
    const rt1 = v.df > zmin + 0.5 * (zmax - zmin);
    labelAt(B, v.df, ymaxA * 0.86,
            '\u0394f = ' + v.df + ' nm, blur \u00b1' + rNow.toFixed(2) + ' ' + ANG,
            T.ac3, rt1 ? 'right' : 'left', rt1 ? -6 : 6, 0);
    if (dfLC / 10 > zmin && dfLC / 10 < zmax) {
      B.vline(dfLC / 10, { color: T.ac2, dash: [5, 4], width: 1.5 });
      const rt2 = dfLC / 10 > zmin + 0.5 * (zmax - zmin);
      labelAt(B, dfLC / 10, -ymaxA * 0.86,
              '\u00be\u00b7Cs\u00b7\u03b1\u00b2 = ' + (dfLC / 10).toFixed(1) + ' nm',
              T.ac2, rt2 ? 'right' : 'left', rt2 ? -6 : 6, 0);
    }

    /* ---------------- panel C: aperture trade-off ---------------- */
    const aG = CX.linspace(0.5, 30, 300);                       /* mrad */
    const rGeo = CX.map(aG, a => Math.max(0.25 * CsA * Math.pow(a * 1e-3, 3), 1e-3));
    const rDif = CX.map(aG, a => 0.61 * lam / (a * 1e-3));
    const rTot = CX.map(aG, (a, i) => Math.max(
      Math.sqrt(rGeo[i] * rGeo[i] + (v.diff ? rDif[i] * rDif[i] : 0)), 1e-3));
    const C = ctx.plot({
      rect: [494, 0, 426, 450], xlim: [0.5, 30], ylim: [0.02, 200],
      xlog: true, ylog: true,
      xlabel: 'aperture semi-angle \u03b1max (mrad)',
      ylabel: 'blur radius (' + ANG + ')',
      title: 'Why there is an optimum aperture',
      margin: { l: 62, r: 16, t: 28, b: 48 },
      xfmt: x => (x >= 1 ? x.toFixed(0) : x.toFixed(1)),
      yfmt: y => (y >= 1 ? y.toFixed(0) : y.toFixed(2)),
    });
    C.line(aG, rGeo, { color: T.ac2, width: 1.8, dash: [6, 4], label: '\u00bc Cs \u03b1\u00b3' });
    if (v.diff) C.line(aG, rDif, { color: T.ac5, width: 1.8, dash: [3, 4], label: '0.61 \u03bb/\u03b1' });
    C.line(aG, rTot, { color: T.ac, width: 2.4, label: 'quadrature sum' });
    const aOpt = v.cs > 0 ? Math.pow(1.4087 * lam / CsA, 0.25) * 1e3 : NaN;   /* mrad */
    if (Number.isFinite(aOpt) && aOpt > 0.5 && aOpt < 30) {
      C.vline(aOpt, { color: T.ac3, dash: [5, 4], width: 1.6 });
      labelAt(C, aOpt, 110, '\u03b1opt = ' + aOpt.toFixed(1) + ' mrad', T.ac3, 'right', -6, 0);
    }
    C.vline(v.amax, { color: T.tx, dash: null, width: 1.3 });
    C.ann(v.amax, 0.035, ' your \u03b1max', { color: T.tx2, align: v.amax > 9 ? 'right' : 'left',
          dx: v.amax > 9 ? -4 : 3 });
    C.legend({ loc: 'bl' });

    /* ---------------- readout ---------------- */
    const rOptGeo = v.cs > 0 ? 0.25 * CsA * Math.pow(aOpt * 1e-3, 3) : 0;
    const rOptDif = v.cs > 0 ? 0.61 * lam / (aOpt * 1e-3) : 0;
    const rOpt = Math.sqrt(rOptGeo * rOptGeo + rOptDif * rOptDif);
    const dSch = 0.66 * Math.pow(CsA, 0.25) * Math.pow(lam, 0.75);
    const dfSch = 1.2 * Math.sqrt(CsA * lam);
    ctx.readout(
      '\u03bb = ' + lam.toFixed(5) + ' ' + ANG + ' at ' + v.kv + ' kV &nbsp;\u00b7&nbsp; ' +
      'disc of least confusion: \u0394f = \u00be Cs \u03b1\u00b2 = <b>' + (dfLC / 10).toFixed(1) +
      ' nm</b>, radius \u00bc Cs \u03b1\u00b3 = <b>' + rLC.toFixed(2) + ' ' + ANG + '</b>' +
      ' &nbsp;\u00b7&nbsp; at your \u0394f the blur is <b>' + rNow.toFixed(2) + ' ' + ANG + '</b>' +
      '<br>' + (v.cs > 0
        ? 'optimum aperture <b>' + aOpt.toFixed(2) + ' mrad</b> giving radius <b>' +
          rOpt.toFixed(2) + ' ' + ANG + '</b>' +
          ' &nbsp;\u00b7&nbsp; Scherzer point resolution 0.66 Cs^\u00bc \u03bb^\u00be = <b>' +
          dSch.toFixed(2) + ' ' + ANG + '</b> at \u0394f = ' + (dfSch / 10).toFixed(0) + ' nm'
        : '<b>Cs = 0</b>: a perfect round lens. The caustic collapses to one crossing point and ' +
          'only diffraction, ' + (0.61 * lam / amax).toFixed(2) + ' ' + ANG +
          ' at your aperture, is left.') +
      '<br><span class="k">Remember that these are incoherent geometric-optics limits. Cryo-EM ' +
      'is coherent phase contrast: Cs enters the CTF as a known phase that is fitted and ' +
      'corrected (Chapter 6), which is how 1.8 ' + ANG + ' maps come out of a microscope whose ' +
      'point resolution is ' + dSch.toFixed(1) + ' ' + ANG + '.</span>'
    );
  }
});

/* ================================================================== */
/* 4. Animated wavefront: convergence, Cs and the disc of least confusion */
/* ================================================================== */
/* Display geometry of the schematic column (dimensionless, y runs down). */
const YOBJ = 0.045, YAP = 0.285, YL = 0.370, YG = 0.790, HAPW = 0.60;
const DOBJ = YL - YOBJ, FCOL = YG - YL;
const LAMD = 0.0295;          /* drawn crest spacing - hugely exaggerated */
const NCREST = 26, NU = 121;
const SPD = 0.125;            /* display length given to Cs*amax^2 */

/* thin lens + quartic phase screen at the exit pupil.
   kappa = fractional shortening of the marginal focal length.           */
function colGeom(kappa) {
  return { f: 1 / (1 / DOBJ + 1 / FCOL),
           S: -kappa / (4 * FCOL * HAPW * HAPW) };
}
function pupilAt(u, G) {
  const h = HAPW * u, dL = Math.sqrt(DOBJ * DOBJ + h * h);
  return { h: h, dL: dL,
           Phi: -h * h / (2 * G.f) + G.S * h * h * h * h,
           th: h / dL - h / G.f + 4 * G.S * h * h * h };
}
/* one crest of constant optical path P, as a polyline in display coords */
function crestPath(P, G, out) {
  for (let j = 0; j < NU; j++) {
    const u = -1 + 2 * j / (NU - 1), q = pupilAt(u, G);
    let x, y;
    if (P <= q.dL) {                       /* still a sphere from the object */
      const s = P / q.dL;
      x = q.h * s; y = YOBJ + DOBJ * s;
    } else {                               /* past the lens: straight rays */
      const t = P - q.dL - q.Phi, n = Math.sqrt(1 + q.th * q.th);
      x = q.h + t * q.th / n; y = YL + t / n;
    }
    out[2 * j] = x; out[2 * j + 1] = y;
  }
  return out;
}

/* geometric point-spread profile of a Cs-limited lens at axial position zA
   (angstrom past the Gaussian focus): ray height = Cs a^3 + z a.          */
function psfRadial(CsA, amax, zA, rmax, NB) {
  const prof = new Float64Array(NB), NS = 1400, dr = rmax / NB;
  let tot = 0;
  for (let i = 1; i <= NS; i++) {
    const a = amax * (i - 0.5) / NS;
    const r = Math.abs(CsA * a * a * a + zA * a);
    tot += a;
    const b = Math.floor(r / dr);
    if (b >= 0 && b < NB) prof[b] += a;
  }
  const sm = new Float64Array(NB);
  for (let b = 0; b < NB; b++) {
    const lo = Math.max(0, b - 1), hi = Math.min(NB - 1, b + 1);
    let s = 0, c = 0;
    for (let m = lo; m <= hi; m++) { s += prof[m]; c++; }
    sm[b] = s / c / (tot * 2 * Math.PI * (b + 0.5) * dr * dr);
  }
  return sm;
}

CX.widget('w01-wavefront', {
  title: 'Animated: a wavefront converging through an aberrated objective',
  caption: 'Press play. The crests are surfaces of constant optical path, computed from a thin ' +
           'lens carrying a quartic phase screen - the drawn wavelength and the drawn Cs are ' +
           'both enormously exaggerated, everything else follows from the optics. Watch the ' +
           'wavefront leave the object as a sphere, get folded into a converging cap by the ' +
           'lens, and then fail to close on a single point: the rim of the wavefront is curved ' +
           'too strongly, crosses the axis first, and the surface develops a cusp. The right ' +
           'panels are in real units - the plane sweeps through the caustic and the geometric ' +
           'spot shrinks to the disc of least confusion three quarters of the way from the ' +
           'Gaussian focus to the marginal one, then opens into a bright ring.',
  hint: 'press play',
  width: 920, height: 470,
  controls: [
    { id: 'go',   label: 'Play', type: 'play', value: false },
    { id: 'pos',  label: 'Wavefront position', min: 0, max: 100, step: 1, value: 66, unit: '%' },
    { id: 'cs',   label: 'Cs',            min: 0, max: 3.0, step: 0.05, value: 2.70, unit: 'mm' },
    { id: 'amax', label: 'Aperture \u03b1max', min: 2, max: 12, step: 0.5, value: 6.0, unit: 'mrad' },
    { id: 'kv',   label: 'Voltage',       min: 80, max: 300, step: 20, value: 300, unit: 'kV' },
    { id: 'rays', label: 'Show the rays underneath', type: 'check', value: true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const frac = CXV.timeline(v, ctx, { play: 'go', pos: 'pos', max: 100,
                                        period: 9, integer: false }) / 100;
    const lam = P.lambda(v.kv * 1e3);
    const CsA = v.cs * 1e7, amax = v.amax * 1e-3;
    const zMarg = CsA * amax * amax;              /* |z| of the marginal focus, A */
    const ZU = Math.max(zMarg, 250);              /* axial unit for the sweep, A  */
    const zA = (-1.5 + 2.0 * frac) * ZU;          /* plane position past Gaussian */
    const kappa = SPD * (zMarg / ZU) / FCOL;
    const G = colGeom(kappa);

    /* ---------------- panel A: the column ---------------- */
    const A = ctx.plot({
      rect: [0, 0, 292, 470], xlim: [-1.22, 1.22], ylim: [1.0, 0.0], grid: false,
      xticks: [], yticks: [], margin: { l: 8, r: 8, t: 26, b: 8 },
      title: 'Wavefront in the column',
    });
    const gx = A.ctx;
    gx.save();
    gx.beginPath(); gx.rect(A.x0, A.y1, A.W, A.H); gx.clip();
    /* optic axis */
    gx.strokeStyle = T.line; gx.lineWidth = 1; gx.setLineDash([5, 5]);
    gx.beginPath(); gx.moveTo(A.X(0), A.Y(0)); gx.lineTo(A.X(0), A.Y(1)); gx.stroke();
    gx.setLineDash([]);
    /* rays */
    if (v.rays) {
      for (let i = -7; i <= 7; i++) {
        if (i === 0) continue;
        const u = i / 7, q = pupilAt(u, G), n = Math.sqrt(1 + q.th * q.th);
        const edge = Math.abs(i) > 5;
        gx.strokeStyle = edge ? T.ac2 : T.tx2;
        gx.globalAlpha = edge ? 0.55 : 0.30; gx.lineWidth = 1;
        gx.beginPath();
        gx.moveTo(A.X(0), A.Y(YOBJ)); gx.lineTo(A.X(q.h), A.Y(YL));
        const tEnd = (1.0 - YL) * n;
        gx.lineTo(A.X(q.h + tEnd * q.th / n), A.Y(1.0));
        gx.stroke();
      }
      gx.globalAlpha = 1;
    }
    /* crests */
    const buf = new Float64Array(2 * NU);
    const P0 = DOBJ + FCOL + SPD * (zA / ZU);
    for (let k = NCREST - 1; k >= 0; k--) {
      const Pk = P0 - k * LAMD;
      if (Pk <= 0.004) continue;
      crestPath(Pk, G, buf);
      gx.strokeStyle = k === 0 ? T.ac3 : T.ac;
      gx.globalAlpha = k === 0 ? 1 : Math.max(0.16, 0.75 - 0.028 * k);
      gx.lineWidth = k === 0 ? 2.2 : 1.3;
      gx.beginPath();
      for (let j = 0; j < NU; j++) {
        const x = buf[2 * j], y = buf[2 * j + 1];
        if (j === 0) gx.moveTo(A.X(x), A.Y(y)); else gx.lineTo(A.X(x), A.Y(y));
      }
      gx.stroke();
    }
    gx.globalAlpha = 1;
    /* pole pieces and aperture blades */
    [1, -1].forEach(s => {
      gx.beginPath();
      gx.moveTo(A.X(s * 1.12), A.Y(YL - 0.030));
      gx.lineTo(A.X(s * 1.12), A.Y(YL + 0.030));
      gx.lineTo(A.X(s * 0.70), A.Y(YL + 0.012));
      gx.lineTo(A.X(s * 0.70), A.Y(YL - 0.012));
      gx.closePath();
      gx.fillStyle = T.ac5; gx.globalAlpha = 0.30; gx.fill(); gx.globalAlpha = 1;
      gx.strokeStyle = T.ac5; gx.lineWidth = 1.3; gx.stroke();
    });
    gx.fillStyle = T.tx3;
    [1, -1].forEach(s => {
      const xa = A.X(s * 1.15), xb = A.X(s * (HAPW + 0.03));
      gx.fillRect(Math.min(xa, xb), A.Y(YAP) - 3, Math.abs(xb - xa), 6);
    });
    /* object point */
    gx.fillStyle = T.tx;
    gx.beginPath(); gx.arc(A.X(0), A.Y(YOBJ), 3.2, 0, 6.2832); gx.fill();
    /* focal markers */
    const yOf = z => YG + SPD * (z / ZU);
    gx.setLineDash([3, 3]); gx.lineWidth = 1.1;
    [[-zMarg, T.ac2, 'marginal'], [-0.75 * zMarg, T.ac3, 'least confusion'],
     [0, T.tx2, 'Gaussian']].forEach(m => {
      if (zMarg <= 0 && m[0] !== 0) return;
      gx.strokeStyle = m[1];
      gx.beginPath(); gx.moveTo(A.X(-0.55), A.Y(yOf(m[0]))); gx.lineTo(A.X(0.55), A.Y(yOf(m[0])));
      gx.stroke();
    });
    gx.setLineDash([]);
    gx.restore();
    /* labels outside the clip */
    labelAt(A, 0, YL - 0.055, 'objective lens', T.ac5, 'center', 0, 0);
    labelAt(A, -(HAPW + 0.06), YAP, 'aperture', T.tx3, 'right', 0, 0);
    labelAt(A, 0, YOBJ, 'object ', T.tx2, 'right', -6, 0);
    labelAt(A, 1.18, yOf(0), 'Gaussian', T.tx2, 'right', 0, 10);
    if (zMarg > 0) {
      labelAt(A, 1.18, yOf(-zMarg), 'marginal', T.ac2, 'right', 0, -9);
      labelAt(A, -1.18, yOf(-0.75 * zMarg), 'least conf.', T.ac3, 'left', 0, 9);
    }
    labelAt(A, 0, 0.965, 'crest spacing and Cs exaggerated', T.tx3, 'center', 0, 0);

    /* ---------------- panel B: the caustic in real units ---------------- */
    const zmin = -1.5 * ZU, zmax = 0.5 * ZU;
    const hmax = Math.max(Math.abs(CsA * amax * amax * amax + zmin * amax),
                          Math.abs(CsA * amax * amax * amax + zmax * amax), 0.5);
    const B = ctx.plot({
      rect: [292, 0, 628, 252], xlim: [zmin / 10, zmax / 10], ylim: [-1.25 * hmax, 1.25 * hmax],
      xlabel: 'axial position past the Gaussian focus, z (nm)   \u2014   electron travels left to right',
      ylabel: 'ray height (' + ANG + ')',
      title: 'The caustic in real units', margin: { l: 66, r: 16, t: 26, b: 46 },
      xfmt: x => x.toFixed(0), yfmt: y => (Math.abs(y) >= 10 ? y.toFixed(0) : y.toFixed(1)),
    });
    B.hline(0, { color: T.line, dash: null });
    const zz = CX.linspace(zmin, zmax, 90);
    for (let i = -9; i <= 9; i++) {
      if (i === 0) continue;
      const a = (i / 9) * amax, edge = Math.abs(i) > 7;
      B.line(CX.map(zz, z => z / 10), CX.map(zz, z => CsA * a * a * a + z * a),
             { color: edge ? T.ac2 : T.ac, width: edge ? 1.5 : 0.9, alpha: edge ? 0.95 : 0.40 });
    }
    if (zMarg > 0) {
      B.vline(-zMarg / 10, { color: T.ac2, dash: [4, 3], width: 1.4 });
      B.vline(-0.75 * zMarg / 10, { color: T.ac3, dash: [4, 3], width: 1.6 });
      labelAt(B, -0.75 * zMarg / 10, -1.08 * hmax, 'least confusion', T.ac3, 'left', 5, 0);
      labelAt(B, -zMarg / 10, 1.10 * hmax, 'marginal focus', T.ac2, 'right', -5, 0);
    }
    B.vline(0, { color: T.tx2, dash: [2, 4], width: 1.3 });
    const rNow = blurGeo(CsA, amax, -zA);
    B.rect(zA / 10 - (zmax - zmin) / 10 * 0.004, -rNow, (zmax - zmin) / 10 * 0.008, 2 * rNow,
           { fill: T.ac3, alpha: 0.45 });
    B.vline(zA / 10, { color: T.ac3, dash: null, width: 1.8 });
    const rt = zA > zmin + 0.6 * (zmax - zmin);
    labelAt(B, zA / 10, 0.72 * hmax, 'z = ' + (zA / 10).toFixed(1) + ' nm',
            T.ac3, rt ? 'right' : 'left', rt ? -6 : 6, 0);

    /* ---------------- panels C and D: the geometric spot ---------------- */
    const rmaxP = 1.08 * Math.max(blurGeo(CsA, amax, -zmin), blurGeo(CsA, amax, -zmax), 1e-2);
    const NB = 90;
    const prof = psfRadial(CsA, amax, zA, rmaxP, NB);
    const rLC = Math.max(0.25 * CsA * amax * amax * amax, 0.03 * rmaxP);
    const vref = 2.0 / (Math.PI * rLC * rLC);
    const NP = 108, img = new Float64Array(NP * NP);
    for (let iy = 0; iy < NP; iy++) {
      const dy = (iy + 0.5 - NP / 2) / (NP / 2) * rmaxP;
      for (let ix = 0; ix < NP; ix++) {
        const dx = (ix + 0.5 - NP / 2) / (NP / 2) * rmaxP;
        const b = Math.floor(Math.sqrt(dx * dx + dy * dy) / rmaxP * NB);
        img[iy * NP + ix] = b < NB ? prof[b] : 0;
      }
    }
    ctx.image([292, 256, 300, 214], img, NP, NP, {
      cmap: 'inferno', vmin: 0, vmax: vref, smooth: true,
      title: 'geometric spot at this plane',
      xlabel: 'field of view ' + (2 * rmaxP).toFixed(1) + ' ' + ANG + ' across',
    });

    const rs = new Float64Array(2 * NB), is = new Float64Array(2 * NB);
    for (let b = 0; b < NB; b++) {
      const rr = (b + 0.5) / NB * rmaxP;
      rs[NB - 1 - b] = -rr; is[NB - 1 - b] = prof[b];
      rs[NB + b] = rr;      is[NB + b] = prof[b];
    }
    const D = ctx.plot({
      rect: [600, 256, 320, 214], xlim: [-rmaxP, rmaxP], ylim: [0, vref * 1.25],
      xlabel: 'radius (' + ANG + ')', ylabel: 'rays per unit area',
      title: 'radial profile', margin: { l: 50, r: 14, t: 26, b: 44 },
      xfmt: x => x.toFixed(1), yticks: [],
    });
    D.fill(rs, CX.map(rs, () => 0), is, { color: T.ac3, alpha: 0.30 });
    D.line(rs, is, { color: T.ac3, width: 1.8 });
    D.vline(-rNow, { color: T.ac2, dash: [4, 3] });
    D.vline(rNow, { color: T.ac2, dash: [4, 3] });
    labelAt(D, 0, vref * 1.10, 'edge \u00b1' + rNow.toFixed(2) + ' ' + ANG, T.ac2, 'center', 0, 0);

    /* ---------------- readout ---------------- */
    const Wrim = 0.25 * CsA * Math.pow(amax, 4);          /* angstrom of path */
    const dfLC = 0.75 * zMarg;
    ctx.readout(
      'plane at z = <b>' + (zA / 10).toFixed(1) + ' nm</b> past the Gaussian focus ' +
      '<span class="k">(equivalently a recording-plane defocus \u0394f = ' +
      (-zA / 10).toFixed(1) + ' nm, underfocus positive)</span> &nbsp;\u00b7&nbsp; ' +
      'geometric blur radius <b>' + rNow.toFixed(2) + ' ' + ANG + '</b><br>' +
      'marginal focus at z = <b>' + (-zMarg / 10).toFixed(1) + ' nm</b> ' +
      '<span class="k">(Cs \u03b1\u00b2)</span>, least confusion at z = <b>' +
      (-dfLC / 10).toFixed(1) + ' nm</b> <span class="k">(\u00be Cs \u03b1\u00b2)</span> ' +
      'with radius \u00bc Cs \u03b1\u00b3 = <b>' + (0.25 * CsA * Math.pow(amax, 3)).toFixed(2) +
      ' ' + ANG + '</b><br>' +
      'wave aberration at the rim \u00bc Cs \u03b1\u2074 = <b>' + Wrim.toFixed(4) + ' ' + ANG +
      '</b> = <b>' + (Wrim / lam).toFixed(2) + ' \u03bb</b> at ' + v.kv + ' kV ' +
      '<span class="k">\u2014 the caustic is ' + (zMarg / 10).toFixed(0) +
      ' nm long but the wavefront departs from a sphere by ' +
      (Wrim < lam ? 'less than a wavelength' : 'only ' + (Wrim / lam).toFixed(1) + ' wavelengths') + '. ' +
      'Cs is a phase error, which is why Chapter 6 can fit it rather than fix it.</span>'
    );
  }
});

})();
