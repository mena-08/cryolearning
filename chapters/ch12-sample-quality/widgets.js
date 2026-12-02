/* Chapter 12 widgets - sample quality and the road to cryo */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const UM  = '\u00b5m';
const NA  = 6.02214076e23;

function fmt(x, n) { return (Math.abs(x) >= 1e5 || (x !== 0 && Math.abs(x) < 1e-3))
  ? x.toExponential(n == null ? 2 : n) : x.toFixed(n == null ? 2 : n); }

/* =======================================================================
   1.  Concentration -> particles per hole
   ======================================================================= */
const PATCH = 400;            /* nm, side of the simulated field patch */

CX.widget('w12-conc', {
  title: 'From mg/mL to particles per hole',
  caption: 'Left: the areal density you get, against concentration, with the workable band of ' +
           'Table 12.1 shaded. Right: a 400 x 400 nm patch of specimen drawn at that density, ' +
           'with one particle shown inside the extraction box that CTF delocalisation forces ' +
           'on you. Move the concentration until the right-hand panel looks like a micrograph ' +
           'you would be happy to pick from, then read the concentration off the slider. Notice ' +
           'that the hole diameter changes particles per hole but never changes what the image ' +
           'looks like - only concentration times ice thickness does that.',
  width: 920, height: 430,
  controls: [
    { id:'c',  label:'Concentration', min:0.05, max:8.0,  step:0.05, value:1.00, unit:'mg/mL' },
    { id:'M',  label:'Molar mass',    min:30,   max:3000, step:10,   value:150,  unit:'kDa' },
    { id:'t',  label:'Ice thickness', min:20,   max:150,  step:5,    value:50,   unit:'nm' },
    { id:'d',  label:'Hole diameter', min:0.6,  max:2.0,  step:0.1,  value:1.2,  unit:UM },
    { id:'D',  label:'Particle diameter', min:40, max:300, step:5,   value:70,   unit:ANG },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const nOf = cc => cc / (v.M * 1e3) * NA / 1e24;     /* per nm^3 */
    const n   = nOf(v.c);
    const Sig = n * v.t * 1e6;                          /* per um^2 */
    const Ahole = Math.PI * Math.pow(v.d * 1e3 / 2, 2); /* nm^2 */
    const Nhole = n * Ahole * v.t;
    const K3    = 0.236;                                /* um^2: 5760 x 4092 px at 1 A/px */
    const perFd = Sig * K3;
    const nn    = Sig > 0 ? 1e3 / (2 * Math.sqrt(Sig)) : 0;
    const aR    = v.D / 20;
    const cover = Sig * Math.PI * aR * aR * 1e-6;

    const cs = CX.linspace(0.05, 8.0, 240);
    const ys = CX.map(cs, cc => nOf(cc) * v.t * 1e6);
    const ymax = Math.max(960, ys[ys.length - 1] * 1.05);
    const p = ctx.plot({
      rect: [0, 0, 470, 430], xlim: [0, 8], ylim: [0, ymax],
      xlabel: 'concentration (mg/mL)', ylabel: 'areal density (per ' + UM + '\u00b2)',
      title: 'areal density = n x t  (hole size does not enter)',
      margin: { l: 72, r: 18, t: 28, b: 46 },
    });
    p.rect(0, 150, 8, 450, { fill: T.ac3, alpha: 0.12 });
    p.rect(0, 600, 8, Math.max(0, Math.min(ymax, 2000) - 600), { fill: T.ac2, alpha: 0.07 });
    p.hline(150,  { color: T.ac3, dash: [4, 4] });
    p.hline(600,  { color: T.ac2, dash: [4, 4] });
    p.ann(0.15, 190, 'workable band 150-600', { color: T.ac3, align: 'left' });
    if (ymax > 760) p.ann(0.15, 648, 'dense: boxes overlap', { color: T.ac2, align: 'left' });
    p.line(cs, ys, { color: T.ac, width: 2 });
    p.points([v.c], [Sig], { color: T.ac4, size: 5 });
    p.vline(v.c, { color: T.ac4, dash: [3, 3] });
    p.ann(v.c, Math.min(Sig + ymax * 0.06, ymax * 0.94),
      '  ' + Sig.toFixed(0) + ' per ' + UM + '\u00b2', { color: T.ac4, align: 'left', box: true });

    const R2 = [490, 26, 420, 380];
    const side = Math.min(R2[2], R2[3] - 24);
    const px = R2[0] + (R2[2] - side) / 2, py = R2[1] + 18;
    g.save();
    g.fillStyle = T.pane; g.fillRect(px, py, side, side);
    g.strokeStyle = T.line; g.lineWidth = 1; g.strokeRect(px + 0.5, py + 0.5, side, side);
    g.fillStyle = T.tx2; g.font = '12.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('a ' + PATCH + ' x ' + PATCH + ' nm patch of the film', R2[0] + R2[2] / 2, R2[1] - 4);

    const scale = side / PATCH;
    const expect = Sig * (PATCH * 1e-3) * (PATCH * 1e-3);
    const nDraw = Math.min(4000, Math.round(expect));
    const r = CX.rng(20250 + Math.round(v.M) + Math.round(v.D));
    const rad = Math.max(1.0, aR * scale);
    for (let i = 0; i < nDraw; i++) {
      const x = px + r() * side, y = py + r() * side;
      g.beginPath(); g.arc(x, y, rad, 0, 6.2832);
      g.fillStyle = T.tx; g.globalAlpha = 0.62; g.fill();
      g.strokeStyle = T.ac; g.globalAlpha = 0.55; g.lineWidth = 1; g.stroke();
    }
    g.globalAlpha = 1;
    const bx = px + side / 2, by = py + side / 2, half = Math.min(side / 2 - 2, 1.6 * aR * scale);
    g.strokeStyle = T.ac2; g.lineWidth = 1.4; g.setLineDash([4, 3]);
    g.strokeRect(bx - half, by - half, 2 * half, 2 * half);
    g.setLineDash([]);
    g.beginPath(); g.arc(bx, by, rad, 0, 6.2832); g.fillStyle = T.ac2; g.fill();
    g.fillStyle = T.ac2; g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'bottom';
    g.fillText('extraction box', bx - half, by - half - 3);
    const L = 100 * scale;
    g.fillStyle = T.tx2; g.fillRect(px + side - L - 12, py + side - 16, L, 3);
    g.textAlign = 'center';
    g.fillText('100 nm', px + side - L / 2 - 12, py + side - 19);
    g.restore();

    const verdict = Sig < 150 ? '<b style="color:#ff7b8a">too sparse</b>'
                  : Sig < 600 ? '<b style="color:#7ee787">workable</b>'
                  : Sig < 2000 ? '<b style="color:#ffb86c">dense - boxes will overlap</b>'
                  : '<b style="color:#ff7b8a">crowded</b>';
    ctx.readout(
      'n = <b>' + fmt(n * 1e21, 2) + ' per mL</b>' +
      ' &nbsp;\u00b7&nbsp; areal density = <b>' + Sig.toFixed(0) + ' per ' + UM + '\u00b2</b> ' + verdict +
      '<br>' + Nhole.toFixed(0) + ' particles per ' + v.d.toFixed(1) + ' ' + UM + ' hole' +
      ' &nbsp;\u00b7&nbsp; <b>' + perFd.toFixed(0) + '</b> per K3 field (0.236 ' + UM + '\u00b2)' +
      ' &nbsp;\u00b7&nbsp; mean spacing ' + nn.toFixed(0) + ' nm' +
      ' &nbsp;\u00b7&nbsp; area coverage ' + (100 * cover).toFixed(1) + '%' +
      '<br><span class="k">micrographs for 100 000 particles: </span><b>' +
      (perFd > 0 ? Math.ceil(1e5 / perFd) : 0) + '</b>' +
      '<span class="k"> &nbsp;\u00b7&nbsp; at an assumed 300 exposures per hour that is </span><b>' +
      (perFd > 0 ? (1e5 / perFd / 300).toFixed(1) : '-') + ' h</b><span class="k"> of collection.</span>'
    );
  }
});

/* =======================================================================
   2.  Negative stain versus vitreous ice, from the cross sections
   ======================================================================= */
const A0 = 0.529177;
function sigAp(Z, thetaAp, lam, gam) {
  const qap = 2 * Math.PI * thetaAp / lam, q0 = Math.pow(Z, 1 / 3) / A0;
  return gam * gam * Z * Z * lam * lam / (Math.PI * A0 * A0 * (qap * qap + q0 * q0));
}
function nSigma(rho, M, comp, thetaAp, lam, gam) {
  let s = 0;
  for (let i = 0; i < comp.length; i++) s += comp[i][1] * sigAp(comp[i][0], thetaAp, lam, gam);
  return rho / M * NA / 1e24 * s;
}
const PROTEIN_COMP = [[1, 50], [6, 30], [7, 9], [8, 10], [16, 1]];
const PROTEIN_M    = 728.8;
const STAINS = {
  ua: { name: 'uranyl acetate', rho: 2.89, M: 424.15, comp: [[92,1],[6,4],[1,10],[8,8]] },
  uf: { name: 'uranyl formate', rho: 3.00, M: 360.06, comp: [[92,1],[6,2],[1,2],[8,6]] },
  mt: { name: 'methylamine tungstate', rho: 4.00, M: 231.84, comp: [[74,1],[8,3]] },
  am: { name: 'ammonium molybdate', rho: 2.50, M: 1235.86, comp: [[42,7],[7,6],[1,32],[8,28]] },
};

/* Protein path length, in angstrom, from the real deposited density.
   The deposited map is sharpened, so a simple contour threshold badly
   under-counts the protein.  Instead the occupancy scale is calibrated by
   bisection so that the enclosed volume equals the molecular volume of the
   complex at the standard 1.21 A^3 per dalton.  Four copies of the resulting
   projected path length are pasted into a 128 x 128 field so that each
   particle is surrounded by empty medium, as in a real micrograph.          */
let TMAP = null, TMAP_N = 0, TMAP_APIX = 0, TMAP_MAX = 0;
const APO_MASS_DA = 480000;
/* centre, then a dihedral transform index so the four copies are not identical */
const SITES = [[34, 37, 0], [92, 33, 1], [37, 95, 2], [95, 91, 3]];
function thicknessMap() {
  if (TMAP) return TMAP;
  const vol = (typeof CXV !== 'undefined') ? CXV.map('apoferritin_overview') : null;
  if (!vol) return null;
  const m = vol.n, d = vol.data, apix = vol.apix;
  const targetOcc = APO_MASS_DA * 1.21 / (apix * apix * apix);
  const b = 0.08 * 255;
  const tot = c => {
    let s = 0;
    for (let i = 0; i < d.length; i++) s += CX.clamp((d[i] - b) / c, 0, 1);
    return s;
  };
  let lo = 1, hi = 255, c = 75;
  for (let it = 0; it < 34; it++) { c = 0.5 * (lo + hi); if (tot(c) > targetOcc) lo = c; else hi = c; }
  const one = new Float32Array(m * m);
  for (let z = 0; z < m; z++) for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
    one[y * m + x] += CX.clamp((d[(z * m + y) * m + x] - b) / c, 0, 1);
  }
  for (let i = 0; i < one.length; i++) { one[i] *= apix; if (one[i] > TMAP_MAX) TMAP_MAX = one[i]; }

  const n = 128, o = new Float32Array(n * n), h = m >> 1;
  for (let si = 0; si < SITES.length; si++) {
    const cx = SITES[si][0], cy = SITES[si][1], tr = SITES[si][2];
    for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
      let sx = x, sy = y;
      if (tr === 1) { sx = y; sy = m - 1 - x; }
      else if (tr === 2) { sx = m - 1 - x; sy = m - 1 - y; }
      else if (tr === 3) { sx = m - 1 - y; sy = x; }
      const X = cx - h + x, Y = cy - h + y;
      if (X >= 0 && X < n && Y >= 0 && Y < n) o[Y * n + X] += one[sy * m + sx];
    }
  }
  TMAP_N = n; TMAP_APIX = apix; TMAP = o;
  return TMAP;
}
function grainField(n, corrPx, seed) {
  const r = CX.rng(seed);
  const re = new Float64Array(n * n), im = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) re[i] = CX.gaussian(r);
  CX.fft2(re, im, n, false);
  for (let y = 0; y < n; y++) {
    const fy = y > n / 2 ? y - n : y;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      const w = Math.exp(-0.5 * (fx * fx + fy * fy) * corrPx * corrPx / (n * n) * 4 * Math.PI * Math.PI / 4);
      const i2 = y * n + x; re[i2] *= w; im[i2] *= w;
    }
  }
  CX.fft2(re, im, n, true);
  let p2 = 0;
  for (let i = 0; i < n * n; i++) p2 += re[i] * re[i];
  const sd = Math.sqrt(p2 / (n * n)) || 1;
  const out = new Float32Array(n * n);
  for (let i = 0; i < n * n; i++) out[i] = re[i] / sd;
  return out;
}
let GRAIN = null;
function grain(n) { return GRAIN || (GRAIN = grainField(n, 2.2, 7717)); }

function ctfImage(phase, n, apix, lam, cs, dfA, w, B) {
  const re = new Float64Array(n * n), im = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) re[i] = phase[i];
  CX.fft2(re, im, n, false);
  const dk = 1 / (n * apix);
  for (let y = 0; y < n; y++) {
    const fy = y > n / 2 ? y - n : y;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      const k = Math.sqrt(fx * fx + fy * fy) * dk;
      const h = -2 * P.ctf(k, lam, cs, dfA, w) * Math.exp(-B * k * k / 4);
      const i2 = y * n + x; re[i2] *= h; im[i2] *= h;
    }
  }
  CX.fft2(re, im, n, true);
  const o = new Float32Array(n * n);
  for (let i = 0; i < n * n; i++) o[i] = 1 + re[i];
  return o;
}

CX.widget('w12-stain', {
  title: 'Negative stain versus vitreous ice, computed from the cross sections',
  caption: 'Four copies of the same real deposited density (EMD-68809, human apoferritin), ' +
           'converted to a protein path length and then imaged by the two contrast mechanisms ' +
           'using the screened-Rutherford cross sections derived in this section. The two ' +
           'panels share one display scale, so their brightness is directly comparable. At 2 ' +
           'micron defocus the ice panel is the stronger of the two: phase contrast is a ' +
           'powerful mechanism when you are allowed to defocus. Now take the defocus to zero ' +
           'and watch it almost vanish (only the small amplitude-contrast term of the CTF, ' +
           'w = 0.07, survives) while the stain panel, modelled as pure aperture contrast, does ' +
           'not change at all - that is the difference the derivation is about. Then switch on ' +
           'shot noise for the second, separate advantage of stain: a dried heavy-atom film has ' +
           'no high-resolution information left to protect, so in this model it receives ten ' +
           'times the dose.',
  width: 920, height: 500,
  controls: [
    { id:'df',    label:'Defocus',       min:0.0, max:3.5, step:0.05, value:2.00, unit:UM },
    { id:'dose',  label:'Cryo dose',     min:5,   max:80,  step:1,    value:40,   unit:'e/' + ANG + '2' },
    { id:'tice',  label:'Ice thickness', min:30,  max:150, step:5,    value:60,   unit:'nm' },
    { id:'tst',   label:'Stain layer',   min:40,  max:400, step:10,   value:200,  unit:ANG },
    { id:'stain', label:'Stain', type:'select', value:'ua',
      options: [['ua','uranyl acetate'], ['uf','uranyl formate'],
                ['mt','methylamine tungstate'], ['am','ammonium molybdate']] },
    { id:'lp',    label:'Display low-pass', min:6, max:40, step:1, value:14, unit:ANG },
    { id:'nz',    label:'Add shot noise', type:'check', value:false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const tmap = thicknessMap();
    if (!tmap) {
      g.fillStyle = T.tx2; g.font = '14px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'left'; g.textBaseline = 'top';
      g.fillText('Real density map not available in this build - widget disabled.', 20, 24);
      ctx.readout(''); return;
    }
    const n = TMAP_N, apix = TMAP_APIX;
    const lam = P.lambda(3e5), gam = 1 + 3e5 / 510998.95, thAp = 0.010;
    const nsP = nSigma(1.35, PROTEIN_M, PROTEIN_COMP, thAp, lam, gam);
    const nsI = nSigma(0.93, 18.015, [[1, 2], [8, 1]], thAp, lam, gam);
    const S = STAINS[v.stain] || STAINS.ua;
    const nsS = nSigma(S.rho, S.M, S.comp, thAp, lam, gam);
    const sigInt = 6.5262e-4, dV0 = 3.4;      /* rad/(V A) at 300 kV; protein-minus-ice potential, Chapter 4 */
    const phase = new Float32Array(n * n);
    for (let i = 0; i < n * n; i++) phase[i] = sigInt * dV0 * tmap[i];
    const idealI = ctfImage(phase, n, apix, lam, 2.7, v.df * 1e4, 0.07, 60);
    const LamIn = 3500;                       /* inelastic mean free path in ice at 300 kV, angstrom (course value) */
    const Dose = v.dose * Math.exp(-v.tice * 10 / LamIn);
    const nePixI = Math.max(1e-3, Dose * apix * apix);
    const rI = CX.rng(4242);
    const obsI = new Float32Array(n * n);
    for (let i = 0; i < n * n; i++)
      obsI[i] = v.nz ? CX.poisson(rI, Math.max(0, idealI[i] * nePixI)) / nePixI : idealI[i];

    const gf = grain(n);
    const tS = v.tst, grainAmp = 0.07 * tS;
    const idealS = new Float32Array(n * n);
    for (let i = 0; i < n * n; i++) {
      const tp = tmap[i];
      const ts = Math.max(0, tS + grainAmp * gf[i] - tp);
      idealS[i] = Math.exp(-(nsP * tp + nsS * ts));
    }
    let mS = 0; for (let i = 0; i < n * n; i++) mS += idealS[i]; mS = mS / (n * n) || 1;
    for (let i = 0; i < n * n; i++) idealS[i] /= mS;
    const DoseS = 10 * v.dose;
    const nePixS = Math.max(1e-3, DoseS * apix * apix);
    const rS = CX.rng(99119);
    const obsS = new Float32Array(n * n);
    for (let i = 0; i < n * n; i++)
      obsS[i] = v.nz ? CX.poisson(rS, Math.max(0, idealS[i] * nePixS)) / nePixS : idealS[i];

    /* every microscopist looks at a micrograph low-pass filtered; so does this widget */
    const shI = CXV.lowpass2(obsI, n, apix, v.lp, { soft: 2 });
    const shS = CXV.lowpass2(obsS, n, apix, v.lp, { soft: 2 });
    /* ONE display scale for both panels, taken from the noise-free images, so that the
       two contrast mechanisms can be compared by eye and not just by number */
    const fI = CXV.lowpass2(idealI, n, apix, v.lp, { soft: 2 });
    const fS = CXV.lowpass2(idealS, n, apix, v.lp, { soft: 2 });
    let amp = 1e-4;
    for (let i = 0; i < n * n; i++) {
      const a1 = Math.abs(fI[i] - 1), a2 = Math.abs(fS[i] - 1);
      if (a1 > amp) amp = a1; if (a2 > amp) amp = a2;
    }
    const clim = { vmin: 1 - amp, vmax: 1 + amp };
    const nzTag = v.nz ? '' : ', noise-free';

    const H = 332;
    ctx.image([6, 0, 300, H], shI, n, n, Object.assign({
      cmap: 'gray', title: 'vitreous ice: phase contrast',
      xlabel: v.df.toFixed(2) + ' ' + UM + ' defocus, ' + v.dose + ' e/' + ANG + '2' + nzTag,
      scalebar: { frac: 0.3, label: (0.3 * n * apix).toFixed(0) + ' ' + ANG },
    }, clim));
    ctx.image([312, 0, 300, H], shS, n, n, Object.assign({
      cmap: 'gray', title: 'negative stain: aperture contrast',
      xlabel: S.name + ', ' + tS + ' ' + ANG + ' layer, ' + DoseS.toFixed(0) + ' e/' + ANG + '2' + nzTag,
      scalebar: { frac: 0.3, label: (0.3 * n * apix).toFixed(0) + ' ' + ANG },
    }, clim));

    const row = Math.floor(n / 2);
    const xs = CX.linspace(0, (n - 1) * apix, n);
    const li = new Float64Array(n), ls = new Float64Array(n);
    for (let x = 0; x < n; x++) {
      li[x] = 100 * (shI[row * n + x] - 1);
      ls[x] = 100 * (shS[row * n + x] - 1);
    }
    const ylim = Math.max(4, Math.ceil(amp * 130));
    const q = ctx.plot({
      rect: [618, 0, 300, H], xlim: [0, (n - 1) * apix], ylim: [-ylim, ylim * 1.35],
      xlabel: 'position (' + ANG + ')', ylabel: 'intensity deviation (%)',
      title: 'central line profile', margin: { l: 58, r: 12, t: 28, b: 46 },
    });
    q.hline(0, { dash: null, color: T.line });
    q.line(xs, li, { color: T.ac, width: 1.5, label: 'in ice' });
    q.line(xs, ls, { color: T.ac2, width: 1.5, label: 'in stain' });
    q.legend({ loc: 'tr' });

    const tp0 = TMAP_MAX;
    const CiceAmp = 1 - Math.exp(-(nsP - nsI) * tp0);
    const Cst = 1 - Math.exp(-(nsS - nsP) * Math.min(tp0, tS));
    const dphi = sigInt * dV0 * tp0;
    const b = ctx.plot({
      rect: [6, H + 4, 912, 500 - H - 4], xlim: [0, 1], ylim: [0, 1], grid: false,
      yticks: [], xticks: [], margin: { l: 10, r: 10, t: 4, b: 8 },
    });
    const items = [
      ['amplitude contrast in ice', 100 * CiceAmp, T.tx3],
      ['peak phase contrast in ice (2 x phase shift)', 100 * 2 * dphi, T.ac],
      ['amplitude contrast in ' + S.name, 100 * Cst, T.ac2],
    ];
    const gg = b.ctx, x0 = 330, full = 500;
    gg.save(); gg.font = '11.5px ui-sans-serif,system-ui,sans-serif'; gg.textBaseline = 'middle';
    items.forEach((it, i) => {
      const yy = b.Y(0.80 - i * 0.30);
      const w = Math.max(1, Math.min(full, it[1] / 45 * full));
      gg.fillStyle = it[2]; gg.globalAlpha = 0.75; gg.fillRect(x0, yy - 7, w, 14);
      gg.globalAlpha = 1; gg.textAlign = 'right'; gg.fillStyle = T.tx2;
      gg.fillText(it[0], x0 - 8, yy);
      gg.textAlign = 'left'; gg.fillStyle = it[2];
      gg.fillText(' ' + it[1].toFixed(2) + ' %', x0 + w + 6, yy);
    });
    gg.restore();

    ctx.readout(
      CXV.provenance('apoferritin_overview') + '; calibrated to a protein path length (maximum ' +
      tp0.toFixed(0) + ' ' + ANG + ') by matching the enclosed volume to 480 kDa at 1.21 ' +
      ANG + '3/Da.<br>' +
      'n x sigma at 300 kV with a 10 mrad aperture: protein <b>' + fmt(nsP, 2) + '</b>, ice <b>' +
      fmt(nsI, 2) + '</b>, ' + S.name + ' <b>' + fmt(nsS, 2) + '</b> per ' + ANG +
      ' (path lengths per scattering beyond the aperture ' + (0.1 / nsP).toFixed(0) + ', ' +
      (0.1 / nsI).toFixed(0) + ', ' + (0.1 / nsS).toFixed(0) + ' nm; not total elastic mean free paths).<br>' +
      'Stain beats ice on amplitude contrast by <b>' +
      ((nsS - nsP) / (nsP - nsI)).toFixed(1) + 'x</b>; with the 10x dose it tolerates, the ' +
      'per-particle signal-to-noise advantage over amplitude contrast in ice is <b>' +
      ((nsS - nsP) / (nsP - nsI) * Math.sqrt(10)).toFixed(0) + 'x</b>. ' +
      (tS < tp0 ? '<b style="color:#ffb86c">The stain layer is thinner than the particle, so ' +
        'the thickest part is no longer embedded and its contrast is capped.</b>' : '')
    );
  }
});

/* =======================================================================
   3.  2D class triage gallery
   ======================================================================= */
const CASES = {
  a: { label: 'Case A - 310 kDa soluble complex, standard preparation',
       cls: ['good_top','good_side','good_tilt','good_side2','blur','junk','edge','good_top2'],
       pop: [22, 19, 14, 12, 11, 10, 6, 6],
       verdict: 'PROCEED. Five interpretable classes covering at least three distinct ' +
                'projection directions, holding 73 % of the particles. The junk and edge ' +
                'classes are ordinary picking contamination and are removed by selection.' },
  b: { label: 'Case B - the same complex after two weeks at 4 C',
       cls: ['agg','agg2','junk','blur','good_top','agg3','junk2','edge'],
       pop: [28, 21, 15, 12, 9, 8, 4, 3],
       verdict: 'STOP. Over half the particles sit in irregular classes whose apparent mass ' +
                'differs from class to class. A conformational ensemble conserves mass; this ' +
                'does not, so it is aggregation. Return to the buffer screen of section 2 ' +
                'before freezing again.' },
  c: { label: 'Case C - membrane protein in 0.03 % DDM',
       cls: ['micelle','micelle2','good_top','blur','micelle3','junk','good_tilt','blur2'],
       pop: [31, 24, 11, 10, 9, 7, 5, 3],
       verdict: 'FIX THE WRAPPER, NOT THE GRID. The two largest classes (31 % and 24 %) are ' +
                'featureless discs of micelle diameter with no internal feature, and a third ' +
                'such class at 9 % has a different diameter again: 64 % of the particles are in ' +
                'micelle-like classes of inconsistent size. Only 16 % sit in the two genuine ' +
                'particle views. This is empty micelles (Example 12.8) plus belt-driven ' +
                'alignment (section 5). Reconstitute into nanodiscs, drop to 2x CMC, or add a ' +
                'fiducial fusion.' },
  d: { label: 'Case D - good biochemistry, restricted orientations',
       cls: ['good_top','good_top2','good_top3','good_top4','good_side','junk','good_top5','blur'],
       pop: [26, 22, 17, 13, 7, 6, 5, 4],
       verdict: 'THE BIOCHEMISTRY IS FINE AND THE GRID IS NOT. Five classes are the same ' +
                'projection direction at different in-plane rotations and hold 83 % of the ' +
                'particles; one genuine side view holds 7 %. Nothing on the column will fix ' +
                'this. Go to Chapter 13.' },
};
const DIAG = {
  good_top:  ['Good - view 1', 'Clear internal features and a defined outline, and the ' +
              'in-plane rotation is resolved, so alignment is working at this signal level.'],
  good_top2: ['Good - view 1, rotated', 'The same projection direction as another class at a ' +
              'different in-plane angle. One or two of these is normal bookkeeping; five is ' +
              'preferred orientation.'],
  good_top3: ['Good - view 1, rotated', 'Same projection direction again.'],
  good_top4: ['Good - view 1, rotated', 'Same projection direction again.'],
  good_top5: ['Good - view 1, rotated', 'Same projection direction again.'],
  good_side: ['Good - orthogonal view', 'A projection direction roughly 90 degrees from view 1. ' +
              'The presence of a genuine second view is the single most informative thing in a ' +
              'triage gallery: it is what makes a reconstruction possible at all.'],
  good_side2:['Good - orthogonal view, shifted', 'A second near-orthogonal view, so the angular ' +
              'distribution is broad rather than two isolated spikes.'],
  good_tilt: ['Good - intermediate view', 'A tilted projection, evidence that the orientation ' +
              'distribution is continuous.'],
  blur:      ['Blurred', 'Low resolution, no internal feature, soft edge. Either genuine ' +
              'flexibility or alignment failure from too little signal. Read the population: a ' +
              'small blurred class is a dustbin, a large one is a problem.'],
  blur2:     ['Blurred', 'As above.'],
  agg:       ['Aggregate', 'Irregular outline, no reproducible internal feature, and an ' +
              'apparent size that differs from the other irregular classes.'],
  agg2:      ['Aggregate', 'A different apparent mass from the previous aggregate class. Mass ' +
              'is not conserved across these classes, which rules out a conformational ensemble.'],
  agg3:      ['Aggregate', 'Larger again, and more irregular.'],
  micelle:   ['Empty micelle or belt-dominated class', 'A featureless disc of 5-7 nm with a ' +
              'soft rim and nothing inside. Either free detergent micelles have been picked, or ' +
              'the belt is dominating the alignment.'],
  micelle2:  ['Empty micelle or belt-dominated class', 'As above, at a slightly different ' +
              'diameter - micelles are not monodisperse.'],
  micelle3:  ['Empty micelle or belt-dominated class', 'As above, smaller.'],
  junk:      ['Noise / false picks', 'No consistent density at all. Every data set has these ' +
              'and they are harmless while the population stays small.'],
  junk2:     ['Noise / false picks', 'As above.'],
  edge:      ['Carbon edge or foil rim', 'A straight high-contrast boundary across the box: the ' +
              'picker is finding the hole edge. Adjust the picking mask, not the sample.'],
};
const ORDER = ['good_top','good_top2','good_top3','good_top4','good_top5','good_side',
               'good_side2','good_tilt','blur','blur2','agg','agg2','agg3',
               'micelle','micelle2','micelle3','junk','junk2','edge'];

let CLSIMG = null;
function classImages() {
  if (CLSIMG) return CLSIMG;
  const vol = (typeof CXV !== 'undefined') ? CXV.map('trpv1_overview') : null;
  if (!vol) return null;
  const n = vol.n, apix = vol.apix, out = {};
  const base = {
    good_top:  vol.rotproj(0, 0, 0),
    good_top2: vol.rotproj(0, 0, 35),
    good_top3: vol.rotproj(0, 0, 70),
    good_top4: vol.rotproj(0, 0, 110),
    good_top5: vol.rotproj(0, 0, 155),
    good_side: vol.rotproj(0, 90, 0),
    good_side2: vol.rotproj(30, 90, 0),
    good_tilt: vol.rotproj(0, 45, 20),
  };
  function norm(a) {
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < a.length; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; }
    const s = hi - lo || 1, o = new Float32Array(a.length);
    for (let i = 0; i < a.length; i++) o[i] = (a[i] - lo) / s;
    return o;
  }
  function addNoise(a, sd, seed) {
    const r = CX.rng(seed), o = new Float32Array(a.length);
    for (let i = 0; i < a.length; i++) o[i] = a[i] + sd * CX.gaussian(r);
    return o;
  }
  function shiftSum(a, offs) {
    const o = new Float32Array(n * n);
    for (let j = 0; j < offs.length; j++) {
      const ox = offs[j][0], oy = offs[j][1];
      for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
        const sy = y - oy, sx = x - ox;
        if (sx >= 0 && sx < n && sy >= 0 && sy < n) o[y * n + x] += a[sy * n + sx];
      }
    }
    return o;
  }
  function disc(radA, soft, seed) {
    const o = new Float32Array(n * n), c = (n - 1) / 2, r = CX.rng(seed);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const rr = Math.sqrt((x - c) * (x - c) + (y - c) * (y - c)) * apix;
      o[y * n + x] = 1 / (1 + Math.exp((rr - radA) / soft)) + 0.04 * CX.gaussian(r);
    }
    return o;
  }
  let seed = 1000;
  for (let i = 0; i < ORDER.length; i++) {
    const k = ORDER[i]; seed += 137;
    let img;
    if (base[k]) img = CXV.lowpass2(norm(base[k]), n, apix, 9, { soft: 2 });
    else if (k === 'blur')  img = CXV.lowpass2(norm(base.good_tilt), n, apix, 30, { soft: 2 });
    else if (k === 'blur2') img = CXV.lowpass2(norm(base.good_side), n, apix, 34, { soft: 2 });
    else if (k === 'agg')   img = CXV.lowpass2(norm(shiftSum(base.good_top, [[0,0],[11,7],[-9,10]])), n, apix, 15, { soft: 2 });
    else if (k === 'agg2')  img = CXV.lowpass2(norm(shiftSum(base.good_side, [[0,0],[13,-8],[-12,-6],[6,13]])), n, apix, 15, { soft: 2 });
    else if (k === 'agg3')  img = CXV.lowpass2(norm(shiftSum(base.good_tilt, [[0,0],[15,3],[-6,-14],[9,11],[-14,6]])), n, apix, 17, { soft: 2 });
    else if (k === 'micelle')  img = CXV.lowpass2(disc(26, 3.0, seed), n, apix, 14, { soft: 2 });
    else if (k === 'micelle2') img = CXV.lowpass2(disc(31, 3.5, seed), n, apix, 14, { soft: 2 });
    else if (k === 'micelle3') img = CXV.lowpass2(disc(21, 3.0, seed), n, apix, 14, { soft: 2 });
    else if (k === 'junk' || k === 'junk2') {
      const r = CX.rng(seed), a = new Float32Array(n * n);
      for (let j = 0; j < n * n; j++) a[j] = CX.gaussian(r);
      img = CXV.lowpass2(a, n, apix, 22, { soft: 2 });
    } else {
      const a = new Float32Array(n * n), r = CX.rng(seed);
      for (let y = 0; y < n; y++) for (let x = 0; x < n; x++)
        a[y * n + x] = (0.62 * n - (x + 0.45 * y) > 0 ? 1 : 0) + 0.05 * CX.gaussian(r);
      img = CXV.lowpass2(a, n, apix, 10, { soft: 2 });
    }
    out[k] = norm(addNoise(norm(img), (k === 'junk' || k === 'junk2') ? 0 : 0.035, seed + 5));
  }
  CLSIMG = { img: out, n: n, apix: apix };
  return CLSIMG;
}

const GW = 4, CELL = 212, CTOP = 26, CLEFT = 36, CELLH = 224;
function cellRect(i) {
  return [CLEFT + (i % GW) * CELL, CTOP + Math.floor(i / GW) * CELLH, CELL - 14, CELLH - 20];
}

CX.widget('w12-triage', {
  title: '2D class triage: score these eight classes',
  caption: 'Eight 2D class averages with their populations, for four preparations of the same ' +
           'kind of target. The particle is the real deposited density of rat TRPV1 ' +
           '(EMD-65644), projected and low-pass filtered; the pathologies - aggregation, ' +
           'micelle-only classes, blurring, foil edges and noise - are simulated on top of it. ' +
           'Decide for yourself whether to proceed before you tick "reveal". Hover any class ' +
           'for its individual diagnosis; the questions to ask are how many distinct ' +
           'projection directions you can see, and what fraction of the particles are in them.',
  hint: 'hover a class',
  width: 920, height: 478,
  controls: [
    { id:'cs', label:'Preparation', type:'select', value:'a',
      options: [['a','Case A'], ['b','Case B'], ['c','Case C'], ['d','Case D']] },
    { id:'rev', label:'Reveal the diagnoses and verdict', type:'check', value:false },
  ],
  onmouse(mx, my, v) {
    let hit = -1;
    for (let i = 0; i < 8; i++) {
      const R = cellRect(i);
      if (mx >= R[0] && mx <= R[0] + R[2] && my >= R[1] && my <= R[1] + R[3]) { hit = i; break; }
    }
    if (hit === v._hov) return false;
    v._hov = hit; return true;
  },
  draw(g, v, ctx) {
    const T = CX.theme();
    const CI = classImages();
    if (!CI) {
      g.fillStyle = T.tx2; g.font = '14px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'left'; g.textBaseline = 'top';
      g.fillText('Real density map not available in this build - widget disabled.', 20, 24);
      ctx.readout(''); return;
    }
    const C = CASES[v.cs] || CASES.a;
    g.fillStyle = T.tx; g.font = '600 13.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillText(C.label, CLEFT, 6);

    for (let i = 0; i < 8; i++) {
      const R = cellRect(i), key = C.cls[i], d = DIAG[key];
      const hov = v._hov === i, bad = d[0].indexOf('Good') !== 0;
      ctx.image(R, CI.img[key], CI.n, CI.n, {
        cmap: 'emgray', percentile: 0.01,
        title: 'class ' + (i + 1) + '  -  ' + C.pop[i] + ' %',
        xlabel: v.rev ? d[0] : ' ',
      });
      if (hov || v.rev) {
        const side = Math.min(R[2], R[3] - 20 - 18);
        const px = R[0] + (R[2] - side) / 2, py = R[1] + 20 + (R[3] - 20 - 18 - side) / 2;
        g.save();
        g.strokeStyle = hov ? T.ac : (bad ? T.ac4 : T.ac3);
        g.lineWidth = hov ? 2.4 : 1.6;
        g.strokeRect(px + 0.5, py + 0.5, side, side);
        g.restore();
      }
    }
    const h = v._hov;
    let msg;
    if (h != null && h >= 0 && h < 8) {
      const d = DIAG[C.cls[h]];
      msg = '<b>Class ' + (h + 1) + ' (' + C.pop[h] + ' % of particles) - ' + d[0] + '</b><br>' + d[1];
    } else {
      msg = '<span class="k">Hover a class for its diagnosis.</span>';
    }
    if (v.rev) msg += '<br><br><b>Verdict:</b> ' + C.verdict;
    msg += '<br><span class="k">' + CXV.provenance('trpv1_overview') +
           '; projections low-pass filtered to 9 ' + ANG + ' for the intact classes, which is ' +
           'well inside this display sampling.</span>';
    ctx.readout(msg);
  }
});
})();
