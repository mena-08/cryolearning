/* Chapter 04 widgets - electron-specimen interaction and the phase object */
(function () {
"use strict";
const P   = CX.PH;
const ANG = '\u00c5';
const A0  = 0.52917721;              /* Bohr radius, Angstrom */

/* ASCII-only scientific notation; canvas fonts lack superscript digits */
function sci(v, sig) {
  if (!Number.isFinite(v)) return 'n/a';
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e-2 && a < 1e4) return Number(v.toPrecision(sig || 2)).toString();
  const e = Math.floor(Math.log10(a));
  return (v / Math.pow(10, e)).toFixed((sig || 2) - 1) + 'e' + e;
}

/* ---------------- composition and potentials ---------------------- */
const N_ICE  = 0.03109;              /* H2O molecules per A^3   (rho 0.93) */
const N_PROT = 0.11372;              /* protein atoms   per A^3 (rho 1.35, Example 4.1) */
const ICE_AT  = [[1, 2], [8, 1]];                                   /* [Z, count] per H2O */
/* atom fractions of Example 4.1; the rounded values sum to 0.999, so normalise to 1 */
const PROT_AT = [[1, 0.498], [6, 0.314], [7, 0.086], [8, 0.098], [16, 0.003]]
  .map(a => [a[0], a[1] / 0.999]);
const V0_ICE = 4.54, V0_PROT = 7.92; /* mean inner potentials, V (Example 4.1) */
const DV     = V0_PROT - V0_ICE;

/* ---------------- Wentzel elastic scattering ----------------------- */
function wentzel(Z, kv) {                       /* returns helper closure */
  const V = kv * 1e3, lam = P.lambda(V), g = P.gamma(V);
  const k0 = 2 * Math.PI / lam, q0 = Math.pow(Z, 1 / 3) / A0;
  return {
    lam: lam, g: g, k0: k0, q0: q0,
    dsdo: th => { const q = 2 * k0 * Math.sin(th / 2);
                  const den = q * q + q0 * q0;
                  return 4 * g * g * Z * Z / (A0 * A0 * den * den); },
    tot: 16 * Math.PI * g * g * Math.pow(Z, 4 / 3) / (4 * k0 * k0 + q0 * q0),
    beyond: b => { const qb = 2 * k0 * Math.sin(b / 2);
                   return 4 * Math.PI * g * g * Z * Z / (A0 * A0 * k0 * k0) *
                          (1 / (qb * qb + q0 * q0) - 1 / (4 * k0 * k0 + q0 * q0)); },
  };
}
/* elastic mean free path, nm */
function lamEl(kv, which) {
  const list = which === 'protein' ? PROT_AT : ICE_AT;
  const n    = which === 'protein' ? N_PROT  : N_ICE;
  let s = 0;
  list.forEach(a => { s += a[1] * wentzel(a[0], kv).tot; });
  return 1 / (n * s) / 10;
}
/* inelastic mean free path, nm: Malis et al. (1988) voltage dependence, scaled to the
   course teaching value 350 nm in ice at 300 kV (not an instrument calibration) */
const EM_ICE = 12.93, BETA_C = 20.0, MALIS_K = 1.894;
function lamIn(kv, which) {
  const F = (1 + kv / 1022) / Math.pow(1 + kv / 511, 2);
  const L = 106 * F * kv / (EM_ICE * Math.log(2 * BETA_C * kv / EM_ICE)) * MALIS_K;
  return which === 'protein' ? L / 1.397 : L;      /* electron-density ratio */
}
function lamTot(kv, which) { return 1 / (1 / lamEl(kv, which) + 1 / lamIn(kv, which)); }

/* ================================================================== */
/* 1. Projected potential, phase shift and the WPOA boundary           */
/* ================================================================== */
const PARTICLES = [
  { d: 40,  n: 'GFP 27 kDa' },
  { d: 120, n: 'apoferritin' },
  { d: 250, n: '70S ribosome' },
  { d: 360, n: 'HBV capsid' },
];

CX.widget('w04-phase', {
  title: 'Projected potential, phase shift and where the weak-phase approximation dies',
  caption: 'Left: a chord through a spherical particle sitting in an ice film. The grey block ' +
           'is the large but uniform phase shift of the ice - invisible, because ' +
           'only modulation is imaged. The coloured bump is the part that forms your image. ' +
           'Right: the peak phase shift against particle diameter for a solid sphere of protein ' +
           '(dV = 3.38 V), with the WPOA bands shaded. Markers sit at outer diameters as if the ' +
           'particles were solid; hollow ones (apoferritin, capsids) have shorter maximum paths ' +
           '(Example 4.5). Drag the diameter past the ribosome marker and watch the exit wave ' +
           'leave the linear regime; drop to 100 kV to see the phase rise by 42% and the ' +
           'boundary move in.',
  width: 920, height: 420,
  controls: [
    { id:'d',   label:'Particle diameter', min:20, max:600, step:5, value:250, unit:ANG },
    { id:'ice', label:'Ice thickness', min:20, max:250, step:5, value:100, unit:'nm' },
    { id:'kv',  label:'Voltage', type:'select', value:300,
      options:[[100, '100 kV'], [200, '200 kV'], [300, '300 kV']] },
    { id:'abs', label:'Show the ice baseline too', type:'check', value:true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const sg = P.sigma(v.kv * 1e3);          /* rad / (V.A) */
    const R  = v.d / 2;
    const tI = v.ice * 10;                   /* ice thickness in A */

    /* ---------- left: projected potential profile ---------- */
    const half = Math.max(R * 1.45, 40);
    const xs = CX.linspace(-half, half, 400);
    const chord = CX.map(xs, x => (Math.abs(x) < R ? 2 * Math.sqrt(R * R - x * x) : 0));
    const vpExc = CX.map(chord, c => DV * c);                    /* V.A, excess over ice */
    const vpAbs = CX.map(chord, c => V0_ICE * tI + DV * c);
    const topAbs = V0_ICE * tI + DV * 2 * R;
    const ymax = v.abs ? topAbs * 1.18 : Math.max(DV * 2 * R * 1.3, 50);

    const p = ctx.plot({
      rect:[0, 0, 470, 420], xlim:[-half, half], ylim:[0, ymax],
      xlabel:'lateral position x (' + ANG + ')',
      ylabel:'projected potential V_p (V' + '\u00b7' + ANG + ')',
      title:'Projected potential through the specimen',
      margin:{ l:80, r:62, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => sci(y, 3),
    });
    const z = CX.map(xs, () => 0);
    if (v.abs) {
      p.fill(xs, z, CX.map(xs, () => V0_ICE * tI),
             { color:T.tx3, alpha:0.22, label:'ice background (uniform)' });
      p.fill(xs, CX.map(xs, () => V0_ICE * tI), vpAbs,
             { color:T.ac, alpha:0.35, label:'protein excess (the signal)' });
      p.line(xs, vpAbs, { color:T.ac, width:2 });
    } else {
      p.fill(xs, z, vpExc, { color:T.ac, alpha:0.35, label:'protein excess (the signal)' });
      p.line(xs, vpExc, { color:T.ac, width:2 });
    }
    /* right-hand phase axis, drawn by hand */
    const gg = p.ctx;
    gg.save();
    gg.strokeStyle = T.ac2; gg.lineWidth = 1;
    gg.beginPath(); gg.moveTo(p.x1 + 0.5, p.y1); gg.lineTo(p.x1 + 0.5, p.y0); gg.stroke();
    gg.fillStyle = T.ac2; gg.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    gg.textAlign = 'left'; gg.textBaseline = 'middle';
    const phMax = sg * ymax;
    const stepPh = phMax > 4 ? 1 : phMax > 1.5 ? 0.5 : 0.1;
    for (let ph = 0; ph <= phMax; ph += stepPh) {
      const py = p.Y(ph / sg);
      gg.beginPath(); gg.moveTo(p.x1, py); gg.lineTo(p.x1 + 5, py); gg.stroke();
      gg.fillText(ph.toFixed(stepPh < 1 ? 1 : 0), p.x1 + 8, py);
    }
    gg.save(); gg.translate(p.x1 + 44, (p.y0 + p.y1) / 2); gg.rotate(-Math.PI / 2);
    gg.textAlign = 'center'; gg.textBaseline = 'top';
    gg.font = '12px ui-sans-serif,system-ui,sans-serif';
    gg.fillText('phase shift (rad)', 0, 0); gg.restore();
    gg.restore();
    p.legend({ loc:'br' });

    /* ---------- right: phase shift vs diameter ---------- */
    const phi = (d, kv) => P.sigma(kv * 1e3) * DV * d;
    const q = ctx.plot({
      rect:[470, 0, 450, 420], xlim:[20, 600], ylim:[0, 1.6],
      xlabel:'particle diameter (' + ANG + ')',
      ylabel:'peak phase shift  sigma' + '\u00b7' + 'dV' + '\u00b7' + 't  (rad)',
      title:'Is the weak-phase approximation valid?',
      margin:{ l:72, r:16, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => y.toFixed(1),
    });
    q.rect(20, 0,   580, 0.3, { fill:T.ac3, alpha:0.12 });
    q.rect(20, 0.3, 580, 0.7, { fill:T.ac2, alpha:0.12 });
    q.rect(20, 1.0, 580, 0.6, { fill:T.ac4, alpha:0.12 });
    /* band key, stacked in the clear area under the legend */
    q.ann(28, 1.22, '> 1.0 rad: broken, use multislice (Ch 5)', { color:T.ac4, align:'left' });
    q.ann(28, 1.11, '0.3-1.0 rad: marginal (omitted term 15-50%)', { color:T.ac2, align:'left' });
    q.ann(28, 1.00, '< 0.3 rad: WPOA good (omitted term < 15%)', { color:T.ac3, align:'left' });

    const ds = CX.linspace(20, 600, 160);
    [[100, T.ac5], [200, T.ac3], [300, T.ac]].forEach(e => {
      q.line(ds, CX.map(ds, d => phi(d, e[0])),
             { color:e[1], width: e[0] === v.kv ? 2.6 : 1.3,
               dash: e[0] === v.kv ? null : [5, 4],
               label: e[0] + ' kV' });
    });
    PARTICLES.forEach(pt => {
      const y = phi(pt.d, v.kv);
      if (y > 1.55) return;
      q.points([pt.d], [y], { color:T.tx2, size:3.4 });
      /* always below-right of the marker: the curves rise, so nothing crosses the text */
      q.ann(pt.d, y, '  ' + pt.n, { color:T.tx2, align:'left', dy: 12 });
    });
    q.vline(v.d, { color:T.tx, dash:[5, 4], width:1.6 });
    q.points([v.d], [phi(v.d, v.kv)], { color:T.ac2, size:5 });
    q.legend({ loc:'tl' });

    /* ---------- readout ---------- */
    const phiMax = sg * DV * v.d;
    const phiIce = sg * V0_ICE * tI;
    const dPOA   = 3 * 3 / P.lambda(v.kv * 1e3);   /* phase-object limit t <= d^2/lambda at d = 3 A */
    ctx.readout(
      'at ' + v.kv + ' kV: sigma = <b>' + sci(sg, 3) + ' rad/(V' + '\u00b7' + ANG + ')</b>, ' +
      'dV = <b>' + DV.toFixed(2) + ' V</b> &nbsp;' + '\u00b7' + '&nbsp; peak V_p excess = <b>' +
      (DV * v.d).toFixed(0) + ' V' + '\u00b7' + ANG + '</b><br>' +
      'particle phase shift <b>' + phiMax.toFixed(3) + ' rad</b> ' +
      '<span class="k">(leading omitted wave term relative to first order ~' + (50 * phiMax).toFixed(0) + '%)</span> ' +
      '&nbsp;vs&nbsp; uniform ice phase shift <b>' + phiIce.toFixed(2) +
      ' rad</b> <span class="k">- unobservable</span><br>' +
      '<span class="k">1 rad boundary at t = </span><b>' + (1 / (sg * DV)).toFixed(0) + ' ' + ANG +
      '</b><span class="k">; phase-object (Fresnel) limit at 3 ' + ANG + ' resolution, ' +
      'd^2/lambda = </span><b>' + dPOA.toFixed(0) + ' ' + ANG + '</b>');
  }
});

/* ================================================================== */
/* 2. Mean free paths versus voltage, and the Poisson budget           */
/* ================================================================== */
CX.widget('w04-mfp', {
  title: 'Mean free paths versus accelerating voltage',
  caption: 'Left: elastic (Wentzel model), inelastic (Malis voltage scaling anchored at the ' +
           'course teaching value of 350 nm for ice at 300 kV) and total mean free paths. ' +
           'Everything lengthens with voltage, which is the main case for 300 kV on thick ' +
           'specimens. Right: the Poisson scattering budget at your chosen thickness - ' +
           'unscattered, singly scattered (elastic or inelastic; only the single elastic ' +
           'events carry the linear signal) and multiply scattered. Note that the single-' +
           'scattering fraction peaks when t equals the total mean free path, not at zero ' +
           'thickness. The protein curves are for pure protein; cytoplasm lies between ice ' +
           'and protein.',
  width: 920, height: 400,
  controls: [
    { id:'t',   label:'Specimen thickness t', min:10, max:500, step:5, value:100, unit:'nm' },
    { id:'mat', label:'Material', type:'select', value:'ice',
      options:[['ice', 'vitreous ice'], ['protein', 'protein']] },
    { id:'kv',  label:'Voltage marker', min:60, max:400, step:5, value:300, unit:'kV' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const mat = v.mat;
    const kvs = CX.linspace(60, 400, 120);

    const p = ctx.plot({
      rect:[0, 0, 470, 400], xlim:[60, 400], ylim:[0, 800],
      xlabel:'accelerating voltage (kV)', ylabel:'mean free path (nm)',
      title:'Mean free paths in ' + (mat === 'ice' ? 'vitreous ice' : 'protein'),
      margin:{ l:66, r:16, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => String(Math.round(y)),
    });
    p.line(kvs, CX.map(kvs, k => lamEl(k, mat)),  { color:T.ac,  width:2.2, label:'elastic' });
    p.line(kvs, CX.map(kvs, k => lamIn(k, mat)),  { color:T.ac2, width:2.2, label:'inelastic' });
    p.line(kvs, CX.map(kvs, k => lamTot(k, mat)), { color:T.ac3, width:2.4, label:'total' });
    const other = mat === 'ice' ? 'protein' : 'ice';
    p.line(kvs, CX.map(kvs, k => lamTot(k, other)),
           { color:T.tx3, width:1.3, dash:[4, 3], label:'total, ' + other });
    p.vline(v.kv, { color:T.tx, dash:[5, 4], width:1.5 });
    p.hline(v.t,  { color:T.ac4, dash:[3, 3], width:1.4 });
    p.ann(395, v.t, 'your specimen, t = ' + v.t + ' nm ', { color:T.ac4, align:'right', dy:-11 });
    p.legend({ loc:'tl' });

    /* ---------- right: Poisson budget vs voltage ---------- */
    const q = ctx.plot({
      rect:[470, 0, 450, 400], xlim:[60, 400], ylim:[0, 1.02],
      xlabel:'accelerating voltage (kV)', ylabel:'fraction of incident electrons',
      title:'Scattering budget through ' + v.t + ' nm',
      margin:{ l:66, r:16, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => y.toFixed(2),
    });
    const mbar = CX.map(kvs, k => v.t / lamTot(k, mat));
    const P0 = CX.map(mbar, m => Math.exp(-m));
    const P1 = CX.map(mbar, m => m * Math.exp(-m));
    const zz = CX.map(kvs, () => 0);
    q.fill(kvs, zz, P0, { color:T.ac3, alpha:0.30, label:'unscattered' });
    q.fill(kvs, P0, CX.map(P0, (a, i) => a + P1[i]), { color:T.ac, alpha:0.30, label:'single' });
    q.fill(kvs, CX.map(P0, (a, i) => a + P1[i]), CX.map(kvs, () => 1),
           { color:T.ac4, alpha:0.30, label:'multiple (>=2)' });
    q.vline(v.kv, { color:T.tx, dash:[5, 4], width:1.5 });
    q.legend({ loc:'bl' });

    const m = v.t / lamTot(v.kv, mat);
    const p0 = Math.exp(-m), p1 = m * Math.exp(-m);
    ctx.readout(
      'at <b>' + v.kv + ' kV</b> in ' + (mat === 'ice' ? 'vitreous ice' : 'protein') +
      ': Lambda_el = <b>' + lamEl(v.kv, mat).toFixed(0) + ' nm</b>, Lambda_in = <b>' +
      lamIn(v.kv, mat).toFixed(0) + ' nm</b>, Lambda_total = <b>' +
      lamTot(v.kv, mat).toFixed(0) + ' nm</b> ' +
      '<span class="k">(ratio sigma_in/sigma_el = ' +
      (lamEl(v.kv, mat) / lamIn(v.kv, mat)).toFixed(2) + ')</span><br>' +
      'through ' + v.t + ' nm: mean events <b>' + m.toFixed(3) +
      '</b> &nbsp;' + '\u00b7' + '&nbsp; unscattered <b>' + (100 * p0).toFixed(1) +
      '%</b>, single <b>' + (100 * p1).toFixed(1) + '%</b>, multiple <b>' +
      (100 * (1 - p0 - p1)).toFixed(1) + '%</b><br>' +
      '<span class="k">Beer-Lambert transmitted (zero-loss) fraction </span><b>' +
      (100 * Math.exp(-v.t / lamIn(v.kv, mat))).toFixed(1) + '%</b>');
  }
});

/* ================================================================== */
/* 3. Differential elastic cross section versus angle                  */
/* ================================================================== */
const ELEMS = [
  { Z:1,  n:'H',  ck:'tx3' },
  { Z:6,  n:'C',  ck:'ac'  },
  { Z:7,  n:'N',  ck:'ac3' },
  { Z:8,  n:'O',  ck:'ac2' },
  { Z:16, n:'S',  ck:'ac5' },
];

CX.widget('w04-xsec', {
  title: 'Elastic scattering cross section versus angle for C, N, O and S',
  caption: 'The screened Rutherford (Wentzel) model: a flat plateau below the screening angle, ' +
           'then a theta^-4 tail. Everything to the right of the aperture line is physically ' +
           'removed from the image; the difference in that loss between protein and ice is the ' +
           'aperture part of the amplitude contrast. Electrons scattered inside the aperture ' +
           'interfere with the unscattered beam and give phase contrast. Move the aperture and ' +
           'watch the removed fraction in the readout; raise the voltage and watch the whole ' +
           'distribution compress forward as lambda shrinks. Sulphur scatters most per atom, ' +
           'but it is only about 0.3% of protein atoms, so it adds little to the total.',
  width: 920, height: 420,
  controls: [
    { id:'kv',   label:'Voltage', min:60, max:400, step:5, value:300, unit:'kV' },
    { id:'beta', label:'Objective aperture semi-angle', min:2, max:100, step:1, value:20, unit:'mrad' },
    { id:'h',    label:'Include hydrogen', type:'check', value:false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const els = ELEMS.filter(e => v.h || e.Z > 1);
    const th = CX.linspace(Math.log10(0.1), Math.log10(300), 260);   /* mrad, log */
    const thm = CX.map(th, u => Math.pow(10, u));

    const p = ctx.plot({
      rect:[0, 0, 470, 420], xlim:[0.1, 300], ylim:[1e-5, 1e2], xlog:true, ylog:true,
      xlabel:'scattering angle theta (mrad)',
      ylabel:'d(sigma)/d(Omega)   (' + ANG + '^2 / sr)',
      title:'Screened Rutherford differential cross section',
      margin:{ l:78, r:16, t:28, b:46 },
      xfmt: x => (x >= 1 ? String(Math.round(x)) : x.toFixed(1)),
      yfmt: y => '1e' + Math.round(Math.log10(y)),
    });
    els.forEach(e => {
      const w = wentzel(e.Z, v.kv);
      p.line(thm, CX.map(thm, t => w.dsdo(t * 1e-3)),
             { color:T[e.ck], width:2, label:e.n + ' (Z=' + e.Z + ')' });
    });
    /* screening angle of carbon */
    const wc = wentzel(6, v.kv);
    const th0 = wc.q0 / wc.k0 * 1e3;
    p.vline(th0, { color:T.tx3, dash:[2, 3] });
    p.ann(th0, 3e1, ' screening angle of C', { color:T.tx3, align:'left' });
    p.vline(v.beta, { color:T.ac4, dash:null, width:2 });
    p.ann(v.beta, 2.2e-5, ' aperture', { color:T.ac4, align:'left', box:true });
    p.legend({ loc:'bl' });

    /* ---------- right: cumulative fraction scattered beyond theta ---- */
    const q = ctx.plot({
      rect:[470, 0, 450, 420], xlim:[0.1, 300], ylim:[0, 1.02], xlog:true,
      xlabel:'aperture semi-angle (mrad)',
      ylabel:'fraction of elastic scattering removed',
      title:'What an aperture of this size throws away',
      margin:{ l:72, r:16, t:28, b:46 },
      xfmt: x => (x >= 1 ? String(Math.round(x)) : x.toFixed(1)),
      yfmt: y => y.toFixed(2),
    });
    els.forEach(e => {
      const w = wentzel(e.Z, v.kv);
      q.line(thm, CX.map(thm, t => CX.clamp(w.beyond(t * 1e-3) / w.tot, 0, 1)),
             { color:T[e.ck], width:2, label:e.n });
    });
    q.vline(v.beta, { color:T.ac4, dash:null, width:2 });
    q.legend({ loc:'tr' });

    /* ---------- readout ---------- */
    const b = v.beta * 1e-3;
    const parts = ELEMS.map(e => {
      const w = wentzel(e.Z, v.kv);
      return e.n + ': sigma_el = <b>' + sci(w.tot, 3) + ' ' + ANG + '&sup2;</b>, ' +
             (100 * w.beyond(b) / w.tot).toFixed(0) + '% beyond aperture';
    }).join(' &nbsp;|&nbsp; ');
    /* removal coefficient difference protein - ice, and the resulting w */
    const mu = which => {
      const list = which === 'protein' ? PROT_AT : ICE_AT;
      const n    = which === 'protein' ? N_PROT  : N_ICE;
      let s = 0; list.forEach(a => { s += a[1] * wentzel(a[0], v.kv).beyond(b); });
      return n * s;                                           /* 1/A */
    };
    const muEl = mu('protein') - mu('ice');
    const muIn = 1 / (lamIn(v.kv, 'protein') * 10) - 1 / (lamIn(v.kv, 'ice') * 10);
    const sg = P.sigma(v.kv * 1e3);
    const toAmplitudeRatio = 0.5 / (sg * DV);
    const aEl = muEl * toAmplitudeRatio, aIn = muIn * toAmplitudeRatio;
    const a = aEl + aIn;
    ctx.readout(
      'lambda = <b>' + P.lambda(v.kv * 1e3).toFixed(4) + ' ' + ANG + '</b>, screening angle of C = <b>' +
      th0.toFixed(1) + ' mrad</b><br>' + parts + '<br>' +
      '<span class="k">amplitude / phase ratio: a_elastic = </span><b>' +
      aEl.toFixed(3) + '</b><span class="k">, plus a_inelastic (energy filtered) = </span><b>' +
      aIn.toFixed(3) + '</b><span class="k"> &rarr; normalised w = a / sqrt(1 + a&sup2;) = </span><b>' +
      (a / Math.sqrt(1 + a * a)).toFixed(3) + '</b>');
  }
});

/* ================================================================== */
/* 4. Animated: electrons walking through the specimen                 */
/* ================================================================== */
const NEL = 300;                 /* electrons in one run */
const BETA_AP = 20e-3;           /* objective aperture semi-angle used in the tally, rad */

/* exact sampling of the screened-Rutherford (Wentzel) polar angle:
   sigma(>theta) / sigma_tot = u  inverted for theta.                  */
function sampleWentzel(w, u) {
  const k0 = w.k0, q0 = w.q0;
  const A = 1 / (q0 * q0), B = 1 / (4 * k0 * k0 + q0 * q0);
  const inv = u * (A - B) + B;                    /* = 1/(q^2 + q0^2) */
  const q2 = Math.max(0, 1 / inv - q0 * q0);
  const sArg = CX.clamp(Math.sqrt(q2) / (2 * k0), 0, 1);
  return 2 * Math.asin(sArg);
}
/* one run of NEL electrons through t nm of material; cached on the parameters */
let WALK = null;
function walkRun(kv, mat, t_nm) {
  const key = kv + '|' + mat + '|' + t_nm;
  if (WALK && WALK.key === key) return WALK;
  const Lel = lamEl(kv, mat), Lin = lamIn(kv, mat);
  const Ltot = 1 / (1 / Lel + 1 / Lin);
  const pEl = Ltot / Lel;                         /* chance an event is elastic */
  /* composition-weighted elastic angle sampler: pick an element in proportion
     to its share of the total elastic cross section, then sample its angle   */
  const list = mat === 'protein' ? PROT_AT : ICE_AT;
  const ws = list.map(a => wentzel(a[0], kv));
  const share = [];
  let stot = 0;
  list.forEach((a, i) => { stot += a[1] * ws[i].tot; share.push(stot); });
  const r = CX.rng(13577);
  const tracks = [];
  let nUn = 0, n1el = 0, n1in = 0, nPlu = 0, nOut = 0;
  for (let e = 0; e < NEL; e++) {
    let z = 0, x = 0, phi = 0, nEl = 0, nIn = 0;
    const pts = [0, 0];
    const ev = [];
    for (let guard = 0; guard < 60; guard++) {
      const s = -Ltot * Math.log(1 - r());         /* nm to the next event */
      const dz = s * Math.cos(phi);
      if (z + dz >= t_nm) break;
      x += s * Math.sin(phi); z += dz;
      pts.push(x, z);
      if (r() < pEl) {
        nEl++;
        const pick = r() * stot;
        let wi = 0; while (wi < share.length - 1 && pick > share[wi]) wi++;
        const th = sampleWentzel(ws[wi], 1 - r());
        phi += (r() < 0.5 ? -th : th);
        ev.push(1);
      } else {
        nIn++;                                     /* deflection far below 1 mrad */
        ev.push(0);
      }
    }
    const dzEnd = t_nm - z;
    x += dzEnd * Math.tan(phi); z = t_nm;
    pts.push(x, z);
    const nev = nEl + nIn;
    if (nev === 0) nUn++;
    else if (nev === 1 && nEl === 1) n1el++;
    else if (nev === 1 && nIn === 1) n1in++;
    else nPlu++;
    if (Math.abs(phi) > BETA_AP) nOut++;
    tracks.push({ p: pts, ev: ev, nEl: nEl, nIn: nIn, phi: phi });
  }
  WALK = { key: key, tracks: tracks, Lel: Lel, Lin: Lin, Ltot: Ltot,
           nUn: nUn, n1el: n1el, n1in: n1in, nPlu: nPlu, nOut: nOut };
  return WALK;
}

CX.widget('w04-walk', {
  title: 'Animated: electrons taking their chances in the specimen',
  caption: 'Three hundred electrons are fired one after another into the slab. The distance to ' +
           'the next event is drawn from an exponential with the total mean free path, each ' +
           'event is elastic or inelastic in the ratio of the two cross sections, and the ' +
           'elastic deflection is sampled from the screened-Rutherford (Wentzel) model of ' +
           'section 2 (drawn in one plane for clarity). Watch the fan build up, and watch the ' +
           'four tallies on the right walk onto their Poisson predictions. Push the thickness ' +
           'to 300 nm and the unscattered bar falls while the plural bar takes over; that ' +
           'is the argument for thin lamellae in one picture. Pause and scrub at any time.',
  hint: 'press play',
  width: 920, height: 440,
  controls: [
    { id:'go', label:'Play', type:'play', value:false },
    { id:'n',  label:'Electrons fired', min:0, max:NEL, step:1, value:NEL },
    { id:'thk', label:'Specimen thickness', min:20, max:400, step:10, value:100, unit:'nm' },
    { id:'mat', label:'Material', type:'select', value:'ice',
      options:[['ice','vitreous ice'], ['protein','protein']] },
    { id:'kv', label:'Voltage', min:100, max:400, step:20, value:300, unit:'kV' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const nNow = CXV.timeline(v, ctx, { play:'go', pos:'n', max:NEL, period:16, integer:false });
    const W = walkRun(v.kv, v.mat, v.thk);
    const done = Math.floor(nNow);
    const xr = Math.max(2, 0.045 * v.thk);

    /* ---------------- panel A: the slab ---------------- */
    const A = ctx.plot({
      rect:[0, 0, 548, 440], xlim:[-xr, xr], ylim:[v.thk * 1.10, -v.thk * 0.10],
      xlabel:'lateral displacement (nm)', ylabel:'depth into the specimen (nm)',
      title:'Every electron takes its own walk',
      margin:{ l:62, r:14, t:26, b:46 },
      xfmt: x => x.toFixed(1), yfmt: y => y.toFixed(0),
    });
    A.rect(-xr, 0, 2 * xr, v.thk, { fill:T.ac5, alpha:0.07 });
    A.hline(0, { color:T.tx2, dash:null, width:1.2 });
    A.hline(v.thk, { color:T.tx2, dash:null, width:1.2 });
    A.ann(-xr * 0.97, -v.thk * 0.045, 'beam in', { color:T.tx2, align:'left' });
    A.ann(xr * 0.97, v.thk * 1.055, v.thk + ' nm of ' +
          (v.mat === 'ice' ? 'vitreous ice' : 'protein'), { color:T.tx2, align:'right' });

    const ga = A.ctx;
    ga.save();
    ga.beginPath(); ga.rect(A.x0, A.y1, A.W, A.H); ga.clip();
    const colOf = tr => tr.nEl + tr.nIn === 0 ? T.ac3
                      : tr.nEl + tr.nIn >= 2 ? T.ac4
                      : tr.nEl === 1 ? T.ac : T.ac2;
    const nShow = Math.min(done + 4, NEL);
    for (let i = 0; i < nShow; i++) {
      const tr = W.tracks[i], live = i >= done;
      const frac = live ? CX.clamp(nNow - i, 0, 1) : 1;
      if (frac <= 0) continue;
      const zEnd = frac * v.thk;
      ga.strokeStyle = colOf(tr);
      ga.globalAlpha = live ? 1 : 0.16;
      ga.lineWidth = live ? 1.8 : 0.8;
      ga.beginPath();
      ga.moveTo(A.X(tr.p[0]), A.Y(tr.p[1]));
      let drew = 0;
      for (let k = 1; k * 2 + 1 < tr.p.length; k++) {
        const x1 = tr.p[2 * k], z1 = tr.p[2 * k + 1];
        if (z1 > zEnd) break;
        ga.lineTo(A.X(x1), A.Y(z1)); drew = k;
      }
      /* partial segment up to the current depth */
      const kx = drew, x0 = tr.p[2 * kx], z0 = tr.p[2 * kx + 1];
      const x1f = tr.p[2 * kx + 2], z1f = tr.p[2 * kx + 3];
      if (z1f !== undefined && zEnd < v.thk) {
        const u2 = CX.clamp((zEnd - z0) / Math.max(1e-9, z1f - z0), 0, 1);
        ga.lineTo(A.X(x0 + (x1f - x0) * u2), A.Y(z0 + (z1f - z0) * u2));
      }
      ga.stroke();
      /* event markers */
      for (let k = 1; k * 2 + 1 < tr.p.length - 2; k++) {
        const z1 = tr.p[2 * k + 1];
        if (z1 > zEnd) break;
        ga.fillStyle = tr.ev[k - 1] === 1 ? T.ac : T.ac2;
        ga.globalAlpha = live ? 1 : 0.35;
        ga.beginPath(); ga.arc(A.X(tr.p[2 * k]), A.Y(z1), live ? 3 : 1.6, 0, 6.2832); ga.fill();
      }
    }
    ga.globalAlpha = 1;
    ga.restore();
    A.ann(-xr * 0.97, v.thk * 0.07, 'blue dot = elastic   orange dot = inelastic',
          { color:T.tx3, align:'left' });

    /* ---------------- panel B: the tallies ---------------- */
    const m = v.thk / W.Ltot;
    const pred = [Math.exp(-m), (v.thk / W.Lel) * Math.exp(-m), (v.thk / W.Lin) * Math.exp(-m),
                  1 - Math.exp(-m) * (1 + m)];
    const lab = ['none', '1 elastic', '1 inelastic', '2+'];
    const cols = [T.ac3, T.ac, T.ac2, T.ac4];
    const obs = done > 0 ? [0, 0, 0, 0] : [0, 0, 0, 0];
    for (let i = 0; i < done; i++) {
      const tr = W.tracks[i], nev = tr.nEl + tr.nIn;
      if (nev === 0) obs[0]++;
      else if (nev === 1 && tr.nEl === 1) obs[1]++;
      else if (nev === 1) obs[2]++;
      else obs[3]++;
    }
    const B = ctx.plot({
      rect:[548, 0, 372, 440], xlim:[-0.65, 3.65], ylim:[0, 1.22],
      yticks:[0, 0.2, 0.4, 0.6, 0.8, 1.0],
      ylabel:'fraction of electrons', xlabel:'events suffered on the way through',
      title:'Tally versus the Poisson prediction',
      xticks:[0, 1, 2, 3], xfmt: x => lab[Math.round(x)] || '',
      margin:{ l:58, r:14, t:26, b:60 }, yfmt: y => y.toFixed(1),
    });
    for (let i = 0; i < 4; i++) {
      B.bars([i], [done > 0 ? obs[i] / done : 0], { color:cols[i], width:34 });
      B.ctx.save();
      B.ctx.strokeStyle = T.tx; B.ctx.lineWidth = 2; B.ctx.setLineDash([]);
      B.ctx.beginPath();
      B.ctx.moveTo(B.X(i) - 24, B.Y(pred[i])); B.ctx.lineTo(B.X(i) + 24, B.Y(pred[i]));
      B.ctx.stroke(); B.ctx.restore();
      if (done > 0) {
        B.ann(i, obs[i] / done + 0.035, (100 * obs[i] / done).toFixed(1) + '%',
              { color:cols[i], align:'center' });
      }
    }
    B.ann(3.6, 1.16, 'horizontal line = Poisson prediction', { color:T.tx2, align:'right' });
    B.ann(-0.6, 1.16, done + ' electrons fired', { color:T.tx, align:'left' });

    /* ---------------- readout ---------------- */
    const sd = done > 0 ? Math.sqrt(pred[0] * (1 - pred[0]) / done) : 0;
    ctx.readout(
      'at <b>' + v.kv + ' kV</b> in ' + (v.mat === 'ice' ? 'vitreous ice' : 'protein') +
      ': \u039b_el = <b>' + W.Lel.toFixed(0) + ' nm</b>, \u039b_in = <b>' + W.Lin.toFixed(0) +
      ' nm</b>, \u039b_tot = <b>' + W.Ltot.toFixed(0) + ' nm</b> &nbsp;\u00b7&nbsp; ' +
      'mean events through ' + v.thk + ' nm: <b>' + m.toFixed(3) + '</b><br>' +
      'fired <b>' + done + '</b> electrons: unscattered <b>' +
      (done ? (100 * obs[0] / done).toFixed(1) : '0.0') + '%</b> ' +
      '<span class="k">(predicted ' + (100 * pred[0]).toFixed(1) + ' \u00b1 ' +
      (100 * sd).toFixed(1) + ' %)</span>, one elastic <b>' +
      (done ? (100 * obs[1] / done).toFixed(1) : '0.0') + '%</b>, one inelastic <b>' +
      (done ? (100 * obs[2] / done).toFixed(1) : '0.0') + '%</b>, plural <b>' +
      (done ? (100 * obs[3] / done).toFixed(1) : '0.0') + '%</b><br>' +
      '<span class="k">Of the whole run, ' + (100 * W.nOut / NEL).toFixed(1) +
      ' % left with a net angle beyond a 20 mrad objective aperture and would be stopped by ' +
      'it; the difference in this loss between protein and ice is the aperture part of the ' +
      'amplitude contrast of section 5. Inelastic events are drawn without ' +
      'deflection because their characteristic angle is a few tens of ' +
      'microradians; it is the energy they take, not the direction, that matters.</span>');
  }
});

})();
