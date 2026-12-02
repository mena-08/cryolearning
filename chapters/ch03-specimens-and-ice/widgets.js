/* Chapter 03 widgets - specimens, vitrification and sample geometry */
(function () {
"use strict";
const ANG = '\u00c5';
const MU  = '\u00b5';
/* ASCII-only scientific notation: canvas fonts do not carry superscript digits */
function sci(v, sig) {
  if (!Number.isFinite(v)) return 'n/a';
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e-2 && a < 1e4) return Number(v.toPrecision(sig || 2)).toString();
  const e = Math.floor(Math.log10(a));
  return (v / Math.pow(10, e)).toFixed((sig || 2) - 1) + 'e' + e;
}

/* ================================================================== */
/* 1. Cooling rate vs sample thickness - the vitrification boundary    */
/* ================================================================== */
const RHOC  = 4.2e6;     /* J/(m^3 K)  water */
const ALPHA = 1.3e-7;    /* m^2/s      thermal diffusivity of water */

const COOLANTS = [
  { id:'ethane',  name:'liquid ethane 93 K',          h:2.0e4, Tc:93,  ck:'ac'  },
  { id:'propane', name:'liquid propane 85 K',         h:3.0e4, Tc:85,  ck:'ac3' },
  { id:'slush',   name:'nitrogen slush 63 K',         h:1.5e3, Tc:63,  ck:'ac5' },
  { id:'ln2',     name:'liquid N2 77 K (film boiling)',h:3.0e2, Tc:77, ck:'ac4' },
];

/* mean cooling rate, K/s, for a free film of thickness d (metres) */
function coolRate(d, h, Tc) {
  const tau = RHOC * d / (2 * h) + d * d / (8 * ALPHA);
  return (293 - Tc) / tau;
}
/* thickness in um at which coolRate equals Rc  (monotone decreasing -> bisect) */
function critThickness(h, Tc, Rc) {
  let lo = -4, hi = 4;                       /* log10(d in metres): 0.1 nm .. 10 km */
  for (let i = 0; i < 60; i++) {
    const mid = 0.5 * (lo + hi);
    if (coolRate(Math.pow(10, mid), h, Tc) > Rc) lo = mid; else hi = mid;
  }
  return Math.pow(10, 0.5 * (lo + hi)) * 1e6;
}
/* critical cooling rate of the water itself: a teaching model, 1e6 K/s for pure water at
   1 bar, falling tenfold per 7.5 % glycerol, and 1000-fold lower at 2100 bar */
function critRate(bar, glyc) {
  const base = Math.pow(10, 6 - 0.1333 * glyc);
  return bar > 1000 ? base / 1000 : base;
}

CX.widget('w03-vitrify', {
  title: 'Vitrification boundary: cooling rate versus specimen thickness',
  caption: 'Each sloping line is the mean cooling rate a free film of that thickness achieves ' +
           'in one coolant (two thermal resistances in series: surface film coefficient, then ' +
           'internal conduction - note the slope change from -1 to -2 where the two ' +
           'resistances become equal). The horizontal line is a teaching-model critical cooling ' +
           'rate of the water (1e6 K/s for pure water at 1 bar, the top of the quoted range). ' +
           'Anything above it vitrifies in this model. Push the thickness slider and watch a ' +
           '100 nm film clear the bar by more than an order of magnitude while a 20 um droplet ' +
           'does not; then switch liquid nitrogen on to see the Leidenfrost penalty, or add ' +
           'pressure/glycerol to lower the bar instead of raising the line.',
  width: 920, height: 430,
  controls: [
    { id:'ld',    label:'Specimen thickness', min:-2, max:3, step:0.02, value:-1,
      fmt: x => (Math.pow(10, x) >= 1 ? Math.pow(10, x).toFixed(1) + ' ' + MU + 'm'
                                      : (Math.pow(10, x) * 1000).toFixed(0) + ' nm') },
    { id:'glyc',  label:'Cryoprotectant (% glycerol)', min:0, max:30, step:1, value:0, unit:'%' },
    { id:'press', label:'Pressure', type:'select', value:1,
      options:[[1, '1 bar (plunge freezing)'], [2100, '2100 bar (high-pressure freezing)']] },
    { id:'ln2',   label:'Show liquid-nitrogen curves', type:'check', value:true },
  ],
  draw(g, v, ctx) {
    const T  = CX.theme();
    const d_um = Math.pow(10, v.ld);
    const Rc = critRate(v.press, v.glyc);

    const p = ctx.plot({
      rect:[0, 0, 920, 430],
      xlim:[1e-2, 1e3], ylim:[1e2, 1e9], xlog:true, ylog:true,
      xlabel:'specimen thickness d (' + MU + 'm)',
      ylabel:'mean cooling rate R (K/s)',
      title:'Can this specimen be vitrified?',
      margin:{ l:72, r:168, t:28, b:46 },
      xfmt: x => (x >= 1 ? String(Math.round(x)) : (x >= 0.1 ? x.toFixed(1) : x.toFixed(2))),
      yfmt: y => '1e' + Math.round(Math.log10(y)),
    });

    /* vitrified / crystalline shading */
    p.rect(1e-2, Rc, 1e3, 1e9, { fill:T.ac3, alpha:0.08 });
    p.rect(1e-2, 1e2, 1e3, Rc - 1e2, { fill:T.ac4, alpha:0.08 });

    const xs = CX.linspace(-2, 3, 220);
    const dm = CX.map(xs, u => Math.pow(10, u) * 1e-6);
    const xum = CX.map(xs, u => Math.pow(10, u));

    COOLANTS.forEach(c => {
      if (!v.ln2 && (c.id === 'ln2' || c.id === 'slush')) return;
      p.line(xum, CX.map(dm, d => coolRate(d, c.h, c.Tc)), { color:T[c.ck], width:2, label:c.name });
    });

    /* pure-conduction ceiling: no coolant can beat this */
    p.line(xum, CX.map(dm, d => 8 * ALPHA * 200 / (d * d)),
           { color:T.tx3, width:1.2, dash:[3,3], label:'conduction ceiling' });

    p.hline(Rc, { color:T.ac2, dash:null, width:2 });
    p.ann(40, Rc * 1.7, 'critical cooling rate  R_c = ' + sci(Rc, 2) + ' K/s',
          { color:T.ac2, align:'left', box:true });
    p.ann(40, Rc / 2.4, 'below this line the water crystallises',
          { color:T.ac4, align:'left', box:true });

    /* current thickness marker */
    p.vline(d_um, { color:T.tx, dash:[5,4], width:1.6 });
    const cur = COOLANTS[0];
    const Rnow = coolRate(d_um * 1e-6, cur.h, cur.Tc);
    p.points([d_um], [Math.min(Math.max(Rnow, 1.1e2), 9e8)], { color:T.tx, size:4.5 });

    p.legend({ loc:'bl' });

    /* readout */
    const rows = COOLANTS.map(c => {
      const R = coolRate(d_um * 1e-6, c.h, c.Tc);
      const dc = critThickness(c.h, c.Tc, Rc);
      const ok = R >= Rc;
      return c.name.split(' ').slice(0, 2).join(' ') +
             ': R = <b>' + CX.fmtSI(R, 2) + '</b> K/s ' +
             (ok ? '<span style="color:' + T.ac3 + '">vitrifies</span>'
                 : '<span style="color:' + T.ac4 + '">crystallises</span>') +
             ' <span class="k">(limit ' + (dc >= 1 ? dc.toFixed(1) + ' ' + MU + 'm'
                                                   : (dc * 1000).toFixed(0) + ' nm') + ')</span>';
    });
    const dtxt = d_um >= 1 ? d_um.toFixed(2) + ' ' + MU + 'm' : (d_um * 1000).toFixed(0) + ' nm';
    ctx.readout(
      'thickness <b>' + dtxt + '</b> &nbsp;' + '\u00b7' + '&nbsp; R_c = <b>' + CX.fmtSI(Rc, 2) +
      ' K/s</b> at ' + v.press + ' bar with ' + v.glyc + '% glycerol<br>' +
      rows.join('<br>'));
  }
});

/* ================================================================== */
/* 2. Ice thickness, transmitted fraction and the log-ratio measurement*/
/* ================================================================== */
/* inelastic and elastic mean free paths in vitreous ice, nm: Chapter 4 Table 4.2
   (elastic from the Wentzel model; inelastic Malis-scaled teaching values, 350 nm at 300 kV) */
const MFP = { 100: { in:208, el:287 }, 200: { in:298, el:461 }, 300: { in:350, el:575 } };

CX.widget('w03-ice', {
  title: 'Ice thickness from the energy-filtered log ratio',
  caption: 'Left: the zero-loss fraction I0/It = exp(-t/Lambda_in). The dashed construction ' +
           'shows the measurement run backwards - you record the ratio, you read off the ' +
           'thickness. Right: the Poisson scattering budget through that ice, which is what ' +
           'actually limits you. Slide the thickness and watch the multiply-scattered ' +
           'fraction (the part no single-scattering reconstruction can model) grow past 20% ' +
           'at 200 nm. Change Lambda_in (Rice et al. measured apparent values of 395 nm with ' +
           'a 15 eV slit and 435 nm with a 20 eV slit) to see how much of a quoted thickness is ' +
           'convention.',
  width: 920, height: 400,
  controls: [
    { id:'t',   label:'Ice thickness t', min:10, max:500, step:2, value:100, unit:'nm' },
    { id:'kv',  label:'Voltage', type:'select', value:300,
      options:[[100, '100 kV'], [200, '200 kV'], [300, '300 kV']] },
    { id:'lam', label:'Lambda_in used (300 kV)', min:300, max:450, step:5, value:350, unit:'nm' },
    { id:'filt',label:'Energy filter in', type:'check', value:true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const base = MFP[v.kv] || MFP[300];
    const scale = v.lam / 350;                 /* rescales the inelastic path only */
    const Lin = base.in * scale, Lel = base.el;
    const Ltot = 1 / (1 / Lin + 1 / Lel);
    const t = v.t;

    /* ---------------- left panel: zero-loss ratio vs thickness ------- */
    const p = ctx.plot({
      rect:[0, 0, 500, 400], xlim:[0, 500], ylim:[0, 1.02],
      xlabel:'ice thickness t (nm)', ylabel:'transmitted fraction',
      title:'Beer-Lambert attenuation in vitreous ice',
      margin:{ l:62, r:14, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => y.toFixed(2),
    });
    const ts = CX.linspace(0, 500, 300);
    const KVCOL = { 100: T.ac5, 200: T.ac3, 300: T.ac };
    const KVDASH = { 100: [2, 3], 200: [7, 4], 300: [12, 5] };
    [100, 200, 300].forEach(kv => {
      const L = MFP[kv].in * scale;
      const on = (kv === v.kv);
      p.line(ts, CX.map(ts, x => Math.exp(-x / L)),
             { color: KVCOL[kv], width: on ? 2.6 : 1.3, alpha: on ? 1 : 0.65,
               dash: on ? null : KVDASH[kv],
               label: kv + ' kV zero-loss' + (on ? '  (selected)' : '') });
    });
    p.line(ts, CX.map(ts, x => Math.exp(-x / Ltot)),
           { color:T.ac4, width:1.8, dash:[6, 4], label:'unscattered (any kind)' });

    const ratio = Math.exp(-t / Lin);
    /* measurement construction: horizontal from the axis, vertical down to t */
    p.hline(ratio, { color:T.ac2, dash:[4, 3], width:1.4 });
    p.vline(t,     { color:T.ac2, dash:[4, 3], width:1.4 });
    p.points([t], [ratio], { color:T.ac2, size:5 });
    p.ann(t, ratio, '  I0/It = ' + ratio.toFixed(3), { color:T.ac2, align:'left', box:true, dy:-12 });
    p.ann(t, 0.05, '  t = ' + t.toFixed(0) + ' nm', { color:T.ac2, align:'left', box:true });
    p.legend({ loc:'tr' });

    /* ---------------- right panel: Poisson scattering budget --------- */
    const q = ctx.plot({
      rect:[500, 0, 420, 400], xlim:[0, 500], ylim:[0, 1.02],
      xlabel:'ice thickness t (nm)', ylabel:'fraction of incident electrons',
      title:'Scattering budget at ' + v.kv + ' kV',
      margin:{ l:62, r:14, t:28, b:46 },
      xfmt: x => String(Math.round(x)), yfmt: y => y.toFixed(2),
    });
    const n = CX.map(ts, x => x / Ltot);
    const P0 = CX.map(n, u => Math.exp(-u));
    const P1 = CX.map(n, u => u * Math.exp(-u));
    const P2 = CX.map(n, (u, i) => 1 - P0[i] - P1[i]);
    const z  = CX.map(ts, () => 0);
    q.fill(ts, z, P0, { color:T.ac3, alpha:0.30, label:'unscattered' });
    q.fill(ts, P0, CX.map(P0, (a, i) => a + P1[i]), { color:T.ac, alpha:0.30, label:'single' });
    q.fill(ts, CX.map(P0, (a, i) => a + P1[i]), CX.map(ts, () => 1),
           { color:T.ac4, alpha:0.30, label:'multiple (>=2)' });
    q.vline(t, { color:T.tx, dash:[5, 4], width:1.6 });
    q.legend({ loc:'bl' });

    /* ---------------- readout ---------------- */
    const u = t / Ltot;
    const p0 = Math.exp(-u), p1 = u * Math.exp(-u), p2 = 1 - p0 - p1;
    const snr = v.filt ? Math.exp(-(t - 30) / (2 * Lin)) : Math.exp(-(t - 30) / Lin);
    ctx.readout(
      'at ' + v.kv + ' kV: Lambda_in = <b>' + Lin.toFixed(0) + ' nm</b>, Lambda_el = <b>' +
      Lel.toFixed(0) + ' nm</b>, Lambda_total = <b>' + Ltot.toFixed(0) + ' nm</b><br>' +
      't = ' + t.toFixed(0) + ' nm &nbsp;' + '\u00b7' + '&nbsp; zero-loss fraction <b>' +
      (100 * Math.exp(-t / Lin)).toFixed(1) + '%</b> &nbsp;' + '\u00b7' + '&nbsp; unscattered <b>' +
      (100 * p0).toFixed(1) + '%</b>, single <b>' + (100 * p1).toFixed(1) +
      '%</b>, multiple <b>' + (100 * p2).toFixed(1) + '%</b><br>' +
      '<span class="k">SNR relative to 30 nm ice, ' + (v.filt ? 'filtered' : 'unfiltered') +
      ': </span><b>' + snr.toFixed(2) + '</b>' +
      '<span class="k"> &nbsp;(filtered: exp(-dt/2L); unfiltered the background dilutes contrast, ' +
      'exp(-dt/L))</span>');
  }
});

/* ================================================================== */
/* 3. Diffusion to the air-water interface versus blot time            */
/* ================================================================== */
const KB = 1.380649e-23;

const DEVICES = [
  { t:1.0,   name:'Vitrobot blot, 1 s' },
  { t:3.0,   name:'Vitrobot blot, 3 s' },
  { t:0.1,   name:'self-wicking, 100 ms' },
  { t:0.054, name:'Spotiton fastest, 54 ms' },
  { t:0.005, name:'5 ms, hypothetical' },
];

function Rh_nm(M_kDa) { return 0.066 * Math.pow(M_kDa * 1000, 1 / 3) * 1.4; }  /* hydrated, mild asphericity */
function Dcoef(Rh, Tk, eta) { return KB * Tk / (6 * Math.PI * eta * Rh * 1e-9); } /* m^2/s */
function mfpt(h_nm, D) { return (h_nm * 1e-9) * (h_nm * 1e-9) / (12 * D); }       /* s */

CX.widget('w03-awi', {
  title: 'Diffusion to the air-water interface versus blot time',
  caption: 'The mean first-passage time to an interface is h^2/12D, derived in the box above. ' +
           'Left: that time against ice thickness, for your particle and three reference ones. ' +
           'Right: the same number laid against the plunge times real devices achieve - note ' +
           'that the encounter time is microseconds and every real device is about three ' +
           'decades or more to the right of it. Make the ice thinner and the gap gets worse, ' +
           'because the time scales as h-squared. Use the sticking-probability readout to see ' +
           'what fraction of particles would stay free of the interface in this model ' +
           '(R_h = 1.4 x 0.066 M^(1/3) nm).',
  width: 920, height: 410,
  controls: [
    { id:'lm',  label:'Particle mass', min:1, max:3.7, step:0.02, value:2.18, unit:'kDa',
      fmt: x => Math.round(Math.pow(10, x)) },
    { id:'h',   label:'Ice thickness h', min:20, max:250, step:2, value:100, unit:'nm' },
    { id:'tk',  label:'Temperature', min:277, max:310, step:1, value:293, unit:'K' },
    { id:'ps',  label:'log10 sticking probability', min:-7, max:0, step:0.1, value:-4,
      fmt: x => Math.pow(10, x).toExponential(1) },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const M = Math.pow(10, v.lm);                   /* kDa */
    const eta = 1.0e-3 * Math.exp(1800 * (1 / v.tk - 1 / 293));  /* crude Arrhenius water viscosity */
    const Rh = Rh_nm(M);
    const D  = Dcoef(Rh, v.tk, eta);
    const Tm = mfpt(v.h, D);

    /* ---------- left: MFPT vs ice thickness ---------- */
    const p = ctx.plot({
      rect:[0, 0, 470, 410], xlim:[20, 250], ylim:[1e-6, 1e-3], ylog:true,
      xlabel:'ice thickness h (nm)', ylabel:'mean time to reach an interface (s)',
      title:'Encounter time  <T> = h^2 / 12D',
      margin:{ l:76, r:16, t:28, b:46 },
      xfmt: x => String(Math.round(x)),
      yfmt: y => (y * 1e6 >= 1 ? (y * 1e6).toFixed(0) + ' ' + MU + 's' : (y * 1e9).toFixed(0) + ' ns'),
    });
    const hs = CX.linspace(20, 250, 200);
    const refs = [[20, 'lysozyme 14 kDa', T.tx3], [1000, '1 MDa complex', T.ac5],
                  [3300, 'ribosome 3.3 MDa', T.ac3]];
    refs.forEach(r => {
      const Dr = Dcoef(Rh_nm(r[0]), v.tk, eta);
      p.line(hs, CX.map(hs, x => mfpt(x, Dr)), { color:r[2], width:1.2, dash:[4, 3], label:r[1] });
    });
    p.line(hs, CX.map(hs, x => mfpt(x, D)),
           { color:T.ac, width:2.4, label:'your particle, ' + (M >= 1000 ? (M / 1000).toFixed(1) + ' MDa'
                                                                        : M.toFixed(0) + ' kDa') });
    p.vline(v.h, { color:T.tx, dash:[5, 4], width:1.5 });
    p.points([v.h], [Tm], { color:T.ac2, size:5 });
    p.legend({ loc:'tl' });

    /* ---------- right: timescale ladder ---------- */
    const q = ctx.plot({
      rect:[470, 0, 450, 410], xlim:[1e-6, 1e1], xlog:true, ylim:[-0.7, DEVICES.length + 0.5],
      xlabel:'time available (s)   -   log scale', yticks:[], grid:false,
      title:'How many chances does the interface get?',
      margin:{ l:22, r:22, t:28, b:46 },
      xfmt: x => { const e = Math.round(Math.log10(x)); return e === 0 ? '1' : '1e' + e; },
    });
    const x0 = 1.02e-6;
    q.vline(Tm, { color:T.ac2, dash:null, width:2 });
    q.ann(Tm, DEVICES.length + 0.2, ' <T> = ' + (Tm * 1e6).toFixed(1) + ' ' + MU + 's',
          { color:T.ac2, align:'left', box:true });
    DEVICES.forEach((dv, i) => {
      const y = DEVICES.length - 1 - i;
      q.rect(x0, y - 0.3, dv.t - x0, 0.6, { fill:T.ac, alpha:0.22 });
      q.rect(x0, y - 0.3, dv.t - x0, 0.6, { color:T.ac, width:1 });
      q.ann(x0, y, '  ' + dv.name, { color:T.tx, align:'left', font:'11px ui-sans-serif,system-ui,sans-serif' });
      const inside = dv.t >= 0.09;
      q.ann(dv.t, y, inside ? sci(dv.t / Tm, 2) + ' encounters  '
                            : '  ' + sci(dv.t / Tm, 2) + ' encounters',
            { color:T.ac2, align: inside ? 'right' : 'left',
              font:'11px ui-sans-serif,system-ui,sans-serif' });
    });
    q.ann(x0, -0.55, '  shaded bar length = time the interface has to capture the particle',
          { color:T.tx3, align:'left', font:'10.5px ui-sans-serif,system-ui,sans-serif' });

    /* ---------- readout ---------- */
    const ps = Math.pow(10, v.ps);
    const surv = t2 => Math.exp(-ps * t2 / Tm);
    ctx.readout(
      'M = <b>' + (M >= 1000 ? (M / 1000).toFixed(2) + ' MDa' : M.toFixed(0) + ' kDa') +
      '</b>, R_h = <b>' + Rh.toFixed(1) + ' nm</b>, eta = <b>' + (eta * 1e3).toFixed(2) +
      ' mPa s</b>, D = <b>' + (D * 1e12).toFixed(1) + ' ' + MU + 'm^2/s</b><br>' +
      '&lt;T&gt; in ' + v.h.toFixed(0) + ' nm ice = <b>' + (Tm * 1e6).toFixed(1) + ' ' + MU +
      's</b> &nbsp;' + '\u00b7' + '&nbsp; encounters in a 1 s blot <b>' +
      CX.fmtSI(1 / Tm, 3) + '</b>, in 100 ms <b>' + CX.fmtSI(0.1 / Tm, 3) + '</b><br>' +
      '<span class="k">with sticking probability ' + ps.toExponential(1) +
      ' per encounter, the surviving free fraction is </span><b>' +
      (100 * surv(1.0)).toFixed(1) + '%</b><span class="k"> after a 1 s blot and </span><b>' +
      (100 * surv(0.1)).toFixed(1) + '%</b><span class="k"> after 100 ms</span>');
  }
});

/* ================================================================== */
/* 4. Animated: the plunge-freeze cycle and its cooling trajectory     */
/* ================================================================== */
const T_ROOM = 293, T_MELT = 273, T_GLASS = 136;   /* K */
const BLOT_FROM = 3.0;                             /* film thickness before blotting, um */

/* stage boundaries of the animation, as a fraction of the cycle */
const ST = { apply: 0.10, blot: 0.26, relax: 0.34, plunge: 0.44 };

function hexLerp(a, b, t) {
  const pa = /^#([0-9a-f]{6})$/i.exec(a || ''), pb = /^#([0-9a-f]{6})$/i.exec(b || '');
  if (!pa || !pb) return b || a || '#888888';
  const A = parseInt(pa[1], 16), B = parseInt(pb[1], 16);
  const r = Math.round(((A >> 16) & 255) + t * (((B >> 16) & 255) - ((A >> 16) & 255)));
  const g2 = Math.round(((A >> 8) & 255) + t * (((B >> 8) & 255) - ((A >> 8) & 255)));
  const b2 = Math.round((A & 255) + t * ((B & 255) - (A & 255)));
  return 'rgb(' + r + ',' + g2 + ',' + b2 + ')';
}
/* time constant of the lumped cooling model used by the widget above */
function tauCool(d_m, h) { return RHOC * d_m / (2 * h) + d_m * d_m / (8 * ALPHA); }

CX.widget('w03-plunge', {
  title: 'Animated: blot, plunge, and the race past 136 K',
  caption: 'Press play to run one plunge-freezing cycle: apply, blot the film down to the ' +
           'thickness you set, let it relax, plunge, and cool. The right panel is the cooling ' +
           'trajectory of the same lumped model the widget above uses, on a logarithmic time ' +
           'axis because a 100 nm film and a 10 micrometre droplet cool about two decades ' +
           'apart. What to watch: the trajectory has to cross the shaded band between the ' +
           'melting point and the glass transition faster than the critical rate (a teaching ' +
           'value, as in the widget above), which is the dashed line. Thin films clear it and ' +
           'the water solidifies as a glass; drag the thickness up towards a droplet, or switch ' +
           'the coolant to nitrogen, and the trajectory falls behind the dashed line and the ' +
           'bottom strip turns into a crystal lattice. Pause anywhere and scrub.',
  hint: 'press play',
  width: 920, height: 442,
  controls: [
    { id:'go',  label:'Play', type:'play', value:false },
    { id:'ph',  label:'Cycle position', min:0, max:100, step:1, value:100, unit:'%' },
    { id:'ld',  label:'Blotted film thickness', min:-2, max:1.2, step:0.02, value:-1,
      fmt: x => (Math.pow(10, x) >= 1 ? Math.pow(10, x).toFixed(2) + ' ' + MU + 'm'
                                      : (Math.pow(10, x) * 1000).toFixed(0) + ' nm') },
    { id:'cool', label:'Coolant', type:'select', value:'ethane',
      options:[['ethane','liquid ethane 93 K'], ['propane','liquid propane 85 K'],
               ['slush','nitrogen slush 63 K'], ['ln2','liquid N2 77 K (film boiling)']] },
    { id:'glyc', label:'Cryoprotectant (% glycerol)', min:0, max:30, step:1, value:0, unit:'%' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const u = CXV.timeline(v, ctx, { play:'go', pos:'ph', max:100, period:9, integer:false }) / 100;
    const C = COOLANTS.filter(c => c.id === v.cool)[0] || COOLANTS[0];
    const d_um = Math.pow(10, v.ld), d_m = d_um * 1e-6;
    const Rc = critRate(1, v.glyc);
    const tau = tauCool(d_m, C.h);
    const Rmean = (T_ROOM - C.Tc) / tau;
    const vitrifies = Rmean >= Rc;

    /* film thickness during the cycle, um */
    const blotU = CX.clamp((u - ST.apply) / (ST.blot - ST.apply), 0, 1);
    const dNow = Math.pow(10, Math.log10(BLOT_FROM) +
                 (Math.log10(d_um) - Math.log10(BLOT_FROM)) * CXV.ease(blotU));

    /* time since immersion and the temperature now */
    const tLo = 1e-8, tHi = 1e1;
    const coolU = CX.clamp((u - ST.plunge) / (1 - ST.plunge), 0, 1);
    const tNow = u <= ST.plunge ? 0 : tLo * Math.pow(tHi / tLo, coolU);
    const Tnow = u <= ST.plunge ? T_ROOM : C.Tc + (T_ROOM - C.Tc) * Math.exp(-tNow / tau);
    const warm = CX.clamp((Tnow - C.Tc) / (T_ROOM - C.Tc), 0, 1);
    const colNow = hexLerp(T.ac, T.ac2, warm);

    /* ================= panel A: the instrument ================= */
    const A = ctx.plot({
      rect:[0, 0, 300, 442], xlim:[0, 1], ylim:[1, 0], grid:false,
      xticks:[], yticks:[], margin:{ l:8, r:8, t:26, b:8 },
      title:'Plunge freezer',
    });
    const a = A.ctx;
    a.save();
    a.beginPath(); a.rect(A.x0, A.y1, A.W, A.H); a.clip();
    /* environmental chamber */
    a.strokeStyle = T.line; a.lineWidth = 1.2; a.setLineDash([5, 4]);
    a.strokeRect(A.X(0.06), A.Y(0.03), A.X(0.94) - A.X(0.06), A.Y(0.63) - A.Y(0.03));
    a.setLineDash([]);
    a.fillStyle = T.tx3; a.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    a.textAlign = 'left'; a.textBaseline = 'top';
    a.fillText('chamber  100 % RH, 22 \u00b0C', A.X(0.08), A.Y(0.045));
    /* cryogen cup inside its nitrogen jacket */
    a.fillStyle = T.pane; a.strokeStyle = T.line; a.lineWidth = 1.2;
    a.beginPath(); a.rect(A.X(0.13), A.Y(0.72), A.X(0.87) - A.X(0.13), A.Y(0.99) - A.Y(0.72));
    a.fill(); a.stroke();
    a.fillStyle = hexLerp(T.ac, T.bg, 0.55);
    a.fillRect(A.X(0.34), A.Y(0.755), A.X(0.66) - A.X(0.34), A.Y(0.925) - A.Y(0.755));
    a.strokeStyle = T[C.ck]; a.lineWidth = 1.6;
    a.strokeRect(A.X(0.34), A.Y(0.755), A.X(0.66) - A.X(0.34), A.Y(0.925) - A.Y(0.755));
    a.fillStyle = T.tx3; a.textAlign = 'left';
    a.fillText('liquid nitrogen bath', A.X(0.15), A.Y(0.725));

    /* grid position: parked, then free fall into the cryogen */
    const fall = CX.clamp((u - ST.relax) / (ST.plunge - ST.relax), 0, 1);
    const yg = 0.33 + (0.84 - 0.33) * fall * fall;
    /* tweezers */
    a.strokeStyle = T.tx2; a.lineWidth = 3;
    a.beginPath();
    a.moveTo(A.X(0.5), A.Y(yg - 0.30)); a.lineTo(A.X(0.5), A.Y(yg - 0.035));
    a.stroke();
    a.lineWidth = 2.4;
    a.beginPath();
    a.moveTo(A.X(0.44), A.Y(yg - 0.075)); a.lineTo(A.X(0.5), A.Y(yg - 0.02));
    a.moveTo(A.X(0.56), A.Y(yg - 0.075)); a.lineTo(A.X(0.5), A.Y(yg - 0.02));
    a.stroke();
    /* the grid itself, coloured by temperature */
    const gw = 0.30, hFilm = 0.004 + 0.052 * CX.clamp((Math.log10(dNow) + 2) / 2.7, 0, 1);
    a.fillStyle = colNow;
    a.fillRect(A.X(0.5 - gw / 2), A.Y(yg) - 2, A.X(0.5 + gw / 2) - A.X(0.5 - gw / 2), 4);
    /* the aqueous film on the grid */
    a.fillStyle = hexLerp(T.ac, T.bg, 0.25);
    a.globalAlpha = u > ST.plunge ? 0.85 : 0.55;
    a.beginPath();
    a.ellipse(A.X(0.5), A.Y(yg), (A.X(0.5 + gw / 2) - A.X(0.5 - gw / 2)) / 2,
              Math.max(2.5, Math.abs(A.Y(hFilm) - A.Y(0))), 0, 0, 6.2832);
    a.fill(); a.globalAlpha = 1;
    /* filter paper closing in during the blot */
    const bl = (u > ST.apply && u < ST.relax)
      ? CXV.ease(CX.clamp((u - ST.apply) / (ST.blot - ST.apply), 0, 1)) *
        (1 - CX.clamp((u - ST.blot) / (ST.relax - ST.blot), 0, 1))
      : 0;
    if (bl > 0.01) {
      a.fillStyle = T.ac5; a.globalAlpha = 0.45;
      const reach = 0.18 + 0.15 * bl;
      a.fillRect(A.X(0.02), A.Y(yg - 0.045), A.X(reach) - A.X(0.02), A.Y(yg + 0.045) - A.Y(yg - 0.045));
      a.fillRect(A.X(1 - reach), A.Y(yg - 0.045), A.X(0.98) - A.X(1 - reach),
                 A.Y(yg + 0.045) - A.Y(yg - 0.045));
      a.globalAlpha = 1;
    }
    a.restore();
    /* stage caption */
    const stage = u < ST.apply ? '1. apply 3 \u00b5L of sample'
                : u < ST.blot  ? '2. blot: the film thins to ' + (dNow >= 1 ? dNow.toFixed(2) + ' \u00b5m'
                                                                            : (dNow * 1000).toFixed(0) + ' nm')
                : u < ST.relax ? '3. paper retracts, film relaxes'
                : u < ST.plunge ? '4. plunge at about 1 m/s'
                : '5. cooling: ' + Tnow.toFixed(0) + ' K';
    A.ann(0.5, 0.665, stage, { color:T.tx, align:'center', box:true });
    A.ann(0.5, 0.60, 'film ' + (dNow >= 1 ? dNow.toFixed(2) + ' \u00b5m'
                                          : (dNow * 1000).toFixed(0) + ' nm'),
          { color:T.ac, align:'center', box:true });
    A.ann(0.5, 0.955, C.name, { color:T[C.ck], align:'center', box:true });

    /* ================= panel B: the cooling trajectory ================= */
    const B = ctx.plot({
      rect:[300, 0, 620, 330], xlim:[tLo, tHi], xlog:true, ylim:[55, 305],
      xlabel:'time since the grid hit the cryogen (s)   -   log scale',
      ylabel:'temperature (K)',
      title:'Cooling trajectory against the vitrification limit',
      margin:{ l:62, r:16, t:26, b:46 },
      xfmt: x => { const e = Math.round(Math.log10(x));
                   return e === 0 ? '1 s' : e === 1 ? '10 s' : e === -3 ? '1 ms'
                        : e === -6 ? '1 ' + MU + 's' : '1e' + e; },
      yfmt: y => String(Math.round(y)),
    });
    B.rect(tLo, T_GLASS, tHi - tLo, T_MELT - T_GLASS, { fill:T.ac4, alpha:0.10 });
    B.hline(T_MELT, { color:T.tx3, dash:[3, 4] });
    B.hline(T_GLASS, { color:T.ac2, dash:null, width:1.6 });
    B.ann(tLo * 1.4, T_MELT + 5, '273 K  melting point', { color:T.tx3, align:'left' });
    B.ann(tLo * 1.4, T_GLASS + 5, '136 K  glass transition', { color:T.ac2, align:'left' });
    B.ann(tLo * 1.4, 0.5 * (T_MELT + T_GLASS), 'ice I can nucleate in here',
          { color:T.ac4, align:'left' });
    /* the slowest trajectory that still vitrifies */
    const tg = CX.linspace(-8, 1, 260);
    const ts = CX.map(tg, e => Math.pow(10, e));
    B.line(ts, CX.map(ts, t2 => Math.max(55, T_ROOM - Rc * t2)),
           { color:T.ac4, width:1.8, dash:[6, 4], label:'critical rate R_c = ' + sci(Rc, 2) + ' K/s' });
    /* the trajectory of this specimen, traced as far as the animation has run */
    const full = CX.map(ts, t2 => C.Tc + (T_ROOM - C.Tc) * Math.exp(-t2 / tau));
    B.line(ts, full, { color:T.tx2, width:1.4, dash:[3, 4], label:'this specimen, whole run' });
    if (tNow > 0) {
      const nsh = [], Tsh = [];
      for (let i = 0; i < ts.length; i++) {
        if (ts[i] <= tNow) { nsh.push(ts[i]); Tsh.push(full[i]); }
      }
      nsh.push(tNow); Tsh.push(Tnow);
      B.line(nsh, Tsh, { color: vitrifies ? T.ac3 : T.ac4, width:2.8, label:'reached so far' });
      B.points([tNow], [Tnow], { color:colNow, size:5.5 });
    } else {
      B.points([tLo], [T_ROOM], { color:colNow, size:5.5 });
    }
    /* crossings of the danger band */
    const tMelt = tau * Math.log((T_ROOM - C.Tc) / (T_MELT - C.Tc));
    const tGl = (T_GLASS > C.Tc) ? tau * Math.log((T_ROOM - C.Tc) / (T_GLASS - C.Tc)) : NaN;
    if (Number.isFinite(tGl) && tGl > tLo && tGl < tHi) {
      B.vline(tGl, { color:T.tx2, dash:[2, 3] });
      B.ann(tGl, 162, ' crosses the band in ' + sci((tGl - tMelt) * 1e6, 2) + ' ' + MU + 's',
            { color:T.tx2, align: tGl > 1e-3 ? 'right' : 'left', box:true });
    }
    B.legend({ loc:'bl' });

    /* ================= panel C: what the water ends up as ============= */
    const Cp = ctx.plot({
      rect:[300, 330, 620, 112], xlim:[0, 1], ylim:[0, 1], grid:false,
      xticks:[], yticks:[], margin:{ l:8, r:8, t:22, b:8 },
      title:'The water, once it is below 136 K',
    });
    const cc = Cp.ctx;
    const done = u > 0.995 || (Number.isFinite(tGl) && tNow >= tGl);
    const frozen = done ? 1 : 0;
    cc.save();
    cc.beginPath(); cc.rect(Cp.x0, Cp.y1, Cp.W, Cp.H); cc.clip();
    const rr = CX.rng(4242);
    const NW = 150;
    for (let i = 0; i < NW; i++) {
      let px, py;
      if (vitrifies || !frozen) {
        px = rr(); py = rr();
      } else {
        const col = i % 25, row = Math.floor(i / 25);
        px = (col + (row % 2) * 0.5) / 25 + 0.02 + 0.006 * (rr() - 0.5);
        py = (row + 0.5) / 6 + 0.012 * (rr() - 0.5);
      }
      cc.fillStyle = frozen ? (vitrifies ? T.ac3 : T.ac4) : T.ac;
      cc.globalAlpha = frozen ? 0.85 : 0.35;
      cc.beginPath(); cc.arc(Cp.X(px), Cp.Y(py), 2.6, 0, 6.2832); cc.fill();
    }
    cc.globalAlpha = 1;
    cc.restore();
    const verdict = !frozen ? 'still above 136 K'
                  : vitrifies ? 'VITREOUS  -  the liquid disorder is simply frozen in'
                              : 'CRYSTALLINE  -  ice crystals, and your specimen is ruined';
    Cp.ann(0.5, 0.5, verdict,
           { color: !frozen ? T.tx2 : vitrifies ? T.ac3 : T.ac4, align:'center', box:true });

    /* ================= readout ================= */
    const dc = critThickness(C.h, C.Tc, Rc);
    ctx.readout(
      'film <b>' + (d_um >= 1 ? d_um.toFixed(2) + ' ' + MU + 'm' : (d_um * 1000).toFixed(0) + ' nm') +
      '</b> in ' + C.name + ' &nbsp;\u00b7&nbsp; time constant \u03c4 = \u03c1c\u00b7d/2h + ' +
      'd\u00b2/8\u03b1 = <b>' + sci(tau * 1e6, 3) + ' ' + MU + 's</b> &nbsp;\u00b7&nbsp; ' +
      'mean rate <b>' + CX.fmtSI(Rmean, 3) + ' K/s</b> versus R_c = <b>' + CX.fmtSI(Rc, 2) +
      ' K/s</b> \u2192 <b style="color:' + (vitrifies ? T.ac3 : T.ac4) + '">' +
      (vitrifies ? 'vitrifies' : 'crystallises') + '</b><br>' +
      'time spent between 273 K and 136 K: <b>' +
      (Number.isFinite(tGl) ? sci((tGl - tMelt) * 1e6, 3) + ' ' + MU + 's' : 'never reaches 136 K') +
      '</b> <span class="k">(the window in which ice I can nucleate)</span> &nbsp;\u00b7&nbsp; ' +
      'thickest film this coolant can still vitrify: <b>' +
      (dc >= 1 ? dc.toFixed(1) + ' ' + MU + 'm' : (dc * 1000).toFixed(0) + ' nm') + '</b><br>' +
      '<span class="k">The cycle before the plunge is seconds long and the cooling is ' +
      'microseconds long, so the two halves of this widget run on wildly different clocks: ' +
      'the time axis on the right starts the moment the grid enters the cryogen. Heat transfer ' +
      'uses the same two-resistance lumped model as the widget above, so the two agree ' +
      'exactly.</span>');
  }
});

})();
