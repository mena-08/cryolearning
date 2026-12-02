/* Chapter 13 widgets - grid preparation in practice */
(function () {
"use strict";
const ANG = '\u00c5';
const UM  = '\u00b5m';
const NA  = 6.02214076e23;
const KB  = 1.380649e-23;

/* =======================================================================
   1.  ANIMATED plunge-freeze cycle
   ======================================================================= */
/* The animation position 0..100 is split into four equal segments so that
   every phase is visible for the same wall-clock time, even though the
   physical phases have very different durations.                          */
const SEG = [0, 25, 55, 75, 100];          /* wait | blot | drain | plunge */
const H_DROP = 3.0e5;                      /* nm, a 3 uL drop over a 3 mm grid */
const R_HOLE = 600;                        /* nm, R1.2 hole radius */
const R_MEN  = 10000;                      /* nm, meniscus radius at the grid bar */
const T_ROOM = 295;                        /* K */
const TAU_COOL = 1.5e-3;                   /* s, lumped cooling time constant */
const T_FALL = 0.30;                       /* s, fall from chamber to ethane */

/* physical state of the film and the grid at animation position u (0..100) */
function state(u, v) {
  const tw = 1.0, tb = v.blot, td = v.drain;
  const hBlot = 55 + 260 * Math.exp(-v.blot / 1.6);        /* nm at end of blot */
  const evap = 210 * (1 - v.rh / 100);                     /* nm/s */
  let phase, tPhys, h, T = T_ROOM, rate = 0, frac;
  if (u < SEG[1]) {
    phase = 'wait'; frac = u / SEG[1];
    tPhys = frac * tw; h = H_DROP;
  } else if (u < SEG[2]) {
    phase = 'blot'; frac = (u - SEG[1]) / (SEG[2] - SEG[1]);
    tPhys = tw + frac * tb;
    h = Math.exp(Math.log(H_DROP) + (Math.log(hBlot) - Math.log(H_DROP)) * Math.pow(frac, 0.55));
  } else if (u < SEG[3]) {
    phase = 'drain'; frac = (u - SEG[2]) / (SEG[3] - SEG[2]);
    tPhys = tw + tb + frac * td;
    h = Math.max(6, hBlot - evap * frac * td);
  } else {
    phase = 'plunge'; frac = (u - SEG[3]) / (SEG[4] - SEG[3]);
    tPhys = tw + tb + td + frac * T_FALL;
    h = Math.max(6, hBlot - evap * td);
    const tIn = (frac - 0.72) * T_FALL;                    /* time since ethane entry */
    if (tIn > 0) {
      T = v.teth + (T_ROOM - v.teth) * Math.exp(-tIn / TAU_COOL);
      rate = (T_ROOM - v.teth) / TAU_COOL * Math.exp(-tIn / TAU_COOL);
    }
  }
  return { phase: phase, t: tPhys, h: h, T: T, rate: rate, frac: frac,
           hBlot: hBlot, evap: evap, tw: tw, tb: tb, td: td };
}

CX.widget('w13-plunge', {
  title: 'The plunge-freeze cycle, animated',
  caption: 'Press play to run one cycle: droplet, blot, drain, plunge. Each phase gets a ' +
           'quarter of the animation even though the physical durations differ, so the fast ' +
           'parts are visible. Pause at any point and scrub with the position slider. The ' +
           'thickness curve uses an illustrative blot curve, the evaporation rate derived in ' +
           'this section and the centre-to-rim split R^2 / r_meniscus of section 4; the cooling ' +
           'curve is a lumped exponential with a 1.5 ms time constant (a teaching model, not a ' +
           'measurement). Change the humidity and watch which ' +
           'segment of the thickness curve moves - only the drain segment does, which is the ' +
           'whole argument for humidity control.',
  width: 920, height: 480,
  controls: [
    { id:'go',    label:'Play',        type:'play', value:false },
    { id:'pos',   label:'Position',    min:0, max:100, step:1, value:0 },
    { id:'blot',  label:'Blot time',   min:0.5, max:8, step:0.5, value:4, unit:'s' },
    { id:'drain', label:'Drain time',  min:0, max:3, step:0.1, value:1.0, unit:'s' },
    { id:'rh',    label:'Humidity',    min:88, max:100, step:0.5, value:95, unit:'%' },
    { id:'teth',  label:'Ethane temp', min:88, max:130, step:1, value:93, unit:'K' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const u = CXV.timeline(v, ctx, { play:'go', pos:'pos', max:100, period:6, integer:false });
    const S = state(u, v);
    const grad = R_HOLE * R_HOLE / R_MEN;                 /* nm, centre-to-rim difference */

    /* ---------------- panel A: the schematic ---------------- */
    const AX = 0, AW = 318, AH = 480;
    g.save();
    g.fillStyle = T.pane; g.fillRect(AX + 6, 22, AW - 12, AH - 30);
    g.strokeStyle = T.line; g.strokeRect(AX + 6.5, 22.5, AW - 12, AH - 30);
    g.fillStyle = T.tx; g.font = '600 13px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('chamber: ' + v.rh.toFixed(1) + ' % RH', AX + AW / 2, 4);

    /* ethane cup */
    const cupTop = 236;
    g.fillStyle = T.ac; g.globalAlpha = 0.18;
    g.fillRect(AX + 56, cupTop, AW - 112, 74);
    g.globalAlpha = 1; g.strokeStyle = T.ac; g.lineWidth = 1.4;
    g.strokeRect(AX + 56.5, cupTop + 0.5, AW - 112, 74);
    g.fillStyle = T.ac; g.font = '11px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText('liquid ethane  ' + v.teth + ' K', AX + AW / 2, cupTop + 6);

    /* grid height: stays put until the plunge, then falls into the cup */
    const yTop = 112;
    let yGrid = yTop;
    if (S.phase === 'plunge') yGrid = yTop + CXV.ease(Math.min(1, S.frac / 0.75)) * (cupTop + 40 - yTop);
    const gx0 = AX + 74, gx1 = AX + AW - 74, gw = gx1 - gx0;

    /* the liquid: half-thickness drawn on a log scale */
    const hpx = CX.clamp(5 * Math.log10(S.h / 5), 1.2, 26);
    g.fillStyle = T.ac; g.globalAlpha = 0.30;
    g.beginPath();
    g.moveTo(gx0 - 10, yGrid);
    g.bezierCurveTo(gx0 + gw * 0.2, yGrid - hpx * 2.2, gx1 - gw * 0.2, yGrid - hpx * 2.2, gx1 + 10, yGrid);
    g.bezierCurveTo(gx1 - gw * 0.2, yGrid + hpx * 2.2, gx0 + gw * 0.2, yGrid + hpx * 2.2, gx0 - 10, yGrid);
    g.closePath(); g.fill(); g.globalAlpha = 1;

    /* the grid itself: three bars with two holes between */
    g.fillStyle = T.tx2;
    for (let i = 0; i <= 3; i++) {
      const bx = gx0 + i * gw / 3;
      g.fillRect(bx - 4, yGrid - 2.5, 8, 5);
    }
    g.strokeStyle = T.tx3; g.lineWidth = 1.5;
    g.beginPath(); g.moveTo(gx0 - 10, yGrid); g.lineTo(gx1 + 10, yGrid); g.stroke();

    /* blotting pads */
    if (S.phase === 'blot') {
      const close = CXV.ease(Math.min(1, S.frac / 0.25)) * (1 - 0.25 * Math.max(0, (S.frac - 0.8) / 0.2));
      const gap = 44 * (1 - close) + 10;
      const padTop = Math.max(72, yGrid - gap - 26);
      g.fillStyle = T.ac2; g.globalAlpha = 0.45;
      g.fillRect(gx0 - 16, padTop, gw + 32, Math.max(8, yGrid - gap - padTop));
      g.fillRect(gx0 - 16, yGrid + gap, gw + 32, 26);
      g.globalAlpha = 1;
      g.fillStyle = T.ac2; g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'left'; g.textBaseline = 'middle';
      g.fillText('filter paper', gx0 - 14, yGrid + gap + 36);
    }
    if (S.phase === 'drain') {
      g.fillStyle = T.tx3; g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText('evaporating at ' + S.evap.toFixed(0) + ' nm/s', AX + AW / 2, yGrid - 46);
    }

    /* phase banner */
    const NAMES = { wait:'1. droplet applied, waiting', blot:'2. blotting',
                    drain:'3. draining and evaporating', plunge:'4. plunging into ethane' };
    g.fillStyle = T.ac2; g.font = '600 12.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'top';
    g.fillText(NAMES[S.phase], AX + AW / 2, 32);
    g.fillStyle = T.tx3; g.font = '11px ui-sans-serif,system-ui,sans-serif';
    g.fillText('t = ' + S.t.toFixed(2) + ' s', AX + AW / 2, 50);

    /* inset: one hole in cross section, once the film is thin enough to matter */
    const iy = 400, ix = AX + 40, iw = AW - 80;
    g.strokeStyle = T.line; g.lineWidth = 1;
    g.strokeRect(AX + 18.5, iy - 60.5, AW - 37, 110);
    g.beginPath(); g.moveTo(ix, iy); g.lineTo(ix + iw, iy); g.stroke();
    g.fillStyle = T.tx3; g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
    g.textAlign = 'center'; g.textBaseline = 'bottom';
    g.fillText('one 1.2 ' + UM + ' hole, cross section', ix + iw / 2, iy - 42);
    if (S.h < 4000) {
      const scale = 34 / Math.max(S.h + grad, 40);
      const hc = Math.max(4, S.h - grad / 2) * scale, hr = (S.h + grad / 2) * scale;
      g.fillStyle = T.ac; g.globalAlpha = 0.35;
      g.beginPath();
      for (let i = 0; i <= 40; i++) {
        const f = i / 40, x = ix + 18 + f * (iw - 36), rr = 2 * f - 1;
        g.lineTo(x, iy - (hc + (hr - hc) * rr * rr) / 2);
      }
      for (let i = 40; i >= 0; i--) {
        const f = i / 40, x = ix + 18 + f * (iw - 36), rr = 2 * f - 1;
        g.lineTo(x, iy + (hc + (hr - hc) * rr * rr) / 2);
      }
      g.closePath(); g.fill(); g.globalAlpha = 1;
      g.fillStyle = T.tx2; g.fillRect(ix, iy - 3, 18, 6);
      g.fillRect(ix + iw - 18, iy - 3, 18, 6);
      g.fillStyle = T.ac3; g.font = '10.5px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'center'; g.textBaseline = 'top';
      g.fillText('centre ' + Math.max(4, S.h - grad / 2).toFixed(0) + ' nm, rim ' +
                 (S.h + grad / 2).toFixed(0) + ' nm', ix + iw / 2, iy + 26);
    } else {
      g.fillStyle = T.tx3; g.textAlign = 'center'; g.textBaseline = 'top';
      g.fillText('film still ' + (S.h / 1000).toFixed(0) + ' ' + UM + ' thick', ix + iw / 2, iy + 10);
    }
    g.restore();

    /* ---------------- panel B: thickness against time ---------------- */
    const tEnd = S.tw + S.tb + S.td + T_FALL;
    const NT = 200, ts = new Float64Array(NT), hs = new Float64Array(NT),
          hlo = new Float64Array(NT), hhi = new Float64Array(NT);
    for (let i = 0; i < NT; i++) {
      const uu = i / (NT - 1) * 100, st = state(uu, v);
      ts[i] = st.t; hs[i] = st.h;
      hlo[i] = Math.max(4, st.h - grad / 2); hhi[i] = st.h + grad / 2;
    }
    const p = ctx.plot({
      rect: [326, 0, 594, 248], xlim: [0, tEnd], ylim: [8, 2e6], ylog: true,
      xlabel: 'time from application (s)', ylabel: 'film thickness',
      title: 'film thickness through the cycle', margin: { l: 72, r: 20, t: 26, b: 42 },
      yticks: [10, 100, 1e3, 1e4, 1e5, 1e6],
      yfmt: y => y >= 1e6 ? '1 mm' : (y >= 1e3 ? (y / 1e3) + ' ' + UM : y + ' nm'),
    });
    p.rect(0, 8, S.tw, 2e6, { fill: T.tx3, alpha: 0.07 });
    p.rect(S.tw + S.tb, 8, S.td, 2e6, { fill: T.ac2, alpha: 0.10 });
    p.rect(S.tw + S.tb + S.td, 8, T_FALL, 2e6, { fill: T.ac, alpha: 0.12 });
    p.fill(ts, hlo, hhi, { color: T.ac3, alpha: 0.35, label: 'centre to rim' });
    p.line(ts, hs, { color: T.ac, width: 2, label: 'mean thickness' });
    p.hline(20, { color: T.ac4, dash: [4, 4] });
    p.ann(tEnd * 0.98, 25, 'particles excluded below ~20 nm ', { color: T.ac4, align: 'right' });
    p.points([S.t], [S.h], { color: T.ac2, size: 5.5 });
    p.vline(S.t, { color: T.ac2, dash: [3, 3] });
    p.ann(S.tw * 0.5, 9e5, 'wait', { color: T.tx3, align: 'center' });
    p.ann(S.tw + S.tb * 0.5, 9e5, 'blot', { color: T.tx2, align: 'center' });
    p.ann(S.tw + S.tb + S.td * 0.5, 9e5, 'drain', { color: T.ac2, align: 'center' });
    p.legend({ loc: 'bl' });

    /* ---------------- panel C: cooling trajectory ---------------- */
    const NC = 240, tc = new Float64Array(NC), Tc = new Float64Array(NC);
    const t0 = S.tw + S.tb + S.td, tEntry = t0 + 0.72 * T_FALL;
    const CW0 = -4, CW1 = 22;                                /* ms either side of entry */
    for (let i = 0; i < NC; i++) {
      const ms = CW0 + (CW1 - CW0) * i / (NC - 1);
      tc[i] = ms;
      Tc[i] = ms > 0 ? v.teth + (T_ROOM - v.teth) * Math.exp(-ms * 1e-3 / TAU_COOL) : T_ROOM;
    }
    const q = ctx.plot({
      rect: [326, 252, 594, 228], xlim: [CW0, CW1], ylim: [80, 320],
      xlabel: 'time from entering the ethane (ms)', ylabel: 'temperature (K)',
      title: 'cooling trajectory, zoomed on the ethane entry',
      margin: { l: 72, r: 20, t: 26, b: 42 },
    });
    q.rect(CW0, 150, CW1 - CW0, 123, { fill: T.ac4, alpha: 0.10 });
    q.ann(CW1 * 0.97, 288, 'ice can form between ~150 and 273 K',
          { color: T.ac4, align: 'right' });
    q.vline(0, { color: T.tx3, dash: [3, 3] });
    q.line(tc, Tc, { color: T.ac5, width: 2.2 });
    q.hline(90.4, { color: T.ac2, dash: [2, 3] });
    q.ann(CW1 * 0.97, 99, 'ethane melts at 90.4 K', { color: T.ac2, align: 'right' });
    if (S.phase === 'plunge') {
      const ms = (S.t - tEntry) * 1e3;
      if (ms > CW0 && ms < CW1) {
        q.points([ms], [S.T], { color: T.ac2, size: 5.5 });
        q.vline(ms, { color: T.ac2, dash: [3, 3] });
      }
    }

    /* ---------------- readout ---------------- */
    const Rmax = (T_ROOM - v.teth) / TAU_COOL;
    /* time the lumped model spends between 273 K and 150 K */
    const tBand = TAU_COOL * Math.log((273 - v.teth) / Math.max(1e-3, 150 - v.teth));
    const warn = v.teth < 91 ? ' <b style="color:#ff7b8a">Ethane at this temperature is at or ' +
      'below its melting point - it will solidify around the grid.</b>' :
      (v.teth > 115 ? ' <b style="color:#ffb86c">Warm ethane cools more slowly: in this model the ' +
      'cooling rate is proportional to (295 K - ethane temperature).</b>' : '');
    ctx.readout(
      '<b>' + NAMES[S.phase] + '</b> at t = ' + S.t.toFixed(2) + ' s &nbsp;\u00b7&nbsp; ' +
      'film <b>' + (S.h > 2000 ? (S.h / 1000).toFixed(1) + ' ' + UM : S.h.toFixed(0) + ' nm') +
      '</b> (centre ' + Math.max(4, S.h - grad / 2).toFixed(0) + ' nm, rim ' +
      (S.h + grad / 2).toFixed(0) + ' nm; the ' + grad.toFixed(0) +
      ' nm split is R\u00b2/r_meniscus)<br>' +
      'blot leaves <b>' + S.hBlot.toFixed(0) + ' nm</b>; the drain then removes <b>' +
      (S.evap * S.td).toFixed(0) + ' nm</b> by evaporation at ' + S.evap.toFixed(0) +
      ' nm/s, concentrating the sample <b>' +
      (S.hBlot / Math.max(6, S.hBlot - S.evap * S.td)).toFixed(2) + '\u00d7</b>.<br>' +
      'Peak cooling rate <b>' + CX.fmtSI(Rmax, 2) + ' K/s</b>; the model spends <b>' +
      (tBand * 1e3).toFixed(2) + ' ms</b> between 273 and 150 K.' +
      ' <span class="k">This lumped curve stands for the grid as a whole; the thin film itself, ' +
      'in direct contact with the ethane, is not limited by its own conduction time (section 3). ' +
      'Pure water needs roughly 1e5-1e6 K/s.</span>' + warn
    );
  }
});

/* =======================================================================
   2.  Diffusion to the interface, and how fast it fills
   ======================================================================= */
const DEVICES = [
  [0.054, 'Chameleon ~54 ms'],
  [1.000, 'fast manual ~1 s'],
  [3.000, 'Vitrobot ~3 s'],
];
/* dynamic viscosity of water, Pa s, from a Vogel fit over 0-40 C */
function etaW(TC) { return 2.414e-5 * Math.pow(10, 247.8 / (TC + 273.15 - 140)); }

CX.widget('w13-awi', {
  title: 'How long until the particle reaches the interface, and until the interface fills',
  caption: 'Left: the mean first-passage time L^2/12D to either surface of the film, against ' +
           'particle radius, with the blot-to-plunge time of the common devices drawn across ' +
           'it. Every curve lies far below every device line, which is the point: no plunger ' +
           'is fast enough to avoid the interface. Right: the diffusion-limited coverage ' +
           'sqrt(t / t_mono), with the depletion ceiling that a thin film imposes. Drop the ' +
           'concentration by ten and watch the coverage curve move right by a hundred - that ' +
           'is the only lever with real leverage, and Chapter 12 explains why you cannot ' +
           'pull it.',
  width: 920, height: 430,
  controls: [
    { id:'a',  label:'Particle radius', min:1.5, max:30, step:0.5, value:5.0, unit:'nm' },
    { id:'L',  label:'Ice thickness',   min:20, max:150, step:5, value:50, unit:'nm' },
    { id:'c',  label:'Concentration',   min:0.05, max:6, step:0.05, value:1.0, unit:'mg/mL' },
    { id:'M',  label:'Molar mass',      min:30, max:3000, step:10, value:150, unit:'kDa' },
    { id:'TC', label:'Temperature',     min:0, max:25, step:1, value:4, unit:'\u00b0C' },
    { id:'tp', label:'Blot-to-plunge',  min:0.03, max:6, step:0.01, value:3.0, unit:'s' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const eta = etaW(v.TC), TK = v.TC + 273.15;
    const Dof = a_nm => KB * TK / (6 * Math.PI * eta * a_nm * 1e-9);     /* m^2/s */
    const D = Dof(v.a);
    const mfpt = (L_nm, a_nm) => Math.pow(L_nm * 1e-9, 2) / (12 * Dof(a_nm));
    const Tm = mfpt(v.L, v.a);

    /* ---------- panel 1: first-passage time vs radius ---------- */
    const aa = CX.linspace(1.5, 30, 160);
    const p = ctx.plot({
      rect: [0, 0, 462, 430], xlim: [1.5, 30], ylim: [1e-7, 10], ylog: true,
      xlabel: 'particle hydrodynamic radius (nm)',
      ylabel: 'mean first-passage time to the interface (s)',
      title: 'every curve is far below every device line',
      margin: { l: 90, r: 16, t: 26, b: 44 },
      yticks: [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10],
      yfmt: y => y >= 1 ? y.toFixed(0) + ' s' : (y >= 1e-3 ? (y * 1e3).toFixed(0) + ' ms' : (y * 1e6).toFixed(0) + ' \u00b5s'),
    });
    for (let i = 0; i < DEVICES.length; i++) {
      p.hline(DEVICES[i][0], { color: T.ac4, dash: [5, 4] });
      p.ann(29.5, DEVICES[i][0] * 1.7, DEVICES[i][1], { color: T.ac4, align: 'right' });
    }
    const LS = [30, 50, 100, 150], cols = [T.ac3, T.ac, T.ac5, T.ac2];
    for (let j = 0; j < LS.length; j++) {
      p.line(aa, CX.map(aa, x => mfpt(LS[j], x)),
             { color: cols[j], width: 1.8, label: LS[j] + ' nm ice' });
    }
    p.points([v.a], [Tm], { color: T.ac2, size: 5.5 });
    p.vline(v.a, { color: T.ac2, dash: [3, 3] });
    p.legend({ loc: 'tl' });

    /* ---------- panel 2: how much of the sample has reached an interface ----------
       Exact solution of the diffusion equation in a slab with absorbing walls:
       the fraction still in the bulk after time t is
          S(t) = sum over odd n of (8 / n^2 pi^2) exp(-n^2 pi^2 D t / L^2)
       so 1 - S(t) is the fraction that has touched a surface. The semi-infinite
       Ward-Tordai form used in the text is the short-time limit of this and is
       not valid once the film is depleted, which happens almost at once.      */
    const cn = v.c * 1000 / (v.M * 1e3) * NA;                 /* per m^3 */
    const Gmono = 0.547 / (Math.PI * Math.pow(v.a * 1e-9, 2));
    const Gfull = cn * v.L * 1e-9 / 2;                        /* all particles, half per side */
    const capMono = Gfull / Gmono;                            /* final monolayer fraction */
    const Lm = v.L * 1e-9;
    function adsorbed(t) {
      let S = 0;
      for (let n = 1; n <= 41; n += 2) {
        const e = n * n * Math.PI * Math.PI * D * t / (Lm * Lm);
        if (e < 60) S += 8 / (n * n * Math.PI * Math.PI) * Math.exp(-e);
      }
      return CX.clamp(1 - S, 0, 1);
    }

    const lo = -6, hi = 1.2;                                   /* log10 seconds */
    const NTT = 260, tt = new Float64Array(NTT),
          fA = new Float64Array(NTT), fM = new Float64Array(NTT);
    for (let i = 0; i < NTT; i++) {
      tt[i] = Math.pow(10, lo + (hi - lo) * i / (NTT - 1));
      fA[i] = Math.max(1e-4, adsorbed(tt[i]));
      fM[i] = Math.max(1e-4, adsorbed(tt[i]) * capMono);
    }
    const q = ctx.plot({
      rect: [474, 0, 446, 430], xlim: [Math.pow(10, lo), Math.pow(10, hi)], xlog: true,
      ylim: [1e-3, 2], ylog: true, xlabel: 'time since the film was formed (s)',
      ylabel: 'fraction', title: 'how much of the sample is at an interface',
      margin: { l: 66, r: 16, t: 26, b: 44 },
      xfmt: x => x >= 1 ? x.toFixed(0) + ' s' : (x >= 1e-3 ? (x * 1e3).toFixed(0) + ' ms'
                                                           : (x * 1e6).toFixed(0) + ' \u00b5s'),
      yticks: [1e-3, 1e-2, 1e-1, 1],
      yfmt: y => (100 * y) >= 1 ? (100 * y).toFixed(0) + '%' : (100 * y).toFixed(1) + '%',
    });
    q.line(tt, fA, { color: T.ac, width: 2.2, label: 'of the particles, adsorbed' });
    q.line(tt, fM, { color: T.ac3, width: 2, dash: [6, 4], label: 'of a jammed monolayer' });
    q.hline(1, { color: T.tx3, dash: [2, 3] });
    for (let i = 0; i < DEVICES.length; i++) {
      q.vline(DEVICES[i][0], { color: T.ac4, dash: [5, 4] });
      q.ann(DEVICES[i][0], Math.pow(10, -2.5 - 0.17 * i), ' ' + DEVICES[i][1].split(' ')[0],
            { color: T.ac4, align: i === DEVICES.length - 1 ? 'right' : 'left' });
    }
    q.points([v.tp], [Math.max(1e-3, adsorbed(v.tp))], { color: T.ac2, size: 6 });
    q.vline(v.tp, { color: T.ac2, dash: [3, 3], width: 1.6 });
    q.legend({ loc: 'bl' });
    q.ann(Math.pow(10, lo + 0.1), 1.5,
          'all of it, long before any device plunges', { color: T.tx2, align: 'left' });

    ctx.readout(
      'At ' + v.TC + ' \u00b0C, water viscosity <b>' + (eta * 1e3).toFixed(2) + ' mPa s</b>; ' +
      'D = kT/6\u03c0\u03b7a = <b>' + (D * 1e12).toFixed(1) + ' ' + UM + '\u00b2/s</b>.<br>' +
      'Mean first-passage time L\u00b2/12D = <b>' +
      (Tm > 1e-3 ? (Tm * 1e3).toFixed(2) + ' ms' : (Tm * 1e6).toFixed(1) + ' \u00b5s') +
      '</b>; by <b>' + v.tp.toFixed(2) + ' s</b>, <b>' + (100 * adsorbed(v.tp)).toFixed(2) +
      ' %</b> of the sample has reached an interface at least once.<br>' +
      'Number concentration <b>' + CX.fmtSI(cn, 2) + ' m\u207b\u00b3</b>, so the film holds <b>' +
      CX.fmtSI(Gfull, 2) + ' m\u207b\u00b2</b> per side against a jamming coverage of <b>' +
      CX.fmtSI(Gmono, 2) + ' m\u207b\u00b2</b>: even with every particle adsorbed the interface ' +
      'is only <b>' + (100 * capMono).toFixed(capMono < 0.1 ? 2 : 1) + ' %</b> occupied.<br>' +
      '<span class="k">That is the honest version of the monolayer argument: in a film this ' +
      'thin the interfaces do not jam, they simply collect everything. What a fast plunger ' +
      'buys is not avoidance but the time the particle spends adsorbed before the ethane ' +
      'arrives.</span>'
    );
  }
});

/* =======================================================================
   3.  Preferred orientation: coverage, point spread function, and the map
   ======================================================================= */
const NPSI = 96;            /* samples around the great circle */
const NBETA = 181;          /* samples of the Fourier direction, 0..180 deg */
const DEG = Math.PI / 180;

/* orientation distribution: a cap of angular width sig about an axis,
   evaluated for a unit vector u. Projection directions are antipodally
   equivalent, so the cap is applied to |u . axis|.                         */
function capAt(ux, uy, uz, ax, ay, az, sigDeg) {
  const d = Math.abs(ux * ax + uy * ay + uz * az);
  const th = Math.acos(CX.clamp(d, -1, 1)) / DEG;
  const sg = Math.max(2, sigDeg);
  return Math.exp(-0.5 * (th / sg) * (th / sg));
}
function pFun(ux, uy, uz, v) {
  if (v.dist === 'uni') return 1;
  if (v.dist === 'band') {
    const d = Math.abs(uz);
    const th = Math.acos(CX.clamp(d, -1, 1)) / DEG;
    const sg = Math.max(2, v.sig);
    return 0.001 + Math.exp(-0.5 * Math.pow((th - 90) / sg, 2));
  }
  const p0 = (x, y, z) => (v.dist === 'two')
    ? capAt(x, y, z, 0, 0, 1, v.sig) + 0.45 * capAt(x, y, z, 1, 0, 0, v.sig)
    : capAt(x, y, z, 0, 0, 1, v.sig);
  const al = v.tilt * DEG, sx = Math.sin(al), cz = Math.cos(al), f = v.tfrac / 100;
  const untl = p0(ux, uy, uz);
  if (f === 0) return 0.001 + untl;
  /* random in-plane particle rotations turn a fixed stage tilt into a ring */
  let tlt = 0;
  const nPhi = 72;
  for (let i = 0; i < nPhi; i++) {
    const phi = 2 * Math.PI * i / nPhi;
    const cp = Math.cos(phi), sp = Math.sin(phi);
    const rx = cp * ux + sp * uy;
    const ry = -sp * ux + cp * uy;
    tlt += p0(cz * rx - sx * uz, ry, sx * rx + cz * uz);
  }
  tlt /= nPhi;
  return 0.001 + (1 - f) * untl + f * tlt;
}

/* W(beta) = great-circle integral of p over directions perpendicular to
   k-hat = (sin beta, 0, cos beta)                                          */
function sampling(v) {
  const W = new Float64Array(NBETA);
  for (let i = 0; i < NBETA; i++) {
    const b = i * DEG, cb = Math.cos(b), sb = Math.sin(b);
    let acc = 0;
    for (let j = 0; j < NPSI; j++) {
      const psi = 2 * Math.PI * j / NPSI, cp = Math.cos(psi), sp = Math.sin(psi);
      /* e1 = (cos b, 0, -sin b), e2 = (0, 1, 0) */
      acc += pFun(cp * cb, sp, -cp * sb, v);
    }
    W[i] = acc / NPSI;
  }
  return W;
}

let TRPVPROJ = null, TRPVN = 0, TRPVAPIX = 0;
function trpvXZ() {
  if (TRPVPROJ) return TRPVPROJ;
  const vol = (typeof CXV !== 'undefined') ? CXV.map('trpv1_overview') : null;
  if (!vol) return null;
  TRPVN = vol.n; TRPVAPIX = vol.apix;
  /* project along y: by the central-slice theorem the 2-D transform of this
     image is exactly the x-z central slice of the 3-D transform            */
  TRPVPROJ = Float32Array.from(vol.project(1));
  return TRPVPROJ;
}

/* apply the directional transfer T(beta) in the x-z plane */
function applyT(img, n, apix, Tb, resA) {
  const re = new Float64Array(n * n), im = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) re[i] = img[i];
  CX.fft2(re, im, n, false);
  const dk = 1 / (n * apix), kc = 1 / resA;
  for (let z = 0; z < n; z++) {
    const fz = z > n / 2 ? z - n : z;
    for (let x = 0; x < n; x++) {
      const fx = x > n / 2 ? x - n : x;
      const k = Math.sqrt(fx * fx + fz * fz) * dk;
      let w = k <= kc ? 1
            : (k >= kc * 1.25 ? 0
            : 0.5 * (1 + Math.cos(Math.PI * (k - kc) / (0.25 * kc))));
      if (fx !== 0 || fz !== 0) {
        let beta = Math.atan2(Math.abs(fx), fz) / DEG;     /* angle from the z axis */
        if (beta < 0) beta += 180;
        w *= Tb[CX.clamp(Math.round(beta), 0, NBETA - 1)];
      }
      const i2 = z * n + x; re[i2] *= w; im[i2] *= w;
    }
  }
  CX.fft2(re, im, n, true);
  const o = new Float32Array(n * n);
  for (let i = 0; i < n * n; i++) o[i] = re[i];
  return o;
}
/* point spread function: inverse transform of the band-limited transfer */
function psfOf(n, apix, Tb, resA) {
  const d = new Float32Array(n * n);
  d[0] = 1;                                     /* a delta at the array origin */
  const out = applyT(d, n, apix, Tb, resA);
  return CX.fftshift2(Float64Array.from(out), n);
}
function fwhm(prof, step) {
  let mx = 0, im = 0;
  for (let i = 0; i < prof.length; i++) if (prof[i] > mx) { mx = prof[i]; im = i; }
  if (mx <= 0) return NaN;
  let lo = im, hi = im;
  while (lo > 0 && prof[lo] > mx / 2) lo--;
  while (hi < prof.length - 1 && prof[hi] > mx / 2) hi++;
  return (hi - lo) * step;
}

CX.widget('w13-orient', {
  title: 'Preferred orientation: from the view distribution to the damaged map',
  caption: 'Everything here is computed from the great-circle integral derived above. Top ' +
           'left: the distribution of view directions, seen down the adsorption axis. Bottom ' +
           'left: the resulting Fourier sampling and the Wiener transfer, against the angle ' +
           'of the Fourier vector from that axis - the dip at zero degrees is the missing ' +
           'cone. Middle: the point spread function of the reconstruction, elongated along ' +
           'the under-sampled direction. Right: the real deposited density of TRPV1 ' +
           '(EMD-65644) as it would be reconstructed, ideal above and damaged below. Start ' +
           'with a narrow single preferred view, then raise the tilt angle and the tilted ' +
           'fraction and watch the cone shrink.',
  width: 920, height: 500,
  controls: [
    { id:'dist', label:'View distribution', type:'select', value:'one',
      options: [['uni','uniform'], ['one','one preferred face'],
                ['two','one face plus a side view'], ['band','side views only']] },
    { id:'sig',  label:'Angular spread',  min:5, max:70, step:1, value:15, unit:'\u00b0' },
    { id:'tilt', label:'Stage tilt',      min:0, max:50, step:1, value:0, unit:'\u00b0' },
    { id:'tfrac',label:'Fraction tilted', min:0, max:60, step:5, value:0, unit:'%' },
    { id:'res',  label:'Target resolution', min:4, max:20, step:0.5, value:8, unit:ANG },
  ],
  draw(g, v, ctx) {
    const Th = CX.theme();
    const proj = trpvXZ();
    if (!proj) {
      g.fillStyle = Th.tx2; g.font = '14px ui-sans-serif,system-ui,sans-serif';
      g.textAlign = 'left'; g.textBaseline = 'top';
      g.fillText('Real density map not available in this build - widget disabled.', 20, 24);
      ctx.readout(''); return;
    }
    const n = TRPVN, apix = TRPVAPIX;
    const W = sampling(v);
    let Wmax = 0;
    for (let i = 0; i < NBETA; i++) if (W[i] > Wmax) Wmax = W[i];
    const lamW = 0.05 * Wmax;
    const Tb = new Float64Array(NBETA);
    for (let i = 0; i < NBETA; i++) Tb[i] = W[i] / (W[i] + lamW);

    /* ---------- A: the view sphere seen down z ---------- */
    const ND = 88, disc = new Float32Array(ND * ND);
    for (let j = 0; j < ND; j++) for (let i = 0; i < ND; i++) {
      const X = (i - (ND - 1) / 2) / ((ND - 1) / 2), Y = (j - (ND - 1) / 2) / ((ND - 1) / 2);
      const r2 = X * X + Y * Y;
      disc[j * ND + i] = r2 > 1 ? 0 : pFun(X, Y, Math.sqrt(Math.max(0, 1 - r2)), v);
    }
    ctx.image([4, 0, 292, 248], disc, ND, ND, {
      cmap: 'inferno', title: 'view directions, seen down the adsorption axis',
      xlabel: 'centre = face-on view, rim = side view',
    });

    /* ---------- B: W(beta) and T(beta) ---------- */
    const bs = CX.linspace(0, 180, NBETA);
    const p = ctx.plot({
      rect: [4, 250, 292, 250], xlim: [0, 180], ylim: [0, 1.45],
      xlabel: 'angle of the Fourier vector from the axis (' + '\u00b0' + ')',
      ylabel: 'normalised', title: 'Fourier sampling and transfer',
      margin: { l: 54, r: 14, t: 26, b: 52 }, xticks: [0, 45, 90, 135, 180],
    });
    p.line(bs, CX.map(bs, (b, i) => W[i] / Wmax), { color: Th.ac5, width: 1.6, label: 'sampling W' });
    p.line(bs, CX.map(bs, (b, i) => Tb[i]), { color: Th.ac, width: 2, label: 'transfer T' });
    p.hline(0.1, { color: Th.ac4, dash: [4, 4] });
    p.ann(178, 0.18, 'T = 0.1', { color: Th.ac4, align: 'right' });
    p.legend({ loc: 'tl' });

    /* ---------- C: point spread function ---------- */
    const psf = psfOf(n, apix, Tb, v.res);
    const half = n >> 1;
    const px = new Float64Array(n), pz = new Float64Array(n);
    for (let i = 0; i < n; i++) { px[i] = Math.abs(psf[half * n + i]); pz[i] = Math.abs(psf[i * n + half]); }
    const fx = fwhm(px, apix), fz = fwhm(pz, apix);
    /* crop to the central quarter: the PSF is compact and the elongation is only
       visible once the empty surround is removed */
    const nc = n >> 1, c0 = (n - nc) >> 1, crop = new Float32Array(nc * nc);
    for (let j = 0; j < nc; j++) for (let i = 0; i < nc; i++)
      crop[j * nc + i] = psf[(c0 + j) * n + (c0 + i)];
    ctx.image([302, 0, 300, 500], crop, nc, nc, {
      cmap: 'magma', percentile: 0.01,
      title: 'point spread function in the x-z plane',
      xlabel: 'z is vertical; FWHM ' + (Number.isFinite(fx) ? fx.toFixed(1) : '-') + ' ' + ANG +
              ' across, ' + (Number.isFinite(fz) ? fz.toFixed(1) : '-') + ' ' + ANG + ' along',
      scalebar: { frac: 0.3, label: (0.3 * nc * apix).toFixed(0) + ' ' + ANG },
    });

    /* ---------- D/E: the real map, ideal and damaged ---------- */
    const flat = new Float64Array(NBETA); flat.fill(1);
    const ideal = applyT(proj, n, apix, flat, v.res);
    const dmg = applyT(proj, n, apix, Tb, v.res);
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < n * n; i++) {
      if (ideal[i] < lo) lo = ideal[i]; if (ideal[i] > hi) hi = ideal[i];
      if (dmg[i] < lo) lo = dmg[i]; if (dmg[i] > hi) hi = dmg[i];
    }
    ctx.image([608, 0, 300, 252], ideal, n, n, {
      cmap: 'emgray', vmin: lo, vmax: hi,
      title: 'TRPV1 x-z projection: isotropic', xlabel: 'low-passed to ' + v.res + ' ' + ANG,
    });
    ctx.image([608, 252, 300, 248], dmg, n, n, {
      cmap: 'emgray', vmin: lo, vmax: hi,
      title: 'the same, with this orientation distribution',
      xlabel: 'same grey scale and same resolution limit',
    });

    /* ---------- readout ---------- */
    let nBad = 0, bmax = 0;
    for (let i = 0; i < NBETA; i++) if (Tb[i] < 0.1) { nBad++; if (Math.min(i, 180 - i) > bmax) bmax = Math.min(i, 180 - i); }
    let Tmin = 1; for (let i = 0; i < NBETA; i++) if (Tb[i] < Tmin) Tmin = Tb[i];
    const elong = (Number.isFinite(fx) && Number.isFinite(fz) && fx > 0) ? fz / fx : NaN;
    ctx.readout(
      'Transfer ranges from <b>' + Tmin.toFixed(3) + '</b> to <b>1.00</b>; <b>' +
      (100 * nBad / NBETA).toFixed(0) + ' %</b> of Fourier directions in this plane fall below ' +
      'T = 0.1' + (nBad ? ', reaching ' + bmax + '\u00b0 from the axis' : '') + '.<br>' +
      'Point spread function FWHM <b>' + (Number.isFinite(fx) ? fx.toFixed(1) : '-') + ' ' + ANG +
      '</b> across the axis and <b>' + (Number.isFinite(fz) ? fz.toFixed(1) : '-') + ' ' + ANG +
      '</b> along it: an elongation of <b>' +
      (Number.isFinite(elong) ? elong.toFixed(2) : '-') + '\u00d7</b>. ' +
      '<span class="k">For comparison, the classical missing-wedge elongation for a ' +
      '\u00b160\u00b0 tilt series is 1.55.</span><br>' +
      '<span class="k">' + CXV.provenance('trpv1_overview') + '. The right-hand panels are a ' +
      'true projection of that density through the y axis, so by the central-slice theorem ' +
      'multiplying its 2-D transform by T is exactly equivalent to damaging the 3-D ' +
      'reconstruction and projecting it.</span>'
    );
  }
});
})();
