/* Chapter 05 widgets - multiple and dynamical scattering */
(function () {
"use strict";
const P = CX.PH;
const ANG = '\u00c5';
const IK = '1/' + ANG;

/* ------------------------------------------------------------------ */
/* shared physics helpers                                              */
/* ------------------------------------------------------------------ */
const M0C2 = 510998.95;
function beta(V) { const g = 1 + V / M0C2; return Math.sqrt(1 - 1 / (g * g)); }
const B300 = beta(3e5);
/* mean free paths in nm, anchored at 300 kV, matching Chapter 4 Table 4.2:
   elastic scales as beta^2 (reproduces the Wentzel values); inelastic follows the
   Malis et al. (1988) form, 106 F E0 / (Em ln(2 beta_c E0 / Em)) with Em = 12.93 eV
   for ice and a 20 mrad collection semi-angle, normalised to the 300 kV input */
function malis(kv) {
  const F = (1 + kv / 1022) / Math.pow(1 + kv / 511, 2);
  return F * kv / Math.log(2 * 20 * kv / 12.93);
}
const MALIS300 = malis(300);
function Lel(V, Lel300) { return Lel300 * beta(V) * beta(V) / (B300 * B300); }
function Lin(V, Lin300) { return Lin300 * malis(V / 1e3) / MALIS300; }
function fact(n) { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; }
function pois(n, mu) { return Math.exp(-mu) * Math.pow(mu, n) / fact(n); }

/* FFT frequency axis, cycles per unit of d */
function fftfreq(N, d) {
  const f = new Float64Array(N);
  for (let i = 0; i < N; i++) f[i] = (i < N / 2 ? i : i - N) / (N * d);
  return f;
}
/* multiply complex array by complex array (in place on a,b) */
function cmul(ar, ai, br, bi, N) {
  for (let i = 0; i < N; i++) {
    const x = ar[i], y = ai[i];
    ar[i] = x * br[i] - y * bi[i];
    ai[i] = x * bi[i] + y * br[i];
  }
}

/* ================================================================== */
/* 1. Poisson scattering-order explorer                                */
/* ================================================================== */
CX.widget('w05-poisson', {
  title: 'Poisson statistics of scattering order',
  caption: 'Every electron takes an independent walk through the specimen, so the number of ' +
           'scattering events it suffers is Poisson-distributed with mean t/Lambda_tot. Push the ' +
           'thickness through the 100-300 nm range a FIB lamella actually occupies and watch ' +
           'the unscattered bar collapse while the n>=2 bars take over. Mean free paths follow ' +
           'the Chapter 4 teaching model (Table 4.2), scaled from the 300 kV values you set. ' +
           'The right panel adds the zero-loss fraction, which is what an energy filter keeps, ' +
           'and the readout turns that into the SNR you gain by filtering.',
  width: 920, height: 400,
  controls: [
    { id:'t',   label:'Specimen thickness', min:10,  max:500, step:5,  value:150, unit:'nm' },
    { id:'kv',  label:'Voltage',            min:80,  max:300, step:20, value:300, unit:'kV' },
    { id:'lin', label:'\u039b_in at 300 kV', min:250, max:450, step:10, value:350, unit:'nm' },
    { id:'lel', label:'\u039b_el at 300 kV', min:200, max:800, step:5, value:575, unit:'nm' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme(), V = v.kv * 1e3;
    const lin = Lin(V, v.lin), lel = Lel(V, v.lel);
    const ltot = 1 / (1 / lin + 1 / lel);
    const mu = v.t / ltot;

    /* ---- left: bar chart of P(n) ---- */
    const NB = 8;
    const xs = [], ys = [];
    for (let n = 0; n < NB; n++) { xs.push(n); ys.push(pois(n, mu)); }
    const p = ctx.plot({
      rect: [0, 0, 430, 400], xlim: [-0.6, NB - 0.4], ylim: [0, 1.0],
      xlabel: 'number of scattering events n', ylabel: 'P(n)',
      title: 'Scattering order at t = ' + v.t.toFixed(0) + ' nm',
      xticks: xs, xfmt: x => String(Math.round(x)),
      margin: { l: 58, r: 14, t: 28, b: 44 },
    });
    for (let n = 0; n < NB; n++) {
      const c = n === 0 ? T.ac3 : n === 1 ? T.ac : T.ac4;
      p.bars([n], [ys[n]], { color: c, width: 26 });
      if (ys[n] > 0.012) {
        p.ann(n, ys[n] + 0.035, (100 * ys[n]).toFixed(1) + '%',
              { color: T.tx2, align: 'center', font: '10.5px ui-sans-serif,system-ui,sans-serif' });
      }
    }
    p.ann(0, 0.93, ' unscattered', { color: T.ac3, align: 'left' });
    p.ann(1, 0.86, ' single (kinematic)', { color: T.ac, align: 'left' });
    p.ann(2, 0.79, ' plural', { color: T.ac4, align: 'left' });

    /* ---- right: fractions versus thickness ---- */
    const NT = 240, tmax = 500;
    const tt = CX.linspace(1, tmax, NT);
    const f0 = CX.map(tt, x => Math.exp(-x / ltot));
    const f1 = CX.map(tt, x => (x / ltot) * Math.exp(-x / ltot));
    const f2 = CX.map(tt, x => 1 - (1 + x / ltot) * Math.exp(-x / ltot));
    const fz = CX.map(tt, x => Math.exp(-x / lin));
    const q = ctx.plot({
      rect: [430, 0, 490, 400], xlim: [0, tmax], ylim: [0, 1.22],
      yticks: [0, 0.2, 0.4, 0.6, 0.8, 1.0],
      xlabel: 'thickness t (nm)', ylabel: 'fraction of incident electrons',
      title: 'Where the electrons go',
      margin: { l: 62, r: 16, t: 28, b: 44 },
    });
    q.rect(100, 0, 100, 1.22, { fill: T.ac2, alpha: 0.08 });
    q.ann(150, 1.08, 'lamella', { color: T.ac2, align: 'center' });
    q.line(tt, f0, { color: T.ac3, label: 'unscattered  P(0)' });
    q.line(tt, f1, { color: T.ac,  label: 'single  P(1)' });
    q.line(tt, f2, { color: T.ac4, label: 'plural  P(>=2)' });
    q.line(tt, fz, { color: T.ac5, dash: [5, 4], label: 'zero-loss (filtered)' });
    q.vline(v.t, { color: T.tx, dash: [2, 3], width: 1.4 });
    q.legend({ loc: 'tr' });

    const gain = Math.exp(v.t / (2 * lin));
    ctx.readout(
      '\u039b_el = <b>' + lel.toFixed(0) + ' nm</b> &nbsp;\u00b7&nbsp; ' +
      '\u039b_in = <b>' + lin.toFixed(0) + ' nm</b> &nbsp;\u00b7&nbsp; ' +
      '\u039b_tot = <b>' + ltot.toFixed(0) + ' nm</b> &nbsp;\u00b7&nbsp; ' +
      't/\u039b_tot = <b>' + mu.toFixed(2) + '</b><br>' +
      'unscattered <b>' + (100 * pois(0, mu)).toFixed(1) + '%</b>, ' +
      'single <b>' + (100 * pois(1, mu)).toFixed(1) + '%</b>, ' +
      'plural <b>' + (100 * (1 - pois(0, mu) - pois(1, mu))).toFixed(1) + '%</b> ' +
      '<span class="k">(mean number of events ' + mu.toFixed(2) + ')</span><br>' +
      'zero-loss fraction <b>' + (100 * Math.exp(-v.t / lin)).toFixed(1) + '%</b> ' +
      '<span class="k">&middot; filtering gains</span> <b>' + gain.toFixed(2) + '\u00d7</b> ' +
      '<span class="k">in SNR, equivalent to</span> <b>' + (gain * gain).toFixed(2) + '\u00d7</b> ' +
      '<span class="k">fewer particles; SNR gain net of an assumed 80% filter transmission,</span> <b>' +
      (gain * Math.sqrt(0.8)).toFixed(2) + '\u00d7</b>'
    );
  }
});

/* ================================================================== */
/* 2. Live multislice propagator                                       */
/* ================================================================== */
const NX = 256, PXA = 1.5;                 /* 256 points over 384 A  */
const XA = (function () { const a = new Float64Array(NX); for (let i = 0; i < NX; i++) a[i] = (i + 0.5) * PXA; return a; })();
const KX = fftfreq(NX, PXA);
const KNYQ = 1 / (2 * PXA), KBWL = (2 / 3) * KNYQ;

/* feature list: [x centre A, half width A, depth centre (frac), depth half (frac), dV volts] */
const FEAT_LAYERS = [
  [70,  5,  0.12, 0.045, 6.0],
  [172, 14, 0.50, 0.055, 4.5],
  [288, 38, 0.86, 0.065, 3.2],
];
const FEAT_COLS = [
  [70,  5,  0.5, 0.8, 6.0],
  [172, 14, 0.5, 0.8, 4.5],
  [288, 38, 0.5, 0.8, 3.2],
];
function topHat(u) { const a = u * u; return Math.exp(-a * a * a * a); }   /* exp(-u^8) */

/* potential (volts above ice) at transverse index ix and fractional depth zf */
function potCol(F, zf, out) {
  for (let i = 0; i < NX; i++) out[i] = 0;
  for (let f = 0; f < F.length; f++) {
    const ft = F[f], zw = topHat((zf - ft[2]) / ft[3]);
    if (zw < 1e-4) continue;
    for (let i = 0; i < NX; i++) out[i] += ft[4] * zw * topHat((XA[i] - ft[0]) / ft[1]);
  }
  return out;
}

CX.widget('w05-multislice', {
  title: 'Live multislice propagator',
  caption: 'The recursion of Section 3, run one slice at a time on a 256-point transverse grid ' +
           '(384 A wide). Potentials are quoted relative to the surrounding ice. Press play and ' +
           'the wave steps down through the specimen slice by slice; pause whenever you like and ' +
           'drag the depth slider to scrub back and forth through the same calculation. The ' +
           'second panel is the one to watch: it shows | |psi|^2 - 1 | at every depth the wave has reached, ' +
           'so you literally see the scattered wave peel off each feature and spread sideways ' +
           'between slices. Ahead of the wave the illumination is still the incident plane wave, ' +
           'so that region is drawn blank (no deviation from 1). A pure phase object has |psi|^2 = 1 everywhere by ' +
           'construction, so every ripple in that panel and in the exit-intensity profile beside ' +
           'it is Fresnel propagation inside the specimen - the projection approximation failing, ' +
           'with no multiple scattering involved. The phase panel compares the multislice phase ' +
           'with the pure phase-object phase; they coincide at the top of the specimen and ' +
           'separate as the narrow feature spreads.',
  hint: 'press play',
  width: 920, height: 470,
  controls: [
    { id:'th',    label:'Thickness',      min:10,  max:400, step:5,    value:120, unit:'nm' },
    { id:'dz',    label:'Slice \u0394z',  min:1,   max:50,  step:1,    value:10,  unit:ANG },
    { id:'kv',    label:'Voltage',        min:80,  max:300, step:20,   value:300, unit:'kV' },
    { id:'depth', label:'Depth reached',  min:0,   max:1,   step:0.01, value:1.00, unit:'of t' },
    { id:'obj',   label:'Specimen', type:'select', value:'layers',
      options:[['layers','Three features at different depths'],
               ['cols','Three columns through the full thickness']] },
    { id:'play',  label:'Play', type:'play', value:false },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const Vacc = v.kv * 1e3, lam = P.lambda(Vacc), sig = P.sigma(Vacc);
    const tA = v.th * 10;                                    /* thickness in A */
    const F = v.obj === 'cols' ? FEAT_COLS : FEAT_LAYERS;

    /* number of slices, capped for interactivity */
    let nz = Math.max(1, Math.round(tA / v.dz));
    if (nz > 600) nz = 600;
    const dz = tA / nz;
    /* play advances the depth slider itself, so pausing leaves the reader
       scrubbing from exactly where the animation got to */
    const dfrac = CXV.timeline(v, ctx, { play:'play', pos:'depth', max:1,
                                         period:10, integer:false });
    const nstep = Math.max(0, Math.round(dfrac * nz));

    /* ---- propagator with 2/3 band limit ---- */
    const Pre = new Float64Array(NX), Pim = new Float64Array(NX);
    for (let i = 0; i < NX; i++) {
      const k = KX[i];
      if (Math.abs(k) > KBWL) { Pre[i] = 0; Pim[i] = 0; continue; }
      const ph = -Math.PI * lam * k * k * dz;
      Pre[i] = Math.cos(ph); Pim[i] = Math.sin(ph);
    }

    /* ---- run the recursion over the whole specimen, recording |psi|^2 at every
       depth so the animation can show the scattered wave building up ---- */
    const FNX = 128, FNZ = 96;
    const field = new Float64Array(FNX * FNZ);
    const wr = new Float64Array(NX), wi = new Float64Array(NX);
    for (let i = 0; i < NX; i++) { wr[i] = 1; wi[i] = 0; }
    const wpoa = new Float64Array(NX), vn = new Float64Array(NX);
    const pr = new Float64Array(NX), pi = new Float64Array(NX);
    const poa = new Float64Array(NX);          /* accumulated phase-object phase */
    for (let i = 0; i < NX; i++) { pr[i] = 1; pi[i] = 0; }
    let maxSlicePhase = 0, rowDone = 0, fmin = 1e9, fmax = -1e9;
    for (let n = 0; n < nz; n++) {
      potCol(F, (n + 0.5) / nz, vn);
      for (let i = 0; i < NX; i++) {
        const ph = sig * vn[i] * dz;
        if (ph > maxSlicePhase) maxSlicePhase = ph;
        wpoa[i] += ph;
        const cr = Math.cos(ph), ci = Math.sin(ph);
        const x = wr[i], y = wi[i];
        wr[i] = x * cr - y * ci; wi[i] = x * ci + y * cr;
      }
      CX.fft1(wr, wi, false);
      cmul(wr, wi, Pre, Pim, NX);
      CX.fft1(wr, wi, true);
      const rowTo = Math.min(FNZ, Math.round((n + 1) / nz * FNZ));
      if (rowTo > rowDone) {
        for (let ix = 0; ix < FNX; ix++) {
          const i2 = ix * 2, I = wr[i2] * wr[i2] + wi[i2] * wi[i2];
          if (I < fmin) fmin = I;
          if (I > fmax) fmax = I;
          for (let iz = rowDone; iz < rowTo; iz++) field[iz * FNX + ix] = I;
        }
        rowDone = rowTo;
      }
      if (n + 1 === nstep) { pr.set(wr); pi.set(wi); poa.set(wpoa); }
    }

    const inten = new Float64Array(NX), phs = new Float64Array(NX);
    let imin = 1e9, imax = -1e9;
    for (let i = 0; i < NX; i++) {
      inten[i] = pr[i] * pr[i] + pi[i] * pi[i];
      if (inten[i] < imin) imin = inten[i];
      if (inten[i] > imax) imax = inten[i];
      let a = Math.atan2(pi[i], pr[i]);
      a += 2 * Math.PI * Math.round((poa[i] - a) / (2 * Math.PI));   /* branch-match to POA */
      phs[i] = a;
    }

    /* ---- panel A: potential map ---- */
    const MNX = 128, MNZ = 96;
    const map = new Float64Array(MNX * MNZ), col = new Float64Array(NX);
    for (let iz = 0; iz < MNZ; iz++) {
      potCol(F, (iz + 0.5) / MNZ, col);
      for (let ix = 0; ix < MNX; ix++) map[iz * MNX + ix] = col[ix * 2];
    }
    const ytk = [0, v.th * 0.25, v.th * 0.5, v.th * 0.75, v.th];
    const pa = ctx.plot({
      rect: [0, 0, 306, 240], xlim: [0, NX * PXA], ylim: [v.th, 0],
      yticks: ytk, xlabel: 'x (' + ANG + ')', ylabel: 'depth z (nm)',
      title: 'Potential above ice (0-6 V)', grid: false,
      margin: { l: 54, r: 12, t: 26, b: 42 },
    });
    pa.imshow(map, MNX, MNZ, { cmap: 'inferno', flip: false, vmin: 0, vmax: 6.2, smooth: true });
    pa.ctx.save(); pa.ctx.strokeStyle = T.line; pa.ctx.lineWidth = 1;
    pa.ctx.strokeRect(pa.x0 + 0.5, pa.y1 + 0.5, pa.W, pa.H); pa.ctx.restore();
    const zNow = dfrac * v.th;
    pa.hline(zNow, { color: T.ac3, dash: null, width: 2 });
    pa.ann(6, Math.max(dfrac, 0.15) * v.th, 'slice ' + nstep + ' / ' + nz,
           { color: T.ac3, align: 'left', baseline: 'bottom', dy: -6, box: true });

    /* ---- panel B: the wave field inside the specimen, as far as it has run ---- */
    const AMP = Math.max(Math.abs(fmax - 1), Math.abs(1 - fmin), 1e-4);
    const rowNow = Math.min(FNZ, Math.round(dfrac * FNZ));
    const shown = new Float64Array(FNX * FNZ);
    for (let iz = 0; iz < FNZ; iz++) {
      for (let ix = 0; ix < FNX; ix++) {
        shown[iz * FNX + ix] = iz < rowNow ? Math.abs(field[iz * FNX + ix] - 1) : 0;
      }
    }
    const pw = ctx.plot({
      rect: [306, 0, 300, 240], xlim: [0, NX * PXA], ylim: [v.th, 0],
      yticks: [], xlabel: 'x (' + ANG + ')',
      title: 'the wave, slice by slice', grid: false,
      margin: { l: 10, r: 12, t: 26, b: 42 },
    });
    pw.imshow(shown, FNX, FNZ, { cmap: 'inferno', vmin: 0, vmax: AMP * 0.55, smooth: true });
    pw.ctx.save(); pw.ctx.strokeStyle = T.line; pw.ctx.lineWidth = 1;
    pw.ctx.strokeRect(pw.x0 + 0.5, pw.y1 + 0.5, pw.W, pw.H); pw.ctx.restore();
    const zLab = Math.max(dfrac, 0.15) * v.th;
    pw.hline(dfrac * v.th, { color: T.ac3, dash: null, width: 2 });
    pw.ann(NX * PXA * 0.5, zLab, 'wave is here',
           { color: T.ac3, align: 'center', baseline: 'bottom', dy: -5, box: true });
    pw.ann(NX * PXA * 0.5, v.th * 0.97, 'brightness = | |psi|^2 - 1 |,  0 to ' +
           (AMP * 0.55).toFixed(4), { color: T.tx2, align: 'center', box: true });

    /* ---- panel C: exit intensity ---- */
    const pad = Math.max(0.02, (imax - imin) * 0.35);
    const pb = ctx.plot({
      rect: [606, 0, 314, 240], xlim: [0, NX * PXA],
      ylim: [imin - pad, imax + pad * 1.4],
      xlabel: 'x (' + ANG + ')', ylabel: '|psi|^2',
      title: 'Intensity at this depth',
      margin: { l: 66, r: 14, t: 26, b: 42 },
      yfmt: y => y.toFixed(3),
    });
    pb.hline(1, { color: T.tx3, dash: [4, 4] });
    pb.line(XA, inten, { color: T.ac2, width: 1.7 });
    pb.ann(NX * PXA * 0.97, 1, 'unscattered level', { color: T.tx3, align: 'right', baseline: 'bottom', dy: -3 });

    /* ---- panel C: phase ---- */
    let plo = 1e9, phi = -1e9;
    for (let i = 0; i < NX; i++) {
      plo = Math.min(plo, phs[i], poa[i]); phi = Math.max(phi, phs[i], poa[i]);
    }
    if (phi - plo < 1e-3) { plo -= 0.05; phi += 0.05; }
    const ppad = (phi - plo) * 0.25;
    const pc = ctx.plot({
      rect: [0, 240, 920, 230], xlim: [0, NX * PXA], ylim: [plo - ppad * 0.4, phi + ppad],
      xlabel: 'x (' + ANG + ')', ylabel: 'phase (rad)',
      title: 'Phase of the wave: multislice versus pure phase object',
      margin: { l: 78, r: 18, t: 26, b: 42 },
      yfmt: y => y.toFixed(2),
    });
    pc.line(XA, poa, { color: T.ac5, width: 4.0, alpha: 0.75, label: 'phase object  sigma * integral V dz' });
    pc.line(XA, phs, { color: T.ac, width: 1.9, label: 'multislice  arg(psi)' });
    pc.legend({ loc: 'tr' });

    /* ---- readout ---- */
    const zNowA = dfrac * tA;
    const fres = Math.sqrt(lam * Math.max(zNowA, 1e-9));
    const spread = lam * KBWL * zNowA;
    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' ' + ANG + '</b>, ' +
      '\u03c3 = <b>' + sig.toExponential(3) + ' rad/(V\u00b7' + ANG + ')</b> &nbsp;\u00b7&nbsp; ' +
      '<b>' + nz + '</b> slices of <b>' + dz.toFixed(2) + ' ' + ANG + '</b> ' +
      (Math.round(tA / v.dz) > 600 ? '<span class="k">(capped at 600 for interactivity)</span>' : '') +
      '<br>max phase imposed by one slice <b>' + maxSlicePhase.toFixed(4) +
      ' rad</b> <span class="k">(weak-phase per slice requires &lt;&lt; 1)</span>' +
      ' &nbsp;\u00b7&nbsp; band limit <b>' + KBWL.toFixed(3) + ' ' + IK +
      '</b> = <b>' + (1 / KBWL).toFixed(2) + ' ' + ANG + '</b> ' +
      '<span class="k">(2/3 of Nyquist ' + KNYQ.toFixed(3) + ' ' + IK + ')</span>' +
      '<br>depth reached <b>' + (zNowA / 10).toFixed(1) + ' nm</b> &nbsp;\u00b7&nbsp; ' +
      'Fresnel radius \u221a(\u03bb z) = <b>' + fres.toFixed(2) + ' ' + ANG + '</b> &nbsp;\u00b7&nbsp; ' +
      'lateral spread of band-limit information \u03bb k z = <b>' + spread.toFixed(1) + ' ' + ANG +
      '</b><br>intensity range <b>' + imin.toFixed(4) + ' to ' + imax.toFixed(4) +
      '</b> <span class="k">- all of it created by propagation, since the object only shifts phase</span>'
    );
  }
});

/* ================================================================== */
/* 3. Single versus multiple scattering                                */
/* ================================================================== */
const DN = 128, DPX = 2.0;                        /* 128 points over 256 A */
const DX = (function () { const a = new Float64Array(DN); for (let i = 0; i < DN; i++) a[i] = (i - DN / 2) * DPX; return a; })();
const DK = fftfreq(DN, DPX);
/* flat-topped protein-like features, edges softened with a 5 A Gaussian so the
   CTF ringing in the profile panel stays readable */
const DPROF = (function () {
  const raw = new Float64Array(DN), out = new Float64Array(DN);
  for (let i = 0; i < DN; i++) {
    const x = DX[i];
    raw[i] = Math.max(topHat((x + 60) / 55), topHat((x - 18) / 32), topHat((x - 88) / 12));
  }
  const sg = 1.6 / DPX, half = Math.max(1, Math.ceil(3 * sg));
  for (let i = 0; i < DN; i++) {
    let acc = 0, wsum = 0;
    for (let j = -half; j <= half; j++) {
      const m = i + j; if (m < 0 || m >= DN) continue;
      const w = Math.exp(-0.5 * (j / sg) * (j / sg));
      acc += w * raw[m]; wsum += w;
    }
    out[i] = acc / wsum;
  }
  return out;
})();

let DCACHE = null;
function divCompute(kv, df_um, dV, dzA) {
  const key = kv + '|' + df_um + '|' + dV + '|' + dzA;
  if (DCACHE && DCACHE.key === key) return DCACHE;
  const Vacc = kv * 1e3, lam = P.lambda(Vacc), sig = P.sigma(Vacc);
  /* pure aberration transfer, exp(-i chi); chi(0) = 0 so the unscattered beam is
     untouched and the weak-phase and phase-object models agree in the thin limit.
     Amplitude contrast is omitted here - it is a 7% effect and would only add a
     constant phase to the reference beam. */
  const Cs = 2.7, dfA = df_um * 1e4;
  const Hr = new Float64Array(DN), Hi = new Float64Array(DN);
  for (let i = 0; i < DN; i++) {
    const x = P.chi(Math.abs(DK[i]), lam, Cs, dfA);
    Hr[i] = Math.cos(x); Hi[i] = -Math.sin(x);
  }
  function linImg(tA) {
    const re = new Float64Array(DN), im = new Float64Array(DN);
    for (let i = 0; i < DN; i++) re[i] = sig * dV * tA * DPROF[i];
    CX.fft1(re, im, false);
    for (let i = 0; i < DN; i++) { const p1 = re[i], q1 = im[i]; re[i] = -q1; im[i] = p1; }
    cmul(re, im, Hr, Hi, DN);
    CX.fft1(re, im, true);
    const out = new Float64Array(DN);
    for (let i = 0; i < DN; i++) out[i] = 1 + 2 * re[i];
    return out;
  }
  function fullImg(wr, wi) {
    const re = Float64Array.from(wr), im = Float64Array.from(wi);
    CX.fft1(re, im, false);
    cmul(re, im, Hr, Hi, DN);
    CX.fft1(re, im, true);
    const out = new Float64Array(DN);
    for (let i = 0; i < DN; i++) out[i] = re[i] * re[i] + im[i] * im[i];
    return out;
  }
  function msWave(tA, cap) {
    let nz = Math.max(1, Math.round(tA / dzA)); if (nz > cap) nz = cap;
    const dz = tA / nz, kb = (2 / 3) / (2 * DPX);
    const Pr = new Float64Array(DN), Pi = new Float64Array(DN);
    for (let i = 0; i < DN; i++) {
      if (Math.abs(DK[i]) > kb) { Pr[i] = 0; Pi[i] = 0; continue; }
      const ph = -Math.PI * lam * DK[i] * DK[i] * dz;
      Pr[i] = Math.cos(ph); Pi[i] = Math.sin(ph);
    }
    const mr = new Float64Array(DN), mi = new Float64Array(DN);
    for (let i = 0; i < DN; i++) { mr[i] = 1; mi[i] = 0; }
    for (let n = 0; n < nz; n++) {
      for (let i = 0; i < DN; i++) {
        const ph = sig * dV * dz * DPROF[i];
        const cr = Math.cos(ph), ci = Math.sin(ph), x = mr[i], y = mi[i];
        mr[i] = x * cr - y * ci; mi[i] = x * ci + y * cr;
      }
      CX.fft1(mr, mi, false); cmul(mr, mi, Pr, Pi, DN); CX.fft1(mr, mi, true);
    }
    return [mr, mi, nz, dz];
  }
  function poaWave(tA) {
    const wr = new Float64Array(DN), wi = new Float64Array(DN);
    for (let i = 0; i < DN; i++) {
      const ph = sig * dV * tA * DPROF[i];
      wr[i] = Math.cos(ph); wi[i] = Math.sin(ph);
    }
    return [wr, wi];
  }
  /* matched filter: reference is the thin-limit linear image, mean removed, so
     the weak-phase model returns exactly the true thickness by construction */
  const t0 = 10, ref = linImg(t0);
  let rm = 0; for (let i = 0; i < DN; i++) rm += ref[i];
  rm /= DN;
  let rr = 0; for (let i = 0; i < DN; i++) { ref[i] -= rm; rr += ref[i] * ref[i]; }
  function amp(img) {
    let m = 0; for (let i = 0; i < DN; i++) m += img[i];
    m /= DN;
    let s2 = 0; for (let i = 0; i < DN; i++) s2 += (img[i] - m) * ref[i];
    return s2 / rr * t0;
  }
  const NT = 40, tmaxA = 4000;
  const ts = new Float64Array(NT);
  const aw = new Float64Array(NT), ap = new Float64Array(NT), am = new Float64Array(NT);
  const ew = new Float64Array(NT), ep = new Float64Array(NT), em = new Float64Array(NT);
  for (let j = 0; j < NT; j++) {
    const tA = tmaxA * (j + 1) / NT;
    ts[j] = tA / 10;
    aw[j] = amp(linImg(tA)) / 10;
    const pw = poaWave(tA);
    ap[j] = amp(fullImg(pw[0], pw[1])) / 10;
    const mw = msWave(tA, 64);
    am[j] = amp(fullImg(mw[0], mw[1])) / 10;
    ew[j] = aw[j] / ts[j]; ep[j] = ap[j] / ts[j]; em[j] = am[j] / ts[j];
  }
  DCACHE = { key: key, ts: ts, aw: aw, ap: ap, am: am, ew: ew, ep: ep, em: em,
             lam: lam, sig: sig, linImg: linImg, fullImg: fullImg,
             msWave: msWave, poaWave: poaWave };
  return DCACHE;
}

CX.widget('w05-divergence', {
  title: 'Single scattering versus the full dynamical calculation',
  caption: 'A protein-like object in ice, imaged three ways at every thickness: the weak-phase ' +
           'object approximation (linear in the potential), the full phase-object approximation ' +
           '(exp(i sigma Vp), still one projection) and multislice (Fresnel propagation between ' +
           'slices). Each exit wave is pushed through a real CTF and the amplitude of the ' +
           'linear-response part of the image is recovered with a matched filter, calibrated so ' +
           'that the weak-phase model returns the true thickness exactly. Left: the recovered ' +
           'signal grows, saturates and reverses sign (beyond the analytic sigma*dV*t = pi/2 and pi points, because the cos(phi) - 1 term also contributes), while the ' +
           'weak-phase line climbs off the top of the panel. Right: the same thing as a fraction ' +
           'of what linear theory promised. Bottom: the actual image profiles - note where the ' +
           'weak-phase intensity goes negative, which is impossible and tells you the ' +
           'approximation has already failed. Amplitude contrast is switched off so that ' +
           'the three models coincide exactly in the thin limit.',
  width: 920, height: 520,
  controls: [
    { id:'dV', label:'\u0394V protein - ice', min:1.0, max:6.0, step:0.1,  value:3.4, unit:'V' },
    { id:'kv', label:'Voltage',               min:80,  max:300, step:20,   value:300, unit:'kV' },
    { id:'df', label:'Defocus \u0394f',       min:0.2, max:3.0, step:0.1,  value:1.0, unit:'\u00b5m' },
    { id:'dz', label:'Slice \u0394z',         min:5,   max:80,  step:5,    value:20,  unit:ANG },
    { id:'tc', label:'Thickness cursor',      min:10,  max:400, step:5,    value:100, unit:'nm' },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const D = divCompute(v.kv, v.df, v.dV, v.dz);
    const sig = D.sig;
    const tHalf = 1.5708 / (sig * v.dV) / 10, tFull = Math.PI / (sig * v.dV) / 10;

    /* ---------- panel A: absolute recovered signal ---------- */
    let alo = 0, ahi = 0;
    for (let j = 0; j < D.ts.length; j++) {
      alo = Math.min(alo, D.ap[j], D.am[j]); ahi = Math.max(ahi, D.ap[j], D.am[j]);
    }
    const aspan = Math.max(ahi - alo, 1e-3);
    const p = ctx.plot({
      rect: [0, 0, 460, 270], xlim: [0, 400],
      ylim: [alo - 0.30 * aspan, ahi + 0.55 * aspan],
      xlabel: 'thickness t (nm)', ylabel: 'recovered signal (nm equivalent)',
      title: 'Contrast grows, saturates, then reverses',
      margin: { l: 64, r: 14, t: 28, b: 42 }, yfmt: y => y.toFixed(0),
    });
    p.hline(0, { color: T.tx3, dash: null });
    p.line(D.ts, D.aw, { color: T.ac3, dash: [6, 4], width: 1.8, label: 'weak phase (y = t)' });
    p.line(D.ts, D.ap, { color: T.ac,  width: 2.0, label: 'phase object' });
    p.line(D.ts, D.am, { color: T.ac2, width: 2.0, label: 'multislice' });
    p.vline(v.tc, { color: T.tx2, dash: [2, 3] });
    if (tHalf < 400) p.vline(tHalf, { color: T.ac5, dash: [4, 3] });
    if (tFull < 400) p.vline(tFull, { color: T.ac4, dash: [4, 3] });
    if (tHalf < 380) p.ann(tHalf, ahi + 0.44 * aspan, ' \u03c3\u0394Vt=\u03c0/2',
                           { color: T.ac5, align: 'left' });
    if (tFull < 380) p.ann(tFull, ahi + 0.26 * aspan, ' \u03c3\u0394Vt=\u03c0',
                           { color: T.ac4, align: 'left' });
    p.legend({ loc: 'tr' });

    /* ---------- panel B: efficiency ---------- */
    let elo = 0, ehi = 1;
    for (let j = 0; j < D.ts.length; j++) {
      elo = Math.min(elo, D.ep[j], D.em[j]); ehi = Math.max(ehi, D.ep[j], D.em[j]);
    }
    const q = ctx.plot({
      rect: [460, 0, 460, 270], xlim: [0, 400], ylim: [elo - 0.12, ehi + 0.30],
      xlabel: 'thickness t (nm)', ylabel: 'recovered / weak-phase prediction',
      title: 'Fraction of the promised signal that survives',
      margin: { l: 66, r: 14, t: 28, b: 42 }, yfmt: y => y.toFixed(2),
    });
    q.hline(0, { color: T.tx3, dash: null });
    q.hline(1, { color: T.ac3, dash: [6, 4] });
    q.ann(6, 1.05, 'weak-phase object = 1 by definition', { color: T.ac3, align: 'left' });
    q.line(D.ts, D.ep, { color: T.ac,  width: 2.0, label: 'phase object' });
    q.line(D.ts, D.em, { color: T.ac2, width: 2.0, label: 'multislice' });
    q.vline(v.tc, { color: T.tx2, dash: [2, 3] });
    q.legend({ loc: 'tr' });

    /* ---------- panel C: image profiles at the cursor ---------- */
    const tA = v.tc * 10;
    const Ilin = D.linImg(tA);
    const pw = D.poaWave(tA), Ipoa = D.fullImg(pw[0], pw[1]);
    const mw = D.msWave(tA, 64), Ims = D.fullImg(mw[0], mw[1]);
    let ilo = 1e9, ihi = -1e9, llo = 1e9;
    for (let i = 0; i < DN; i++) {
      ilo = Math.min(ilo, Ipoa[i], Ims[i]); ihi = Math.max(ihi, Ipoa[i], Ims[i]);
      llo = Math.min(llo, Ilin[i]);
    }
    const ipad = Math.max(0.05, (ihi - ilo) * 0.30);
    const r = ctx.plot({
      rect: [0, 270, 920, 250], xlim: [DX[0], DX[DN - 1]],
      ylim: [ilo - ipad * 1.1, ihi + ipad],
      xlabel: 'x (' + ANG + ')', ylabel: 'image intensity',
      title: 'Image profiles at t = ' + v.tc.toFixed(0) + ' nm  (\u0394f = ' +
             v.df.toFixed(1) + ' \u00b5m, Cs = 2.7 mm)',
      margin: { l: 66, r: 18, t: 28, b: 42 }, yfmt: y => y.toFixed(2),
    });
    const objBase = ilo - ipad * 1.0;
    r.fill(DX, CX.map(DPROF, () => objBase), CX.map(DPROF, d => objBase + d * ipad * 0.55),
           { color: T.tx2, alpha: 0.30, label: 'object' });
    r.hline(1, { color: T.tx3, dash: [4, 4] });
    r.line(DX, Ilin, { color: T.ac3, dash: [6, 4], width: 1.6, label: 'weak phase' });
    r.line(DX, Ipoa, { color: T.ac,  width: 1.9, label: 'phase object' });
    r.line(DX, Ims,  { color: T.ac2, width: 1.9, label: 'multislice' });
    r.legend({ loc: 'tl' });
    if (llo < 0) {
      r.ann(DX[DN - 1] - 4, ihi + ipad * 0.55,
            'weak-phase image dips to ' + llo.toFixed(2) + ' - a negative intensity, so the ' +
            'linear model is already invalid here',
            { color: T.ac4, align: 'right' });
    }

    /* ---------- numbers ---------- */
    function firstBelow(arr, thr) {
      for (let j = 0; j < arr.length; j++) if (arr[j] < thr) return D.ts[j];
      return null;
    }
    function firstGap(a2, b2, thr) {
      for (let j = 0; j < a2.length; j++) if (Math.abs(a2[j] - b2[j]) > thr) return D.ts[j];
      return null;
    }
    function zeroCross(arr) {
      for (let j = 1; j < arr.length; j++) if (arr[j - 1] > 0 && arr[j] <= 0) {
        const f = arr[j - 1] / (arr[j - 1] - arr[j]);
        return D.ts[j - 1] + f * (D.ts[j] - D.ts[j - 1]);
      }
      return null;
    }
    let jpk = 0; for (let j = 0; j < D.ts.length; j++) if (D.ap[j] > D.ap[jpk]) jpk = j;
    const tdiv = firstBelow(D.ep, 0.9), tms = firstGap(D.ep, D.em, 0.10), tzero = zeroCross(D.ep);
    const fmt = x => (x == null ? 'beyond 400 nm' : x.toFixed(0) + ' nm');
    let jc = 0; for (let j = 0; j < D.ts.length; j++) if (D.ts[j] <= v.tc) jc = j;
    ctx.readout(
      '\u03c3\u0394V = <b>' + (sig * v.dV).toExponential(3) + ' rad/' + ANG + '</b> &nbsp;\u00b7&nbsp; ' +
      'phase through the thickest part at the cursor <b>' + (sig * v.dV * tA).toFixed(2) +
      ' rad</b> <span class="k">(= ' + (sig * v.dV * tA / Math.PI).toFixed(2) + '\u03c0)</span><br>' +
      'weak-phase model is 10% optimistic by <b>' + fmt(tdiv) + '</b>; signal peaks at <b>' +
      D.ts[jpk].toFixed(0) + ' nm</b> <span class="k">(analytic \u03c3\u0394Vt = \u03c0/2 at ' +
      tHalf.toFixed(0) + ' nm)</span>; contrast reverses at <b>' + fmt(tzero) +
      '</b> <span class="k">(analytic \u03c0 at ' + tFull.toFixed(0) + ' nm)</span><br>' +
      'multislice departs from the single projection by 10% of the linear prediction at <b>' +
      fmt(tms) + '</b> <span class="k">- this is Fresnel propagation inside the specimen, not ' +
      'plural scattering</span><br>' +
      'at the cursor the phase object recovers <b>' + (100 * D.ep[jc]).toFixed(0) +
      '%</b> and multislice <b>' + (100 * D.em[jc]).toFixed(0) +
      '%</b> <span class="k">of the weak-phase prediction</span>'
    );
  }
});

/* ================================================================== */
/* 4. Ewald sphere geometry                                            */
/* ================================================================== */
CX.widget('w05-ewald', {
  title: 'Ewald sphere curvature and the flat-projection limit',
  caption: 'Elastic scattering samples a sphere of radius 1/lambda, not a plane. The left panel ' +
           'draws that sphere against the rel-rods of a slab of thickness t (half-length 1/2t); ' +
           'the vertical axis is exaggerated by the factor printed in the readout, because ' +
           '1/lambda is 50.8 1/A at 300 kV while the frequencies of interest are below 1 1/A. Where the ' +
           'sphere leaves the rods, the projection approximation has failed. The right panel ' +
           'turns that crossing into the familiar d = sqrt(lambda t) and places your current ' +
           'specimen on it.',
  width: 920, height: 420,
  controls: [
    { id:'kv',   label:'Voltage',           min:80,  max:300, step:20,   value:300, unit:'kV' },
    { id:'t',    label:'Specimen / particle thickness', min:10, max:400, step:5, value:100, unit:'nm' },
    { id:'kmax', label:'Frequency range shown', min:0.1, max:1.0, step:0.05, value:0.5, unit:IK },
    { id:'ssb',  label:'Show both sidebands', type:'check', value:true },
  ],
  draw(g, v, ctx) {
    const T = CX.theme();
    const lam = P.lambda(v.kv * 1e3), tA = v.t * 10;
    const S = 1e4;                                   /* plot qz in units of 1e-4 1/A */
    const qz = k => (1 / lam - Math.sqrt(Math.max(0, 1 / (lam * lam) - k * k))) * S;
    const rod = 0.5 / tA * S;                        /* rel-rod half length, same units */
    const M = Math.max(qz(v.kmax), rod);
    const ylo = -1.45 * M, yhi = 1.85 * M;

    const p = ctx.plot({
      rect: [0, 0, 470, 420], xlim: [-v.kmax, v.kmax], ylim: [ylo, yhi],
      xlabel: 'in-plane spatial frequency k (' + IK + ')',
      ylabel: 'q_z   (10^-4 ' + IK + ')',
      title: 'Ewald sphere against the rel-rods of a ' + v.t.toFixed(0) + ' nm slab',
      margin: { l: 70, r: 16, t: 28, b: 44 },
      xfmt: x => x.toFixed(2), yfmt: y => y.toFixed(1),
    });
    /* rel-rods: vertical bars at a comb of k */
    const nrod = 21;
    for (let i = 0; i < nrod; i++) {
      const k = -v.kmax + 2 * v.kmax * i / (nrod - 1);
      p.ctx.save();
      p.ctx.strokeStyle = T.tx3; p.ctx.globalAlpha = 0.55; p.ctx.lineWidth = 2.5;
      p.ctx.beginPath(); p.ctx.moveTo(p.X(k), p.Y(-rod)); p.ctx.lineTo(p.X(k), p.Y(rod)); p.ctx.stroke();
      p.ctx.restore();
    }
    p.hline(0, { color: T.tx2, dash: null });
    p.ann(0, ylo * 0.80, 'rel-rods of the slab, half-length 1/2t = ' +
          (0.5 / tA).toExponential(2) + ' ' + IK,
          { color: T.tx2, align: 'center', box: true });

    /* the sphere */
    const ks = CX.linspace(-v.kmax, v.kmax, 400);
    p.line(ks, CX.map(ks, k => qz(k)), { color: T.ac, width: 2.2, label: 'Ewald sphere  q_z = \u03bbk\u00b2/2' });
    if (v.ssb) {
      p.line(ks, CX.map(ks, k => -qz(k)), { color: T.ac5, dash: [5, 4], width: 1.8,
             label: 'conjugate sideband' });
    }
    p.line(ks, CX.map(ks, () => 0), { color: T.ac3, dash: [3, 4], width: 1.6, label: 'projection assumes q_z = 0' });

    /* crossing: qz(k) = rod  ->  k = sqrt(1/(lam t)) */
    const kcross = Math.sqrt(1 / (lam * tA));
    if (kcross < v.kmax) {
      p.vline(kcross, { color: T.ac4, dash: [4, 3], width: 1.6 });
      p.vline(-kcross, { color: T.ac4, dash: [4, 3], width: 1.6 });
      p.points([kcross], [qz(kcross)], { color: T.ac4, size: 4.5 });
      p.ann(kcross, yhi - (yhi - ylo) * 0.08, ' d = ' + (1 / kcross).toFixed(2) + ' ' + ANG,
            { color: T.ac4, align: 'left', box: true });
    }
    p.legend({ loc: 'tl' });

    /* exaggeration factor */
    const exag = ((2 * v.kmax) / p.W) / (((yhi - ylo) / S) / p.H);

    /* ---- right: d_min versus thickness ---- */
    const tt = CX.linspace(10, 400, 200);
    const q = ctx.plot({
      rect: [470, 0, 450, 420], xlim: [0, 400], ylim: [0, 11],
      xlabel: 'thickness or particle diameter (nm)', ylabel: 'limiting resolution d (' + ANG + ')',
      title: 'Where the flat-Ewald approximation fails',
      margin: { l: 62, r: 16, t: 28, b: 44 },
    });
    q.fill(tt, CX.map(tt, x => Math.sqrt(lam * x * 10 / 2)),
               CX.map(tt, x => Math.sqrt(2 * lam * x * 10)),
           { color: T.tx2, alpha: 0.10,
             label: 'prefactor range at ' + v.kv + ' kV' });
    const cyc = [[300, T.ac], [200, T.ac2], [100, T.ac5]];
    cyc.forEach(c => {
      const l2 = P.lambda(c[0] * 1e3);
      q.line(tt, CX.map(tt, x => Math.sqrt(l2 * x * 10)), { color: c[1], width: 2.0,
             label: c[0] + ' kV,  d = \u221a(\u03bbt)' });
    });
    const dmin = Math.sqrt(lam * tA);
    q.points([v.t], [dmin], { color: T.ac4, size: 5.5 });
    q.ann(v.t, dmin + 0.55, ' ' + dmin.toFixed(2) + ' ' + ANG, { color: T.ac4, align: 'left', box: true });
    [[1.6, '13 nm particle at 300 kV'], [4.44, '100 nm at 300 kV']].forEach(mk => {
      q.hline(mk[0], { color: T.tx3, dash: [2, 4] });
      q.ann(396, mk[0] + 0.3, mk[1], { color: T.tx3, align: 'right' });
    });
    q.legend({ loc: 'tl' });

    ctx.readout(
      '\u03bb = <b>' + lam.toFixed(4) + ' ' + ANG + '</b>, Ewald radius 1/\u03bb = <b>' +
      (1 / lam).toFixed(1) + ' ' + IK + '</b> &nbsp;\u00b7&nbsp; vertical axis exaggerated <b>' +
      exag.toFixed(0) + '\u00d7</b><br>' +
      'rel-rod half-length 1/2t = <b>' + (0.5 / tA).toExponential(2) + ' ' + IK +
      '</b> &nbsp;\u00b7&nbsp; q_z at k = ' + v.kmax.toFixed(2) + ' ' + IK + ' is <b>' +
      (qz(v.kmax) / S).toExponential(2) + ' ' + IK + '</b> <span class="k">(= ' +
      (qz(v.kmax) / S * 2 * tA).toFixed(1) + ' rel-rod half-lengths)</span><br>' +
      'flat-Ewald limit: <b>' + dmin.toFixed(2) + ' ' + ANG + '</b> with d = \u221a(\u03bbt); ' +
      '<span class="k">strict \u221a(2\u03bbt) = </span><b>' + Math.sqrt(2 * lam * tA).toFixed(2) +
      ' ' + ANG + '</b>, <span class="k">loose \u221a(\u03bbt/2) = </span><b>' +
      Math.sqrt(lam * tA / 2).toFixed(2) + ' ' + ANG + '</b><br>' +
      '<span class="k">Maximum thickness that is still a projection at 3 ' + ANG + ': </span><b>' +
      (9 / lam / 10).toFixed(0) + ' nm</b><span class="k">; at 5 ' + ANG + ': </span><b>' +
      (25 / lam / 10).toFixed(0) + ' nm</b>'
    );
  }
});
})();
