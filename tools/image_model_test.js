#!/usr/bin/env node
/* Deterministic numerical checks for the shared teaching image model. */
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const ctx = vm.createContext({ console }); ctx.window = ctx;
for (const file of ['cx.js', 'cxvol.js']) vm.runInContext(fs.readFileSync(path.join(__dirname, '../assets/js', file), 'utf8'), ctx);
const { CX, CXV } = ctx;
const n = 32, apix = 2, amplitude = 0.02, phase = new Float64Array(n * n);
for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) phase[y * n + x] = amplitude * Math.cos(2 * Math.PI * x / n);
const close = (actual, expected, tolerance = 1e-6) => assert.ok(Math.abs(actual - expected) <= tolerance, `${actual} differs from ${expected}`);
const opts = { defocus: 1.5, cs: 0, w: 0 };
const image = CXV.expose(phase, n, apix, opts);
const lambda = CX.PH.lambda(300000), k = 1 / (n * apix);
const transfer = Math.sin(Math.PI * lambda * 15000 * k * k);
for (let i = 0; i < image.length; i++) close(image[i], 1 - 2 * phase[i] * transfer);
assert.ok(image[0] < 1, 'positive low-frequency phase must give dark underfocus contrast');
const shifted = CXV.expose(Float64Array.from(phase, x => x + 0.7), n, apix, opts);
for (let i = 0; i < image.length; i++) close(shifted[i], image[i]);
for (const value of CXV.expose(phase, n, apix, { defocus: 0, cs: 0, w: 0 })) close(value, 1);
const plate = CXV.expose(phase, n, apix, { defocus: 0, cs: 0, w: 0, phasePlate: Math.PI / 2 });
for (let i = 0; i < plate.length; i++) close(plate[i], 1 - 2 * phase[i]);
/* Absorption darkens rather than brightens a positive-density region at focus.
   The legacy plotting API and image model must also place their zeros together. */
for (const phasePlate of [0, Math.PI / 2]) {
  for (const frequency of [0, 0.01, 0.05, 0.1, 0.2]) {
    close(CX.PH.ctf(frequency, lambda, 2.7, 15000, 0.07, phasePlate),
      CXV.ctf1(frequency, { defocus: 1.5, w: 0.07, phasePlate }));
  }
}
const absorption = CXV.expose(phase, n, apix, { defocus: 0, cs: 0, w: 0.1 });
for (let i = 0; i < absorption.length; i++) close(absorption[i], 1 - 0.2 * phase[i]);
const flat = new Float64Array(64 * 64), mean = 8;
const counts = CXV.expose(flat, 64, 2, { dose: mean / 4, rng: CX.rng(867) });
let sum = 0, sum2 = 0;
for (const c of counts) { assert.ok(Number.isInteger(c) && c >= 0); sum += c; sum2 += c * c; }
const measured = sum / counts.length, variance = sum2 / counts.length - measured * measured;
close(measured, mean, 0.25); close(variance, mean, 0.8);
/* A rounded normal can pass mean/variance checks but has the wrong skew.
   The Poisson third central moment equals its mean, also above the old cutoff. */
for (const lambda of [10, 40, 10000]) {
  const random = CX.rng(711 + lambda), samples = 131072;
  let first = 0, second = 0, third = 0;
  for (let i = 0; i < samples; i++) {
    const value = CX.poisson(random, lambda), d = value - lambda;
    assert.ok(Number.isInteger(value) && value >= 0);
    first += d; second += d * d; third += d * d * d;
  }
  close(first / samples, 0, 6 * Math.sqrt(lambda / samples));
  close(second / samples, lambda, lambda * 0.04);
  if (lambda === 40) close(third / samples, lambda, lambda * 0.35);
}
console.log('all good: CTF sign and magnitude, uniform-phase invariance, in-focus/phase-plate contrast, Poisson mean, variance and skew');
