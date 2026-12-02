#!/usr/bin/env node
/* Browser checks of the guided resolution lesson. Requires optional Playwright.
   node tools/guided_test.js --browsers chromium,firefox,webkit --shots /tmp/cryo-guided */
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), { pathToFileURL } = require('node:url');
const pw = require('playwright');
const args = process.argv.slice(2);
const option = (name, fallback) => { const i = args.indexOf('--' + name); return i < 0 ? fallback : args[i + 1]; };
const engines = option('browsers', 'chromium').split(','), shots = option('shots', null);
if (shots) fs.mkdirSync(shots, { recursive: true });
const url = pathToFileURL(path.resolve(__dirname, '../chapters/p01-why-electrons/index.html')).href;
(async () => {
  for (const engine of engines) {
    const browser = await pw[engine].launch();
    try {
      for (const mobile of [false, true]) for (const theme of ['light', 'dark']) {
        const context = await browser.newContext({ viewport: mobile ? { width: 390, height: 844 } : { width: 1280, height: 900 }, hasTouch: mobile });
        const page = await context.newPage(), errors = [];
        page.setDefaultTimeout(5000);
        page.on('pageerror', error => errors.push(error.message));
        const click = locator => mobile ? locator.tap() : locator.click();
        const name = engine + '-' + (mobile ? 'phone' : 'desktop') + '-' + theme;
        const snapshot = async state => { if (shots) await widget.screenshot({ path: path.join(shots, name + '-' + state + '.png') }); };
        await page.goto(url);
        await page.addStyleTag({ content: 'html{scroll-behavior:auto !important}' });
        if (await page.getAttribute('html', 'data-theme') !== theme) await click(page.locator('#themebtn'));
        const widget = page.locator('#wp01-rayleigh');
        await widget.locator('canvas').scrollIntoViewIfNeeded();
        const waitForResult = text => page.waitForFunction(value => document.querySelector('#wp01-rayleigh .wsummary').textContent.includes(value), text);
        await waitForResult('The two points merge.');
        assert.equal(await widget.locator('.wctl input:visible, .wctl select:visible').count(), 1, name + ': expose only the main lever');
        assert.equal(await widget.locator('.wout').isVisible(), false, name + ': technical output starts collapsed');
        await snapshot('light-preset');
        const electrons = widget.locator('.wpresets button').filter({ hasText: 'Electrons' });
        await click(electrons);
        await waitForResult('Two distinct points.');
        assert.equal(await electrons.getAttribute('aria-pressed'), 'true');
        await snapshot('electrons-preset');
        const separation = widget.getByLabel('Distance between the two points', { exact: true });
        await separation.press('Home');
        await waitForResult('Nearly there: the points still overlap.');
        await separation.press('End');
        await waitForResult('Two distinct points.');
        await click(widget.locator('.wadvanced > summary'));
        const wavelength = widget.getByLabel('Wavelength', { exact: true });
        await wavelength.press('ArrowRight');
        assert.equal(await electrons.getAttribute('aria-pressed'), 'false', name + ': a custom setting must not retain a preset label');
        const custom = await wavelength.inputValue();
        await widget.getByLabel('Show the brightness profile and scale', { exact: true }).check();
        await click(widget.locator('.wdetails > summary'));
        assert.match(await widget.locator('.wout').innerText(), /EMD-68809/);
        assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), true, name + ': expanded controls must not overflow');
        await snapshot('analysis');
        await click(widget.locator('.wadvanced > summary'));
        assert.equal(await wavelength.isVisible(), false);
        await click(widget.locator('.wadvanced > summary'));
        assert.equal(await wavelength.inputValue(), custom, name + ': collapsing controls must preserve the experiment');
        assert.deepEqual(errors, []);
        await context.close();
        console.log('ok   ' + name + ': presets, resolution threshold, custom settings, optional analysis and provenance');
      }
    } finally { await browser.close(); }
  }
  console.log('all good');
})().catch(error => { console.error(error); process.exitCode = 1; });
