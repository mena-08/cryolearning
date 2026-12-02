#!/usr/bin/env node
/* Optional Playwright check of the visible code, disclosure and visual links.
   node tools/code_examples_browser_test.js --browsers chromium,webkit --shots /tmp/cryo-code */
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), { pathToFileURL } = require('node:url');
const pw = require('playwright');
const args = process.argv.slice(2);
const option = (name, fallback) => { const i = args.indexOf('--' + name); return i < 0 ? fallback : args[i + 1]; };
const engines = option('browsers', 'chromium').split(','), shots = option('shots', null);
const chapters = ['p01-why-electrons', 'p04-image-formation', 'ch15-spa-pipeline', 'ch90-fourier-toolkit'];
if (shots) fs.mkdirSync(shots, { recursive: true });
(async () => {
  for (const engine of engines) {
    const browser = await pw[engine].launch();
    try {
      for (const mobile of [false, true]) for (const theme of ['light', 'dark']) {
        const context = await browser.newContext({ viewport: mobile ? { width: 390, height: 844 } : { width: 1280, height: 900 }, hasTouch: mobile });
        const page = await context.newPage(), errors = [];
        page.setDefaultTimeout(5000);
        page.on('pageerror', error => errors.push(error.message));
        for (const chapter of chapters) {
          await page.goto(pathToFileURL(path.resolve(__dirname, '../chapters', chapter, 'index.html')).href);
          await page.addStyleTag({ content: 'html{scroll-behavior:auto !important}' });
          if (await page.getAttribute('html', 'data-theme') !== theme) await page.locator('#themebtn').click();
          const example = page.locator('.code-example').first(), summary = example.locator('summary');
          const source = example.locator('pre').first();
          assert.equal(await source.isVisible(), false, 'code is optional, not a prerequisite');
          assert.equal(await page.locator('.katex-error').count(), 0, 'supporting equations must still render');
          if (mobile) await summary.tap(); else await summary.press('Enter');
          assert.equal(await source.isVisible(), true, 'native disclosure must reveal copyable code');
          const result = await example.evaluate(element => {
            const actual = [];
            Function('console', element.querySelector('code').textContent)({ log: (...values) => actual.push(values.map(String).join(' ')) });
            return { actual: actual.join('\n').trim(), expected: element.querySelector('samp').textContent.trim() };
          });
          assert.equal(result.actual, result.expected, 'visible copied code must reproduce visible output');
          assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), true, 'code must not widen the page');
          await source.focus();
          assert.equal(await source.evaluate(element => element.scrollWidth <= element.clientWidth + 1), true, 'long code lines must wrap so no text is hidden off-screen');
          const name = engine + '-' + (mobile ? 'phone' : 'desktop') + '-' + theme + '-' + chapter;
          if (shots) await example.screenshot({ path: path.join(shots, name + '.png') });
          const visual = example.locator('a[href^="#"]').first(), hash = await visual.getAttribute('href');
          await visual.click();
          assert.equal(new URL(page.url()).hash, hash, 'visual link must navigate to its supporting example');
          if (mobile) await summary.tap(); else await summary.press('Enter');
          assert.equal(await source.isVisible(), false, 'reader can return to visual-only reading');
          assert.deepEqual(errors, []);
          console.log('ok   ' + name);
        }
        await context.close();
      }
    } finally { await browser.close(); }
  }
  console.log('all good');
})().catch(error => { console.error(error); process.exitCode = 1; });
