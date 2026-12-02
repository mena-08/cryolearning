#!/usr/bin/env node
/* Execute the code readers copy, and compare it with the published output.
   node tools/code_examples_test.js [chapter-slug ...] */
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const root = path.resolve(__dirname, '..');
const manifest = { window: {} };
vm.runInNewContext(fs.readFileSync(path.join(root, 'assets/js/course.js'), 'utf8'), manifest);
const chapters = manifest.window.COURSE.parts.flatMap(part => part.chapters.map(chapter => chapter.slug));
const requested = process.argv.slice(2), slugs = requested.length ? requested : chapters;
const entities = { lt: '<', gt: '>', amp: '&', quot: '"', apos: "'", nbsp: '\u00a0' };
const decode = text => text.replace(/&(lt|gt|amp|quot|apos|nbsp|#x[\da-f]+|#\d+);/gi, (_, key) => {
  if (key.startsWith('#')) return String.fromCodePoint(key[1].toLowerCase() === 'x' ? parseInt(key.slice(2), 16) : Number(key.slice(1)));
  return entities[key.toLowerCase()];
});
let failures = 0, count = 0;
for (const slug of slugs) {
  try {
    assert.ok(chapters.includes(slug), 'unknown chapter');
    const html = fs.readFileSync(path.join(root, 'chapters', slug, 'index.html'), 'utf8');
    const examples = [...html.matchAll(/<details\b[^>]*class="code-example"[^>]*>([\s\S]*?)<\/details>/g)];
    assert.ok(examples.length, 'no code example in this chapter');
    const ids = new Set([...html.matchAll(/\bid="([^"]+)"/g)].map(match => match[1]));
    for (const [index, example] of examples.entries()) {
      const source = example[1].match(/<code class="language-javascript">([\s\S]*?)<\/code>/);
      const expected = example[1].match(/<samp>([\s\S]*?)<\/samp>/);
      assert.ok(source && expected, 'code or expected output missing');
      const actual = [];
      vm.runInNewContext(decode(source[1]), { console: { log: (...values) => actual.push(values.map(String).join(' ')) } }, { filename: slug + ':example-' + (index + 1), timeout: 1000 });
      assert.equal(actual.join('\n').trim(), decode(expected[1]).trim(), 'published output differs from the executable example');
      const links = [...example[1].matchAll(/href="#([^"]+)"/g)];
      assert.ok(links.length, 'example has no link to its visual explanation');
      for (const link of links) assert.ok(ids.has(link[1]), 'missing visual anchor #' + link[1]);
      count++;
    }
    console.log('ok   ' + slug + ': ' + examples.length + ' executable example(s)');
  } catch (error) {
    failures++;
    console.error('FAIL ' + slug + ': ' + error.message);
  }
}
console.log(failures ? failures + ' chapter(s) failed' : 'all good: ' + count + ' examples match their published outputs');
process.exitCode = failures ? 1 : 0;
