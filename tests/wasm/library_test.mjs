// Tests of the browser build of the whole library, under node.
// @author Olumuyiwa Oluwasanmi
//
//   node tests/wasm/library_test.mjs <directory with nimblecas_library.js>
//
// It copies web/library.js and web/library-worker.js there, because the worker finds the engine next
// to itself, and runs them on a worker of node.

import assert from 'node:assert/strict';
import { copyFile, readFile } from 'node:fs/promises';
import { resolve } from 'node:path';
import test, { after, before } from 'node:test';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { Worker } from 'node:worker_threads';

const root = fileURLToPath(new URL('../../', import.meta.url));
const built = resolve(process.argv[2] ?? process.env.NIMBLECAS_WASM ?? '.');
for (const name of ['library.js', 'library-worker.js']) {
  await copyFile(`${root}web/${name}`, `${built}/${name}`);
}
const { Library } = await import(pathToFileURL(`${built}/library.js`));

// A worker of node with what library.js uses of a worker of the browser.
const shim = `
  import { parentPort } from 'node:worker_threads';
  globalThis.self = globalThis;
  globalThis.postMessage = (m) => parentPort.postMessage(m);
  const early = [];
  let hear = (m) => early.push(m);
  parentPort.on('message', (data) => hear({ data }));
  globalThis.addEventListener = (_, f) => { hear = f; early.splice(0).forEach(f); };
  await import(${JSON.stringify(pathToFileURL(`${built}/library-worker.js`).href)});`;
const start = () => {
  const worker = new Worker(new URL(`data:text/javascript,${encodeURIComponent(shim)}`));
  const facade = {
    postMessage: (m) => worker.postMessage(m),
    terminate: () => worker.terminate(),
  };
  worker.on('message', (data) => facade.onmessage?.({ data }));
  worker.on('error', (problem) => facade.onerror?.(problem));
  return facade;
};

let library;
before(async () => {
  library = new Library(start);
  await library.ready;
});
after(() => library.close());

test('values, names and expressions', async () => {
  assert.deepEqual(await library.evaluate('2/4 + 1/4'), { kind: 'an exact number', text: '3/4', latex: '\\frac{3}{4}', picture: '' });
  await library.evaluate('a = 3');
  assert.equal((await library.evaluate('a + 4')).text, '7');
  assert.equal((await library.evaluate('diff(x^3, x)')).latex, '3 x^{2}');
  await library.forget();
  assert.notEqual((await library.evaluate('a + 4')).text, '7');
});

test('functions of many modules', async () => {
  assert.equal((await library.evaluate('stats.mean([1, 2, 6])')).text, '3');
  assert.equal((await library.evaluate('bigeigen.determinant([[1, 2], [3, 4]])')).text, '-2');
  const names = (await library.functions()).map((f) => f.name);
  assert.ok(names.length > 1000, `${names.length} functions`);
  assert.ok(names.includes('stats.mean'));
});

test('pictures', async () => {
  const { kind, picture } = await library.evaluate('plot(sin(x), x, 0, 6)');
  assert.equal(kind, 'graphic');
  assert.match(picture, /^<svg xmlns=/);
});

test('errors are replies', async () => {
  assert.equal((await library.evaluate('stats.mean(1, 2, 3)')).text, 'stats.mean: takes 1 arguments, not 3');
  assert.equal((await library.evaluate('1 +')).kind, 'error');
  assert.equal((await library.evaluate('"ä \u{1f600}"')).text, '"ä \u{1f600}"');
});

test('a document has the bytes of every other platform', async () => {
  const source = await readFile(`${root}tests/execdoc_tests.cpp`, 'utf8');
  const markdown = source.replaceAll('\r\n', '\n').match(/string_view document = R"\(([^]*?)\)";/)[1];
  const { kind, text } = await library.document(markdown);
  assert.equal(kind, 'document');
  assert.equal(text, await readFile(`${root}tests/golden/document.html`, 'utf8'));
});

test('much memory', async () => {
  // More than the engine starts with.
  const reply = await library.evaluate('long_text = "' + 'x'.repeat(40_000_000) + '"');
  assert.notEqual(reply.kind, 'error');
  assert.equal((await library.evaluate('1 + 1')).text, '2');
});

test('a calculation is cancelled and the engine works again', async () => {
  const lost = library.evaluate('1 + 1');
  library.cancel();
  await assert.rejects(lost, /cancelled/);
  assert.equal((await library.evaluate('2 + 2')).text, '4');
});

test('an engine that does not load', async () => {
  const broken = new Library(() => {
    const worker = { postMessage() {}, terminate() {} };
    queueMicrotask(() => worker.onmessage({ data: { failure: 'no file' } }));
    return worker;
  });
  await assert.rejects(broken.ready, /no file/);
});
