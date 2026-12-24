// Runs the whole NimbleCAS library in a worker, so that a page stays usable while it loads and
// while it computes. web/library.js talks to it.
// @author Olumuyiwa Oluwasanmi
//
// A message is {id, name, argument} with name evaluate, document, functions or forget; the answer
// is {id, value}, or {id, failure} when the engine itself broke down, after which this worker is of
// no more use. {ready: true} or {failure} comes first, when the engine has loaded.

import start from './nimblecas_library.js';

const engine = start();
engine.then(
  () => self.postMessage({ ready: true }),
  (problem) => self.postMessage({ failure: String(problem) }),
);

self.addEventListener('message', async ({ data: { id, name, argument } }) => {
  try {
    const call = (await engine)[`nimblecas_${name}`];
    self.postMessage({ id, value: argument === undefined ? call() : call(argument) });
  } catch (problem) {
    // An abort, or a recursion deeper than the stack of the worker.
    self.postMessage({ id, failure: String(problem) });
  }
});
