// The whole NimbleCAS library for a web page.
// @author Olumuyiwa Oluwasanmi
//
//   import { Library } from './library.js';
//   const library = new Library();
//   const reply = await library.evaluate('stats.mean([1, 2, 6])');   // {kind, text, latex, picture}
//
// The engine loads in a worker. Calls may be made at once; they are answered in their order when it
// is there. The names that evaluate binds are lost when the engine is restarted.

const startWorker = () => new Worker(new URL('./library-worker.js', import.meta.url), { type: 'module' });

export class Library {
  #start;
  #worker;
  #waiting = new Map(); // id -> {resolve, reject}
  #last = 0;
  #signalReady;

  // Settles when the engine of the first start has loaded, or cannot be.
  ready = new Promise((resolve, reject) => { this.#signalReady = { resolve, reject }; });

  // `start` makes a worker: anything with postMessage, terminate, onmessage and onerror.
  constructor(start = startWorker) {
    this.#start = start;
    this.ready.catch(() => {}); // a page may not ask
    this.#open();
  }

  // One cell: values, calls and assignments.
  evaluate(text) { return this.#call('evaluate', String(text)); }
  // A Markdown document with nimblecas cells; text of the reply is its HTML.
  document(markdown) { return this.#call('document', String(markdown)); }
  // [{name: 'stats.mean', parameters: 'a list'}, ...]
  async functions() {
    const lines = (await this.#call('functions')).trimEnd().split('\n');
    return lines.map((line) => {
      const at = line.indexOf('(');
      return { name: line.slice(0, at), parameters: line.slice(at + 1, -1) };
    });
  }
  // Forgets the names and the document.
  forget() { return this.#call('forget'); }

  // Stops what is running and what waits, and starts a new engine.
  cancel() { this.#restart(new Error('cancelled')); }
  close() {
    this.#worker.terminate();
    this.#abandon(new Error('closed'));
  }

  #open() {
    const worker = this.#start();
    this.#worker = worker;
    worker.onmessage = ({ data }) => { if (worker === this.#worker) this.#receive(data); };
    worker.onerror = (event) => { if (worker === this.#worker) this.#lose(event.message ?? String(event)); };
  }
  #receive({ id, ready, value, failure }) {
    if (ready) {
      this.#signalReady.resolve();
    } else if (failure !== undefined && id === undefined) {
      this.#lose(failure);
    } else if (failure !== undefined) {
      this.#restart(new Error(`the engine broke down and was started again: ${failure}`));
    } else {
      this.#waiting.get(id)?.resolve(value);
      this.#waiting.delete(id);
    }
  }
  // The engine cannot be loaded; another try would do no better.
  #lose(why) {
    const problem = new Error(`the engine does not load: ${why}`);
    this.#signalReady.reject(problem);
    this.#abandon(problem);
  }
  #restart(why) {
    this.#worker.terminate();
    this.#abandon(why);
    this.#open();
  }
  #abandon(why) {
    const waiting = [...this.#waiting.values()];
    this.#waiting.clear();
    waiting.forEach(({ reject }) => reject(why));
  }
  #call(name, argument) {
    const id = ++this.#last;
    return new Promise((resolve, reject) => {
      this.#waiting.set(id, { resolve, reject });
      this.#worker.postMessage({ id, name, argument });
    });
  }
}
