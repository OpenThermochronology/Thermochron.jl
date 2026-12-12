// The worker, and the client of it, for the library `thermochron-varkinetics` that Julia has made: written by `compile_shlib` next to the module and the host that loads it, and the same file for both
// (the page imports it, and it is the script of the worker that the page starts). The page does not have to know how the library is called, or how what Julia sends is passed to it:
//
//   import { Julia } from './thermochron-varkinetics.worker.mjs';
//   const julia = new Julia({ progress(n, total) { bar.value = n / total; } });   // the functions of the page that Julia calls (`@jsimport`), by their names
//   const { value, seconds } = await julia.f(a, b);                               // a function of the library, by its name; `julia.call('f', a, b)` is the same
//   julia.terminate();                                                            // stops what is running, and fails what waits
//
// The library runs in a Web Worker, so the page does not freeze. The module is compiled once, and each call has a library of its own (one that stopped on an error is not used again). What Julia
// calls on the page has to return `Nothing`: it is called from where Julia is running, and the page is not (an `Int` is passed on as a number, a `Vector` as a typed array, a `String` as a text).
const EXPORTS = { "invert_varkinetics": 12 };   // the functions of the library, and how many arguments each takes

if (typeof WorkerGlobalScope !== 'undefined' && self instanceof WorkerGlobalScope) {
  // ---- the worker
  // (`onmessage` is set before anything is waited for: a message that comes while a module worker waits at its top level may be lost)
  const loading = import('./thermochron-varkinetics.browser.mjs');
  let compiling = null;
  const compiled = () => (compiling ??= fetch(new URL('./thermochron-varkinetics.wasm', import.meta.url)).then((r) => { if (!r.ok) throw new Error(`could not load thermochron-varkinetics.wasm (${r.status})`); return r.arrayBuffer(); }).then(async (bytes) => { (await loading).checkRelaxedFma(new Uint8Array(bytes)); return WebAssembly.compile(bytes); }));
  const plain = (x) => (typeof x === 'bigint' && x >= BigInt(Number.MIN_SAFE_INTEGER) && x <= BigInt(Number.MAX_SAFE_INTEGER) ? Number(x) : x);
  // each function of the page that the library calls is passed on to the page, with what it was given
  const imports = new Proxy({}, {
    get: (_, name) => (...args) => {
      const values = args.map(plain);
      postMessage({ type: 'import', name, args: values }, values.filter((v) => ArrayBuffer.isView(v)).map((v) => v.buffer));
    },
  });
  onmessage = async ({ data: { id, name, args } }) => {
    let said = '';
    try {
      const { load } = await loading;
      const library = await load(await compiled(), { imports, stdout: () => {}, stderr: (text) => { said = (said + text).slice(-2000); } });
      if (typeof library[name] !== 'function') throw new Error(`the library has no function ${name}`);
      const t = performance.now();
      const value = library[name](...args);
      postMessage({ type: 'result', id, value, seconds: (performance.now() - t) / 1000 });
    } catch (e) {
      const error = said.slice(said.lastIndexOf('ERROR')).trim();
      postMessage({ type: 'error', id, message: error.startsWith('ERROR') ? `${e.message}\n${error}` : e.message });
    }
  };
}

// ---- the page
export class Julia {
  #worker; #handlers; #pending = new Map(); #next = 1;
  constructor(handlers = {}) {
    this.#handlers = handlers;
    this.#worker = new Worker(import.meta.url, { type: 'module' });
    this.#worker.onmessage = ({ data: m }) => {
      if (m.type === 'import') return this.#handlers[m.name]?.(...m.args);
      const call = this.#pending.get(m.id);
      this.#pending.delete(m.id);
      if (m.type === 'result') call?.resolve({ value: m.value, seconds: m.seconds });
      else call?.reject(new Error(m.message));
    };
    this.#worker.onerror = (e) => this.#fail(new Error(e.message || 'the library of Julia could not be started: is it built?'));
    for (const name of Object.keys(EXPORTS)) if (!(name in this)) this[name] = (...args) => this.call(name, ...args);
  }
  call(name, ...args) {
    if (!this.#worker) return Promise.reject(Object.assign(new Error('stopped'), { stopped: true }));
    if (name in EXPORTS && args.length !== EXPORTS[name]) return Promise.reject(new TypeError(`${name} takes ${EXPORTS[name]} arguments, not ${args.length}`));
    return new Promise((resolve, reject) => {
      const id = this.#next++;
      this.#pending.set(id, { resolve, reject });
      this.#worker.postMessage({ id, name, args });
    });
  }
  terminate() {
    this.#worker?.terminate();
    this.#worker = undefined;
    this.#fail(Object.assign(new Error('stopped'), { stopped: true }));
  }
  #fail(error) {
    for (const call of this.#pending.values()) call.reject(error);
    this.#pending.clear();
  }
}
