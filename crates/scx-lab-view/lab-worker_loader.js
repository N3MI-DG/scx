// Written for solidcorex. Apache-2.0.
// The case lab's worker (row PF5960): the page compiles lab-worker_bg.wasm once and posts the
// compiled module as each worker's first message, so a worker starts in milliseconds; given
// anything else, the worker fetches and compiles the program itself. The program then says
// it is ready, and the page posts its asks. A program that fails to load or start says so as
// the worker's own failure (no request number), which the page answers (t2 1220zzIZ).
importScripts("./lab-worker.js");
const FAILED = "failed\t\tworker initialization failed\n";
self.onmessage = (e) => {
  self.onmessage = null;
  const m = e.data;
  try {
    Promise.resolve(
      wasm_bindgen(m instanceof WebAssembly.Module ? { module_or_path: m } : "./lab-worker_bg.wasm")
    ).catch(() => self.postMessage(FAILED));
  } catch (_) {
    self.postMessage(FAILED);
  }
};
