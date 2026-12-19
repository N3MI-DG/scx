// Written for solidcorex. Apache-2.0.
//! The case lab's check worker (D77): in the browser, a Web Worker that runs the check the
//! page asks ([`scx_lab_view::job::serve`]) off the page's thread, so the body is drawn and
//! the page stays live while it runs. The page terminates it to cancel a stale check.
//! Natively the check runs on a thread instead, and this program does nothing.

#[cfg(target_arch = "wasm32")]
fn main() {
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};
    let scope: web_sys::DedicatedWorkerGlobalScope = web_sys::js_sys::global().unchecked_into();
    let reply = scope.clone();
    let on = Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
        if let Some(out) = e
            .data()
            .as_string()
            .and_then(|m| scx_lab_view::job::serve(&m))
        {
            let _ = reply.post_message(&JsValue::from_str(&out));
        }
    });
    scope.set_onmessage(Some(on.as_ref().unchecked_ref()));
    // the page holds its first ask until this: a message sent while loading is lost
    let _ = scope.post_message(&JsValue::from_str(scx_lab_view::wire::READY));
    // the handler lives as long as the worker
    on.forget();
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {}
