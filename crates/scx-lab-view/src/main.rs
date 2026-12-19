// Written for solidcorex. Apache-2.0.
//! The viewer's program: a native window, or the page's canvas in the browser.
// On Windows a released viewer is a window program: no console window beside it.
#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]

use scx_lab_view::app::App;
use scx_lab_view::render::DEPTH_BITS;

#[cfg(not(target_arch = "wasm32"))]
fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        depth_buffer: DEPTH_BITS,
        renderer: eframe::Renderer::Wgpu,
        viewport: egui::ViewportBuilder::default()
            .with_title(scx_lab_view::app::title())
            .with_inner_size([1400.0, 900.0]),
        ..eframe::NativeOptions::default()
    };
    eframe::run_native(
        &scx_lab_view::app::title(),
        options,
        Box::new(|cc| Ok(Box::new(App::new(cc)))),
    )
}

#[cfg(target_arch = "wasm32")]
fn main() {
    use wasm_bindgen::JsCast as _;
    let options = eframe::WebOptions {
        depth_buffer: DEPTH_BITS,
        ..eframe::WebOptions::default()
    };
    wasm_bindgen_futures::spawn_local(async move {
        if let Some(d) = web_sys::window().and_then(|w| w.document()) {
            d.set_title(&scx_lab_view::app::title());
        }
        let Some(canvas) = web_sys::window()
            .and_then(|w| w.document())
            .and_then(|d| d.get_element_by_id("lab"))
            .and_then(|e| e.dyn_into::<web_sys::HtmlCanvasElement>().ok())
        else {
            return;
        };
        let _ = eframe::WebRunner::new()
            .start(canvas, options, Box::new(|cc| Ok(Box::new(App::new(cc)))))
            .await;
    });
}
