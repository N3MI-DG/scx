// Written for solidcorex. Apache-2.0.
//! The case lab's viewer (PF5719): pick a bundled case, set its parameters with sliders,
//! build it under Prove or Sample, and look at the shown body (faces coloured by surface
//! kind, edges drawn, a face or an edge picked by its id and kind) beside the lab's report
//! (outcome rank, Full-check findings, Owed debts, warnings, unmet expectations), and beside
//! it the same case built on the pinned solidcore ([`pin`]: scx-lab-pin's JSON, computed here
//! with the `pin` feature, else asked of a lab server).
//!
//! It runs in the browser (wasm, built with trunk) and natively, on eframe with wgpu, the
//! window stack SolidCraft uses. Nothing depends on it (layers.txt `[lab]`).

pub mod app;
pub mod camera;
pub mod clock;
pub mod display;
pub mod editor;
pub mod job;
pub mod link;
pub mod pin;
pub mod points;
pub mod render;
pub mod scene;
pub mod sched;
pub mod server;
pub mod source;
pub mod wire;

include!(concat!(env!("OUT_DIR"), "/cases.rs"));

/// A case offered: its name and script, shared (a server's list is replaced on each connect,
/// never kept for the life of the program).
pub type Offered = (std::sync::Arc<str>, std::sync::Arc<str>);

/// The cases offered without a server: natively the bundled ones and the cases folder's as
/// it is now (a script saved from the editor is offered at once, row PF5766); in the browser
/// the bundled ones.
#[must_use]
pub fn offered() -> Vec<Offered> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        let mut all: std::collections::BTreeMap<std::sync::Arc<str>, std::sync::Arc<str>> =
            CASES.iter().map(|&(n, s)| (n.into(), s.into())).collect();
        for (name, source) in folder_cases() {
            all.insert(name.into(), source.into());
        }
        all.into_iter().collect()
    }
    #[cfg(target_arch = "wasm32")]
    {
        cases().iter().map(|&(n, s)| (n.into(), s.into())).collect()
    }
}

/// Each case's test points file text, by the case's name (PF5896): the bundled ones
/// ([`POINTS`]), natively the `.points` files of a cases folder replacing them, or a server's.
pub type PointsText = std::collections::BTreeMap<String, std::sync::Arc<str>>;

/// The bundled test points, with a cases folder's natively (as [`cases`]).
#[must_use]
pub fn bundled_points() -> PointsText {
    #[cfg_attr(target_arch = "wasm32", allow(unused_mut))]
    let mut out: PointsText = POINTS
        .iter()
        .map(|&(n, t)| (n.to_string(), t.into()))
        .collect();
    #[cfg(not(target_arch = "wasm32"))]
    for (name, text) in folder_files("points") {
        out.insert(name, text.into());
    }
    out
}

/// The largest case script read from a cases folder.
#[cfg(not(target_arch = "wasm32"))]
const MOST: u64 = 1 << 20;

/// The cases the viewer offers, by name. In the browser: the bundled ones ([`CASES`]).
/// Natively: the bundled ones and the `.rhai` scripts of a cases folder (`SCX_LAB_CASES`, else
/// `cases` beside the program, if there is one), read once at start, a folder's script
/// replacing the bundled one of its name. Connected to a lab server, the viewer offers the
/// server's cases instead ([`crate::server`]).
#[must_use]
pub fn cases() -> &'static [(&'static str, &'static str)] {
    #[cfg(not(target_arch = "wasm32"))]
    {
        static ALL: std::sync::OnceLock<Vec<(&'static str, &'static str)>> =
            std::sync::OnceLock::new();
        ALL.get_or_init(|| {
            let mut all: std::collections::BTreeMap<&'static str, &'static str> =
                CASES.iter().copied().collect();
            for (name, source) in folder_cases() {
                all.insert(
                    &*Box::leak(name.into_boxed_str()),
                    &*Box::leak(source.into_boxed_str()),
                );
            }
            all.into_iter().collect()
        })
    }
    #[cfg(target_arch = "wasm32")]
    {
        CASES
    }
}

/// The scripts of the cases folder ([`editor::user_dir`]), if there is one, by name.
#[cfg(not(target_arch = "wasm32"))]
fn folder_cases() -> Vec<(String, String)> {
    folder_files("rhai")
}

/// The files of the cases folder with extension `ext`, by plain name: at most 1 MiB each.
#[cfg(not(target_arch = "wasm32"))]
fn folder_files(ext: &str) -> Vec<(String, String)> {
    let Some(entries) = editor::user_dir().and_then(|d| std::fs::read_dir(d).ok()) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for path in entries.filter_map(|e| e.ok().map(|e| e.path())) {
        let name = path
            .file_stem()
            .and_then(|s| s.to_str())
            .filter(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'))
            .map(str::to_string);
        let small = std::fs::metadata(&path).is_ok_and(|m| m.is_file() && m.len() <= MOST);
        if let (true, true, Some(name)) = (path.extension().is_some_and(|e| e == ext), small, name)
            && let Ok(source) = std::fs::read_to_string(&path)
        {
            out.push((name, source));
        }
    }
    out
}
