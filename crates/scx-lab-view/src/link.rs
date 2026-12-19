// Written for solidcorex. Apache-2.0.
//! The deep link: the page's address carries the case, its parameters and the mode
//! (`#case=sphere_box_fillet&cross=corner&fillet=0.5&mode=sample`), so a view can be shared.
//! Natively there is no address: nothing is read or written.

use scx_lab::{Mode, Point};

/// The case, the parameters (as text) and the mode the address names.
pub type Link = (Option<String>, Vec<(String, String)>, Option<String>);

/// Splits an address's fragment into its case, parameters and mode.
pub fn parse(fragment: &str) -> Link {
    let mut case = None;
    let mut mode = None;
    let mut point = Vec::new();
    for pair in fragment.trim_start_matches('#').split('&') {
        let Some((k, v)) = pair.split_once('=') else {
            continue;
        };
        match k {
            "case" => case = Some(v.to_string()),
            "mode" => mode = Some(v.to_string()),
            _ => point.push((k.to_string(), v.to_string())),
        }
    }
    (case, point, mode)
}

/// The fragment naming `case` at `point` under `mode`.
pub fn fragment(case: &str, point: &Point, mode: Mode) -> String {
    let mut s = format!("#case={case}");
    for (k, v) in point {
        s.push('&');
        s.push_str(k);
        s.push('=');
        s.push_str(&v.text());
    }
    s.push_str("&mode=");
    s.push_str(mode.name());
    s
}

/// What the page's address names.
pub fn read() -> Link {
    #[cfg(target_arch = "wasm32")]
    {
        let hash = web_sys::window()
            .and_then(|w| w.location().hash().ok())
            .unwrap_or_default();
        parse(&hash)
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        (None, Vec::new(), None)
    }
}

/// Puts the view into the page's address (replacing, not adding, a history entry).
pub fn write(case: &str, point: &Point, mode: Mode) {
    let f = fragment(case, point, mode);
    #[cfg(target_arch = "wasm32")]
    {
        if let Some(h) = web_sys::window().and_then(|w| w.history().ok()) {
            let _ = h.replace_state_with_url(&wasm_bindgen::JsValue::NULL, "", Some(&f));
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let _ = f;
    }
}

#[cfg(test)]
mod tests {
    use super::{fragment, parse};
    use scx_lab::{Mode, Point, Value};

    #[test]
    fn a_fragment_reads_back_as_written() {
        let mut p = Point::new();
        p.insert("cross".into(), Value::Text("corner".into()));
        p.insert("fillet".into(), Value::Num(0.5));
        let f = fragment("sphere_box_fillet", &p, Mode::Sample);
        assert_eq!(
            f,
            "#case=sphere_box_fillet&cross=corner&fillet=0.5&mode=sample"
        );
        let (case, point, mode) = parse(&f);
        assert_eq!(case.as_deref(), Some("sphere_box_fillet"));
        assert_eq!(mode.as_deref(), Some("sample"));
        assert_eq!(
            point,
            [
                ("cross".into(), "corner".into()),
                ("fillet".into(), "0.5".into())
            ]
        );
    }
}
