// Written for solidcorex. Apache-2.0.
//! The publish's preview drawer (PF6131): `lab-preview OUT_DIR CASE.rhai...` builds each case
//! script named at its defaults under Sample, once, draws its body small
//! ([`scx_lab_view::thumb`]) and writes `OUT_DIR/NAME.MARK.png`, MARK the script's mark: the
//! picture the case browser shows for that script. coord/lab-view-serve.sh runs it over the
//! published cases, builds the page and the Windows program with the pictures in
//! (`SCX_LAB_PREVIEWS`) and leaves them beside the cases for the server's case list.
//!
//! A case that cannot be drawn is said on stderr and has no picture (the browser shows a
//! placeholder or draws its own); the others are still written. Exit 2 on a usage error or a
//! file that cannot be read or written. In the browser this program does nothing.

#[cfg(not(target_arch = "wasm32"))]
fn main() -> std::process::ExitCode {
    use std::path::Path;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((out, scripts)) = args.split_first().filter(|(_, s)| !s.is_empty()) else {
        eprintln!("usage: lab-preview OUT_DIR CASE.rhai...");
        return std::process::ExitCode::from(2);
    };
    let mut failed = false;
    for script in scripts {
        let path = Path::new(script);
        let name = path.file_stem().and_then(|s| s.to_str()).unwrap_or_default();
        if !scx_lab_view::server::case_name_ok(name) {
            eprintln!("lab-preview: {script}: not a plain case name");
            failed = true;
            continue;
        }
        let source = match std::fs::read_to_string(path) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("lab-preview: {script}: {e}");
                failed = true;
                continue;
            }
        };
        let mark = scx_lab_view::pin::script_mark(&source);
        let png = scx_lab_view::thumb::of_case(&source)
            .and_then(|p| scx_lab_view::thumb::png(&p));
        match png {
            Ok(bytes) => {
                let file = Path::new(out).join(format!("{name}.{mark}.png"));
                if let Err(e) = std::fs::write(&file, &bytes) {
                    eprintln!("lab-preview: {}: {e}", file.display());
                    failed = true;
                } else {
                    println!("lab-preview: {name} {} bytes", bytes.len());
                }
            }
            Err(why) => eprintln!("lab-preview: {name}: no picture: {why}"),
        }
    }
    if failed {
        std::process::ExitCode::from(2)
    } else {
        std::process::ExitCode::SUCCESS
    }
}

#[cfg(target_arch = "wasm32")]
fn main() {}
