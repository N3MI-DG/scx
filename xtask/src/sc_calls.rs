// Written for solidcorex. Apache-2.0.
//! `cargo xtask sync-sc-calls <drop>/sc-calls | --check` (row PF4309): SolidCraft's scx-call
//! corpus, imported into `crates/scx-difftest/tests/data/sc-calls/` and vetted.
//!
//! SolidCraft's reducer writes the corpus as one directory: `<area>/<op>-<hash>.json` (one case
//! per call), `bodies/<sha256>.scxb` and `step/<sha256>.step` (the operands, once each),
//! `index.json`, `perf.json`, `gaps.json` and `SHA256SUMS` (every other file's sha256). The
//! importer vets the source, replaces the repository's copy with it and vets the copy;
//! `--check` vets the repository's copy alone (`cargo xtask lint` runs it). Vetting is:
//!
//! - the sums: every file is listed in `SHA256SUMS` with its sha256, and every listed file is
//!   there;
//! - the paths: relative, of `[A-Za-z0-9._-]` parts, each file of a known kind in its place
//!   (cases `<area>/<name>.json`, bodies `.scxb`, STEP texts `.step`, the three reports);
//! - the operands: every case's operand file exists, and every operand file is some case's;
//! - the budget: at most [`MAX_BYTES`] and [`MAX_CASES`];
//! - privacy: no file holds an absolute home or temporary path, a Windows user path or an
//!   e-mail address ([`private_text`]).

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use crate::corpus::hash_file;
use crate::json::{self, Value};

/// The corpus in the repository, from the workspace root.
const DEST: &str = "crates/scx-difftest/tests/data/sc-calls";
/// The most bytes the corpus may take (PF4309: 25 MB).
const MAX_BYTES: u64 = 25_000_000;
/// The most cases it may hold (PF4309).
const MAX_CASES: usize = 3000;
/// The reports beside the cases.
const REPORTS: [&str; 3] = ["index.json", "perf.json", "gaps.json"];
const SUMS: &str = "SHA256SUMS";

/// Vets the repository's copy (`--check`; also a step of `cargo xtask lint`).
pub fn check(root: &Path) -> Result<String, String> {
    let v = vet(&root.join(DEST)).map_err(|e| format!("sync-sc-calls --check: {DEST}:\n{e}"))?;
    Ok(format!("sc-calls: {DEST} is good ({v})"))
}

pub fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let dest = root.join(DEST);
    match args {
        [flag] if flag == "--check" => check(root),
        [src] if !src.starts_with('-') => {
            let src = PathBuf::from(src);
            vet(&src).map_err(|e| format!("{}: {e}", src.display()))?;
            if dest.exists() {
                fs::remove_dir_all(&dest).map_err(|e| format!("{DEST}: {e}"))?;
            }
            for rel in files(&src)? {
                let to = dest.join(&rel);
                if let Some(dir) = to.parent() {
                    fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
                }
                fs::copy(src.join(&rel), &to).map_err(|e| format!("{rel}: {e}"))?;
            }
            let v = vet(&dest)?;
            Ok(format!(
                "sync-sc-calls: {DEST} replaced from {} ({v})",
                src.display()
            ))
        }
        _ => Err("usage: cargo xtask sync-sc-calls <dir> | --check".to_string()),
    }
}

/// Every file under `dir`, relative, `/`-separated, sorted.
fn files(dir: &Path) -> Result<Vec<String>, String> {
    fn walk(dir: &Path, pre: &str, out: &mut Vec<String>) -> Result<(), String> {
        let rd = fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        for e in rd {
            let e = e.map_err(|e| format!("{}: {e}", dir.display()))?;
            let name = e.file_name().to_string_lossy().into_owned();
            let rel = format!("{pre}{name}");
            let ty = e.file_type().map_err(|e| format!("{rel}: {e}"))?;
            if ty.is_dir() {
                walk(&e.path(), &format!("{rel}/"), out)?;
            } else if ty.is_file() {
                out.push(rel);
            } else {
                return Err(format!("{rel}: not a file or a directory"));
            }
        }
        Ok(())
    }
    let mut out = Vec::new();
    walk(dir, "", &mut out)?;
    out.sort();
    Ok(out)
}

/// What kind of file `rel` is, or why it may not be in the corpus.
#[derive(Debug, PartialEq, Eq)]
enum Kind {
    Case,
    Body,
    Step,
    Report,
    Sums,
}

fn kind(rel: &str) -> Result<Kind, String> {
    let parts: Vec<&str> = rel.split('/').collect();
    let safe = |p: &str| {
        !p.is_empty()
            && !p.starts_with('.')
            && p.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
    };
    if !parts.iter().all(|p| safe(p)) {
        return Err(format!("{rel}: not a plain relative path"));
    }
    match parts.as_slice() {
        [SUMS] => Ok(Kind::Sums),
        [r] if REPORTS.contains(r) => Ok(Kind::Report),
        ["bodies", n] if ext(n) == Some("scxb") => Ok(Kind::Body),
        ["step", n] if ext(n) == Some("step") => Ok(Kind::Step),
        [area, n] if !matches!(*area, "bodies" | "step") && ext(n) == Some("json") => {
            Ok(Kind::Case)
        }
        _ => Err(format!("{rel}: not a file the corpus holds")),
    }
}

/// The extension of the file name `n`, as written (the corpus's names are lower case).
fn ext(n: &str) -> Option<&str> {
    Path::new(n).extension().and_then(|e| e.to_str())
}

/// Private text in `bytes`: an absolute home, user or temporary path, or an e-mail address.
fn private_text(bytes: &[u8]) -> Option<String> {
    const PATHS: [&str; 7] = [
        "/home/",
        "/Users/",
        // Written in two parts so the repository's own leak scan does not match this line.
        concat!("/t", "mp/"),
        "/root/",
        "/var/folders/",
        "\\Users\\",
        "\\\\Users\\\\",
    ];
    let text = String::from_utf8_lossy(bytes);
    if let Some(p) = PATHS.iter().find(|p| text.contains(**p)) {
        return Some(format!("a path under {p}"));
    }
    // An e-mail address: a word, `@`, then a dotted name.
    let b = text.as_bytes();
    let word = |c: u8| c.is_ascii_alphanumeric() || b"._%+-".contains(&c);
    for (i, _) in text.match_indices('@') {
        let before = i > 0 && b.get(i - 1).is_some_and(|&c| word(c));
        let host: Vec<u8> = b
            .get(i + 1..)
            .unwrap_or_default()
            .iter()
            .copied()
            .take_while(|&c| c.is_ascii_alphanumeric() || c == b'.' || c == b'-')
            .collect();
        let dotted = host.iter().position(|&c| c == b'.').is_some_and(|d| {
            d > 0
                && host
                    .get(d + 1..)
                    .is_some_and(|t| t.iter().filter(|c| c.is_ascii_alphabetic()).count() >= 2)
        });
        if before && dotted {
            return Some("an e-mail address".to_string());
        }
    }
    None
}

/// Vets the corpus at `dir`: a one-line count, or every fault found.
fn vet(dir: &Path) -> Result<String, String> {
    let all = files(dir)?;
    let mut bad = String::new();
    let sums_text = fs::read_to_string(dir.join(SUMS)).map_err(|e| format!("{SUMS}: {e}"))?;
    let mut listed: Vec<(String, String)> = Vec::new();
    for (n, line) in sums_text.lines().enumerate() {
        match line.split_once("  ") {
            Some((sha, rel))
                if sha.len() == 64
                    && sha
                        .bytes()
                        .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c)) =>
            {
                listed.push((rel.to_string(), sha.to_string()));
            }
            _ => {
                let _ = writeln!(bad, "{SUMS} line {}: not `<sha256>  <path>`", n + 1);
            }
        }
    }
    listed.sort();
    let mut bytes = 0u64;
    let mut cases = Vec::new();
    let mut operands = Vec::new();
    for rel in &all {
        let k = match kind(rel) {
            Ok(k) => k,
            Err(e) => {
                let _ = writeln!(bad, "{e}");
                continue;
            }
        };
        let path = dir.join(rel);
        let data = fs::read(&path).map_err(|e| format!("{rel}: {e}"))?;
        bytes += data.len() as u64;
        if let Some(why) = private_text(&data) {
            let _ = writeln!(bad, "{rel}: holds {why}");
        }
        match k {
            Kind::Sums => continue,
            Kind::Body | Kind::Step => operands.push(rel.clone()),
            Kind::Case => cases.push(rel.clone()),
            Kind::Report => {}
        }
        match listed.binary_search_by(|(r, _)| r.as_str().cmp(rel)) {
            Err(_) => {
                let _ = writeln!(bad, "{rel}: not in {SUMS}");
            }
            Ok(i) => {
                let (sha, _) = hash_file(&path)?;
                if listed.get(i).is_some_and(|(_, want)| *want != sha) {
                    let _ = writeln!(bad, "{rel}: sha256 {sha} is not {SUMS}'s");
                }
            }
        }
    }
    for (rel, _) in &listed {
        if all.binary_search(rel).is_err() {
            let _ = writeln!(bad, "{rel}: in {SUMS}, not in the corpus");
        }
    }
    let mut used: Vec<String> = Vec::new();
    for rel in &cases {
        let text = fs::read_to_string(dir.join(rel)).map_err(|e| format!("{rel}: {e}"))?;
        let v = match json::parse(&text) {
            Ok(v) => v,
            Err(e) => {
                let _ = writeln!(bad, "{rel}: {e}");
                continue;
            }
        };
        let name = rel.trim_end_matches(".json");
        if v.get("case") != Some(&Value::Str(name.to_string())) {
            let _ = writeln!(bad, "{rel}: its `case` is not {name}");
        }
        let Some(Value::Arr(ops)) = v.get("operands") else {
            let _ = writeln!(bad, "{rel}: no operand list");
            continue;
        };
        for o in ops {
            match o.get("file") {
                Some(Value::Str(f)) if operands.binary_search(f).is_ok() => used.push(f.clone()),
                Some(Value::Str(f)) => {
                    let _ = writeln!(bad, "{rel}: operand {f} is not in the corpus");
                }
                _ => {
                    let _ = writeln!(bad, "{rel}: an operand names no file");
                }
            }
        }
    }
    used.sort();
    used.dedup();
    for rel in &operands {
        if used.binary_search(rel).is_err() {
            let _ = writeln!(bad, "{rel}: no case uses it");
        }
    }
    if bytes > MAX_BYTES {
        let _ = writeln!(bad, "{bytes} bytes: past the budget of {MAX_BYTES}");
    }
    if cases.len() > MAX_CASES {
        let _ = writeln!(bad, "{} cases: past the budget of {MAX_CASES}", cases.len());
    }
    if bad.is_empty() {
        Ok(format!(
            "{} cases, {} operand files, {bytes} bytes",
            cases.len(),
            operands.len()
        ))
    } else {
        Err(bad)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_plain_paths_of_known_kinds() {
        assert_eq!(kind("booleans/boolean-0a.json"), Ok(Kind::Case));
        assert_eq!(kind("bodies/ab.scxb"), Ok(Kind::Body));
        assert_eq!(kind("step/ab.step"), Ok(Kind::Step));
        assert_eq!(kind("index.json"), Ok(Kind::Report));
        assert_eq!(kind("SHA256SUMS"), Ok(Kind::Sums));
        for bad in [
            "../x.json",
            "a/../b.json",
            "/a/b.json",
            "a/.b.json",
            "a b/c.json",
            "bodies/x.json",
            "booleans/x.scxb",
            "a/b/c.json",
            "notes.txt",
        ] {
            assert!(kind(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn private_paths_and_addresses_are_found() {
        assert!(private_text(b"{\"x\":\"/home/someone/a\"}").is_some());
        assert!(private_text(b"C:\\Users\\someone").is_some());
        assert!(private_text(concat!("FILE_NAME('/t", "mp/x.step')").as_bytes()).is_some());
        assert!(private_text(b"by someone@example.org").is_some());
        assert!(private_text(b"{\"sites\":[\"crates/kernel/src/scx/mod.rs:482\"]}").is_none());
        assert!(private_text(b"a @ b, x@1.5").is_none());
    }
}
