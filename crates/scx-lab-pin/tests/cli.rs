// Written for solidcorex. Apache-2.0.
//! The command line's exit codes: 2 for no work or a usage error, never a pass on nothing.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::process::Command;

const NO_GATE: &str = "describe(\"cube\", \"a cube, no gate\");\n\
    show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0));";

fn exit(args: &[&str]) -> (Option<i32>, Vec<u8>) {
    let dir = std::env::temp_dir().join(format!("scx-lab-pin-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("no_gate.rhai");
    std::fs::write(&file, NO_GATE).unwrap();
    let (cmd, rest) = args.split_first().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
        .arg(cmd)
        .arg(&file)
        .args(rest)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (out.status.code(), out.stdout)
}

/// A gate with no point is no work: exit 2 and nothing printed, not a pass on nothing.
#[test]
fn an_empty_gate_exits_2() {
    let (code, stdout) = exit(&["gate"]);
    assert_eq!(code, Some(2));
    assert!(stdout.is_empty(), "{}", String::from_utf8_lossy(&stdout));
}

/// Arguments a command does not take, or given twice, are usage errors.
#[test]
fn stray_and_repeated_arguments_exit_2() {
    assert_eq!(exit(&["gate", "s=3"]).0, Some(2));
    assert_eq!(
        exit(&["run", "--mode", "prove", "--mode", "sample"]).0,
        Some(2)
    );
}
