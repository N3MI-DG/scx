// Written for solidcorex. Apache-2.0.
//! The case lab's viewer (PF5719): pick a bundled case, set its parameters with sliders,
//! build it under Prove or Sample, and look at the shown body (faces coloured by surface
//! kind, edges drawn, a face or an edge picked by its id and kind) beside the lab's report
//! (outcome rank, Full-check findings, Owed debts, warnings, unmet expectations), and beside
//! it the same case built on the pinned solidcore ([`pin`]: scx-lab-pin's JSON, never linked).
//!
//! It runs in the browser (wasm, built with trunk) and natively, on eframe with wgpu, the
//! window stack SolidCraft uses. Nothing depends on it (layers.txt `[lab]`).

pub mod app;
pub mod camera;
pub mod job;
pub mod link;
pub mod pin;
pub mod render;
pub mod scene;
pub mod wire;

include!(concat!(env!("OUT_DIR"), "/cases.rs"));
