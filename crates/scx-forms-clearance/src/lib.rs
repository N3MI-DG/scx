// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! Proving a Forms limit surface clear of a body, the pin's `form_clearance` (solidcore-forms,
//! #32523), above `scx-forms` and `scx-bodyq` (PF5753).
//!
//! - [`separate`]: a plane between two point sets' hulls (Gilbert, Johnson and Keerthi).
//! - [`round`]: the closed-form hulls of round faces, and the point of a Bézier patch, or of a
//!   curve on it, nearest another point (a guide, never a proof).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod round;
pub mod separate;
