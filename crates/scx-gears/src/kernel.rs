// Written for solidcorex. Apache-2.0.
//! [`Kernel`]: the kernel operations a gear feature uses, and nothing more (ruling D49, 12-17:
//! one interface per feature crate, defined in that crate; research 107 §9).
//!
//! A gear feature is a plan computed from plain values (`scx-teeth`, `scx-planar`, `scx-num`)
//! and a short composition of body operations. Those operations reach the kernel only
//! through this trait, so the same feature runs on any kernel that implements it. Bodies,
//! faces, edits and proved results are the kernel's own types, opaque here: a feature holds
//! them and hands them back, and never looks inside.
//!
//! What the trait offers, by capability (research 107 §9.3):
//!
//! - **Construct:** [`Kernel::extrude`] and [`Kernel::revolve`] of a planar region.
//! - **Combine:** [`Kernel::boolean`] and, inside an edit, [`Kernel::edit_boolean`].
//! - **Face edits:** [`Kernel::edit_offset`], faces moved out along their normals with every
//!   neighbour carried on its own surface.
//! - **Edit:** an edit chains the steps of one feature on one part, so the result is one edit
//!   of the part it was given ([`Kernel::edit`], [`Kernel::rejoin`], [`Kernel::prove_edit`]).
//! - **Prove:** the contract at a feature's exit ([`Kernel::prove_made`],
//!   [`Kernel::prove_edit`]); only these make a [`Kernel::Featured`].
//! - **Measure, Topology, Pick:** the readings of a part about a round face (the boxes, the
//!   planes square to the axis, the faces on the round face's cylinder).
//!
//! Errors are the kernel's own types, classified through [`Kernel::classify`] so a feature's
//! causes still name what to do next and a stable name.

use core::fmt::Debug;

use scx_bodyq::{Near, SeatFrame};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_planar::{PlanarError, Region};

/// How a Boolean combines two bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Combine {
    /// Both bodies together.
    Union,
    /// The first body less the second.
    Subtract,
    /// What the two bodies share.
    Intersect,
}

/// A kernel error a gear feature met, by the operation that gave it.
#[derive(Debug)]
pub enum KernelError<'a, K: Kernel + ?Sized> {
    /// A body was not made ([`Kernel::extrude`], [`Kernel::revolve`]), or a region not built
    /// ([`Kernel::region_error`]).
    Make(&'a K::MakeError),
    /// A Boolean failed.
    Boolean(&'a K::BooleanError),
    /// A face offset failed.
    Offset(&'a K::OffsetError),
    /// The contract failed or was not decided.
    Contract(&'a K::ContractError),
}

/// The kernel operations a gear feature uses. Implemented once per kernel (for scx: the
/// `scx-gears-scx` crate); a feature is generic over it and calls its associated functions
/// with the caller's run context [`Kernel::Cx`].
pub trait Kernel {
    /// The run context: the document, budget, stop and scratch the kernel works in.
    type Cx<'a>;
    /// A body, opaque.
    type Body: Clone + Debug;
    /// A face of one body, opaque.
    type Face: Copy + Debug;
    /// One finished operation on a body, with what it changed.
    type Done;
    /// The steps of one feature on one part, as one edit of that part.
    type Edit;
    /// A body proved by the contract, with what the feature changed and its report.
    type Featured: Clone + Debug;
    /// Why a body or a region was not made.
    type MakeError: Clone + Debug + PartialEq;
    /// Why a Boolean failed.
    type BooleanError: Clone + Debug + PartialEq;
    /// Why a face offset failed.
    type OffsetError: Clone + Debug + PartialEq;
    /// Why the contract failed or was not decided.
    type ContractError: Clone + Debug + PartialEq;

    /// The document's resolution.
    fn resolution(cx: &Self::Cx<'_>) -> Resolution;
    /// A fresh budget for one step of plain-value work.
    fn budget(cx: &Self::Cx<'_>) -> Budget;
    /// The stop the work polls.
    fn stop<'s>(cx: &'s Self::Cx<'_>) -> &'s Stop;
    /// What to do about a kernel error, and its stable name.
    fn classify(e: KernelError<'_, Self>) -> (ErrorKind, &'static str);
    /// A region the planar layer refused, as the kernel's make error.
    fn region_error(e: PlanarError) -> Self::MakeError;

    /// `region` (in `frame`'s x, y plane) extruded along `frame`'s z axis over `from..to`.
    ///
    /// # Errors
    ///
    /// The kernel's refusal.
    fn extrude(
        region: &Region,
        frame: &Frame,
        span: [f64; 2],
        cx: &mut Self::Cx<'_>,
    ) -> Result<Self::Body, Self::MakeError>;

    /// `region` (in `frame`'s x, y plane) turned once about `frame`'s y axis.
    ///
    /// # Errors
    ///
    /// The kernel's refusal.
    fn revolve(
        region: &Region,
        frame: &Frame,
        cx: &mut Self::Cx<'_>,
    ) -> Result<Self::Body, Self::MakeError>;

    /// `a` combined with `b`; both are only read.
    ///
    /// # Errors
    ///
    /// The Boolean's own cause.
    fn boolean(
        a: &Self::Body,
        b: &Self::Body,
        op: Combine,
        cx: &mut Self::Cx<'_>,
    ) -> Result<Self::Done, Self::BooleanError>;

    /// The body a finished operation made.
    fn done_body(done: &Self::Done) -> &Self::Body;

    /// An edit of `body` with no steps yet; what the kernel notes from here on is the edit's.
    fn edit(body: &Self::Body, cx: &mut Self::Cx<'_>) -> Self::Edit;

    /// The part as the edit has it so far.
    fn edit_body(edit: &Self::Edit) -> &Self::Body;

    /// The edit's part combined with `tool`: [`Kernel::boolean`] as the edit's next step.
    /// Returns whether the step changed nothing; it is the edit's either way.
    ///
    /// # Errors
    ///
    /// The Boolean's own cause.
    fn edit_boolean(
        edit: &mut Self::Edit,
        tool: &Self::Body,
        op: Combine,
        cx: &mut Self::Cx<'_>,
    ) -> Result<bool, Self::BooleanError>;

    /// The edit's part with each of `faces` moved out by `by` along its normal, every face next
    /// to them carried on or cut back on its own surface, as the edit's next step.
    ///
    /// # Errors
    ///
    /// The offset's own cause.
    fn edit_offset(
        edit: &mut Self::Edit,
        faces: &[Self::Face],
        by: f64,
        cx: &mut Self::Cx<'_>,
    ) -> Result<(), Self::OffsetError>;

    /// A stretch replaced, as the edit's next step: `input` less `tool`, joined with `part`
    /// (an edit of `input` cut down to `tool` and changed). The step is one edit of `input`:
    /// what is past the stretch, then joined; the stretch's own history is the tool's.
    ///
    /// # Errors
    ///
    /// A Boolean's own cause.
    fn rejoin(
        edit: &mut Self::Edit,
        input: &Self::Body,
        tool: &Self::Body,
        part: Self::Edit,
        cx: &mut Self::Cx<'_>,
    ) -> Result<(), Self::BooleanError>;

    /// The contract on a body made from nothing, with `work` the plain-value work counted.
    ///
    /// # Errors
    ///
    /// The contract's own cause.
    fn prove_made(
        body: Self::Body,
        work: u64,
        cx: &mut Self::Cx<'_>,
    ) -> Result<Self::Featured, Self::ContractError>;

    /// The contract on the whole edit of `base`.
    ///
    /// # Errors
    ///
    /// The contract's own cause.
    fn prove_edit(
        edit: Self::Edit,
        base: &Self::Body,
        cx: &mut Self::Cx<'_>,
    ) -> Result<Self::Featured, Self::ContractError>;

    /// The exact box of `body` moved by the rigid map `map`; none where it cannot be read.
    fn box_in(body: &Self::Body, map: &Affine, cx: &mut Self::Cx<'_>) -> Option<Extent3d>;

    /// The exact box of `body`; none where it cannot be read.
    fn tight_box(body: &Self::Body, cx: &mut Self::Cx<'_>) -> Option<Extent3d>;

    /// Whether `body` has no faces.
    fn is_empty(body: &Self::Body) -> bool;

    /// The frames of `body`'s plane faces, in the body's face order.
    fn plane_frames(body: &Self::Body) -> Vec<Frame>;

    /// The faces of `body` that make the round face of `radius` on `seat` (none where it
    /// cannot be read).
    fn band_faces(body: &Self::Body, seat: &SeatFrame, radius: f64, near: &Near)
    -> Vec<Self::Face>;

    /// Whether the round face of `radius` on `seat` is a whole band of `body`: nothing opens
    /// in it. False where it cannot be read.
    fn whole_band(body: &Self::Body, seat: &SeatFrame, radius: f64, near: &Near) -> bool;
}
