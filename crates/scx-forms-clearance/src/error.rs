// Written for solidcorex. Apache-2.0.
//! Why a clearance question cannot be answered at all (an answer of "not proved" is not an
//! error: [`crate::clearance::Answer::Unproven`]).

use core::fmt;

use scx_bodyq::BodyqError;
use scx_forms_model::CageError;
use scx_num::budget::Stopped;
use scx_num::error::ErrorKind;

/// Why [`crate::clearance::clearance`] or [`crate::raise::raise`] gives no answer.
#[derive(Clone, Debug, PartialEq)]
pub enum ClearanceError {
    /// The request is not one: an offset or tolerance that is not a distance, a face the cage
    /// does not have, a raise of a point it does not have (the pin's `InvalidInput`).
    Invalid {
        /// The operation, a path in this crate.
        op: &'static str,
        /// What is wrong with the request.
        why: &'static str,
    },
    /// The cage's rules refuse it.
    Cage(CageError),
    /// The body's measure refused (a stop or a spent budget is [`ClearanceError::Cancelled`]
    /// or this, as the body query says).
    Body(BodyqError),
    /// The caller's stop was set.
    Cancelled,
}

impl ClearanceError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid { .. } => ErrorKind::Refused,
            Self::Cage(e) => e.kind(),
            Self::Body(e) => e.kind(),
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Invalid { .. } => "clearance_invalid",
            Self::Cage(e) => e.name(),
            Self::Body(_) => "clearance_body",
            Self::Cancelled => "cancelled",
        }
    }
}

impl fmt::Display for ClearanceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid { op, why } => write!(f, "{op}: {why}"),
            Self::Cage(e) => write!(f, "{e}"),
            Self::Body(e) => write!(f, "{e}"),
            Self::Cancelled => write!(f, "cancelled"),
        }
    }
}

impl std::error::Error for ClearanceError {}

impl scx_brep::Located for ClearanceError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Body(e) => e.loci(),
            Self::Invalid { .. } | Self::Cage(_) | Self::Cancelled => Vec::new(),
        }
    }
}

impl From<CageError> for ClearanceError {
    fn from(e: CageError) -> Self {
        Self::Cage(e)
    }
}

impl From<BodyqError> for ClearanceError {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Cancelled => Self::Cancelled,
            e => Self::Body(e),
        }
    }
}

impl From<Stopped> for ClearanceError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}
