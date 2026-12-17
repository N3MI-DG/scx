// Written for solidcorex. Apache-2.0.
//! The contract run at a gear feature's exit (R19): the kernel's [`Kernel::prove_made`] or
//! [`Kernel::prove_edit`], its refusal named at the feature's [`Stage::Contract`].

use crate::error::{FeatureError, Stage, StepName};
use crate::kernel::Kernel;
use crate::params::Feature;

/// `proved` (the contract's answer on `feature`'s body) as the feature's result: its refusal
/// is [`FeatureError::Contract`] at `feature`'s [`Stage::Contract`], with the contract's own
/// cause.
pub(crate) fn exit<K: Kernel, C>(
    feature: Feature,
    proved: Result<K::Featured, K::ContractError>,
) -> Result<K::Featured, FeatureError<K, C>> {
    proved.map_err(|cause| FeatureError::Contract {
        step: StepName::new(feature, Stage::Contract),
        cause,
    })
}
