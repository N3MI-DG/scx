// Written for solidcorex. Apache-2.0.
//! What in a written body is not certified (research 105 §5.3, PF3480): counted per kind from
//! the written entities' records ([`Marks`]) and the surfaces' proof states ([`NetProof`]), so
//! no note can be forgotten. A sampled, deferred or decided body is written as a certified one
//! is (the owner 12-12: export indicates, never rejects), and says so twice: in the
//! [`Provenance`] the writer hands back beside the output, and in one `not certified: ..` line
//! of the file ([`Provenance::line`]) that a reader gives back ([`Provenance::read`]).
//! scx-cadir's writer counts the same way.

use std::collections::BTreeMap;

use scx_brep::op::Marks;
use scx_num::cert::{Basis, Owed};
use scx_surface::NetProof;

/// What starts the file's line: a reader looks for it.
const PREFIX: &str = "not certified: ";

/// What in a written body is not certified, counted per kind. Empty for a body every record and
/// net of which is certified.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Provenance {
    /// Debt (A) kinds: the written edges and vertices with a [`Basis::Sampled`] record, and the
    /// nets whose estimate is Sampled, per owed proof.
    pub sampled: BTreeMap<Owed, usize>,
    /// Bound (B) kinds: the written edges and vertices with a [`Basis::Deferred`] record, and the
    /// faces on a [`NetProof::Deferred`] net, per skipped proof.
    pub deferred: BTreeMap<Owed, usize>,
    /// Decision (C) kinds: records decided on a sample. None is counted until scx records such
    /// a basis (PF3301); the field is here so the API and the file line do not change then.
    pub decided: BTreeMap<Owed, usize>,
    /// Export-time approximations past the resolution: a STEP face written as its net where
    /// the net's gap over it is past the file's accuracy or not known ([`Owed::ExportNetGap`],
    /// PF3474).
    pub export: BTreeMap<Owed, usize>,
    /// Faces written on a net that states no finite bound at all.
    pub unbounded: usize,
}

impl Provenance {
    /// Nothing sampled, deferred, decided, unbounded or approximated past the resolution.
    #[must_use]
    pub fn is_certified(&self) -> bool {
        self.sampled.is_empty()
            && self.deferred.is_empty()
            && self.decided.is_empty()
            && self.export.is_empty()
            && self.unbounded == 0
    }

    /// Counts a written edge or vertex's marks.
    pub fn mark(&mut self, m: Marks) {
        if let Some(o) = m.sampled {
            *self.sampled.entry(o).or_default() += 1;
        }
        if let Some(o) = m.deferred {
            *self.deferred.entry(o).or_default() += 1;
        }
    }

    /// Counts a face written on (or by the definition of) a procedural surface whose net is
    /// `proof`: a Deferred net by its basis, and one with no finite bound as unbounded. A
    /// certified or unproven net with a finite bound states it, which the writer records.
    pub fn net(&mut self, proof: NetProof) {
        let bound = match proof {
            NetProof::Certified { bound } | NetProof::Unproven { bound, .. } => bound,
            NetProof::Deferred { estimate, basis } => {
                match basis {
                    Basis::Sampled { owed } => *self.sampled.entry(owed).or_default() += 1,
                    Basis::Deferred { owed } => *self.deferred.entry(owed).or_default() += 1,
                    _ => {}
                }
                estimate
            }
        };
        if !bound.is_finite() {
            self.unbounded += 1;
        }
    }

    /// Counts one export-time approximation owing `owed`.
    pub fn export(&mut self, owed: Owed) {
        *self.export.entry(owed).or_default() += 1;
    }

    /// The file's line, `None` when certified: `not certified: ` and each kind with its proofs'
    /// record words ([`Owed::record_word`]) and counts, e.g. `not certified: sampled blend_net 3,
    /// march_cert 1; unbounded 1`. A certified body's file is unchanged.
    #[must_use]
    pub fn line(&self) -> Option<String> {
        if self.is_certified() {
            return None;
        }
        let mut groups = Vec::new();
        for (kind, map) in [
            ("sampled", &self.sampled),
            ("deferred", &self.deferred),
            ("decided", &self.decided),
            ("export", &self.export),
        ] {
            if map.is_empty() {
                continue;
            }
            let kinds: Vec<String> = map
                .iter()
                .map(|(o, n)| format!("{} {n}", o.record_word()))
                .collect();
            groups.push(format!("{kind} {}", kinds.join(", ")));
        }
        if self.unbounded > 0 {
            groups.push(format!("unbounded {}", self.unbounded));
        }
        Some(format!("{PREFIX}{}", groups.join("; ")))
    }

    /// The provenance a file's lines state ([`Provenance::line`], among a STEP file's
    /// `FILE_DESCRIPTION` lines or a model's description): `None` where no line says the file
    /// is not certified, or the line names a kind or proof this build does not know.
    #[must_use]
    pub fn read<S: AsRef<str>>(lines: &[S]) -> Option<Self> {
        let line = lines.iter().find_map(|l| l.as_ref().strip_prefix(PREFIX))?;
        let mut p = Self::default();
        for group in line.split("; ") {
            let (kind, rest) = group.split_once(' ')?;
            if kind == "unbounded" {
                p.unbounded = rest.parse().ok()?;
                continue;
            }
            let map = match kind {
                "sampled" => &mut p.sampled,
                "deferred" => &mut p.deferred,
                "decided" => &mut p.decided,
                "export" => &mut p.export,
                _ => return None,
            };
            for item in rest.split(", ") {
                let (word, n) = item.split_once(' ')?;
                map.insert(Owed::from_record_word(word)?, n.parse().ok()?);
            }
        }
        Some(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The line names each kind with its proofs' record words and counts, and reads back to
    /// the same provenance; a net with no finite estimate counts as deferred and unbounded.
    #[test]
    fn the_line_reads_back() {
        let mut p = Provenance::default();
        assert_eq!(p.line(), None);
        p.mark(Marks {
            sampled: Some(Owed::RibTrace),
            deferred: Some(Owed::PcurveEdgeGap),
        });
        p.net(NetProof::Deferred {
            estimate: f64::INFINITY,
            basis: Basis::Deferred {
                owed: Owed::BlendNet,
            },
        });
        p.net(NetProof::Certified { bound: 1e-9 });
        p.export(Owed::ExportNetGap);
        assert_eq!(p.unbounded, 1);
        assert_eq!(p.deferred.len(), 2);
        let line = p.line().unwrap();
        assert!(
            line.starts_with("not certified: sampled rib_trace 1; deferred "),
            "{line}"
        );
        assert!(
            line.ends_with("; export export_net_gap 1; unbounded 1"),
            "{line}"
        );
        assert_eq!(Provenance::read(&["other", line.as_str()]), Some(p));
        assert_eq!(
            Provenance::read(&["not certified: sampled no_such_kind 1"]),
            None
        );
        assert_eq!(Provenance::read::<&str>(&[]), None);
    }
}
