// Written for solidcorex. Apache-2.0.
//! Pinned cases: a case at chosen parameters whose body a person approved in the viewer,
//! recorded, and the comparison of a rebuild with it (Brett, 12-19: "select specific cases,
//! run them with the viewer to allow a user to human-verify it, then record that output body
//! ... if any of the edges exceed the toleranced comparison, it fails").
//!
//! **The file.** Header lines `key: value` (the case, its script's path from the crate, each
//! parameter, the mode, the kernel's sha, the resolution the body was built at, any extra
//! allowance and who approved it), then `body:` and the body as scx-record's text record
//! ([`scx_record::write_text`]), which keeps every bit and reads back to the same body.
//!
//! **An edge's tolerance** (Brett, 12-19) is the resolution its body was built at: scx builds
//! every edge to agree within it. Whether a rebuilt edge does stay within it is the kernel's
//! validity check and its unit tests' to prove, not the lab's; the lab fails only when the
//! geometry has really changed.
//!
//! **The comparison** ([`compare`]). The face, edge and vertex counts and the faces' surface
//! kinds must be the same. A recorded edge matches a rebuilt edge when the two-sided distance
//! between their curves (the Hausdorff distance over their intervals, each curve sampled at
//! [`SAMPLES`] points, each sample's distance to the other curve found from the nearest of its
//! dense points then refined along its parameter) is at most the recorded body's resolution
//! plus the rebuilt body's (twice the resolution when both were built at the same), plus any
//! extra allowance (0 unless given). A recorded edge with no rebuilt edge in reach fails
//! ("moved"), and so does a rebuilt edge with no recorded one ("extra"); the report names each
//! by id with its distance to the nearest edge of the other body. Ids are not compared: the
//! kernel may number a rebuilt body otherwise.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_record::Limits;

use crate::case::{Point, Value};
use crate::json::Json;
use crate::run::{Mode, counts, surfaces};

/// The points each edge is sampled at for the two-sided distance.
pub const SAMPLES: usize = 33;

/// The dense points the nearest sample of a curve is first found among.
const DENSE: usize = 256;

/// A pinned case.
#[derive(Debug, Clone)]
pub struct Pin {
    /// The case's name.
    pub case: String,
    /// Its script, from the lab crate's directory (`cases/<name>.rhai`).
    pub script: String,
    /// The parameters it was approved at, every one.
    pub point: Point,
    /// The mode it was built under.
    pub mode: Mode,
    /// The kernel's commit it was built by.
    pub sha: String,
    /// An allowance added to every edge's reach, in mm (0 unless given).
    pub allowance: f64,
    /// Who approved it, and when.
    pub approved: String,
    /// The body approved.
    pub body: Brep,
}

/// Why a pin file does not read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PinError(pub String);

impl core::fmt::Display for PinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for PinError {}

/// A body's resolution in mm.
#[must_use]
pub fn resolution(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

impl Pin {
    /// The pin as its file's text.
    ///
    /// # Errors
    ///
    /// The record's, for a body it cannot write.
    pub fn to_text(&self) -> Result<String, PinError> {
        let body = scx_record::write_text(&self.body).map_err(|e| PinError(format!("{e:?}")))?;
        let mut out =
            String::from("# scx-lab pinned case: a body a person approved in the viewer\n");
        let _ = writeln!(out, "case: {}\nscript: {}", self.case, self.script);
        for (k, v) in &self.point {
            let _ = match v {
                Value::Num(x) => writeln!(out, "param: {k} num {x:?}"),
                Value::Text(s) => writeln!(out, "param: {k} text {s}"),
            };
        }
        let _ = write!(
            out,
            "mode: {}\nsha: {}\nresolution: {:?}\nallowance: {:?}\napproved: {}\nbody:\n{body}",
            self.mode.name(),
            self.sha,
            resolution(&self.body),
            self.allowance,
            self.approved
        );
        Ok(out)
    }

    /// The pin a file's text holds.
    ///
    /// # Errors
    ///
    /// A missing or malformed header line, a body record that does not read, or a body whose
    /// resolution is not the one the header names.
    pub fn parse(text: &str) -> Result<Self, PinError> {
        let bad = |what: &str| PinError(format!("pin: {what}"));
        let (head, body) = text.split_once("\nbody:\n").ok_or_else(|| bad("no body"))?;
        let mut fields: BTreeMap<&str, &str> = BTreeMap::new();
        let mut point = Point::new();
        for line in head.lines().filter(|l| !l.starts_with('#')) {
            let (k, v) = line.split_once(": ").ok_or_else(|| bad(line))?;
            if k == "param" {
                let mut w = v.splitn(3, ' ');
                let (name, kind, value) = (w.next(), w.next(), w.next());
                let value = match (kind, value) {
                    (Some("num"), Some(x)) => Value::Num(x.parse().map_err(|_| bad(line))?),
                    (Some("text"), Some(s)) => Value::Text(s.to_string()),
                    _ => return Err(bad(line)),
                };
                point.insert(name.ok_or_else(|| bad(line))?.to_string(), value);
            } else {
                fields.insert(k, v);
            }
        }
        let get = |k: &str| {
            fields
                .get(k)
                .copied()
                .ok_or_else(|| bad(&format!("no {k}")))
        };
        let res: f64 = get("resolution")?.parse().map_err(|_| bad("resolution"))?;
        let res = Resolution::new(Length::from_mm(res)).ok_or_else(|| bad("resolution"))?;
        let doc = Document::with_resolution(res);
        let body = scx_record::read_text(body, &doc, Limits::DEFAULT)
            .map_err(|e| PinError(format!("pin body: {e:?}")))?;
        if body.resolution() != res {
            return Err(bad("the body's resolution is not the header's"));
        }
        Ok(Self {
            case: get("case")?.to_string(),
            script: get("script")?.to_string(),
            point,
            mode: Mode::named(get("mode")?).ok_or_else(|| bad("mode"))?,
            sha: get("sha")?.to_string(),
            allowance: get("allowance")?
                .parse()
                .ok()
                .filter(|a: &f64| *a >= 0.0)
                .ok_or_else(|| bad("allowance"))?,
            approved: get("approved")?.to_string(),
            body,
        })
    }
}

/// One edge's distance from the nearest edge of the other body.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeDiff {
    /// The edge's id in its own body (the recorded one, or the rebuilt one for an extra
    /// edge).
    pub edge: u32,
    /// The nearest edge of the other body, if it has any.
    pub nearest: Option<u32>,
    /// The two-sided distance between them, in mm (infinite with no match).
    pub distance: f64,
}

/// A rebuild compared with its pin.
#[derive(Debug, Clone, PartialEq)]
pub struct Comparison {
    /// The recorded body's resolution, then the rebuilt one's, in mm.
    pub resolutions: [f64; 2],
    /// The allowance added, in mm.
    pub allowance: f64,
    /// The reach: an edge matches one within it (the two resolutions and the allowance).
    pub reach: f64,
    /// The recorded body's face, edge and vertex counts, then the rebuilt one's.
    pub counts: [[usize; 3]; 2],
    /// The recorded body's faces by surface kind, then the rebuilt one's.
    pub surfaces: [BTreeMap<String, usize>; 2],
    /// The recorded edges out of reach of every rebuilt edge, by id.
    pub moved: Vec<EdgeDiff>,
    /// The rebuilt edges out of reach of every recorded edge, by id.
    pub extra: Vec<EdgeDiff>,
    /// The largest distance of a recorded edge from its nearest rebuilt edge.
    pub worst: f64,
}

impl Comparison {
    /// Whether the rebuild holds: the same counts and surface kinds, and every edge within
    /// reach both ways.
    #[must_use]
    pub fn holds(&self) -> bool {
        self.counts[0] == self.counts[1]
            && self.surfaces[0] == self.surfaces[1]
            && self.moved.is_empty()
            && self.extra.is_empty()
    }

    /// The comparison as a JSON object.
    #[must_use]
    pub fn json(&self) -> Json {
        let diffs = |list: &[EdgeDiff]| {
            list.iter()
                .map(|d| {
                    Json::obj()
                        .with("edge", u64::from(d.edge))
                        .with("nearest", d.nearest.map(u64::from))
                        .with("distance", d.distance)
                })
                .collect::<Vec<_>>()
        };
        let kinds = |m: &BTreeMap<String, usize>| {
            Json::Obj(m.iter().map(|(k, v)| (k.clone(), Json::from(*v))).collect())
        };
        Json::obj()
            .with("holds", self.holds())
            .with("resolutions", self.resolutions.to_vec())
            .with("allowance", self.allowance)
            .with("reach", self.reach)
            .with(
                "counts",
                vec![self.counts[0].to_vec(), self.counts[1].to_vec()]
                    .into_iter()
                    .map(Json::from)
                    .collect::<Vec<_>>(),
            )
            .with(
                "surfaces",
                vec![kinds(&self.surfaces[0]), kinds(&self.surfaces[1])],
            )
            .with("moved", diffs(&self.moved))
            .with("extra", diffs(&self.extra))
            .with("worst", self.worst)
    }
}

/// An edge's curve over its interval, with dense points along it.
struct Track<'a> {
    id: u32,
    curve: Option<(&'a Curve, f64, f64)>,
    dense: Vec<(f64, Point3)>,
}

impl<'a> Track<'a> {
    fn new(id: u32, shape: &'a EdgeShape) -> Self {
        let curve = match shape {
            EdgeShape::Curve { curve, interval } => Some((curve, interval.min(), interval.max())),
            EdgeShape::Collapsed => None,
        };
        let dense = curve.map_or_else(Vec::new, |(c, lo, hi)| {
            (0..=DENSE)
                .map(|i| {
                    let t = lo + (hi - lo) * (i as f64) / (DENSE as f64);
                    (t, c.point(t))
                })
                .collect()
        });
        Self { id, curve, dense }
    }

    fn samples(&self) -> impl Iterator<Item = Point3> + '_ {
        let step = DENSE / (SAMPLES - 1);
        self.dense.iter().step_by(step.max(1)).map(|(_, p)| *p)
    }

    /// The distance from `p` to the curve over its interval: the nearest dense point, then
    /// a golden-section search over the dense intervals either side of it.
    fn distance(&self, p: Point3) -> f64 {
        let Some((curve, lo, hi)) = self.curve else {
            return f64::INFINITY;
        };
        let d = |t: f64| (curve.point(t) - p).length();
        let Some((k, _)) = self
            .dense
            .iter()
            .enumerate()
            .map(|(k, (_, q))| (k, (*q - p).length()))
            .min_by(|a, b| a.1.total_cmp(&b.1))
        else {
            return f64::INFINITY;
        };
        let at = |k: usize| self.dense.get(k).map_or(lo, |x| x.0);
        let (mut a, mut b) = (
            at(k.saturating_sub(1)),
            self.dense.get(k + 1).map_or(hi, |x| x.0),
        );
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut c, mut e) = (b - g * (b - a), a + g * (b - a));
        let (mut fc, mut fe) = (d(c), d(e));
        for _ in 0..80 {
            if fc < fe {
                b = e;
                e = c;
                fe = fc;
                c = b - g * (b - a);
                fc = d(c);
            } else {
                a = c;
                c = e;
                fc = fe;
                e = a + g * (b - a);
                fe = d(e);
            }
        }
        fc.min(fe).min(d(at(k)))
    }

    /// The two-sided distance between this edge and `other`.
    fn hausdorff(&self, other: &Track<'_>) -> f64 {
        match (self.curve, other.curve) {
            (None, None) => 0.0,
            (None, _) | (_, None) => f64::INFINITY,
            _ => {
                let one = self
                    .samples()
                    .map(|p| other.distance(p))
                    .fold(0.0, f64::max);
                let two = other
                    .samples()
                    .map(|p| self.distance(p))
                    .fold(0.0, f64::max);
                one.max(two)
            }
        }
    }
}

fn tracks(body: &Brep) -> Vec<Track<'_>> {
    body.edges()
        .map(|e| Track::new(e.id().raw(), e.shape()))
        .collect()
}

/// Each edge of `from` against its nearest edge of `to`, those past `reach` kept, and the
/// largest distance.
fn nearest(from: &[Track<'_>], to: &[Track<'_>], reach: f64) -> (Vec<EdgeDiff>, f64) {
    let mut out = Vec::new();
    let mut worst: f64 = 0.0;
    for f in from {
        let best = to
            .iter()
            .map(|t| (t.id, f.hausdorff(t)))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let distance = best.map_or(f64::INFINITY, |b| b.1);
        worst = worst.max(distance);
        if distance > reach {
            out.push(EdgeDiff {
                edge: f.id,
                nearest: best.map(|b| b.0),
                distance,
            });
        }
    }
    (out, worst)
}

/// `current` compared with `recorded`: each edge within the two bodies' resolutions summed,
/// plus `allowance` (mm), of an edge of the other.
#[must_use]
pub fn compare(recorded: &Brep, current: &Brep, allowance: f64) -> Comparison {
    let resolutions = [resolution(recorded), resolution(current)];
    let reach = resolutions[0] + resolutions[1] + allowance;
    let (r, c) = (tracks(recorded), tracks(current));
    let (moved, worst) = nearest(&r, &c, reach);
    let (extra, _) = nearest(&c, &r, reach);
    Comparison {
        resolutions,
        allowance,
        reach,
        counts: [counts(recorded), counts(current)],
        surfaces: [surfaces(recorded), surfaces(current)],
        moved,
        extra,
        worst,
    }
}
