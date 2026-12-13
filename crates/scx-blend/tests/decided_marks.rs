// Written for solidcorex. Apache-2.0.
//! Row PF3475: a sampled decision's mark (`Basis::Decided`, research 105) on a vertex of the
//! body a blend is asked on is never silently erased. A vertex the round replaces by one it
//! makes passes its mark on to that one (`pass_on`), as it passes a Sampled or Deferred
//! record, so the result still lists the decision (`op::decided`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{PlainCx, decided, owing};
use scx_brep::{Brep, Document, Entity};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const MARK: Basis = Basis::Decided {
    owed: Owed::MarchCert,
};

fn block() -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(
        &frame,
        [10.0, 6.0, 4.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A block's edge rounded r1 where both its end vertices carry a decision's mark: the round
/// replaces both ends, and the result keeps a mark of that kind on a vertex.
#[test]
fn a_rounded_edges_marked_ends_pass_their_mark_on() {
    let doc = Document::default();
    let b = block();
    let e = b.edges().next().unwrap();
    let (id, ends) = (e.id(), e.ends());
    let mut d = b.edit();
    for v in ends {
        let r = d.vertex_mut(v).unwrap();
        r.accuracy = Some(owing(MARK, r.accuracy.as_deref()));
    }
    let marked = d.finish(&doc).unwrap().0;
    assert_eq!(decided(&marked).len(), 2);
    let ask = BlendAsk {
        edges: vec![id],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let out = blend(&marked, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    for v in ends {
        assert!(out.vertex(v).is_none(), "the round replaces end {v:?}");
    }
    let got = decided(&out);
    assert!(
        got.iter()
            .any(|&(at, o)| matches!(at, Entity::Vertex(_)) && o == Owed::MarchCert),
        "{got:?}"
    );
}
