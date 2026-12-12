// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's `strips_come_from_their_edges`
//! (`crates/kernel-solidcore/src/surface_ruled.rs` at 3ca17ff6e4), restated on
//! [`ruled_strip`]'s pieces: off two edges of a 10 mm block's top meeting at a corner,
//! continuing the top 2 out with round corners, each strip stands on one edge and the corner
//! face on the two edges meeting there.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surfacing::ruled::{Corners, Piece, RuledStrip, Rulings, ruled_strip};
use scx_testkit::bodies::made::block;

/// The edge of `b` whose middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            Some((m.distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

#[test]
fn strips_come_from_their_edges() {
    let doc = Document::default();
    let b = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
        .unwrap()
        .body;
    let rim = [
        edge_at(&b, Point3::new(5.0, 0.0, 10.0)),
        edge_at(&b, Point3::new(10.0, 5.0, 10.0)),
    ];
    let r = RuledStrip {
        corners: Corners::Round,
        ..RuledStrip::new(2.0, Rulings::Tangent)
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let s = ruled_strip(&b, &rim, &r, &mut cx).unwrap();
    assert_eq!(
        s.pieces.len(),
        s.done.body.faces().count(),
        "{:?}",
        s.pieces
    );
    let mut strips: Vec<EdgeId> = s
        .pieces
        .iter()
        .filter_map(|p| match p {
            Piece::Strip(e) => Some(*e),
            Piece::Corner(_) => None,
        })
        .collect();
    strips.sort_unstable();
    let mut want = rim.to_vec();
    want.sort_unstable();
    assert_eq!(strips, want, "{:?}", s.pieces);
    let corners: Vec<_> = s
        .pieces
        .iter()
        .filter_map(|p| match p {
            Piece::Corner(c) => Some(*c),
            Piece::Strip(_) => None,
        })
        .collect();
    assert!(!corners.is_empty(), "{:?}", s.pieces);
    for c in corners {
        assert!(
            c.iter().all(Option::is_some) && c.iter().flatten().all(|e| rim.contains(e)),
            "a corner on the two edges: {c:?}"
        );
    }
}
