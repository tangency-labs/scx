// Written for solidcorex. Apache-2.0.
//! Issue 3647: a block of 100 x 80 x 20, its top edge at y = 80 rounded curvature-continuous, then
//! the top edge at x = 0 rounded with its tangent chain, over the first round's end. The edge between
//! the two rounds starts at the corner of the flat top and leaves the top's plane by the fourth power
//! of the way, so the first tenth of a millimetre is within coincidence of it. A union with a part
//! standing on the top read that stretch as a line the two bodies share and refused it as
//! non-manifold.
//!
//! Expected values: the part stands on the plane of the top, so it adds its own volume, takes nothing
//! and shares nothing.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::b3::{block, chain, edges_at, faces, g2_ask, p3, round_ask, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn rounded(ask: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk, big: f64, small: f64) -> Brep {
    rounded_at([0.0; 3], ask, big, small)
}

fn moved([x, y, z]: [f64; 3], [a, b, c]: [f64; 3]) -> [f64; 3] {
    [x + a, y + b, z + c]
}

/// The rounded block with its corner at `at`.
fn rounded_at(
    at: [f64; 3],
    ask: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk,
    big: f64,
    small: f64,
) -> Brep {
    rounded_by(Proofs::Prove, at, ask, big, small)
}

/// The same with its rounds made under `proofs`.
fn rounded_by(
    proofs: Proofs,
    at: [f64; 3],
    ask: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk,
    big: f64,
    small: f64,
) -> Brep {
    let round = |b: &Brep, ask: BlendAsk| {
        under(proofs, |cx| {
            blend_with(b, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    };
    let on = |q: [f64; 3]| {
        let [x, y, z] = moved(q, at);
        p3(x, y, z)
    };
    let b = block(at, moved([100.0, 80.0, 20.0], at));
    let b = round(&b, ask(edges_at(&b, &[on([50.0, 80.0, 20.0])]), big));
    let b = round(&b, round_ask(chain(&b, &[on([0.0, 32.0, 20.0])]), small));
    assert_eq!(faces(&b), 10);
    b
}

/// The union, both differences and the common of the rounded block and the box `lo` to `hi`, which
/// stands on the plane of its top.
fn stands_on_the_top(b: &Brep, lo: [f64; 3], hi: [f64; 3], what: &str) {
    use BooleanOp::{Intersect, Subtract, Union};
    stands_there(b, &block(lo, hi), &[Union, Subtract, Intersect], what);
}

/// What `ops` make of `b` and a part that stands on its top, in both orders.
fn stands_there(b: &Brep, part: &Brep, ops: &[BooleanOp], what: &str) {
    stands_there_by(Proofs::Prove, b, part, ops, what);
}

/// The same with the operations run under `proofs`.
fn stands_there_by(proofs: Proofs, b: &Brep, part: &Brep, ops: &[BooleanOp], what: &str) {
    let (own, more) = (vol(b), vol(part));
    let run = |x: &Brep, y: &Brep, op: BooleanOp, want: f64| {
        let made = under(proofs, |cx| boolean(x, y, op, cx))
            .unwrap_or_else(|e| panic!("{what}, {op:?}: {e}"))
            .body;
        if want == 0.0 {
            assert_eq!(faces(&made), 0, "{what}, {op:?}");
            return;
        }
        let found = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
        assert_eq!(found.class, scx_check::Class::Solid, "{what}, {op:?}");
        assert!(found.list.is_empty(), "{what}, {op:?}: {:?}", found.list);
        let got = vol(&made);
        assert!(
            (got - want).abs() < 1e-6,
            "{what}, {op:?}: {got}, by hand {want}"
        );
    };
    for (x, y, first) in [(b, part, own), (part, b, more)] {
        for &op in ops {
            let want = match op {
                BooleanOp::Union => own + more,
                BooleanOp::Subtract => first,
                BooleanOp::Intersect => 0.0,
            };
            run(x, y, op, want);
        }
    }
}

const PAD: [[f64; 3]; 2] = [[0.0, 60.0, 20.0], [20.0, 80.0, 25.0]];
const COVER: [[f64; 3]; 2] = [[0.0, 0.0, 20.0], [100.0, 80.0, 25.0]];

#[test]
fn a_pad_over_the_corner_of_a_smooth_round_and_a_round() {
    for (big, small) in [(5.0, 2.0), (12.0, 5.0)] {
        let b = rounded(g2_ask, big, small);
        let what = format!("pad, {big} and {small}");
        stands_on_the_top(&b, PAD[0], PAD[1], &what);
    }
}

#[test]
fn a_cover_over_the_corner_of_a_smooth_round_and_a_round() {
    for (big, small) in [(5.0, 2.0), (12.0, 5.0)] {
        let b = rounded(g2_ask, big, small);
        let what = format!("cover, {big} and {small}");
        stands_on_the_top(&b, COVER[0], COVER[1], &what);
    }
}

/// The pad's own edge runs from the corner over the edge between the two rounds.
#[test]
fn a_pad_whose_side_stands_on_the_edge_between_the_rounds() {
    let b = rounded(g2_ask, 5.0, 2.0);
    stands_on_the_top(&b, [2.0, 60.0, 20.0], [20.0, 80.0, 25.0], "side");
}

/// The same block with two circular rounds, which leave the plane faster.
#[test]
fn a_pad_over_the_corner_of_two_circular_rounds() {
    let b = rounded(round_ask, 5.0, 2.0);
    stands_on_the_top(&b, PAD[0], PAD[1], "circular");
}

/// Ten metres from the origin along each axis, where the last place of a coordinate is three times the
/// fall allowed beside the edge for the edge's own height: the rounding of the coordinates counts too.
#[test]
fn a_part_over_the_corner_ten_metres_out() {
    let at = [10_000.0; 3];
    for (big, small, parts) in [(5.0, 2.0, &[PAD, COVER][..]), (12.0, 5.0, &[PAD])] {
        let b = rounded_at(at, g2_ask, big, small);
        for [lo, hi] in parts {
            let what = format!("{big} and {small}, {hi:?} at 10,000");
            stands_on_the_top(&b, moved(*lo, at), moved(*hi, at), &what);
        }
    }
}

/// `body` turned by `degrees` about z and then as far about the new x, through the origin.
fn turned(body: Brep, degrees: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
    let by = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s * c, c * c, s),
        Vec3::new(s * s, -s * c, c),
        p3(0.0, 0.0, 0.0),
    );
    let doc = Document::default();
    let mut draft = body.into_draft();
    draft.transform(&by, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The round's start moved and turned stands off the top's plane by the rounding of its numbers, a few
/// 1e-12, to one side or the other by the place (issue 3868). Each of these was refused: the round and
/// the part's underside, nowhere crossing, were not proved to touch along the start.
#[test]
fn a_part_over_the_corner_of_a_block_moved_and_turned() {
    for (big, small, at, by, [lo, hi]) in [
        (12.0, 5.0, [0.0, 0.0, 100.0], 0.0, PAD),
        (5.0, 2.0, [0.0, 0.0, -1000.0], 0.0, COVER),
        (12.0, 5.0, [10_000.0; 3], 0.0, COVER),
        (5.0, 2.0, [0.0, 100.0, 0.0], 30.0, PAD),
        (12.0, 5.0, [-10_000.0; 3], 17.0, PAD),
        (12.0, 5.0, [0.0, 0.0, 10_000.0], 30.0, COVER),
    ] {
        let b = rounded_at(at, g2_ask, big, small);
        let part = block(moved(lo, at), moved(hi, at));
        let what = format!("{big} and {small}, {hi:?} at {at:?}, turned {by}");
        let (b, part) = if by == 0.0 {
            (b, part)
        } else {
            (turned(b, by), turned(part, by))
        };
        stands_there(&b, &part, &[BooleanOp::Union], &what);
    }
}

/// Rounds and join both sampled. The small round's net, a cubic over each span, stood up to 8e-7 over
/// the plane of the top beside the corner, where its contact line leaves that plane downwards by the
/// fourth power of the way: 5 and 2 was refused as a crossing that could not be traced, and 12 and 5
/// built a body that touched itself at the corner (issue 3868).
#[test]
fn a_part_over_the_corner_of_sampled_rounds() {
    for (big, small) in [(5.0, 2.0), (12.0, 5.0)] {
        for (at, by) in [([0.0; 3], 0.0), ([0.0; 3], 17.0), ([0.0, 100.0, 0.0], 17.0)] {
            let b = rounded_by(Proofs::Sample, at, g2_ask, big, small);
            for [lo, hi] in [PAD, COVER] {
                let part = block(moved(lo, at), moved(hi, at));
                let what = format!("sampled, {big} and {small}, {hi:?} at {at:?}, turned {by}");
                let (b, part) = if by == 0.0 {
                    (b.clone(), part)
                } else {
                    (turned(b.clone(), by), turned(part, by))
                };
                stands_there_by(Proofs::Sample, &b, &part, &[BooleanOp::Union], &what);
            }
        }
    }
}

/// The edge between the two rounds runs along a line of the first round, one piece from the corner to
/// the foot, and is stored as that line whichever way the rounds are proved. Sampled it was the small
/// round's own row, many pieces long, whose first are all rounding beside the top: 12 and 5 is 4.1e-6
/// off the line, within the fit's 5e-6, and was not told to be.
#[test]
fn the_edge_between_sampled_rounds_is_the_first_rounds_own_line() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (big, small) in [(5.0, 2.0), (5.0, 3.0), (8.0, 3.0), (10.0, 5.0), (12.0, 5.0)] {
            let b = rounded_by(proofs, [0.0; 3], g2_ask, big, small);
            let corner = p3(small, 80.0 - big, 20.0);
            let points: Vec<usize> = b
                .edges()
                .filter(|e| {
                    let [p, q] = [e.start().point(), e.end().point()];
                    // the edge that goes out to the block's side, not the small round's own end arc
                    let out = |q: Point3| q.y > corner.y + 1.0 && q.z < 19.0;
                    (p.distance(corner) < 1e-4 && out(q)) || (q.distance(corner) < 1e-4 && out(p))
                })
                .map(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(n),
                        ..
                    } => n.points().len(),
                    other => panic!("{proofs:?}, {big} and {small}: {other:?}"),
                })
                .collect();
            // of degree 7 and one piece
            assert_eq!(points, [8], "{proofs:?}, {big} and {small}");
        }
    }
}

/// The rounds made with [`Proofs::Sample`] on a block away from the origin: the reading of the second one's
/// rim did not end in a quarter of an hour (issue 3868), by rounding alone.
#[test]
fn a_part_over_the_corner_of_sampled_rounds_away_from_the_origin() {
    for (big, small, at, by, [lo, hi]) in [
        (5.0, 2.0, [0.0, -1000.0, 0.0], 0.0, PAD),
        (5.0, 2.0, [-1000.0; 3], 17.0, COVER),
        (12.0, 5.0, [0.0, 0.0, 10_000.0], 0.0, COVER),
        (12.0, 5.0, [10_000.0; 3], 17.0, PAD),
    ] {
        let b = rounded_by(Proofs::Sample, at, g2_ask, big, small);
        let part = block(moved(lo, at), moved(hi, at));
        let (b, part) = (turned(b, by), turned(part, by));
        let what = format!("{big} and {small}, {hi:?} at {at:?}, turned {by}");
        stands_there_by(Proofs::Sample, &b, &part, &[BooleanOp::Union], &what);
    }
}
