// Written for solidcorex. Apache-2.0.
//! A plate with a spline side, its top edge rounded, its flat top's outline extruded up and
//! joined (row PF7660, a SolidCraft user's part restated in plain values). The round and the
//! tool's bottom plane touch along the round's whole contact line, with equal curvature where
//! the round is curvature-continuous: they meet nowhere else, so the join is the rounded plate
//! and the prism over its flat top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{block, edges_at, full_clean, g2_ask, mm, p2, p3, plane_xy, round_ask, vol};
use scx_blend::{BlendOptions, blend_with};
use scx_bodyq::project_edges;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Seg2, Segment, SketchPiece, nurbs_segments};
use scx_surface::Surface;

/// The far side of a plate, between (0, 20) and (40, 20).
#[derive(Clone, Copy, Debug)]
enum Side {
    /// One cubic with its middle poles 40/3 and 80/3 along, at these heights.
    Poles([f64; 2]),
    /// The natural cubic spline through points 40/3 and 80/3 along, at these heights.
    Through([f64; 2]),
}

const ARCH: Side = Side::Through([30.0, 30.0]);
const S: Side = Side::Through([30.0, 10.0]);
const ARCH_POLES: Side = Side::Poles([30.0, 30.0]);
const S_POLES: Side = Side::Poles([30.0, 10.0]);

impl Side {
    /// From (40, 20) back to (0, 20).
    fn segments(self) -> Vec<Segment> {
        let (Self::Poles([a, b]) | Self::Through([a, b])) = self;
        let points = [
            p2(40.0, 20.0),
            p2(80.0 / 3.0, b),
            p2(40.0 / 3.0, a),
            p2(0.0, 20.0),
        ];
        let spans = match self {
            Self::Poles(_) => vec![points],
            Self::Through(_) => fit_beziers(&points, Closure::Open).unwrap(),
        };
        spans
            .into_iter()
            .map(|[p, q, r, s]| Segment::cubic(p, q, r, s))
            .collect()
    }
}

/// Runs `f` in a fresh context on the default document, deciding as `proofs` says.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `outer` extruded from `z0` to `z1`, its neighbouring free-form segments drawn as one curve
/// (SolidCraft names them so): one wall each, whatever their number of pieces.
fn drawn(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let free = |s: &Segment| matches!(s, Segment::Cubic { .. } | Segment::Bezier(_));
    let joins = (0..outer.len())
        .map(|i| free(&outer[i]) && free(&outer[(i + outer.len() - 1) % outer.len()]))
        .collect();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(z0), mm(z1));
    extrude_joined(
        &region,
        &[joins],
        &plane_xy(),
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The plate 40 long and 10 thick with `side` for its far side.
fn plate(side: Side) -> Brep {
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let mut outer = vec![
        line([0.0, 0.0], [40.0, 0.0]),
        line([40.0, 0.0], [40.0, 20.0]),
    ];
    outer.extend(side.segments());
    outer.push(line([0.0, 20.0], [0.0, 0.0]));
    drawn(outer, 0.0, 10.0)
}

/// `body` with the top edges at `picks` rounded.
fn round_at(body: &Brep, picks: &[Point3], r: f64, g2: bool) -> Brep {
    let picks = edges_at(body, picks);
    let ask = if g2 {
        g2_ask(picks, r)
    } else {
        round_ask(picks, r)
    };
    // As SolidCraft builds: under Prove a smooth section along a spline wall is refused.
    under(Proofs::Sample, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

/// A point of the top edge over `side`.
fn on_top(side: Side) -> Point3 {
    let p = side.segments()[0].point_at(0.5);
    p3(p.x, p.y, 10.0)
}

/// `plate` with the top edge of its far side rounded.
fn rounded(side: Side, r: f64, g2: bool) -> Brep {
    round_at(&plate(side), &[on_top(side)], r, g2)
}

/// The plate between `side` and its mirror image in y = 0, both its long top edges rounded.
fn both_rounded(side: Side, r: f64) -> Brep {
    let far = side.segments();
    let turn = |p: Point2| p2(p.x, -p.y);
    let near: Vec<Segment> = far
        .iter()
        .rev()
        .map(|s| match s.reversed() {
            Segment::Cubic { start, c1, c2, end } => {
                Segment::cubic(turn(start), turn(c1), turn(c2), turn(end))
            }
            other => panic!("{other:?}"),
        })
        .collect();
    let mut outer = near;
    outer.push(Segment::line(p2(40.0, -20.0), p2(40.0, 20.0)));
    outer.extend(far);
    outer.push(Segment::line(p2(0.0, 20.0), p2(0.0, -20.0)));
    let p = on_top(side);
    round_at(&drawn(outer, 0.0, 10.0), &[p, p3(p.x, -p.y, 10.0)], r, true)
}

/// The outline of the flat top of `b` at height 10, as segments end to end.
fn top(b: &Brep) -> Vec<Segment> {
    let doc = Document::default();
    let up = Frame::new(p3(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let flat = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .all(|u| match u.edge().shape() {
                        EdgeShape::Curve { curve, interval } => {
                            [0.0, 0.3, 0.7, 1.0].iter().all(|k| {
                                let t = interval.min() + k * (interval.max() - interval.min());
                                (curve.point(t).z - 10.0).abs() < 1e-7
                            })
                        }
                        EdgeShape::Collapsed => false,
                    })
        })
        .unwrap();
    let ids: Vec<_> = flat
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.edge().id())
        .collect();
    let mut loose = Vec::new();
    for read in project_edges(b, &up, &ids, &mut PlainCx::new().cx(&doc)).unwrap() {
        for piece in read.unwrap() {
            match piece {
                SketchPiece::Seg(Seg2::Line { a, b }) => loose.push(Segment::line(a, b)),
                SketchPiece::Spline(c) => loose.extend(nurbs_segments(&c).unwrap()),
                other @ SketchPiece::Seg(_) => panic!("{other:?}"),
            }
        }
    }
    // End to end, each piece from the last one's end: SolidCraft moves the ends of an outline
    // onto the body's vertices within their accuracy.
    let mut out = vec![loose.remove(0)];
    while !loose.is_empty() {
        let end = out.last().unwrap().end();
        let gap = |s: &Segment| (s.start() - end).length();
        let ((i, next), off) = loose
            .iter()
            .enumerate()
            .flat_map(|(i, s)| [(i, *s), (i, s.reversed())])
            .map(|n| (n, gap(&n.1)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        assert!(off < 1e-5, "{off} between {end:?} and {next:?}");
        loose.remove(i);
        out.push(next.with_ends([end, next.end()]));
    }
    out
}

/// What a plate's rounds are: where its far side runs, and the section's order.
#[derive(Clone, Copy, Debug)]
struct Case {
    side: Side,
    r: f64,
    /// The rounded plate's volume, and with the prism 10 high over its flat top: the side's
    /// curve moved in by `r`, run on straight to the end walls, and the equal-area section
    /// (weight -0.5252108323808) integrated over its depth, outside scx.
    truth: [f64; 2],
}

const fn case(side: Side, r: f64, truth: [f64; 2]) -> Case {
    Case { side, r, truth }
}

const CASES: [Case; 12] = [
    case(ARCH, 1.0, [10_965.630_1, 21_467.058_1]),
    case(ARCH, 2.0, [10_935.086_3, 20_957.759_1]),
    case(ARCH, 3.0, [10_884.026_9, 20_423.545_0]),
    case(S, 1.0, [7_987.270_2, 15_394.087_9]),
    case(S, 2.0, [7_949.080_8, 14_762.695_1]),
    case(S, 3.0, [7_885.431_0, 14_105.767_6]),
    case(ARCH_POLES, 1.0, [9_990.658_2, 19_554.753_9]),
    case(ARCH_POLES, 2.0, [9_962.592_2, 19_088.653_8]),
    case(ARCH_POLES, 3.0, [9_915.741_6, 18_601.638_9]),
    case(S_POLES, 1.0, [7_990.957_9, 15_569.587_2]),
    case(S_POLES, 2.0, [7_963.829_4, 15_120.878_1]),
    case(S_POLES, 3.0, [7_918.607_9, 14_653.700_5]),
];

/// The contact line is held to about 1e-6 over 45 mm of side: 5e-4 on ten times the top's area.
const WITHIN: f64 = 1e-3;

/// What the Full check says of a result.
#[derive(Clone, Copy, PartialEq)]
enum Check {
    /// Clean: no finding, nothing left undecided.
    Clean,
    /// No finding. It may leave undecided how the round and a flat face over it, tangent with
    /// equal curvature, lie about the contact line, and a wall's crossing of the round.
    NothingFound,
}

/// `a op b` in both proof modes, each a solid (nothing for 0) of volume `truth`.
fn holds(a: &Brep, b: &Brep, op: BooleanOp, truth: f64, check: Check, what: &str) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{what} {op:?} {proofs:?}");
        let made = under(proofs, |cx| boolean(a, b, op, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
        let v = vol(&made);
        assert!((v - truth).abs() < WITHIN, "{what}: {v} against {truth}");
        // The Full check reads the body, whichever mode made it: once is enough.
        if truth <= 0.0 || proofs == Proofs::Prove {
            continue;
        }
        if check == Check::Clean {
            full_clean(&made, &what);
        } else {
            let found = under(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
            let found = found.unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        }
    }
}

/// `b` with `tool` standing on its top plane, whose solids only touch: joined, both; cut, `b`
/// as it was; in common, nothing.
fn stands_on(b: &Brep, tool: &Brep, check: Check, what: &str) {
    let (v, w) = (vol(b), vol(tool));
    holds(b, tool, BooleanOp::Union, v + w, check, what);
    holds(b, tool, BooleanOp::Subtract, v, check, what);
    holds(b, tool, BooleanOp::Intersect, 0.0, check, what);
}

/// Row PF7660, as the user has it: the flat top's own outline, extruded up.
#[test]
fn a_prism_over_the_flat_top_meets_the_curvature_round_only_along_its_contact_line() {
    for c in CASES {
        let b = rounded(c.side, c.r, true);
        let outline = top(&b);
        let up = drawn(outline, 10.0, 20.0);
        let what = format!("{c:?}");
        // One plate's own round and wall are left undecided before any join (arch of poles, 1).
        let own = under(Proofs::Prove, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(own.list.is_empty(), "{what}: {:?}", own.list);
        let check = if own.undecided.is_empty() {
            Check::Clean
        } else {
            Check::NothingFound
        };
        let (v, w) = (vol(&b), vol(&up));
        assert!((v - c.truth[0]).abs() < WITHIN, "{what}: {v}");
        assert!((v + w - c.truth[1]).abs() < WITHIN, "{what}: {}", v + w);
        stands_on(&b, &up, check, &what);
    }
}

/// A block standing on the top plane across the contact line, over the round: the line is not
/// the block's, and the round falls away under it. And one clear of the arch's round.
#[test]
fn a_block_across_the_contact_line_meets_the_round_only_there() {
    for c in [CASES[1], CASES[4]] {
        let b = rounded(c.side, c.r, true);
        for y in [12.0, 30.0] {
            let tool = block([5.0, 3.0, 10.0], [35.0, y, 20.0]);
            stands_on(
                &b,
                &tool,
                Check::NothingFound,
                &format!("{c:?} block to {y}"),
            );
        }
    }
}

/// The same profiles over a circular round, which touches the plane to the first order: the
/// control, built before the row.
#[test]
fn a_prism_over_the_flat_top_beside_a_circular_round_still_builds() {
    for side in [ARCH, S] {
        let b = rounded(side, 2.0, false);
        let up = drawn(top(&b), 10.0, 20.0);
        stands_on(&b, &up, Check::Clean, &format!("{side:?} circular"));
        for y in [12.0, 30.0] {
            let tool = block([5.0, 3.0, 10.0], [35.0, y, 20.0]);
            stands_on(
                &b,
                &tool,
                Check::NothingFound,
                &format!("{side:?} circular, block to {y}"),
            );
        }
    }
}

/// The flat top's outline extruded down through the plate instead: the prism lies in the plate, its
/// wall leaving the round along their shared rim. At radius 1, and beside a circular round, the join
/// is the plate, the cut what lies past the wall, and the common part the prism.
#[test]
fn a_prism_under_the_flat_top_builds_beside_a_small_round() {
    for (c, g2) in [(CASES[0], true), (CASES[1], false)] {
        let b = rounded(c.side, c.r, g2);
        let down = drawn(top(&b), 0.0, 10.0);
        let what = format!("{c:?} curvature {g2} down");
        let (v, w) = (vol(&b), vol(&down));
        holds(&b, &down, BooleanOp::Union, v, Check::Clean, &what);
        holds(&b, &down, BooleanOp::Subtract, v - w, Check::Clean, &what);
        holds(&b, &down, BooleanOp::Intersect, w, Check::Clean, &what);
    }
}

/// The same at radius 2 beside a curvature-continuous round is refused, and only after about a minute
/// (PF7660): the plane's touch, which used to stop it after 0.1 s, is now proved, and the search of the
/// prism's wall against the round runs on along their shared rim until it gives up. This holds the
/// refusal for row PF7839, which owns its cost. Once it builds, the join is the plate: hold it with
/// [`a_prism_under_the_flat_top_builds_beside_a_small_round`].
#[test]
#[ignore = "about 1 min (the refused search of the wall against the round): CI's slow tier"]
fn a_prism_under_the_flat_top_beside_a_curvature_round_of_radius_2_is_refused() {
    let c = CASES[1];
    let b = rounded(c.side, c.r, true);
    let down = drawn(top(&b), 0.0, 10.0);
    let made = under(Proofs::Sample, |cx| {
        boolean(&b, &down, BooleanOp::Union, cx).map(|m| vol(&m.body))
    });
    let e = made.expect_err("it builds now: hold its volume, the plate's");
    let e = e.to_string();
    assert!(e.contains("could not be certified"), "{e}");
}

/// The same with every face of both solids a net: neither the top nor the tool's bottom is a
/// plane by kind.
///
/// The arch only: the s plate's nets are refused before the faces meet, at an edge against a
/// face, with a circular round too.
#[test]
fn a_prism_over_the_flat_top_builds_with_every_face_a_net() {
    let c = CASES[1];
    let b = rounded(c.side, c.r, true);
    let up = drawn(top(&b), 10.0, 20.0);
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    stands_on(&net(&b), &net(&up), Check::Clean, &format!("{c:?} nets"));
}

/// Both long sides the same curve, both rounded: two contact lines on one plane.
#[test]
fn a_prism_between_two_curvature_rounds_joins() {
    let c = CASES[1];
    let b = both_rounded(c.side, c.r);
    let up = drawn(top(&b), 10.0, 20.0);
    let what = format!("{c:?} both sides");
    let v = vol(&b);
    assert!((v - 2.0 * c.truth[0]).abs() < 2.0 * WITHIN, "{what}: {v}");
    let sum = v + vol(&up);
    assert!(
        (sum - 2.0 * c.truth[1]).abs() < 2.0 * WITHIN,
        "{what}: {sum}"
    );
    stands_on(&b, &up, Check::Clean, &what);
}
