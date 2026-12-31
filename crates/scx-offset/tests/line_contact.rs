// Written for solidcorex. Apache-2.0.
//! A plane cut that stops exactly at a hole's edge or along its wall (row PF8542): the material
//! ends in two sharp edges that meet along a line. Joined elsewhere, each gets an edge of its own,
//! recorded and warned; where the line alone holds the two parts, it stays.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, NoItems, boolean, uncontacted};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{
    PatchSide,
    loft::{LoftRules, loft_capped},
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

fn block(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(0., 0., lo[2]), Vec3::Z, Vec3::X).unwrap();
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    prism(polygon(&p), &at, hi[2] - lo[2], cx)
}

fn prism(outline: Vec<Segment>, at: &Frame, long: f64, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(long));
    scx_make::extrude(&region, at, span, cx).unwrap().body
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

/// The ellipse of half axes `a` along x and `b`, about the origin.
fn oval(a: f64, b: f64) -> Vec<Segment> {
    let (l, r) = (Point2::new(-a, 0.), Point2::new(a, 0.));
    let arc = |ends| {
        Segment::ellipse(
            Point2::new(0., 0.),
            Vec2::new(a, 0.),
            b / a,
            ends,
            Sense::Forward,
        )
    };
    vec![arc([r, l]), arc([l, r])]
}

fn volume(b: &Brep) -> f64 {
    let to = scx_mass::RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    scx_mass::volume(b, to, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn each(ask: impl Fn(Proofs, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        ask(
            proofs,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        );
    }
}

/// The most faces at one edge, the solids, and the edges' openings recorded and warned, of a body
/// the full check finds nothing in; the same read back from its record.
fn seen(done: &Done<NoItems>, cx: &mut Cx<'_>) -> (usize, usize, bool) {
    let b = &done.body;
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        c.list.is_empty() && c.undecided.is_empty(),
        "{:?} {:?}",
        c.list,
        c.undecided
    );
    let counts = |b: &Brep| {
        (
            b.edges().map(|e| e.fins().len()).max().unwrap(),
            b.regions().filter(|r| r.is_solid()).count(),
            b.vertices().len(),
        )
    };
    // a caller that takes no line contact is still told of it, opened or not
    assert!(uncontacted(done).is_err());
    let bytes = scx_record::encode(b).unwrap();
    let limits = scx_record::Limits::default();
    let back = scx_record::decode(&bytes, &Document::default(), limits).unwrap();
    assert_eq!(counts(&back), counts(b));
    let kind = WarningKind::FeatureRemoved {
        how: Removal::Opened,
    };
    let opened = done.report.warnings.iter().any(|w| w.kind == kind);
    (counts(b).0, counts(b).1, opened)
}

/// The volume is `truth` but for what the line's own record says was left out, and rounding. It is the
/// tightest `Opened` one: earlier stages may record whole walls beside it, far more loosely.
/// `loosest` is the most it may say.
fn holds(done: &Done<NoItems>, truth: f64, loosest: f64, case: &str) {
    let v = volume(&done.body);
    let all = done.body.removed();
    let opened = all.iter().filter(|r| r.how == Removal::Opened);
    let out = opened.map(|r| r.bound).fold(f64::INFINITY, f64::min);
    // a line kept as one edge has none, and the exact volume
    let out = if out.is_finite() { out } else { 0. };
    assert!(out < loosest, "{case}: {all:?}");
    assert!(
        (v - truth).abs() < out + 1e-8,
        "{case}: {v} for {truth}, {all:?}"
    );
}

/// Triangles with a corner at the origin that point along -x.
const TIPS: [[[f64; 2]; 3]; 4] = [
    [[0., 0.], [4., -2.], [4., 2.]],
    [[0., 0.], [4., 0.], [4., 3.]],
    [[0., 0.], [3., 1.], [2., 4.]],
    [[0., 0.], [0.5, -2.], [0.5, 2.]],
];

/// Row `PF8542`: a pocket's side at the tip of a triangular hole, or along the end of an oval
/// one, anywhere the two are one place (to 1e-5): each part gets an edge of its own there, in
/// both orders, the hole's walls as made or as nets. The volume by hand: the plate less the pocket and the hole.
#[test]
fn a_pocket_that_ends_at_a_holes_tip_leaves_two_edges() {
    each(|proofs, cx| {
        let stock = block([0., 0., 0.], [30., 20., 5.], cx);
        let at = |x: f64| Frame::new(Point3::new(x, 10., -1.), Vec3::Z, Vec3::X).unwrap();
        let mut cases = Vec::new();
        for p in TIPS {
            let area = 0.5 * (p[1][0] * p[2][1] - p[1][1] * p[2][0]);
            let offs = &[1e-6, 0., -1e-6, -9e-6][..];
            cases.push((prism(polygon(&p), &at(20.), 7., cx), area, offs));
        }
        // short of an oval's end the wall between is refused as thinner than the resolution
        let hole = prism(oval(2.5, 2.), &at(22.5), 7., cx);
        cases.push((hole, 5. * std::f64::consts::PI, &[0.][..]));
        for (i, (stored, area, offs)) in cases.iter().enumerate() {
            // an oval's end runs along the pocket's side, so far more of both is in the opening
            let loosest = if i == 4 { 1e-6 } else { 1e-7 };
            let net = scx_bodyq::nurbs_twin(stored, &[]).unwrap().body;
            for (form, tool) in [("stored", stored), ("net", &net)] {
                let holed = boolean(&stock, tool, BooleanOp::Subtract, cx).unwrap().body;
                for &off in *offs {
                    let pocket = block([14., 7., -1.], [20. + off, 13., 6.], cx);
                    let pocketed = boolean(&stock, &pocket, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body;
                    let truth = 3000. - 30. * (6. + off) - 5. * area;
                    for (order, a, b) in [(0, &holed, &pocket), (1, &pocketed, tool)] {
                        let case = format!("{proofs:?} {form} hole {i} off {off:e} order {order}");
                        let done = boolean(a, b, BooleanOp::Subtract, cx).expect(&case);
                        assert_eq!(seen(&done, cx), (2, 1, true), "{case}");
                        holds(&done, truth, loosest, &case);
                    }
                }
            }
        }
    });
}

/// An oval hole cut by a ruled net, its seam where the pocket ends: the line of the contact is the net's
/// seam, stored as a NURBS curve of degree 1. It is shown straight as it is stored and read as no line, so
/// the two edges are there whether the operation may read nets as lines and planes or not.
#[test]
fn a_contact_stored_as_a_net_s_ruling_is_opened_with_promotion_on_and_off() {
    let doc = Document::default();
    let s = std::f64::consts::FRAC_1_SQRT_2;
    // about (22.5, 10), 2.5 by 2, from the end the pocket stops at (a round one is opened as a cylinder's, `mouth`)
    let oval = |z: f64| {
        let c = [
            [-1., 0.],
            [-1., -1.],
            [0., -1.],
            [1., -1.],
            [1., 0.],
            [1., 1.],
            [0., 1.],
            [-1., 1.],
            [-1., 0.],
        ];
        let knots = [0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
        let points = c.map(|[x, y]: [f64; 2]| [22.5 + 2.5 * x, 10. + 2. * y, z]);
        let weights = (0..9).map(|i| if i % 2 == 0 { 1. } else { s }).collect();
        let knots = KnotVector::new(2, knots.to_vec()).unwrap();
        let curve = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
        let over = Extent1d::new(0., 4.).unwrap();
        vec![PatchSide::new(Curve::Nurbs(curve.into()), over)]
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for off in [false, true] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let tool = loft_capped(&[oval(-1.), oval(6.)], 1, LoftRules::as_saved(), cx)
                .unwrap()
                .body;
            let seam = tool.edges().find_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Nurbs(c),
                    ..
                } if c.degree() == 1 => Some(c.points().to_vec()),
                _ => None,
            });
            let seam = seam.expect("a ruling of degree 1");
            assert!(seam.iter().all(|p| p[0] == 20. && p[1] == 10.), "{seam:?}");
            let stock = block([0., 0., 0.], [30., 20., 5.], cx);
            let pocket = block([14., 7., -1.], [20., 13., 6.], cx);
            let pocketed = boolean(&stock, &pocket, BooleanOp::Subtract, cx).unwrap();
            let holed = boolean(&stock, &tool, BooleanOp::Subtract, cx).unwrap();
            let truth = 3000. - 30. * 6. - 25. * std::f64::consts::PI;
            for (order, a, b) in [(0, &holed.body, &pocket), (1, &pocketed.body, &tool)] {
                let case = format!("{proofs:?}, promotion off {off}, order {order}");
                let done = boolean(a, b, BooleanOp::Subtract, cx).expect(&case);
                assert_eq!(seen(&done, cx), (2, 1, true), "{case}");
                holds(&done, truth, 1e-6, &case);
            }
        }
    }
}

/// A work limit that ends anywhere on the way, the last line's proof included, is said to have ended
/// there: no body is given back with a line left at four fins for want of work.
#[test]
fn a_limit_that_ends_on_the_way_is_said() {
    let doc = Document::default();
    let ask = |limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let own = Settings::new();
        let (mut other, halt) = (Scratch::new(), Stop::new());
        let mut free = Cx::new(&doc, &own, &mut other, &halt, &NoTrace);
        let at = Frame::new(Point3::new(20., 10., -1.), Vec3::Z, Vec3::X).unwrap();
        let stock = block([0., 0., 0.], [30., 20., 5.], &mut free);
        let tool = prism(polygon(&TIPS[2]), &at, 7., &mut free);
        let net = scx_bodyq::nurbs_twin(&tool, &[]).unwrap().body;
        let pocket = block([14., 7., -1.], [20., 13., 6.], &mut free);
        let holed = boolean(&stock, &net, BooleanOp::Subtract, &mut free).unwrap();
        boolean(&holed.body, &pocket, BooleanOp::Subtract, &mut cx)
    };
    let work = ask(None).unwrap().report.work;
    let near = (0..200).map(|d| work.saturating_sub(d));
    let far = (1..64).map(|k| work * k / 64);
    let mut ended = 0;
    for limit in near.chain(far) {
        match ask(Some(limit)) {
            Ok(done) => {
                let most = done.body.edges().map(|e| e.fins().len()).max();
                assert_eq!(most, Some(2), "{limit} of {work}");
            }
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
                ended += 1;
            }
        }
    }
    assert!(ended > 60, "{ended} of {work}");
}

/// Two posts that meet only along the top of the trough cut under them: the line alone holds
/// them, so it stays one edge, unwarned, in both orders.
#[test]
fn two_posts_joined_only_along_a_line_stay_joined() {
    each(|proofs, cx| {
        let along = Frame::new(Point3::new(0., 9., 0.), -Vec3::Y, Vec3::X).unwrap();
        let wedge = polygon(&[[-3., -1.], [3., -1.], [0., 3.]]);
        let disc = vec![Segment::circle(Point2::new(0., 0.), 2., Sense::Forward)];
        let pi = std::f64::consts::PI;
        for (i, (outline, top, truth)) in [
            (wedge, 3., 234.),
            (disc, 2., 192. - 16. * pi),
            (oval(2., 1.5), 1.5, 144. - 12. * pi),
        ]
        .into_iter()
        .enumerate()
        {
            let tool = prism(outline, &along, 10., cx);
            let whole = block([-6., 0., 0.], [6., 8., 6.], cx);
            let low = block([-6., 0., 0.], [6., 8., top], cx);
            let lid = block([-7., -1., top], [7., 9., 9.], cx);
            let trough = boolean(&whole, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            for (order, a, b) in [(0, &trough, &lid), (1, &low, &tool)] {
                let case = format!("{proofs:?} trough {i} order {order}");
                let done = boolean(a, b, BooleanOp::Subtract, cx).expect(&case);
                assert_eq!(seen(&done, cx), (4, 2, false), "{case}");
                let v = volume(&done.body);
                assert!((v - truth).abs() < 1e-9, "{case}: {v} for {truth}");
            }
        }
    });
}

/// The same two posts on a frame that joins them far below the line: one piece of material without
/// it, so each has an edge of its own. Where the cut takes the frame's lower part away too, the
/// line alone holds them, though both come from one solid, and it stays one edge. Laid along y, and
/// along a line that leans on every axis: the volume is closed over the strips beside the new edges
/// however they lie, which an upright line does not show.
#[test]
fn a_frame_far_from_the_line_is_what_joins_the_posts() {
    let lays = [
        (Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X),
        (
            Point3::new(3., 4., 5.),
            Vec3::new(1., 2., 3.),
            Vec3::new(2., -1., 0.),
        ),
    ];
    each(|proofs, cx| {
        for (i, (origin, axis, across)) in lays.into_iter().enumerate() {
            let unit = axis * (1. / axis.length());
            // a prism on `p`, across the line and up, from `from` on along it
            let bar = |p: &[[f64; 2]], from: f64, long: f64, cx: &mut Cx<'_>| {
                let at = Frame::new(origin + unit * from, axis, across).unwrap();
                prism(polygon(p), &at, long, cx)
            };
            let boxed = |[x, y]: [f64; 2], [u, v]: [f64; 2]| [[x, y], [u, y], [u, v], [x, v]];
            let wedge = bar(&[[-3., -1.], [3., -1.], [0., 3.]], -9., 10., cx);
            let net = scx_bodyq::nurbs_twin(&wedge, &[]).unwrap().body;
            let window = bar(&boxed([-6., -3.], [6., 0.]), -9., 10., cx);
            let framed = |top: f64, cx: &mut Cx<'_>| {
                let whole = bar(&boxed([-10., -5.], [10., top]), -8., 8., cx);
                let done = boolean(&whole, &window, BooleanOp::Subtract, cx);
                done.unwrap().body
            };
            let (high, low) = (framed(6., cx), framed(3., cx));
            let trough = boolean(&high, &wedge, BooleanOp::Subtract, cx);
            let trough = trough.unwrap().body;
            let net_trough = boolean(&high, &net, BooleanOp::Subtract, cx).unwrap().body;
            let lid = bar(&boxed([-11., 3.], [11., 9.]), -9., 10., cx);
            let base = bar(&boxed([-11., -6.], [11., 0.]), -9., 10., cx);
            let both = boolean(&lid, &base, BooleanOp::Union, cx).unwrap().body;
            // the wedge above 0 is 6.75 across and 8 long
            for (name, a, b, truth, fins, opened) in [
                ("joined, lid", &trough, &lid, 1280. - 288. - 54., 2, true),
                ("joined, wedge", &low, &wedge, 1280. - 288. - 54., 2, true),
                (
                    "joined, net, lid",
                    &net_trough,
                    &lid,
                    1280. - 288. - 54.,
                    2,
                    true,
                ),
                ("joined, net wedge", &low, &net, 1280. - 288. - 54., 2, true),
                ("cut off", &trough, &both, 480. - 54., 4, false),
            ] {
                let case = format!("{proofs:?} lay {i} {name}");
                let done = boolean(a, b, BooleanOp::Subtract, cx).expect(&case);
                let got = seen(&done, cx);
                assert_eq!((got.0, got.2), (fins, opened), "{case}");
                holds(&done, truth, 1e-7, &case);
            }
        }
    });
}
