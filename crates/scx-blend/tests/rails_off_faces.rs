// Written for solidcorex. Apache-2.0.
//! Rails that run off their faces past the ends of the blended edge, or round the far side of
//! a closed rail: the pin's rail classification and its check of rails leaving their faces
//! (`fillet_solver::p5`, `p5/rails_fit.rs`; area blend-solver), on the pin's own cases. Each
//! built case is judged by its closed form and the full check; a refused one by its name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerKind, EdgeOverflow, EndKind, InsertError, Size,
    blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// The pairs of `b`'s curve edges between the same two vertices, each with whether a point of
/// one is proved further from the other than the wider of the two edges' reaches (the full
/// check's `EdgesWithinCoincidence` allowance, PF2816): a lens two such edges bound is then a face the exact
/// geometry has, not one edge held twice.
fn lenses(b: &Brep) -> Vec<(EdgeId, EdgeId, bool)> {
    use scx_surface::{Aim, curve_curve_gap};
    let zone = b.resolution().zone().mm();
    let reach =
        |e: &scx_brep::Edge<'_>| e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
    let edges: Vec<_> = b
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .collect();
    let mut out = Vec::new();
    for (i, a) in edges.iter().enumerate() {
        for c in edges.iter().skip(i + 1) {
            let ([p, q], [r, s]) = (a.ends(), c.ends());
            if !((p == r && q == s) || (p == s && q == r)) {
                continue;
            }
            let (
                EdgeShape::Curve {
                    curve: ca,
                    interval: ia,
                },
                EdgeShape::Curve {
                    curve: cc,
                    interval: ic,
                },
            ) = (a.shape(), c.shape())
            else {
                continue;
            };
            let allowed = reach(a).max(reach(c));
            let apart = |x, xi, y, yi| {
                curve_curve_gap(
                    x,
                    xi,
                    y,
                    yi,
                    Aim::Against(allowed),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .ok()
                .and_then(|g| g.exceeds(allowed))
                    == Some(true)
            };
            out.push((
                a.id(),
                c.id(),
                apart(ca, ia, cc, ic) || apart(cc, ic, ca, ia),
            ));
        }
    }
    out
}

/// The edge whose curve passes nearest `q` at its middle, within `within`.
fn edge_near(body: &Brep, q: Point3, within: f64) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < within, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The edge whose ends are `a` and `b` (either way round).
fn edge_between(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map(scx_brep::Edge::id)
        .expect("the edge")
}

fn round(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

/// [`round`] rolling past a face's far edge (row `PF3892`, [`EdgeOverflow::RollPast`]): the
/// cliff overflow's round on the face continued, as before the pin's #30567.
fn round_rolling_past(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &[ask], &opts, cx))
}

/// The area a section `t` thick loses to a round of `r` keeping the face's far edge (row
/// `PF3892`): the ball tangent to the other face at `xc = sqrt(r² - (r - t)²)` and through
/// the far edge loses `xc r - ∫₀^xc sqrt(r² - u²) du`.
fn lost_keeping_the_edge(t: f64, r: f64) -> f64 {
    let xc = (r * r - (r - t) * (r - t)).sqrt();
    xc * r - (xc * (r * r - xc * xc).sqrt() + r * r * fmath::asin(xc / r)) / 2.0
}

fn chamfer(body: &Brep, e: EdgeId, d: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

fn block(origin: Point3, size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    scx_make::block(&frame, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn prism(profile: &[Segment], height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(profile.to_vec(), vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), &doc)
        .unwrap()
        .body
}

fn lines(outline: &[(f64, f64)]) -> Vec<Segment> {
    (0..outline.len())
        .map(|i| {
            let (a, b) = (outline[i], outline[(i + 1) % outline.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

/// The pin's #2175 (tangency-labs/solidcraft#17646): a block with an arc side less a ball of
/// radius 5 at (2.5, 22.5, 5) cut from its back face y = 22.5; the ball's rim on the back face
/// touches the bottom face z = 0 at (2.5, 22.5, 0). The rim edge ending there is chamfered 0.5.
/// Both rails are closed circles that run off their faces round the far side, past both ends of
/// the rim edge: neither run is off its face between the ends. The back-face rail crosses the
/// bottom face's edge in span heading out past the bottom end, where that edge is tangent to the
/// rim: the bottom end is an End at a smooth vertex whose rail end is off its face, so the pin
/// refuses the chamfer there (`ROLLS_INTO_SMOOTH_END`), on both of its kernels.
#[test]
fn a_chamfer_whose_closed_rails_run_round_past_both_ends_is_refused_at_its_smooth_end() {
    let c = (24.0625, 11.25);
    let q = |x: f64, y: f64| Point2::new(x, y);
    let mut profile = lines(&[
        (0.0, 0.0),
        (47.5, 0.0),
        (47.5, 22.5),
        (27.5, 22.5),
        (27.5, 12.5),
        (15.0, 12.5),
        (15.0, 22.5),
        (0.0, 22.5),
    ]);
    // the closing line (0, 22.5) to (0, 0) is the arc about c instead, bulging to x = -2.5
    profile.pop();
    profile.push(Segment::arc(
        q(c.0, c.1),
        q(0.0, 22.5),
        q(0.0, 0.0),
        Sense::Forward,
    ));
    let block = prism(&profile, 17.5);
    let doc = Document::default();
    let ball = scx_make::sphere(
        &Frame::new(
            Point3::new(2.5, 22.5, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&block, &ball, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert_eq!(body.faces().count(), 12);
    let e = edge_near(
        &body,
        Point3::new(3.152_630_987_392_417_4, 22.5, 0.042_775_695_948_521_88),
        5.0,
    );
    let got = chamfer(&body, e, 0.5);
    // the pin's `ROLLS_INTO_SMOOTH_END`: the End at the smooth bottom vertex refuses it
    assert!(
        matches!(
            got,
            Err(InsertError::Corner {
                kind: CornerKind::End(EndKind::AtSmooth { .. }),
                ..
            })
        ),
        "{:?}",
        got.map(|_| ())
    );
}

/// The pin's WR-302 (the fork's d6a6d53): a 40 x 20 x 10 box united with a cylinder of radius
/// 5 and height 20 on (30, 0); the front top edge runs (0, 0, 10) to (25, 0, 10). A chamfer or
/// round of 2 has its top rail at y = 2, crossing the boss's base arc at x = 30 - sqrt 21, just
/// past the edge's end, and coming back onto the top beyond the boss at 30 + sqrt 21. That run
/// leaves and returns past the same end: no rail leaves its face between the ends, and the blend
/// builds, removing at least the straight section times the edge's 25.
#[test]
fn a_rail_back_on_its_face_beyond_the_boss_is_not_refused() {
    let bx = block(Point3::new(0.0, 0.0, 0.0), [40.0, 20.0, 10.0]);
    let doc = Document::default();
    let boss = scx_make::cylinder(
        &Frame::new(
            Point3::new(30.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(5.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&bx, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let before = vol(&body);
    let e = edge_between(
        &body,
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(25.0, 0.0, 10.0),
    );
    for (name, got, section) in [
        ("chamfer", chamfer(&body, e, 2.0), 2.0),
        ("round", round(&body, e, 2.0), (1.0 - FRAC_PI_4) * 4.0),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{name}: {err:?}"));
        let b = &got.done.body;
        let removed = before - vol(b);
        assert!(solid(b), "{name}: not a solid");
        eprintln!(
            "wr302 {name}: removed {removed}, section x 25 {}",
            25.0 * section
        );
        assert!(removed > 25.0 * section, "{name}: removed {removed}");
    }
}

/// The pin's #1024: the prism of height 10 over the outline (0,0) (40,0) (40,5) (52,5)
/// (55,`tip`) (58,5) (70,5) (70,20) (0,20). The front top edge (0,0,10)-(40,0,10) rounded 2: the
/// top's rail at y = 2, run on past the edge's end at x = 40, passes through the spur's tip
/// (55, 2, 10) when `tip` is 2 and clear of it at 2.5. The round removes (1 - pi/4) 2^2 40 either
/// way and is not refused.
#[test]
fn a_rail_through_a_boundary_vertex_past_the_edge_end_is_not_refused() {
    let removed = (1.0 - FRAC_PI_4) * 4.0 * 40.0;
    for tip in [2.0, 2.5] {
        let body = prism(
            &lines(&[
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 5.0),
                (52.0, 5.0),
                (55.0, tip),
                (58.0, 5.0),
                (70.0, 5.0),
                (70.0, 20.0),
                (0.0, 20.0),
            ]),
            10.0,
        );
        let before = vol(&body);
        let e = edge_between(
            &body,
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(40.0, 0.0, 10.0),
        );
        let got = round(&body, e, 2.0).unwrap_or_else(|err| panic!("tip {tip}: {err:?}"));
        let b = &got.done.body;
        assert!(solid(b), "tip {tip}: not a solid");
        let off = before - vol(b);
        assert!(
            (off - removed).abs() <= 1e-6,
            "tip {tip}: removed {off}, expected {removed}"
        );
    }
}

/// The area of the section a round of radius `r` removes between perpendicular faces `w` and
/// `h` wide, in closed form (the pin's `removed_area`).
fn removed_area(r: f64, w: f64, h: f64) -> f64 {
    let a = w.min(r);
    let f = |s: f64| s / 2.0 * (r * r - s * s).max(0.0).sqrt() + r * r / 2.0 * fmath::asin(s / r);
    let u_h = if h >= r {
        0.0
    } else {
        r - (r * r - (r - h) * (r - h)).sqrt()
    };
    let mut area = if h < r { h * u_h.min(a) } else { 0.0 };
    if a > u_h {
        area += r * (a - u_h) - (f(r - u_h) - f(r - a));
    }
    area
}

/// The pin's #1467 (WR-630): a 40 x 20 x 10 box's top edge along x rounded just over 10, past
/// the 10 high face: each rail on that face lies `r - 10` below its bottom edge, and the cliff
/// overflow builds the round end to end, removing its section times 40.
/// Rolling past ([`EdgeOverflow::RollPast`], row `PF3892`); by default the round keeps the
/// face's bottom edge (each just past it by more than the tolerance), its own section times 40.
#[test]
fn a_round_just_past_the_face_keeps_its_rail_ends_on_the_rails() {
    let _ = PI;
    let body = block(Point3::new(0.0, 0.0, 0.0), [40.0, 20.0, 10.0]);
    for y in [0.0, 20.0] {
        let e = edge_between(&body, Point3::new(0.0, y, 10.0), Point3::new(40.0, y, 10.0));
        for r in [10.05, 10.06, 10.07, 12.0] {
            // rolling past: the cliff overflow on the face continued
            let expected = 8000.0 - 40.0 * removed_area(r, 20.0, 10.0);
            let got = round_rolling_past(&body, e, r)
                .unwrap_or_else(|err| panic!("y {y} r {r}: {err:?}"));
            let b = &got.done.body;
            assert!(solid(b), "y {y} r {r}: not a solid");
            let v = vol(b);
            assert!(
                (v - expected).abs() <= 1e-8 * expected,
                "y {y} r {r}: volume {v} against {expected}"
            );
            // by default the round keeps the 10 high face's bottom edge (row PF3892)
            let expected = 8000.0 - 40.0 * lost_keeping_the_edge(10.0, r);
            let got = round(&body, e, r).unwrap_or_else(|err| panic!("y {y} r {r}: {err:?}"));
            let v = vol(&got.done.body);
            assert!(solid(&got.done.body), "y {y} r {r} kept: not a solid");
            assert!(
                (v - expected).abs() <= 1e-8 * expected,
                "y {y} r {r} kept: volume {v} against {expected}"
            );
        }
    }
}

/// The pin's WR-631 stepped bar: the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20
/// along z. The edge at (10,0) is convex between the bottom and the 5 high side; the edge at
/// (10,5) convex between that side and the 3 wide step; the edge at (7,5) concave, the step's
/// foot.
fn stepped_bar() -> Brep {
    prism(
        &lines(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 5.0),
            (7.0, 5.0),
            (7.0, 10.0),
            (0.0, 10.0),
        ]),
        20.0,
    )
}

/// The swept edge of a prism through `(x, y)`.
fn swept(body: &Brep, x: f64, y: f64) -> EdgeId {
    edge_between(body, Point3::new(x, y, 0.0), Point3::new(x, y, 20.0))
}

/// The pin's WR-631 choice: a convex round over a cliff is built (the cliff overflow), a
/// round of 2 fits, and a chamfer whose leg runs past the step's foot under the wall is built
/// taking off its whole `d^2 / 2` (`chamfer_past_wall_foot_trimmed`). Each volume is the pin's
/// closed form (`wr631_cliff_overflow_construction`), but the chamfer's: by default it stops on
/// the wall carried down (row PF5612, Brett D69), the pin's cut under the wall's foot being
/// [`scx_blend::WallFoot::CutUnder`]'s.
///
/// The round of 4 at (10, 5), whose rail on the 3 wide step runs on into the wall beyond the
/// foot, the pin refuses (`RoundIntoMaterial`); here it is built, trimmed at the wall: the body
/// less the corner region clipped to the step, `{0 <= u <= 3, 0 <= v <= 4}` outside the
/// circle, the pin's own construction rule for a cliff overflow
/// (`bug:cliff-overflow-round-into-wall-refused`).
///
/// The rounds roll past a face's far edge ([`EdgeOverflow::RollPast`], row `PF3892`), as the
/// pin's did before its #30567; by default the round of 6 keeps the side's top edge.
#[test]
fn the_stepped_bar_overflows_as_the_pin_builds() {
    let body = stepped_bar();
    for (x, y, r, chamfered, expected) in [
        (
            10.0,
            0.0,
            6.0,
            false,
            1700.0 - 20.0 * removed_area(6.0, 10.0, 5.0),
        ),
        (
            10.0,
            0.0,
            2.0,
            false,
            1700.0 - 20.0 * removed_area(2.0, 10.0, 5.0),
        ),
        (
            10.0,
            5.0,
            4.0,
            false,
            1700.0 - 20.0 * removed_area(4.0, 3.0, 5.0),
        ),
        // stopped on the riser carried down (row PF5612, the default wall foot): the
        // triangle past x = 7 under it kept, `20 (d - 3)^2 / 2`; the pin's 1540 cuts under it
        // (`wall_foot_setting`)
        (10.0, 5.0, 4.0, true, 1700.0 - 20.0 * 8.0 + 10.0),
    ] {
        let e = swept(&body, x, y);
        let got = if chamfered {
            chamfer(&body, e, r)
        } else {
            round_rolling_past(&body, e, r)
        };
        let b = got.unwrap_or_else(|err| panic!("({x}, {y}) r {r}: {err:?}"));
        assert!(solid(&b.done.body), "({x}, {y}) r {r}: not a solid");
        let v = vol(&b.done.body);
        assert!(
            (v - expected).abs() <= 1e-8 * expected,
            "({x}, {y}) r {r}: volume {v} against {expected}"
        );
    }
    // by default the round of 6 at (10, 0) keeps the 5 high side's top edge (10, 5) (row
    // PF3892): tangent to the bottom and through that edge
    let got = round(&body, swept(&body, 10.0, 0.0), 6.0).unwrap();
    assert!(solid(&got.done.body), "kept: not a solid");
    let (v, expected) = (
        vol(&got.done.body),
        1700.0 - 20.0 * lost_keeping_the_edge(5.0, 6.0),
    );
    assert!(
        (v - expected).abs() <= 1e-8 * expected,
        "kept: volume {v} against {expected}"
    );
}

/// The pin's WR-631: the concave round of 8 at the step's foot (7, 5) runs past the step's
/// rim and past the wall's top. The ball rolled on the step's rim against the wall has its
/// foot on the wall's plane at y = 5 + sqrt 39, above the wall's top (y = 10): off the wall,
/// so no ball of 8 touches the wall and the rim there (`scx_blend::RollWhy::OffFace`, the wall). No
/// asked edge rolls over a smooth edge, so the refusal names the faces' fit, as the pin's
/// `RailLeavesFace` does (PF3037): the floor's 3, the floor used up exactly (row PF6138; the
/// pin names 2.99, read on the pin 12-12, its fit margin off), which builds. Built, it was a
/// lip standing above the top face (volume 1813.72).
#[test]
fn a_concave_round_past_both_rims_is_refused() {
    let body = stepped_bar();
    let got = round(&body, swept(&body, 7.0, 5.0), 8.0);
    match got {
        Err(InsertError::TooLarge { fits, .. }) => {
            assert!((fits - 3.0).abs() < 1e-9, "{fits}");
            let at = round(&body, swept(&body, 7.0, 5.0), fits).unwrap();
            crate::sc::sound("at the fit", &at.done.body);
        }
        other => panic!("{:?}", other.map(|b| vol(&b.done.body))),
    }
}

/// An L bar ((0,0) (10,0) (10,10) (7,10) (7,5) (0,5) swept 20) plus a wall box over
/// x in [0, 5], y in [4, 10], z in [5, 15] (the pin's `finite_concave_crash_bar`).
fn finite_concave_crash_bar(extra_cliff: bool) -> Brep {
    let mut outline = if extra_cliff {
        vec![(0.0, 0.0), (20.0, 0.0), (20.0, 1.0), (10.0, 1.0)]
    } else {
        vec![(0.0, 0.0), (10.0, 0.0)]
    };
    outline.extend([(10.0, 10.0), (7.0, 10.0), (7.0, 5.0), (0.0, 5.0)]);
    let base = prism(&lines(&outline), 20.0);
    let wall = block(Point3::new(0.0, 4.0, 5.0), [5.0, 6.0, 10.0]);
    with_cx(|cx| boolean(&base, &wall, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin's WR-631 concave crash: the floor rail of the round of 3 at the step's foot (7, 5)
/// is x = 4, on the floor for z in [0, 5] and [15, 20] and crossing the finite wall between
/// them. The pin trims the round at its creases: the untrimmed section adds
/// `A = 9 (1 - pi/4)`, the middle one, clipped at x = 5, adds
/// `B = 6 - 9 pi/4 + sqrt 2 + 4.5 asin(1/3)`, so the volume is `1550 + 10 A + 10 B`.
#[test]
fn a_concave_round_crossing_a_finite_wall_is_trimmed_at_its_creases() {
    let body = finite_concave_crash_bar(false);
    let e = swept(&body, 7.0, 5.0);
    let got = round(&body, e, 3.0);
    let full = 9.0 * (1.0 - PI / 4.0);
    let clipped = 6.0 - 9.0 * PI / 4.0 + 2.0_f64.sqrt() + 4.5 * fmath::asin(1.0 / 3.0);
    let expected = 1550.0 + 10.0 * full + 10.0 * clipped;
    let got = got.unwrap_or_else(|err| panic!("{err:?} ({err})"));
    let b = &got.done.body;
    assert!(solid(b));
    // the pin's topology: the round one face cut at the creases on z = 5 and z = 15 (arcs)
    // and x = 5 (a line); the floor in two pieces; 14 faces, 36 edges, 24 vertices
    assert_eq!(b.faces().count(), 14);
    assert_eq!(b.edges().count(), 36);
    assert_eq!(b.vertices().count(), 24);
    // the made face is the exact cylinder of 3 about the line through (4, 8) along z, its
    // eight edges on it
    let [m] = got.made.as_slice() else {
        panic!("made {:?}", got.made.len());
    };
    let f = b.face(m.face()).expect("the made face");
    let scx_surface::Surface::Cylinder(c) = f.surface() else {
        panic!("{:?}", f.surface());
    };
    let axis: Vec3 = c.frame().z().into();
    let o = c.frame().origin();
    assert!(axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12);
    assert!(
        (o.x - 4.0).abs() < 1e-9 && (o.y - 8.0).abs() < 1e-9,
        "{o:?}"
    );
    assert!((c.radius().mm() - 3.0).abs() < 1e-12);
    assert_eq!(f.uses().count(), 8);
    for u in f.uses() {
        if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
            for t in [interval.min(), interval.mid(), interval.max()] {
                let p = curve.point(t);
                let d = Point3::new(p.x - 4.0, p.y - 8.0, 0.0) - Point3::new(0.0, 0.0, 0.0);
                assert!((d.length() - 3.0).abs() < 1e-9, "{p:?}");
            }
        }
    }
    let v = vol(b);
    assert!((v - expected).abs() < 1e-8 * expected, "{v} vs {expected}");
}

/// The pin's WR-631: the same concave round beside an unrelated convex overflow (the edge at
/// (20, 0), round 3 over its 1 high side) is refused in either order
/// (`OverflowWithConcaveBlend`).
#[test]
fn a_concave_crash_does_not_allow_an_unrelated_convex_overflow() {
    let body = finite_concave_crash_bar(true);
    let edges = [swept(&body, 7.0, 5.0), swept(&body, 20.0, 0.0)];
    for reverse in [false, true] {
        let mut edges = edges;
        if reverse {
            edges.reverse();
        }
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&body, &[ask], cx));
        eprintln!(
            "concave crash + cliff, reverse {reverse}: {:?}",
            got.as_ref().map(|_| ())
        );
        assert!(got.is_err(), "reverse {reverse}");
    }
}

/// The pin's WR-631: the step's foot round of 3 where the wall stands over the whole floor
/// beside it (the profile (0,0) (10,0) (10,10) (7,10) (7,5) (5,5) (5,10) (0,10)): its floor rail
/// x = 4 is wholly off the floor, past the slot's far wall x = 5. The pin refuses it
/// (`ConcaveOverflow`: no classified exit and return). Here it is built, and the body is the
/// truth: the body with the round's region added, `B u W`, where `W` is the round's section
/// clipped at x = 5, `6 - 9 pi/4 + sqrt 2 + 4.5 asin(1/3)` (the pin's `B` of the finite wall
/// case), swept 20.
#[test]
fn a_concave_round_wholly_off_its_support_is_built_as_the_body_with_its_region() {
    let body = prism(
        &lines(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (7.0, 10.0),
            (7.0, 5.0),
            (5.0, 5.0),
            (5.0, 10.0),
            (0.0, 10.0),
        ]),
        20.0,
    );
    let got = round(&body, swept(&body, 7.0, 5.0), 3.0);
    let b = got.unwrap_or_else(|err| panic!("{err:?} ({err})"));
    let clipped = 6.0 - 9.0 * PI / 4.0 + 2.0_f64.sqrt() + 4.5 * fmath::asin(1.0 / 3.0);
    let expected = 1800.0 + 20.0 * clipped;
    assert!(solid(&b.done.body));
    let v = vol(&b.done.body);
    assert!((v - expected).abs() <= 1e-8 * expected, "{v} vs {expected}");
}

/// The volume of the quarter washer between radii 9 and 10, 1 thick, inside the torus whose
/// tube of radius `r` (1 <= r < 3.4) has its centre at radius `10 - r`, height `1 - r`: what
/// a round of radius `r` on the outer top arc keeps where its ball is off both 1 wide faces.
/// By Pappus, a quarter turn of the section's moment about the axis: the section is the
/// rectangle under the tube's upper arc (it lies below z = 1 over the rectangle), from rho 9
/// to where the arc crosses z = 0.
fn quarter_washer_in_ball(r: f64) -> f64 {
    let (c, h) = (10.0 - r, 1.0 - r);
    let out = c + (r * r - h * h).sqrt();
    let f = |s: f64| s / 2.0 * (r * r - s * s).max(0.0).sqrt() + r * r / 2.0 * fmath::asin(s / r);
    let g = |s: f64| {
        let q = (r * r - s * s).max(0.0);
        -q * q.sqrt() / 3.0 + c * f(s)
    };
    PI / 2.0 * (h * (out * out - 81.0) / 2.0 + g(out - c) - g(9.0 - c))
}

/// PF1967: a quarter washer (between radii 9 and 10, a quarter turn, 1 thick), its outer top
/// arc rounded wider than both its faces. The plan names one face off (the trace stops at the
/// first foot off); the other is judged off by the pin's judge, so neither rail is asked to
/// end on the end faces' edges and the region is turned to the end planes through the axis.
/// The pin builds 10.231702572763442 at 1.2 and 8.01042307801801 at 1.5, and refuses from 2
/// on, its trace's domain capped (`bug:pin-round-refuses-past-trace-domain`). scx builds
/// the closed form at every size.
#[test]
fn a_quarter_washer_s_arc_rounded_wider_than_both_faces_keeps_it_inside_the_torus() {
    let p = Point2::new;
    let profile = vec![
        Segment::line(p(9.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 9.0)),
        Segment::arc(p(0.0, 0.0), p(0.0, 9.0), p(9.0, 0.0), Sense::Reversed),
    ];
    let body = prism(&profile, 1.0);
    let s = core::f64::consts::FRAC_1_SQRT_2 * 10.0;
    let e = edge_near(&body, Point3::new(s, s, 1.0), 1e-6);
    let cases = [
        (1.2, Some(10.231_702_572_763_442)),
        (1.5, Some(8.010_423_078_018_01)),
        (2.0, None),
        (3.0, None),
    ];
    for (r, pin) in cases {
        let expected = quarter_washer_in_ball(r);
        if let Some(pin) = pin {
            assert!(
                (pin - expected).abs() <= 1e-10,
                "r {r}: pin {pin} vs {expected}"
            );
        }
        let got = round(&body, e, r).unwrap_or_else(|err| panic!("r {r}: {err:?}"));
        let b = &got.done.body;
        assert!(solid(b), "r {r}: not a solid");
        let v = vol(b);
        assert!(
            (v - expected).abs() <= 1e-8 * expected,
            "r {r}: {v} vs {expected}"
        );
    }
}

/// The area of the unit square `[0, 1]^2` inside the circle of radius `r > 1` about
/// `(1 - r, 1 - r)`: the section a round of radius `r` on the square's corner at (1, 1)
/// keeps where the ball's contacts lie off both 1 wide faces. Every point of the square
/// lies below the circle's top (it touches y = 1 only at x = 1 - r), so the area is the
/// circle's upper arc integrated from x = 0 to where it crosses y = 0.
fn unit_square_in_ball(r: f64) -> f64 {
    let c = 1.0 - r;
    let x1 = c + (r * r - c * c).sqrt();
    let f = |s: f64| s / 2.0 * (r * r - s * s).max(0.0).sqrt() + r * r / 2.0 * fmath::asin(s / r);
    c * x1 + f(x1 - c) - f(-c)
}

/// PF1968: the bar 1 x 1 x 10, a long edge rounded wider than both its faces. The pin builds
/// the bar inside the ball's cylinder at 1.5 and 1.9 (5.454060401859, 3.578748074771) and
/// refuses from 2 on (`NoRoom(RailLeavesFace)`, its trace finding no point once the contact
/// leaves the trace's grown domain): `bug:pin-round-refuses-past-trace-domain`. scx builds
/// the same closed form at every size.
#[test]
fn a_round_wider_than_both_faces_is_the_bar_inside_its_ball_past_the_pins_trace_domain() {
    let p = Point2::new;
    let bar = prism(
        &[
            Segment::line(p(0.0, 0.0), p(1.0, 0.0)),
            Segment::line(p(1.0, 0.0), p(1.0, 1.0)),
            Segment::line(p(1.0, 1.0), p(0.0, 1.0)),
            Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
        ],
        10.0,
    );
    let e = edge_near(&bar, Point3::new(1.0, 1.0, 5.0), 1e-6);
    // the pin's answers where it builds, then the sizes it refuses
    for (r, pin) in [
        (1.5, Some(5.454060401859)),
        (1.9, Some(3.578748074771)),
        (2.0, None),
        (3.0, None),
    ] {
        let expected = 10.0 * unit_square_in_ball(r);
        if let Some(pin) = pin {
            assert!(
                (pin - expected).abs() <= 1e-10,
                "r {r}: pin {pin} vs {expected}"
            );
        }
        let got = round(&bar, e, r).unwrap_or_else(|err| panic!("r {r}: {err:?}"));
        let b = &got.done.body;
        assert!(solid(b), "r {r}: not a solid");
        let v = vol(b);
        assert!(
            (v - expected).abs() <= 1e-8 * expected,
            "r {r}: {v} vs {expected}"
        );
    }
}

/// Row PF1986: a strip between two cubic Béziers (outer (10, 0) to (0, 10), handles at 0.55,
/// the inner offset by `w`), `h` high, its outer top cubic edge rounded `r`: the round rolls
/// off the top all across and over the inner wall (the pin's `trim_at_creases` cliff roll,
/// `crate::cone_wall` on a curved edge). The pin builds all 24 (probe at 303f928276 with its
/// fixes); each scx build is a Solid at the pin's volume to 1e-7 relative. At r 3 the round
/// reaches round past where the two end faces' planes meet, so it is cut by the wedge between
/// them (`crease_trim::slab`). At w 1 h 3 r 3 the round's section arc at an end leaves the
/// body's end edge tangent at the bottom corner, so the edge lies within coincidence of the
/// round's face for a stretch from that corner; the span's end there is the corner's touch, not
/// a crossing of the edge and the arc (row PF2074, `scx_boolean` `points::touch_of_vertex`).
/// At w 1 h 1.5 r 3 the caps stand far past the edge's ends, where a section's box about its
/// two ends reaches past the continued wall's domain; the box is cut to that domain, so the
/// section is the wall's closed form. At w 3 h 1 r 3 and w 1.2 h 1.2 r 1.2 the round's top
/// rail crosses the inner wall's top edge at about 3e-4 radians inside their coincidence band
/// at `B \ W`; the Boolean's band rule places the crossing (row PF2074 (2), `scx_boolean`
/// `contact::band_crossings`), and at w 1.2 h 1.2 r 1.2 the lens under the coincidence is one
/// edge (PF2204). All 24 build, as the pin does.
#[test]
fn a_cubic_strip_s_top_edge_rounded_off_the_top_rolls_over_its_inner_wall() {
    let p = Point2::new;
    let c = 0.55;
    let pin = |w: f64, h: f64, r: f64| -> Option<f64> {
        let rows: [(f64, f64, f64, f64); 24] = [
            (1.0, 1.0, 1.2, 10.2194946509526),
            (1.0, 1.0, 1.6, 7.271141668161416),
            (1.0, 1.0, 2.0, 4.579015693886204),
            (1.0, 3.0, 1.2, 40.01773531869481),
            (1.0, 3.0, 1.6, 36.727039515141065),
            (1.0, 3.0, 2.0, 33.04316257906475),
            (1.0, 3.0, 3.0, 22.85576136614108),
            (3.0, 1.0, 1.2, 35.31169894397705),
            (3.0, 1.0, 1.6, 32.05872329826902),
            (3.0, 1.0, 2.0, 28.492633813947826),
            (1.5, 1.0, 1.2, 17.06916769397709),
            (1.5, 1.0, 1.6, 13.817610155996139),
            (1.5, 1.0, 2.0, 10.389008194313702),
            (1.0, 1.5, 1.2, 17.655922818694727),
            (1.0, 1.5, 1.6, 14.366863264507794),
            (1.0, 1.5, 2.0, 10.846149086742601),
            (1.2, 1.2, 1.6, 13.122224655395163),
            (1.2, 1.2, 2.0, 9.642278366305447),
            (1.0, 1.0, 3.0, 0.410314169888397),
            (1.5, 1.0, 3.0, 3.3488882344729807),
            (1.2, 1.2, 3.0, 2.782539523787408),
            (1.0, 1.5, 3.0, 3.522884792740162),
            // built by PF2074 (2): W's top rail crosses the body's inner top edge at about
            // 3e-4 rad inside their coincidence band
            (3.0, 1.0, 3.0, 19.095445634031385),
            (1.2, 1.2, 1.2, 16.519682613228223),
        ];
        rows.iter()
            .find(|q| q.0 == w && q.1 == h && q.2 == r)
            .map(|q| q.3)
    };
    for (w, h) in [
        (1.0, 1.0),
        (1.0, 3.0),
        (3.0, 1.0),
        (1.0, 1.5),
        (1.5, 1.0),
        (1.2, 1.2),
    ] {
        let (o, i) = (10.0, 10.0 - w);
        let profile = vec![
            Segment::line(p(i, 0.0), p(o, 0.0)),
            Segment::Cubic {
                start: p(o, 0.0),
                c1: p(o, c * o),
                c2: p(c * o, o),
                end: p(0.0, o),
            },
            Segment::line(p(0.0, o), p(0.0, i)),
            Segment::Cubic {
                start: p(0.0, i),
                c1: p(c * i, i),
                c2: p(i, c * i),
                end: p(i, 0.0),
            },
        ];
        let doc = Document::default();
        let region = Region::new(profile, vec![], doc.resolution()).unwrap();
        let body = scx_make::extrude(
            &region,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(h)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let m = (o + 3.0 * o + 3.0 * c * o) / 8.0;
        let e = edge_near(&body, Point3::new(m, m, h), 1e-6);
        for r in [1.2, 1.6, 2.0, 3.0] {
            let got = round(&body, e, r);
            match (pin(w, h, r), got) {
                (Some(want), Ok(b)) => {
                    let v = vol(&b.done.body);
                    assert!(
                        (v - want).abs() <= 1e-7 * want,
                        "w {w} h {h} r {r}: {v} vs {want}"
                    );
                    assert!(solid(&b.done.body), "w {w} h {h} r {r}");
                    // built by PF2074 (and w 1 h 1.5 r 3 by the section's box cut to the
                    // wall's domain): clean under the full check (12-08 ruling)
                    if [
                        (1.0, 3.0, 3.0),
                        (1.0, 1.5, 3.0),
                        (3.0, 1.0, 3.0),
                        (1.2, 1.2, 1.2),
                    ]
                    .contains(&(w, h, r))
                    {
                        let report =
                            with_cx(|cx| scx_check::check(&b.done.body, cx, Scope::Full)).unwrap();
                        assert!(report.list.is_empty(), "w {w} h {h} r {r}: {report:?}");
                    }
                    // PF2204: the rail crosses the inner top edge, so each bounds a lens with
                    // it from their shared vertex to the crossing, on the top. At w 3 h 1 r 3
                    // both lenses are proved wider than the coincidence somewhere (about
                    // 4.2e-5 at the widest): faces of the exact geometry, kept. The pin merges
                    // them (5 faces, 11 edges; here 7 faces, 13 curve edges): a recorded
                    // difference, bug:pin-merges-resolvable-lens.
                    if (w, h, r) == (3.0, 1.0, 3.0) {
                        let found = lenses(&b.done.body);
                        let counts = (b.done.body.faces().count(), b.done.body.edges().count());
                        assert!(
                            found.len() == 2 && found.iter().all(|l| l.2) && counts == (7, 13),
                            "w {w} h {h} r {r}: {found:?} {counts:?}"
                        );
                    }
                    // PF2204: at w 1.2 h 1.2 r 1.2 both lenses lie under the reaches summed
                    // (2e-5) all along, and the Boolean collapsed each into one edge (the
                    // pin's 5 faces and 11 edges). Each is proved wider than the resolution
                    // (1e-5) somewhere, so since PF2788 (Brett's 12-10 sub-resolution ruling,
                    // clause (e)) both are faces of the exact geometry and kept, as at w 3:
                    // 7 faces, 13 curve edges, clean under the full check (PF2816).
                    if (w, h, r) == (1.2, 1.2, 1.2) {
                        let found = lenses(&b.done.body);
                        let counts = (b.done.body.faces().count(), b.done.body.edges().count());
                        assert!(
                            found.len() == 2 && found.iter().all(|l| l.2) && counts == (7, 13),
                            "w {w} h {h} r {r}: {found:?} {counts:?}"
                        );
                    }
                }
                (None, Err(InsertError::Unrolled { .. })) => {}
                (want, got) => panic!(
                    "w {w} h {h} r {r}: want {want:?}, got {:?}",
                    got.map(|b| vol(&b.done.body))
                ),
            }
        }
    }
}
