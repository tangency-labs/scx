// Written for solidcorex. Apache-2.0.
//! A face taken whole by its edges' blends is refused naming the size that leaves it standing
//! (the pin's #2401 `polygon_fit`):
//!
//! - a 10 x 10 x 10 cube with its four top edges chamfered 5.01: the four chamfers meet at the
//!   top's centre at 5, so the fit is 5 less the pin's fit margin, 1000 zones; chamfered
//!   there, the top is cut down to the frustum `d/6 (a1 + 4 am + a2)` of a prismoid. At 5
//!   itself the pyramid is built (row `PF7618`, `taken_at_limit.rs`);
//! - a 10 x 6 x 10 block chamfered 3.5 on its four top edges: the long sides meet at 3, so the
//!   fit is 3 less the margin, and it builds there to the same prismoid;
//! - the same tops rounded past their fit (5.5 and 7 on the cube, 3.5 on a 10 x 6 x 20 slab),
//!   refused naming the same fits, which build;
//! - a size short of the fit (chamfer 4.9 and 2.9, round 4) builds as before;
//! - the three edges at a 20 cube's corner rounded 20 or 25 (the fork's a3d6d81,
//!   `corner_takes_per_radius`): the corner takes `r` of each edge, so the fit is 20 less the
//!   margin, and builds there to the edges' fillet sections and the corner's ball octant;
//! - the three edges at a 20 x 20 x 5 plate's corner rounded 5, its thickness, build in two
//!   passes (row `PF5591`, the pin's #34256); rounded 6, past it, they build too (row
//!   `PF5630`), the top rounds and the ball's octant cut at the floor, as the pin's.
//!
//! The pin's tests are `chamfers_taking_a_square_top_name_its_depth`,
//! `chamfers_taking_a_square_top_build_at_the_named_size` and
//! `chamfers_taking_a_rectangular_top_name_its_depth_and_build_there` in
//! `issue_2401_refusal_sizes.rs`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(size: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, size.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The four edges round the top face at height `z`.
fn top_edges(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            (a.z - z).abs() < 1e-9 && (b.z - z).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's fit margin: 1000 of the body's zones.
fn margin(body: &Brep) -> f64 {
    1000.0 * body.resolution().zone().mm()
}

/// The refusal's named fit, on one of the top's edges.
fn fits(edges: &[EdgeId], e: &InsertError) -> f64 {
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    match e {
        InsertError::TooLarge { edge, fits, .. } => {
            assert!(edges.contains(edge), "{edge:?}");
            *fits
        }
        other => panic!("{other}"),
    }
}

/// The volume a `w` x `h` top keeps under chamfers of `d` on all four edges: the slab of
/// depth `d` less the prismoid of the chamfers, `w h d - d/6 (a1 + 4 am + a2)`.
fn chamfered(w: f64, h: f64, depth: f64, d: f64) -> f64 {
    let a1 = (w - 2.0 * d) * (h - 2.0 * d);
    let am = (w - d) * (h - d);
    let a2 = w * h;
    w * h * depth - (w * h * d - d / 6.0 * (a1 + 4.0 * am + a2))
}

fn assert_named(body: &Brep, edges: &[EdgeId], asks: &[BlendAsk], deepest: f64) -> f64 {
    let fit = fits(edges, &run(body, asks).unwrap_err());
    let want = deepest - margin(body);
    assert!(
        (fit - want).abs() <= 1e-9 * deepest,
        "fit {fit}, want {want}"
    );
    fit
}

#[test]
fn chamfers_taking_a_square_top_name_its_depth() {
    let b = block([10.0, 10.0, 10.0]);
    let es = top_edges(&b, 10.0);
    assert_eq!(es.len(), 4);
    assert_named(&b, &es, &[chamfer(&es, 5.01)], 5.0);
    // at the depth itself, the pyramid the top shrinks to (row `PF7618`, the pin's #34897)
    let built = run(&b, &[chamfer(&es, 5.0)]).unwrap();
    let want = chamfered(10.0, 10.0, 10.0, 5.0);
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
}

#[test]
fn chamfers_taking_a_square_top_build_at_the_named_size() {
    let b = block([10.0, 10.0, 10.0]);
    let es = top_edges(&b, 10.0);
    let fit = assert_named(&b, &es, &[chamfer(&es, 5.01)], 5.0);
    let built = run(&b, &[chamfer(&es, fit)]).unwrap();
    let want = chamfered(10.0, 10.0, 10.0, fit);
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
}

#[test]
fn chamfers_taking_a_rectangular_top_name_its_depth_and_build_there() {
    let b = block([10.0, 6.0, 10.0]);
    let es = top_edges(&b, 10.0);
    let fit = assert_named(&b, &es, &[chamfer(&es, 3.5)], 3.0);
    let built = run(&b, &[chamfer(&es, fit)]).unwrap();
    let want = chamfered(10.0, 6.0, 10.0, fit);
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
}

#[test]
fn rounds_taking_a_top_name_its_depth_and_build_there() {
    let cube = block([10.0, 10.0, 10.0]);
    let es = top_edges(&cube, 10.0);
    for r in [5.5, 7.0] {
        let fit = assert_named(&cube, &es, &[round(&es, r)], 5.0);
        run(&cube, &[round(&es, fit)]).unwrap();
    }
    let slab = block([10.0, 6.0, 20.0]);
    let es = top_edges(&slab, 20.0);
    let fit = assert_named(&slab, &es, &[round(&es, 3.5)], 3.0);
    run(&slab, &[round(&es, fit)]).unwrap();
}

#[test]
fn sizes_short_of_the_top_s_depth_build() {
    let cube = block([10.0, 10.0, 10.0]);
    let es = top_edges(&cube, 10.0);
    let built = run(&cube, &[chamfer(&es, 4.9)]).unwrap();
    let want = chamfered(10.0, 10.0, 10.0, 4.9);
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
    run(&cube, &[round(&es, 4.0)]).unwrap();
    let b = block([10.0, 6.0, 10.0]);
    let es = top_edges(&b, 10.0);
    let built = run(&b, &[chamfer(&es, 2.9)]).unwrap();
    let want = chamfered(10.0, 6.0, 10.0, 2.9);
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
}

/// The three edges at the corner `(w, d, h)` of a `w` x `d` x `h` block.
fn corner_edges(b: &Brep, [w, d, h]: [f64; 3]) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            [(p.x - w).abs(), (p.y - d).abs(), (p.z - h).abs()]
                .iter()
                .filter(|c| **c < 1e-9)
                .count()
                == 2
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// What rounds of `r` on the three edges at a block's corner, of lengths `lengths`, take
/// off: each edge's fillet section `(1 - pi/4) r^2` along the length past the corner's cell,
/// and the cell `r^3` less the ball's octant.
fn corner_rounded_off(lengths: [f64; 3], r: f64) -> f64 {
    use std::f64::consts::PI;
    let along: f64 = lengths.iter().map(|l| l - r).sum();
    (1.0 - PI / 4.0) * r * r * along + r * r * r * (1.0 - PI / 6.0)
}

#[test]
fn rounds_whose_corner_takes_their_edges_fit_at_the_edge_length() {
    // the fork's capi `scenario_cube_corner_rounds_as_wide_as_faces_refused`: a 20 cube's
    // corner takes `r <u, e> = r` of each edge, so the fit is 20. At 20 itself the rounds are an
    // eighth of the ball, which the fork refuses (row `PF8803`): 20 is named, not a step under
    let cube = block([20.0, 20.0, 20.0]);
    let es = corner_edges(&cube, [20.0; 3]);
    assert_eq!(es.len(), 3);
    for r in [20.1, 25.0] {
        let fit = fits(&es, &run(&cube, &[round(&es, r)]).unwrap_err());
        assert!((fit - 20.0).abs() <= 1e-9, "{r}: {fit}");
    }
    for r in [20.0, 19.99] {
        let built = run(&cube, &[round(&es, r)]).unwrap();
        let want = 8000.0 - corner_rounded_off([20.0; 3], r);
        assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
    }
}

/// A 20 x 20 x 5 plate's corner rounded at its three edges: at 5, the thickness, the
/// corner's ball takes the 5 upright whole and the pin since #34256 (row `PF5591`) builds it in
/// two passes, the upright first and the top pair with the arc it left second, an eighth of a
/// sphere; to the edges' fillet sections and the ball's octant. Past it (6) it builds too (row
/// `PF5630`): the top rounds and the octant run on past the floor and are cut there, to the
/// closed form [`past_floor`] and the pin's `1689.547200849233` (probe at pin `ca90a33b45`).
#[test]
fn a_short_upright_its_corner_takes_builds_in_two_passes() {
    let plate = block([20.0, 20.0, 5.0]);
    let es = corner_edges(&plate, [20.0, 20.0, 5.0]);
    assert_eq!(es.len(), 3);
    let five = run(&plate, &[round(&es, 5.0)]).unwrap();
    let want = 2000.0 - corner_rounded_off([20.0, 20.0, 5.0], 5.0);
    assert!(
        (vol(&five) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&five)
    );
    let six = run(&plate, &[round(&es, 6.0)]).unwrap();
    let want = past_floor(20.0, 5.0, 6.0);
    assert!(
        (want - 1_689.547_200_849_233).abs() <= 1e-12 * want,
        "{want}"
    );
    assert!((vol(&six) - want).abs() <= 1e-9 * want, "{}", vol(&six));
    run(&plate, &[round(&es, 4.0)]).unwrap();
}

/// The volume an `l x l x h` plate keeps with the three edges at a top corner rounded `r > h`
/// (the pin test `issue_34105_three_edges_at_thin_block_corner_round_past_thickness`'s form):
/// the top rounds' sections and the ball's octant cut at the floor, `a = r - h` below it,
/// integrated over the height.
fn past_floor(l: f64, h: f64, r: f64) -> f64 {
    use std::f64::consts::PI;
    let a = r - h;
    let int_r =
        0.5 * (r * r * (PI / 2.0 - scx_num::fmath::asin(a / r)) - a * (r * r - a * a).sqrt());
    let int_r2 = r * r * h - (r * r * r - a * a * a) / 3.0;
    h * (l - r) * (l - r) + 2.0 * (l - r) * int_r + (PI / 4.0) * int_r2
}

#[test]
fn a_round_taking_a_can_top_names_its_radius_and_builds_a_dome_there() {
    // the pin's `circle_top_fit` (5e8c9c1): the ball touching the top at its centre has the
    // can's radius. scx names it closed (the wall's curvature, `TooTight`): at 5 the top is
    // the dome's pole, the can of height 15 and a half ball, 3 faces
    use scx_blend::{PlanError, TraceError};
    use scx_num::vector3d::{Point3, Vec3};
    use std::f64::consts::PI;
    let doc = Document::default();
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let can = made::cylinder(&axis, mm(5.0), mm(20.0), &doc).unwrap().body;
    let rim = top_edges(&can, 20.0);
    assert_eq!(rim.len(), 1);
    let err = run(&can, &[round(&rim, 5.5)]).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause: TraceError::TooTight { fits, .. },
        ..
    }) = err
    else {
        panic!("{err}");
    };
    assert!((fits - 5.0).abs() <= 1e-9, "{fits}");
    let built = run(&can, &[round(&rim, fits)]).unwrap();
    assert_eq!(built.faces().count(), 3);
    let want = PI * 25.0 * 15.0 + 2.0 / 3.0 * PI * 125.0;
    assert!((vol(&built) - want).abs() <= 1e-9 * want, "{}", vol(&built));
}
