// Written for solidcorex. Apache-2.0.
//! A flat weld's face stays clear of the round faces it welds, or is refused by name (rows
//! PF9344 and PF9346). A plate stands along a rod, or inside a bore, its side through the
//! axis; every volume is its section's closed form times the joint's length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_weld::{
    BeadEnd, BeadError, BeadJoint, BeadRefusal, BeadRun, BeadsError, Crown, Joint, Legs,
    OutsideCorner, Weld, beads_with, joints_between,
};

/// The plate's length along the rod.
const LONG: f64 = 30.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The section's plane at `x`: its axes are `y` and `z`.
fn across(x: f64) -> Frame {
    Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap()
}

fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, x: f64, length: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, mm(length));
    extrude(&region, &across(x), span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn circle(radius: f64, sense: Sense) -> Vec<Segment> {
    vec![Segment::Circle {
        centre: Point2::new(0.0, 0.0),
        radius,
        seam: UnitVec2::X,
        sense,
    }]
}

/// A plate 2 thick, `y` from -2 to 0 and `z` from `z0` to `z1`.
fn plate(z0: f64, z1: f64) -> Brep {
    let p = [[-2.0, z0], [0.0, z0], [0.0, z1], [-2.0, z1]].map(|[y, z]| Point2::new(y, z));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    prism(sides, Vec::new(), 5.0, LONG)
}

fn combined(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).unwrap().body
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// A rod of radius `r` and the plate standing on its top.
fn rod(r: f64) -> [Brep; 2] {
    [
        prism(circle(r, Sense::Forward), Vec::new(), 0.0, 40.0),
        plate(0.0, r + 40.0),
    ]
}

/// The joint at the plate's side over `z = at`, on the two joined, legs `seat` on the round
/// face and `wall` up the plate.
fn joint(body: &Brep, at: f64, [seat, wall]: [f64; 2]) -> BeadJoint {
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - at).abs() < 1e-6 && p.y.abs() < 1e-6 && (p.x - 20.0).abs() < 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let side = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .find(|f| f.uses().any(|u| u.edge().id() == edge))
        .unwrap()
        .id();
    BeadJoint::Edge {
        part: 0,
        joint: Joint {
            edge,
            legs: Legs::Distances([mm(wall), mm(seat)]),
            along: Some(side),
            across: None,
        },
    }
}

fn weld(parts: &[&Brep], joints: &[BeadJoint], proofs: Proofs) -> Result<Vec<Weld>, BeadsError> {
    weld_over(parts, joints, &BeadRun::whole(), proofs)
}

fn weld_over(
    parts: &[&Brep],
    joints: &[BeadJoint],
    run: &BeadRun,
    proofs: Proofs,
) -> Result<Vec<Weld>, BeadsError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    beads_with(
        parts,
        joints,
        Crown::Flat,
        run,
        OutsideCorner::Wrap,
        &mut cx,
    )
}

fn built(got: Result<Vec<Weld>, BeadsError>) -> f64 {
    let welds = got.unwrap_or_else(|e| panic!("{e}"));
    welds.iter().map(|w| volume(w.body())).sum()
}

/// The leg named by the refusal of a flat face that cuts a round one.
fn refused(got: &Result<Vec<Weld>, BeadsError>) -> f64 {
    let Err(BeadsError::Joints(failed)) = got else {
        panic!("{got:?}")
    };
    let BeadError::Refused(why @ BeadRefusal::ChordCutsFace { face, cuts, .. }) = &failed[0].error
    else {
        panic!("{failed:?}")
    };
    assert_eq!(face, cuts);
    why.largest_leg(Length::ZERO).unwrap().mm()
}

/// The turn of a rod or a bore of radius `r` between the root and the toe `seat` from it.
fn turn(r: f64, seat: f64) -> f64 {
    2.0 * fmath::asin(0.5 * seat / r)
}

/// The weld's volume beside a rod of radius `r` (`bulge` -1) or in a bore (1): the triangle
/// of the root and the toes, less or with the round's segment under the seat leg.
fn section(r: f64, [seat, wall]: [f64; 2], bulge: f64) -> f64 {
    let t = turn(r, seat);
    let triangle = 0.5 * seat * wall * fmath::cos(0.5 * t);
    (triangle + bulge * 0.5 * r * r * (t - fmath::sin(t))) * LONG
}

/// The wall leg at which the straight face touches the rod at its toe: the tangent there
/// meets the plate's side `r / cos t` from the axis.
fn touching(r: f64, seat: f64) -> f64 {
    r / fmath::cos(turn(r, seat)) - r
}

/// The straight face of a flat weld beside a rod passes through the rod where the wall leg is
/// short. It is refused, naming the seat leg that clears, and the weld at that leg builds;
/// before, a body crossing itself came back, its volume the part outside the rod less the
/// part inside. As one part and as two, in both modes.
#[test]
fn a_flat_face_that_would_cut_the_rod_is_refused_naming_a_leg_that_builds() {
    for (r, legs) in [(12.0, [6.0, 1.0]), (6.0, [4.0, 1.2]), (3.0, [4.0, 4.0])] {
        let [round, slab] = rod(r);
        let one = combined(&round, &slab, BooleanOp::Union);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let fit = refused(&weld(&[&one], &[joint(&one, r, legs)], proofs));
            let [_, wall] = legs;
            // at the limit from below
            assert!(touching(r, fit) < wall, "{r} {legs:?}: {fit}");
            assert!(touching(r, fit * 1.001) > wall, "{r} {legs:?}: {fit}");
            let at = [fit, wall];
            let got = built(weld(&[&one], &[joint(&one, r, at)], proofs));
            let want = section(r, at, -1.0);
            assert!((got - want).abs() < 1e-6 * want, "{r} {at:?}: {got} {want}");
        }
    }
    let [round, slab] = rod(12.0);
    let web = combined(&slab, &round, BooleanOp::Subtract);
    let side = web
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().y.abs() > 0.99 && p.frame().origin().y.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let doc = Document::default();
    let joints: Vec<BeadJoint> = round
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .flat_map(|f| {
            let faces = [side, f.id()];
            let found = joints_between([&web, &round], faces, &PlainCx::new().cx(&doc)).unwrap();
            found.into_iter().map(move |j| BeadJoint::Faces {
                parts: [0, 1],
                faces,
                legs: Legs::Distances([mm(1.0), mm(6.0)]),
                curve: j.curve,
                interval: j.interval,
            })
        })
        .collect();
    let fit = refused(&weld(&[&web, &round], &joints, Proofs::Sample));
    assert!(touching(12.0, fit) < 1.0 && touching(12.0, fit * 1.001) > 1.0);
}

/// Where the straight face touches the rod the weld builds, legs of the rod's own radius
/// among them; just short of it it is refused. So too with the rod's side written as NURBS.
#[test]
fn the_limit_is_where_the_flat_face_touches_the_rod() {
    let (r, seat) = (12.0, 6.0);
    assert!((touching(r, r) - r).abs() < 1e-12);
    let [round, slab] = rod(r);
    let one = combined(&round, &slab, BooleanOp::Union);
    let need = touching(r, seat);
    assert!((need - 12.0 / 7.0).abs() < 1e-12);
    for body in [&one, &as_nurbs(&one)] {
        for legs in [[seat, need], [seat, need * 1.0001], [r, r]] {
            let got = built(weld(&[body], &[joint(body, r, legs)], Proofs::Prove));
            let want = section(r, legs, -1.0);
            assert!((got - want).abs() < 1e-6 * want, "{legs:?}: {got} {want}");
        }
        // (by a thousandth it dips under the resolution)
        let legs = [seat, need * 0.99];
        refused(&weld(&[body], &[joint(body, r, legs)], Proofs::Prove));
    }
}

/// `body` with each round face written as its NURBS image.
fn as_nurbs(body: &Brep) -> Brep {
    let doc = Document::default();
    let mut draft = body.clone().into_draft();
    let round = |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_));
    for f in body.faces().filter(round) {
        let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    for f in body.faces().filter(round) {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// A seat leg near the rod's radius, the wall leg clear: refused before as not certified, a
/// step of the chain from the root to the toe spanning too much of the rod's turn. The pin
/// builds both.
#[test]
fn a_seat_leg_near_the_rods_radius_is_built() {
    for (r, legs) in [(3.0, [2.9, 2.9]), (10.0, [8.0, 4.8])] {
        let [round, slab] = rod(r);
        let one = combined(&round, &slab, BooleanOp::Union);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = built(weld(&[&one], &[joint(&one, r, legs)], proofs));
            let want = section(r, legs, -1.0);
            assert!((got - want).abs() < 1e-6 * want, "{legs:?}: {got} {want}");
        }
    }
}

/// In a bore the straight face runs through the open middle, whatever the legs: it is built
/// with the round's segment behind the seat leg.
#[test]
fn a_flat_weld_in_a_bore_is_built_at_uneven_legs() {
    let r = 10.0;
    let holes = vec![circle(r, Sense::Reversed)];
    let tube = prism(circle(13.0, Sense::Forward), holes, 0.0, 40.0);
    let one = combined(&tube, &plate(-11.0, 2.0), BooleanOp::Union);
    for legs in [[6.0, 1.0], [2.0, 8.0]] {
        let got = built(weld(&[&one], &[joint(&one, -r, legs)], Proofs::Prove));
        let want = section(r, legs, 1.0);
        assert!((got - want).abs() < 1e-6 * want, "{legs:?}: {got} {want}");
    }
}

/// The section square to a cone's line where its radius square to the surface is `big`: the
/// cone falls `(big - sqrt(big² - (1 - k²) x²)) / (1 - k²)` below the line at `x` across, `k`
/// the cone's slope.
fn fall(big: f64, k: f64, x: f64) -> [f64; 2] {
    let (m, root) = (1.0 - k * k, (big * big - (1.0 - k * k) * x * x).sqrt());
    [(big - root) / m, x / root]
}

/// The toe `seat` from the line on that section: across, below, and the slope there.
fn cone_toe(big: f64, k: f64, seat: f64) -> [f64; 3] {
    let down = ((big * big + k * k * seat * seat).sqrt() - big) / (k * k);
    let x = (seat * seat - down * down).sqrt();
    let [at, slope] = fall(big, k, x);
    assert!((at - down).abs() < 1e-9);
    [x, down, slope]
}

/// A plate along a cone, its side through the axis, the cone narrowing upwards and widening:
/// the straight face is refused where it would pass through the cone at its thin end, and
/// builds at the leg named and just over the limit, at its section's integral.
#[test]
fn a_flat_weld_along_a_cone_clears_it_or_is_refused_both_ways_up() {
    let (tall, seat) = (30.0, 5.0);
    for (r0, r1) in [(10.0, 6.0), (6.0, 10.0)] {
        let doc = Document::default();
        let upright = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let radii = [mm(r0), mm(r1)];
        let round = scx_make::cone(&upright, radii, mm(tall), &mut PlainCx::new().cx(&doc));
        // x 1 to 30, z 5 to 25, y 0 to 1
        let p = [[1.0, 5.0], [30.0, 5.0], [30.0, 25.0], [1.0, 25.0]];
        let p = p.map(|[x, z]| Point2::new(x, z));
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        let slab = {
            let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
            let along = Frame::new(
                Point3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::X,
            );
            let span = Span::new(Length::ZERO, mm(1.0));
            extrude(&region, &along.unwrap(), span, &mut PlainCx::new().cx(&doc)).unwrap()
        };
        let one = combined(&round.unwrap().body, &slab.body, BooleanOp::Union);
        let edge = one.edges().find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.y.abs() < 1e-6 && p.x > 0.0 && p.x < 11.0 && (p.z - 15.0).abs() < 1.0
            }
            EdgeShape::Collapsed => false,
        });
        let edge = edge.unwrap().id();
        let side = one
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .find(|f| f.uses().any(|u| u.edge().id() == edge));
        let side = side.unwrap().id();
        let k = (r1 - r0) / tall;
        let lean = (1.0 + k * k).sqrt();
        // the middle half of the joint: z from 10 to 20
        let run = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
        let big = |z: f64| (r0 + k * z) * lean;
        let go = |[on, up]: [f64; 2]| {
            let joint = BeadJoint::Edge {
                part: 0,
                joint: Joint {
                    edge,
                    legs: Legs::Distances([mm(up), mm(on)]),
                    along: Some(side),
                    across: None,
                },
            };
            weld_over(&[&one], &[joint], &run, Proofs::Prove)
        };
        // the wall leg whose straight face touches at the toe, where the cone is thinnest
        let need = |on: f64| {
            let [x, down, slope] = cone_toe(big(10.0).min(big(20.0)), k, on);
            x * slope - down
        };
        // the section by Simpson's rule, and the lengths by it again
        let simpson = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
            let h = (b - a) / 200.0;
            let weight = |i: u32| {
                if i.is_multiple_of(200) {
                    1.0
                } else {
                    2.0 + 2.0 * f64::from(i % 2)
                }
            };
            (0..=200)
                .map(|i| weight(i) * f(a + h * f64::from(i)))
                .sum::<f64>()
                * h
                / 3.0
        };
        let want = |[on, up]: [f64; 2]| {
            let area = |z: f64| {
                let [x, down, _] = cone_toe(big(z), k, on);
                // the face's line over the cone, across to the toe
                0.5 * x * (up - down) + simpson(0.0, x, &|x| fall(big(z), k, x)[0])
            };
            simpson(10.0, 20.0, &area) * lean
        };
        let up = 0.9 * need(seat);
        let fit = refused(&go([seat, up]));
        assert!(need(fit) < up && need(fit * 1.001) > up, "{r0} {r1}: {fit}");
        for legs in [[fit, up], [seat, 1.001 * need(seat)], [seat, seat]] {
            let (got, want) = (built(go(legs)), want(legs));
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{r0} {r1} {legs:?}: {got} {want}"
            );
        }
    }
}
