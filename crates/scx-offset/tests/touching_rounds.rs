// Written for solidcorex. Apache-2.0.
//! Row `PF8722`: a prism whose outline runs from a round of radius 6 into one of radius 1 that
//! touches it from inside, the small round's centre a rounding (or a little more) off the place
//! where the two are tangent. Hollowed with no face open, and with every face moved out, it is
//! the prism of the outline with both radii changed by the wall, and the line between the two
//! rounds states how far it stands off them.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const HIGH: f64 = 10.0;

/// The prism, the small round's centre `off` past the place of tangency, away from the large
/// one's. An arc's wall has its seam where the arc starts, going round to the left: on the
/// touching line that is the large round's here, and the small one's in the outline's image
/// (`mirrored`).
fn prism(off: f64, mirrored: bool, cx: &mut Cx<'_>) -> Brep {
    let p = Point2::new;
    let far = 5.0 + off;
    let small = p(0.6 * far, 0.8 * far);
    let side = small.x + 1.0;
    let (from, meet, to) = (p(side, small.y), p(3.6, 4.8), p(0.0, 6.0));
    let foot = p(side, 0.0);
    let mid = p(0.0, 0.0);
    let outline = if mirrored {
        let m = |q: Point2| p(-q.x, q.y);
        vec![
            Segment::line(m(foot), mid),
            Segment::line(mid, to),
            Segment::arc(mid, to, m(meet), Sense::Forward),
            Segment::arc(m(small), m(meet), m(from), Sense::Forward),
            Segment::line(m(from), m(foot)),
        ]
    } else {
        vec![
            Segment::line(mid, foot),
            Segment::line(foot, from),
            Segment::arc(small, from, meet, Sense::Forward),
            Segment::arc(mid, meet, to, Sense::Forward),
            Segment::line(to, mid),
        ]
    };
    let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(HIGH));
    scx_make::extrude(&region, &frame, span, cx).unwrap().body
}

/// The prism's volume with every face moved in by `t`: the area under the two arcs, less the
/// strip under the moved foot, by the height left.
fn moved_in(t: f64) -> f64 {
    // the area under a circle of radius `r` about the origin, up to `x`
    let under =
        |r: f64, x: f64| 0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * fmath::asin(x / r));
    let (large, small) = (6.0 - t, 1.0 - t);
    let meet = 0.6 * large;
    let area = under(large, meet) - under(large, t) + 4.0 * (4.0 - t - meet) + under(small, small)
        - under(small, 0.6 * small)
        - t * (4.0 - 2.0 * t);
    area * (HIGH - 2.0 * t)
}

fn sound(b: &Brep, what: &str, cx: &mut Cx<'_>) -> f64 {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The one line between two rounds of `b` that `from` does not hold states at least its
/// distance from either's wall.
fn the_new_line_states_its_distance(b: &Brep, from: &Brep, what: &str) {
    let mut lines = 0;
    for e in b.edges() {
        if from.edge(e.id()).is_some_and(|o| o.shape() == e.shape()) {
            continue;
        }
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = e.shape()
        else {
            continue;
        };
        let walls: Vec<_> = e
            .fins()
            .filter_map(|n| match b.face(n.face)?.surface() {
                Surface::Cylinder(c) => Some(*c),
                _ => None,
            })
            .collect();
        if walls.len() != 2 {
            continue;
        }
        lines += 1;
        let q = curve.point(interval.mid());
        let off = walls
            .iter()
            .map(|c| {
                let d = q - c.frame().origin();
                (fmath::hypot(d.x, d.y) - c.radius().mm()).abs()
            })
            .fold(0.0, f64::max);
        let says = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        // eight units of the outline's size, 6: the reading's own rounding
        assert!(
            off <= says + 6.0 * 8.0 * f64::EPSILON,
            "{what}: {off:e} {says:e}"
        );
    }
    assert_eq!(lines, 1, "{what}");
}

#[test]
fn two_rounds_that_touch_to_a_rounding_move_together() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let offs = [0.0, 5e-13, -5e-13, 1e-7, -1e-7];
        for (off, mirrored) in offs.iter().flat_map(|&o| [(o, false), (o, true)]) {
            let b = prism(off, mirrored, &mut cx);
            // the moved centre sweeps the small round, at most 2 long, over the height
            let within = 1e-8 + 4.0 * HIGH * off.abs();
            for t in [0.1, 0.4] {
                let what = format!("{proofs:?} {off:e} {mirrored} wall {t}");
                let made = scx_offset::shell(&b, &[], Length::from_mm(-t), Join::Extend, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let v = sound(&made, &what, &mut cx);
                let truth = moved_in(0.0) - moved_in(t);
                assert!((v - truth).abs() < within, "{what}: {v} {truth}");
                assert_eq!(made.faces().count(), 14, "{what}");
                the_new_line_states_its_distance(&made, &b, &what);
            }
            let what = format!("{proofs:?} {off:e} {mirrored} out");
            let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(0.2))).collect();
            let made = scx_offset::offset_faces(&b, &asks, Join::Extend, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let (v, truth) = (sound(&made, &what, &mut cx), moved_in(-0.2));
            assert!((v - truth).abs() < within, "{what}: {v} {truth}");
            the_new_line_states_its_distance(&made, &b, &what);
        }
    }
}

/// Two upright rounds of radius 6 and 1, the large one's axis at world x = 2^23, where one step
/// of a coordinate is 2^-29. They touch exactly at spacing 5. The small one moved out by that
/// step leaves the touch midway between two numbers, so a line stored on either stands a whole
/// step off one wall, twice what the gap alone would give.
#[test]
fn a_line_far_from_the_origin_states_the_step_it_is_rounded_by() {
    let (far, step) = (8_388_608.0, 1.0 / 536_870_912.0);
    let p = Point2::new;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for turned in [false, true] {
            let what = format!("{proofs:?} {turned}");
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // the outline as it is, or its image in x = 0 turned half round, which runs the
            // two arcs the other way: the walls' order on the line changes
            let k = if turned { -1.0 } else { 1.0 };
            let q = |x: f64, y: f64| p(k * x, y);
            let mut outline = vec![
                Segment::line(q(0.0, 6.0), q(0.0, -1.0)),
                Segment::line(q(0.0, -1.0), q(5.0, -1.0)),
                Segment::arc(q(5.0, 0.0), q(5.0, -1.0), q(6.0, 0.0), Sense::Forward),
                Segment::arc(q(0.0, 0.0), q(6.0, 0.0), q(0.0, 6.0), Sense::Forward),
            ];
            if turned {
                outline = vec![
                    Segment::arc(q(0.0, 0.0), q(0.0, 6.0), q(6.0, 0.0), Sense::Forward),
                    Segment::arc(q(5.0, 0.0), q(6.0, 0.0), q(5.0, -1.0), Sense::Forward),
                    Segment::line(q(5.0, -1.0), q(0.0, -1.0)),
                    Segment::line(q(0.0, -1.0), q(0.0, 6.0)),
                ];
            }
            let region = Region::new(outline, vec![], doc.resolution()).unwrap();
            let at = Point3::new(far, 0.0, 0.0);
            let frame = Frame::new(at, Vec3::Z, Vec3::X * k).unwrap();
            let span = scx_make::Span::new(Length::ZERO, Length::from_mm(HIGH));
            let b = scx_make::extrude(&region, &frame, span, &mut cx)
                .unwrap()
                .body;
            let (face, wall) = b
                .faces()
                .find_map(|f| match f.surface() {
                    Surface::Cylinder(c) if c.radius().mm() < 3.0 => Some((f.id(), *c)),
                    _ => None,
                })
                .unwrap();
            assert_eq!(wall.frame().origin().x, far + 5.0, "{what}");
            let o = wall.frame().origin();
            let (z, x) = (wall.frame().z().as_vec(), wall.frame().x().as_vec());
            let moved = Frame::new(Point3::new(o.x + step, o.y, o.z), z, x).unwrap();
            let moved = scx_surface::Cylinder::new(moved, wall.radius(), wall.sense()).unwrap();
            let made = scx_local::replace_faces(&b, &[(face, moved.into())], &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let line = made
                .edges()
                .find(|e| {
                    let rounds = e.fins().filter(|n| {
                        matches!(made.face(n.face).unwrap().surface(), Surface::Cylinder(_))
                    });
                    rounds.count() == 2
                })
                .unwrap();
            // x less a centre, less a radius: exact in this range
            let x = line.start().point().x;
            let EdgeShape::Curve { curve, interval } = line.shape() else {
                panic!("{what}: no curve");
            };
            assert!((curve.point(interval.min()).x - x).abs() <= step, "{what}");
            let x = curve.point(interval.min()).x;
            let off = (x - far - 6.0)
                .abs()
                .max((x - (far + 5.0 + step) - 1.0).abs());
            assert_eq!(off, step, "{what}");
            let says = line.accuracy().map_or(0.0, |r| r.acc.length().mm());
            assert!(says >= off, "{what}: {off:e} off, says {says:e}");
        }
    }
}
