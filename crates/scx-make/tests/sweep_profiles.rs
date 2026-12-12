// Written for solidcorex. Apache-2.0.
//! Profiles `extrude` and `sweep` take in unusual forms (TP-make-b), judged against closed
//! forms: a circle drawn in two halves, and a plate whose triangular hole shares a vertex
//! with its outline (the pin's `arcs_on_one_circle_sweep_one_wall` and
//! `wr591_on_sweep_is_the_plate_less_the_hole`). The pin took a soup of lines and ordered
//! them into loops; here the loops are given, so what is ported is the geometry: the
//! volume and area of the solid, whichever way each loop is drawn and whichever vertex
//! it starts at.
//!
//! Each wall is the segment's own (`ExtrudeFaces::walls[loop][segment]`): a circle in two
//! halves has two walls on one cylinder, where the pin joined them into one. The solid is
//! the same.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Piece, Refusal, Span, extrude, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};
use scx_record::{Limits, decode, encode};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got} vs {want}"
    );
}

/// A circle of radius `r` about the origin in two half arcs, the first from `(r, 0)`.
fn two_halves(r: f64) -> Vec<Segment> {
    vec![
        Segment::arc(p(0.0, 0.0), p(r, 0.0), p(-r, 0.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(-r, 0.0), p(r, 0.0), Sense::Forward),
    ]
}

/// A circle in two halves, extruded and swept along a line, is the cylinder: volume `pi r^2
/// h`, area `2 pi r h + 2 pi r^2`, a wall on each half and both on one cylinder.
#[test]
fn a_circle_in_two_halves_extrudes_to_the_cylinder() {
    let (r, h) = (5.0, 10.0);
    let region = Region::new(two_halves(r), vec![], doc().resolution()).unwrap();
    let want = [PI * r * r * h, 2.0 * PI * r * h + 2.0 * PI * r * r];

    let m = extrude(
        &region,
        &plain(),
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls[0].len(), 2);
    assert_eq!(m.body.faces().len(), 4);
    let cylinders: Vec<_> = m.faces.walls[0]
        .iter()
        .map(|&f| match m.body.face(f).unwrap().surface() {
            Surface::Cylinder(c) => *c,
            other => panic!("{other:?}"),
        })
        .collect();
    // One cylinder: the same radius, axis and place (each half's frame turns its x axis to
    // its own start).
    let (a, b) = (cylinders[0].frame(), cylinders[1].frame());
    assert_eq!(cylinders[0].radius(), cylinders[1].radius());
    assert_eq!((a.origin(), *a.z()), (b.origin(), *b.z()));
    let got = measure(&m.body);
    assert_near(got.volume, want[0], "extrusion volume");
    assert_near(got.area, want[1], "extrusion area");

    let path = scx_make::Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, h),
        }],
        doc().resolution(),
    )
    .unwrap();
    let swept = sweep(
        &region,
        &plain(),
        &path,
        &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_valid(&swept.body);
    let got = measure(&swept.body);
    assert_near(got.volume, want[0], "sweep volume");
    assert_near(got.area, want[1], "sweep area");
}

const OUTLINE: [[f64; 2]; 5] = [[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0], [0.0, 3.0]];
const HOLE: [[f64; 2]; 3] = [[0.0, 3.0], [2.0, 3.5], [2.0, 2.5]];

/// The closed polygon through `points`, started at `start` and run backwards if `reversed`.
fn polygon(points: &[[f64; 2]], start: usize, reversed: bool) -> Vec<Segment> {
    let n = points.len();
    let mut idx: Vec<usize> = (0..n).map(|i| (start + i) % n).collect();
    if reversed {
        idx.reverse();
    }
    (0..n)
        .map(|i| {
            let (a, b) = (points[idx[i]], points[idx[(i + 1) % n]]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

/// A 10 by 6 plate whose triangular hole's corner is at the outline's vertex `(0, 3)` (the
/// pin's WR-591 plate, which `create_linear_sweep` joined into one loop) is not a region:
/// `Region::new` takes loops that are apart (research 72 section 14.6, PL1), and says which
/// two segments touch, whichever way each loop runs and wherever it starts. The solid the pin
/// built, the plate less the hole (volume 118), is not one of this crate's profiles. A caller
/// who wants it draws the hole a resolution inside the plate, which this test also builds.
#[test]
fn a_hole_touching_the_outline_at_a_vertex_is_refused_as_touching() {
    for (reverse_outline, reverse_hole) in [(false, false), (true, false), (false, true)] {
        for so in 0..OUTLINE.len() {
            for sh in 0..HOLE.len() {
                let got = Region::new(
                    polygon(&OUTLINE, so, reverse_outline),
                    vec![polygon(&HOLE, sh, reverse_hole)],
                    doc().resolution(),
                );
                assert!(
                    matches!(got, Err(PlanarError::Touching { .. })),
                    "outline {so} {reverse_outline}, hole {sh} {reverse_hole}: {got:?}"
                );
            }
        }
    }
    // Moved off the outline by 0.01 (far above the resolution): apart, so a plate with a
    // hole, volume `(60 - 1) 2` (the triangle's area is 1), extruded 2.
    let moved: Vec<[f64; 2]> = HOLE.iter().map(|q| [q[0] + 0.01, q[1]]).collect();
    let region = Region::new(
        polygon(&OUTLINE, 0, false),
        vec![polygon(&moved, 0, false)],
        doc().resolution(),
    )
    .unwrap();
    let m = extrude(
        &region,
        &plain(),
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_valid(&m.body);
    assert_near(measure(&m.body).volume, 118.0, "volume");
}

fn line_piece(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// A bend of radius `rho` (a quarter turn about `+y`, from the origin heading `+z`) decides a
/// profile reaches its axis at the reach and not at the profile's turn: a square of half-side
/// 1 turned by any angle about its centre reaches `|cos| + |sin|` toward the axis (centre
/// `rho` along `+x`), so with a corner after the bend a profile a little under that reach is
/// refused `TightArc` and one a little over is not. Without the corner both build: a half
/// turn in two quarter bends and one quarter bend alone a little under the reach are cut
/// along the axis and swept by their sides (PF3238, PF3254). The pin's `bend_clearance_*` and
/// `round_section_clearance_is_independent_of_section_rotation`.
#[test]
fn a_bend_refuses_a_profile_that_reaches_its_axis_whatever_its_turn() {
    // the quarter bend, then the next quarter about the same axis (`Next::Half`) or a line
    // at a corner (`Next::Corner`)
    #[derive(Clone, Copy, PartialEq)]
    enum Next {
        None,
        Half,
        Corner,
    }
    let turned = |theta: f64| -> Vec<Segment> {
        let (c, s) = (theta.cos(), theta.sin());
        let q = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .map(|(x, y)| p(c * x - s * y, s * x + c * y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    };
    let bend = |rho: f64, next: Next| {
        let axis = Vec3::new(0.0, 1.0, 0.0).normalized().unwrap();
        let mut pieces = vec![Piece::Arc {
            centre: Point3::new(rho, 0.0, 0.0),
            axis,
            start: Point3::ORIGIN,
            angle: core::f64::consts::FRAC_PI_2,
        }];
        match next {
            Next::None => {}
            Next::Half => pieces.push(Piece::Arc {
                centre: Point3::new(rho, 0.0, 0.0),
                axis,
                start: Point3::new(rho, 0.0, rho),
                angle: core::f64::consts::FRAC_PI_2,
            }),
            Next::Corner => pieces.push(line_piece(
                Point3::new(rho, 0.0, rho),
                Point3::new(rho, 0.0, rho + 10.0),
            )),
        }
        scx_make::Path::new(&pieces, doc().resolution()).unwrap()
    };
    let run = |theta: f64, rho: f64, next: Next| {
        let profile = Region::new(turned(theta), vec![], doc().resolution()).unwrap();
        sweep(
            &profile,
            &plain(),
            &bend(rho, next),
            &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
    };
    for degrees in [0.0_f64, 15.0, 30.0, 45.0, 70.0, 90.0] {
        let theta = degrees.to_radians();
        let reach = theta.cos().abs() + theta.sin().abs();
        for next in [Next::Half, Next::None] {
            let over = run(theta, reach * 1.01, next);
            assert!(over.is_ok(), "{degrees} over: {over:?}");
            let under = run(theta, reach * 0.99, next);
            assert!(under.is_ok(), "{degrees} under: {under:?}");
        }
        let corner = run(theta, reach * 0.99, Next::Corner);
        assert!(
            matches!(corner, Err(MakeError::Refused(Refusal::TightArc { .. }))),
            "{degrees} under, corner: {corner:?}"
        );
        let corner = run(theta, reach * 1.01, Next::Corner);
        assert!(
            !matches!(corner, Err(MakeError::Refused(Refusal::TightArc { .. }))),
            "{degrees} over, corner: {corner:?}"
        );
    }
}

/// A path piece that is not finite is refused by name, as is one with no length.
#[test]
fn a_path_piece_that_is_not_finite_is_refused() {
    let o = Point3::ORIGIN;
    let up = Point3::new(0.0, 0.0, 5.0);
    for bad in [
        line_piece(o, Point3::new(0.0, 0.0, f64::NAN)),
        line_piece(Point3::new(f64::INFINITY, 0.0, 0.0), up),
        line_piece(up, up),
        Piece::Arc {
            centre: Point3::new(f64::NAN, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: o,
            angle: 1.0,
        },
        Piece::Arc {
            centre: Point3::new(5.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: o,
            angle: f64::NAN,
        },
    ] {
        assert!(
            scx_make::Path::new(&[bad], doc().resolution()).is_err(),
            "{bad:?}"
        );
    }
}

/// A small circle swept along a line far from the origin, along no axis, round trips through
/// the record: decoded and encoded again it is the same bytes, and the decoded body has the
/// swept volume (the pin's `a_swept_circle_s_record_opens_again`, where a cap plane written
/// with axes off square refused to open).
#[test]
fn a_swept_circle_far_from_the_origin_round_trips_through_its_record() {
    for r in [0.01_f64, 0.5, 5.0, 80.0] {
        for start in [
            [0.0, 0.0, 0.0],
            [1.0e3, -2.0e5, 3.0e4],
            [-7.5e5, 4.0e5, 1.0e6],
        ] {
            let d = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap();
            let o = Point3::new(start[0], start[1], start[2]);
            let frame = Frame::new(o, *d, Vec3::new(-3.0, 0.5, 1.0)).unwrap();
            let profile = Region::new(
                vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)],
                vec![],
                doc().resolution(),
            )
            .unwrap();
            let length = 7.0;
            let path =
                scx_make::Path::new(&[line_piece(o, o + *d * length)], doc().resolution()).unwrap();
            let what = format!("r {r} from {start:?}");
            let m = sweep(
                &profile,
                &frame,
                &path,
                &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let bytes = encode(&m.body).unwrap();
            let back = decode(&bytes, &doc(), Limits::default())
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(encode(&back).unwrap(), bytes, "{what}");
            assert_eq!(back.faces().len(), m.body.faces().len(), "{what}");
            let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(o);
            let v = mass(
                &back,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .volume;
            let want = PI * r * r * length;
            assert!((v - want).abs() <= 1e-8 * want, "{what}: {v} vs {want}");
        }
    }
}

/// A twisted, scaled square swept round a bend, then moved and patterned (PF1484): its
/// path-sweep faces are placed, the body still saves, and the record reads back to the same
/// bytes and the same volume, the placed faces kept, and passes the check.
#[test]
fn a_moved_and_patterned_path_sweep_body_round_trips_through_its_record() {
    use scx_make::{Orientation, PathFrame, Shape};
    use scx_num::math::Affine;
    use scx_surface::{Definition, Motion};
    let square: Vec<Segment> = {
        let q = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(x, y)| p(x, y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    };
    let profile = Region::new(square, vec![], doc().resolution()).unwrap();
    let path = scx_make::Path::new(
        &[Piece::Arc {
            centre: Point3::new(6.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: Point3::ORIGIN,
            angle: core::f64::consts::FRAC_PI_2,
        }],
        doc().resolution(),
    )
    .unwrap();
    let shape = Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.4,
        end_scale: 1.5,
    };
    let made = sweep(
        &profile,
        &plain(),
        &path,
        &PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let volume = |b: &Brep| {
        mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .volume
    };
    let want = volume(&made.body);
    let placed = |b: &Brep| {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Procedural(p) => match p.definition() {
                    Definition::Sweep(s) => {
                        matches!(s.motion(), Motion::Path(m) if *m.place() != Affine::IDENTITY)
                    }
                    _ => false,
                },
                _ => false,
            })
            .count()
    };
    assert_eq!(placed(&made.body), 0);
    let shift = Affine::translation(Vec3::new(10.0, -3.0, 7.5));
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.2), 0.7).unwrap();
    for (what, maps) in [
        ("moved", vec![shift]),
        ("moved then patterned", vec![shift, turn]),
    ] {
        let mut draft = made.body.edit();
        for a in &maps {
            draft.transform(a, &doc()).unwrap();
        }
        let (moved, _) = draft.finish(&doc()).unwrap();
        let n = placed(&moved);
        assert!(n > 0, "{what}: no placed path sweep face");
        let bytes = encode(&moved).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let back =
            decode(&bytes, &doc(), Limits::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(encode(&back).unwrap(), bytes, "{what}");
        assert_eq!(placed(&back), n, "{what}");
        assert_valid(&back);
        scx_check::contract(
            &back,
            &mut PlainCx::new().cx(&doc()),
            scx_check::Contacts::Refused,
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let v = volume(&back);
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} vs {want}");
    }
}
