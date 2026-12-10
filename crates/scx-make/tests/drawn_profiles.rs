// Written for solidcorex. Apache-2.0.
//! Extrusions of profiles as a sketch draws them, through `Region::drawn` (PF2595): the two
//! loop shapes the pin's profile takes and `Region::new` refuses. (a) A hook whose opening
//! touches the post, the opening's whole circle joined into the outer loop at the touch
//! (SolidCraft `a_hook_whose_opening_touches_the_post_extrudes_around_the_opening`, #16613):
//! the circle becomes a hole pinched at its seam, which the extrusion holds as a shared
//! vertex. (b) An SVG outline of two cubics each turning past a half turn (SolidCraft
//! `repeated_svg_cubic_outlines_keep_their_curves_and_extrude`, #15408): each cubic is halved
//! into parts proved under a half turn, and `extrude_joined` with `Drawn::joins` makes the
//! parts of one cubic its one wall again, as the pin's one face per cubic. Truths: the volumes
//! in closed form (two circles' lens; Green's theorem over the cubics, 1353/20), the full
//! check (one solid, no finding), the face counts.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_drawn, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Drawn, Region, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `drawn` extruded `h` along z, with its joins: the body, which must pass the full check as
/// one solid, its face count, and its volume.
fn extruded(drawn: &Drawn, h: f64) -> (Brep, usize, f64) {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let made = extrude_joined(
        drawn.region(),
        &drawn.joins(),
        &plain(),
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    measured(made.body)
}

/// `body`, which must pass the full check as one solid: it, its face count, and its volume.
fn measured(body: Brep) -> (Brep, usize, f64) {
    let doc = Document::default();
    let check = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.undecided.is_empty() && check.class == Class::Solid,
        "{check:?}"
    );
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let v = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let faces = body.faces().len();
    (body, faces, v.abs())
}

#[test]
fn a_hook_whose_opening_touches_the_post_extrudes_around_the_opening() {
    let (post, arc, opening, d): (f64, f64, f64, f64) = (34.0, 23.0, 11.0, 45.0);
    let lens = arc * arc * fmath::acos((d * d + arc * arc - post * post) / (2.0 * d * arc))
        + post * post * fmath::acos((d * d + post * post - arc * arc) / (2.0 * d * post))
        - 0.5 * ((-d + arc + post) * (d + arc - post) * (d - arc + post) * (d + arc + post)).sqrt();
    let want = 10.0 * (PI * arc * arc - lens - PI * opening * opening);
    let x = (d * d + post * post - arc * arc) / (2.0 * d);
    let y = (post * post - x * x).sqrt();
    let (o, c, touch) = (p(0.0, 0.0), p(d, 0.0), p(post, 0.0));
    let outer = vec![
        Segment::arc(c, p(x, -y), p(x, y), Sense::Forward),
        Segment::arc(o, p(x, y), touch, Sense::Reversed),
        Segment::circle_seamed_at(c, opening, touch, Sense::Reversed).unwrap(),
        Segment::arc(o, touch, p(x, -y), Sense::Reversed),
    ];
    let drawn = Region::drawn(outer, Vec::new(), Document::default().resolution()).unwrap();
    let (_, faces, v) = extruded(&drawn, 10.0);
    // the arc's, the post's two arcs' and the opening's walls, and the two caps
    assert_eq!(faces, 6);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

#[test]
fn svg_cubics_turning_past_a_half_turn_extrude_one_wall_each() {
    let outer = vec![
        Segment::cubic(p(0.0, 0.0), p(0.0, 5.0), p(12.0, 4.0), p(11.0, -1.0)),
        Segment::cubic(p(11.0, -1.0), p(10.0, -6.0), p(-1.0, -5.0), p(0.0, 0.0)),
    ];
    let drawn = Region::drawn(outer, Vec::new(), Document::default().resolution()).unwrap();
    assert!(drawn.region().outer().segments().len() > 2);
    let (_, faces, v) = extruded(&drawn, 2.0);
    // one wall per cubic, as the pin's, and the two caps
    assert_eq!(faces, 4);
    assert!(rel(v, 1353.0 / 20.0 * 2.0) < 1e-9, "{v}");
}

/// The square (0, 0) to (10, 10) drawn counter-clockwise with a disc of radius `sqrt 18`
/// about (13, 13) touching its corner (10, 10) from outside, as one loop through the corner
/// twice (the pin's `prism::profile` builds it as one face).
fn square_with_lobe() -> Vec<Segment> {
    let corner = p(10.0, 10.0);
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), corner),
        Segment::circle_seamed_at(p(13.0, 13.0), 18f64.sqrt(), corner, Sense::Forward).unwrap(),
        Segment::line(corner, p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]
}

/// `drawn` extruded `h` along z (or down, `h` negative) by `extrude_drawn`.
fn extruded_drawn(drawn: &Drawn, h: f64) -> (Brep, usize, f64) {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let made = extrude_drawn(drawn, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(made.faces.lobes.len(), drawn.lobes().len());
    measured(made.body)
}

#[test]
fn an_outward_lobe_extrudes_to_a_cylinder_touching_the_prism_along_one_line() {
    let res = Document::default().resolution();
    let drawn = Region::drawn(square_with_lobe(), Vec::new(), res).unwrap();
    for h in [7.0, -7.0] {
        let (_, faces, v) = extruded_drawn(&drawn, h);
        // four sides and the disc's wall, and two caps for each component
        assert_eq!(faces, 9);
        let want = 7.0 * (100.0 + PI * 18.0);
        assert!(rel(v, want) < 1e-9, "{v} vs {want}");
    }
    // drawn clockwise: the same solid
    let turned: Vec<Segment> = square_with_lobe()
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let back = Region::drawn(turned, Vec::new(), res).unwrap();
    let (_, faces, v) = extruded_drawn(&back, 7.0);
    assert_eq!(faces, 9);
    assert!(rel(v, 7.0 * (100.0 + PI * 18.0)) < 1e-9, "{v}");
}

#[test]
fn a_lobe_beside_a_pinched_hole_and_a_hole_extrudes_as_one_solid() {
    let res = Document::default().resolution();
    let mid = p(5.0, 0.0);
    let mut outer = square_with_lobe();
    outer.splice(
        0..1,
        [
            Segment::line(p(0.0, 0.0), mid),
            Segment::circle_seamed_at(p(5.0, 2.0), 2.0, mid, Sense::Reversed).unwrap(),
            Segment::line(mid, p(10.0, 0.0)),
        ],
    );
    let hole = vec![Segment::circle(p(2.0, 7.0), 1.0, Sense::Reversed)];
    let drawn = Region::drawn(outer, vec![hole], res).unwrap();
    assert_eq!(drawn.lobes().len(), 1);
    let (_, faces, v) = extruded_drawn(&drawn, 3.0);
    // five sides, the pinched circle's, the hole's and the disc's walls, four caps
    assert_eq!(faces, 12);
    let want = 3.0 * (100.0 - 4.0 * PI - PI + 18.0 * PI);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}
