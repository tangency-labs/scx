// Written for solidcorex. Apache-2.0.
//! A short wall drafted past where its sides converge (the pin's #1126, research 88
//! "offset-gaps port slice 1 as built"): the prism of the trapezoid (-15, 0) (15, 0) (5, 10)
//! (-5, 10), 20 tall, whose slanted sides `x = ±(15 - y)` converge on the line `x = 0, y = 15`.
//! The short wall `y = 10` drafted by `atan t` about the top, pulled up, leans out below: at
//! depth `d = 20 - z` it stands at `y = 10 + d t`. The section at height `z` is the
//! trapezoid's slab `0 <= y <= Y = min(10 + d t, 15)`, of area `30 Y - Y^2`, so the volume is
//! `∫ (30 Y - Y^2) dz`: `12625/3` for `t = 1/8` (the foot short of the line), and
//! `4500 - 125 / (3 t)` for `t >= 1/4`. At `t = 1/4` the foot edge closes to the point
//! `(0, 15, 0)` and is squeezed out; past it the edge flips into one between the two sides,
//! from `(0, 15, 20 - 5/t)` down to `(0, 15, 0)`. Each is checked against its volume, the
//! pin's counts and vertices, as a solid, as the pin's tests do.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_4;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DraftRefusal, LocalError, LocalRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::atan;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{OffsetError, draft_faces};
use scx_surface::{Plane, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The converging prism, and its short wall `y = 10`.
fn converging() -> (Brep, FaceId) {
    let p = [[-15.0, 0.0], [15.0, 0.0], [5.0, 10.0], [-5.0, 10.0]];
    let corners: Vec<Point3> = [0.0, 20.0]
        .iter()
        .flat_map(|&z| p.iter().map(move |q| Point3::new(q[0], q[1], z)))
        .collect();
    let rings: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let made = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let wall = made.faces.faces[4];
    (made.body, wall)
}

/// The top's plane, the drafts' neutral plane.
fn top() -> Plane {
    Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 20.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    )
}

fn drafted(b: &Brep, wall: FaceId, angle: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| {
        draft_faces(
            b,
            &[wall],
            &top(),
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .map(|d| d.body)
}

/// Points rounded to 1e-9 and sorted, to compare vertex sets.
fn rounded(points: impl IntoIterator<Item = [f64; 3]>) -> Vec<[i64; 3]> {
    let mut out: Vec<[i64; 3]> = points
        .into_iter()
        .map(|q| q.map(|c| (c * 1e9).round() as i64))
        .collect();
    out.sort_unstable();
    out
}

/// The short wall drafted by `atan t` holds `want`, the counts and the vertices (beyond the
/// prism's top corners, which the hinge keeps), as a solid.
fn held(t: f64, want: f64, counts: [usize; 3], below: &[[f64; 3]]) {
    let (b, wall) = converging();
    let angle = if t == 1.0 { FRAC_PI_4 } else { atan(t) };
    let d = drafted(&b, wall, angle).unwrap_or_else(|e| panic!("t {t}: {e:?}"));
    let v = vol(&d);
    assert!((v - want).abs() <= 1e-9 * want, "t {t}: {v} != {want}");
    let class = with_cx(|cx| scx_check::check(&d, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "t {t}");
    let got = [d.faces().count(), d.edges().count(), d.vertices().count()];
    assert_eq!(got, counts, "t {t}");
    let mut points = vec![
        [-15.0, 0.0, 20.0],
        [15.0, 0.0, 20.0],
        [5.0, 10.0, 20.0],
        [-5.0, 10.0, 20.0],
        [-15.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
    ];
    points.extend_from_slice(below);
    let at = d.vertices().map(|x| {
        let p = x.point();
        [p.x, p.y, p.z]
    });
    assert_eq!(rounded(at), rounded(points), "t {t}");
}

/// `t = 1/8`: the wall's foot, `y = 12.5`, stays short of the line; the prism's topology, the
/// foot's ends at `x = ±2.5`.
#[test]
fn a_short_wall_drafted_short_of_where_its_sides_converge() {
    held(
        0.125,
        12625.0 / 3.0,
        [6, 12, 8],
        &[[2.5, 12.5, 0.0], [-2.5, 12.5, 0.0]],
    );
}

/// `t = 1/4`: the foot reaches the line, its edge closes to `(0, 15, 0)` where four faces
/// meet, and no new edge.
#[test]
fn a_short_wall_drafted_onto_where_its_sides_converge() {
    held(0.25, 13000.0 / 3.0, [6, 11, 7], &[[0.0, 15.0, 0.0]]);
}

/// `t = 1/2`: the wall ends in a point on the line at `z = 10` (a triangle), and below it the
/// two sides meet along a new edge down to the bottom, now the triangle (-15, 0) (15, 0)
/// (0, 15).
#[test]
fn a_short_wall_drafted_past_where_its_sides_converge() {
    held(
        0.5,
        13250.0 / 3.0,
        [6, 12, 8],
        &[[0.0, 15.0, 0.0], [0.0, 15.0, 10.0]],
    );
}

/// `t = 1`: as at `1/2`, the sides' new edge from `z = 15` down.
#[test]
fn a_short_wall_drafted_at_45_degrees_past_where_its_sides_converge() {
    held(
        1.0,
        13375.0 / 3.0,
        [6, 12, 8],
        &[[0.0, 15.0, 0.0], [0.0, 15.0, 15.0]],
    );
}

/// The flip takes plane neighbours only: with the right side an arc about (0, -5) through
/// (15, 0) and (5, 10) instead of a line, the wall drafted by `atan(1/2)` stays refused (the
/// arc's cylinder tops out at `y = 5 sqrt(10) - 5`, short of the wall's foot at `y = 15`).
/// The pin refuses it `LoopGapUncertified`; scx refuses it earlier, as the wall missing the
/// cylinder.
#[test]
fn a_short_wall_drafted_past_a_curved_side_is_refused() {
    use scx_make::Span;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(-15.0, 0.0), Point2::new(15.0, 0.0)),
        Segment::arc(
            Point2::new(0.0, -5.0),
            Point2::new(15.0, 0.0),
            Point2::new(5.0, 10.0),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(Point2::new(5.0, 10.0), Point2::new(-5.0, 10.0)),
        Segment::line(Point2::new(-5.0, 10.0), Point2::new(-15.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let wall = body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().y - 10.0).abs() < 1e-9 && p.frame().z().as_vec().y.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    // The arc side's cylinder misses the wall's line: refused before any gap is read.
    let got = drafted(&body, wall, atan(0.5));
    assert!(
        matches!(
            got,
            Err(OffsetError::Local(LocalError::Refused(
                LocalRefusal::Draft(DraftRefusal::MissesWall { .. })
            )))
        ),
        "{got:?}"
    );
}
