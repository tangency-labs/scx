// Written for solidcorex. Apache-2.0.
//! An elliptic post with a ring groove, hollowed through its foot: the crease where the groove
//! bulges into the hollow goes once round it, and its round is one closed face (row PF12341,
//! issue #2630). The hollow's wall is a net fitted to the post's wall moved inward. That net
//! turned by 3e-5 rad across the ellipse's axes and its own seam, and the ball stopped there
//! from a radius of 0.03 up.
//!
//! The volume a round adds is held against an integral made apart from the kernel: over the
//! path of the ball's centre (`r` inside the hollow's wall and `T + r` from the ring's centre
//! circle, `T` the groove's radius in the hollow), the area between the ball and the two walls
//! in the plane square to the path, times the way its centroid goes (Pappus). 256 even steps
//! round the crease and 512 give the same to 1e-12.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_joined, torus};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// Half axes of the post, the ring's radius, the groove's, the wall's thickness and the height.
const POST: [f64; 2] = [20.0, 16.0];
const RING: f64 = 20.0;
const TUBE: f64 = 5.0;
const WALL: f64 = 2.0;
const HEIGHT: f64 = 40.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

/// The hollowed post, open at its foot: its ellipse started at `start` degrees and the groove's
/// ring at `turn` degrees.
fn post(start: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let [a, b] = POST;
    let at = |deg: f64| {
        let t = deg.to_radians();
        Point2::new(a * fmath::cos(t), b * fmath::sin(t))
    };
    let half = |start, end| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(a, 0.0),
        ratio: b / a,
        start,
        end,
        sense: Sense::Forward,
    };
    let (p, q) = (at(start), at(start + 180.0));
    let section = Region::new(
        vec![half(p, q), half(q, p)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let span = Span::new(mm(0.0), mm(HEIGHT));
    let solid = extrude_joined(&section, &[vec![true, true]], &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let t = turn.to_radians();
    let middle = Point3::new(0.0, 0.0, HEIGHT / 2.0);
    let ring = Frame::new(
        middle,
        Vec3::Z,
        Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
    )
    .unwrap();
    let groove = torus(&ring, mm(RING), mm(TUBE), cx).unwrap().body;
    let grooved = boolean(&solid, &groove, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let foot = grooved
        .faces()
        .find(|f| f.uses().all(|u| level(u.edge().shape()) == Some(0.0)))
        .unwrap()
        .id();
    shell(&grooved, &[foot], mm(-WALL), Join::Extend, cx)
        .unwrap()
        .body
}

/// The height an edge lies at, to 1e-6; `None` for one that is not level.
fn level(shape: &EdgeShape) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = shape else {
        return None;
    };
    let at = |t: f64| curve.point(t).z;
    let (z, mid) = (at(interval.min()), at(interval.mid()));
    ((z - mid).abs() < 1e-6).then_some((z * 1e6).round() / 1e6)
}

/// The crease above the ring where the groove bulges into the hollow: the edges on the groove's
/// wall in the hollow, `TUBE + WALL` from the ring's centre circle, well above its middle. One
/// closed edge where the hollow's seam and the ring's start it at one place, else one from each
/// seam to the other.
fn crease(b: &Brep) -> Vec<EdgeId> {
    let on = |p: Point3| {
        let (out, up) = (fmath::hypot(p.x, p.y) - RING, p.z - HEIGHT / 2.0);
        up > 1.0 && (fmath::hypot(out, up) - TUBE - WALL).abs() < 1e-3
    };
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let at = |s: f64| curve.point(interval.min() + s * (interval.max() - interval.min()));
            [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
                .into_iter()
                .all(|s| on(at(s)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The crease, `edges` of them, is rounded at each radius: clean, and as much more volume as the
/// integral.
fn rounds(start: f64, turn: f64, edges: usize, proofs: Proofs, radii: &[(f64, f64)]) {
    with_cx(proofs, |cx| {
        let b = post(start, turn, cx);
        let (picked, before) = (crease(&b), vol(&b));
        assert_eq!(picked.len(), edges);
        for &(r, fill) in radii {
            let ask = BlendAsk {
                edges: picked.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let made = blend(&b, &[ask], cx).unwrap().done.body;
            let report = scx_check::check(&made, cx, Scope::Full).unwrap();
            assert!(report.list.is_empty(), "{r}: {:?}", report.list);
            assert_eq!(report.class, Class::Solid, "{r}");
            let off = vol(&made) - before - fill;
            assert!(off.abs() < 1e-5, "{r}: {off:e}");
        }
    });
}

/// The ellipse and the ring both start where the crease does: at 0.1 the ball rests on the net's
/// seam at the crease's end, at 2 it crosses the ellipse's axes.
#[test]
fn a_crease_round_an_elliptic_post_is_rounded_over_its_seam() {
    rounds(
        0.0,
        0.0,
        1,
        Proofs::Prove,
        &[(0.1, 0.047_916_858), (2.0, 14.445_470_693)],
    );
}

/// The ellipse started between its axes, the ring turned: the seams stay where they are and the
/// crease has a vertex at each.
#[test]
fn a_crease_round_an_elliptic_post_is_rounded_over_a_turned_seam() {
    rounds(45.0, 90.0, 2, Proofs::Sample, &[(0.5, 1.120_671_886)]);
}

/// The ellipse started on its other axis, with the ring's seam elsewhere and in the same place
/// (row PF12559). The wall's net has a knot there that is a rounding off its three copies' mean.
#[test]
fn a_crease_round_an_elliptic_post_started_at_its_short_axis_is_rounded() {
    rounds(90.0, 0.0, 2, Proofs::Sample, &[(0.5, 1.120_671_886)]);
    rounds(90.0, 90.0, 1, Proofs::Prove, &[(0.5, 1.120_671_886)]);
}

/// 45 degrees of the ellipse and 45 of the ring are two places about the axis: the crease has a
/// short edge between the two seams and a long one, and is rounded over both.
#[test]
fn a_crease_with_a_short_edge_between_its_two_seams_is_rounded() {
    rounds(45.0, 45.0, 2, Proofs::Sample, &[(0.5, 1.120_671_886)]);
}
