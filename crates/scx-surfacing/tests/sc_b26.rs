// Written for solidcorex. Apache-2.0.
//! SolidCraft's surfacing tests of PF3018 batch B26, restated over scx's fill, boundary
//! surface and boundary patch, each held to a closed form or a named refusal:
//!
//! - `a_loop_across_two_surfaces_follows_edges_that_moved_within_the_picks_reach`
//!   (`crates/kernel-solidcore/src/fill.rs`): two L-shaped walls 5 high whose top edges close
//!   the square 0..10 x 0..10 at z = 5, stitched as the pin sews them for the fill; picks 0.3
//!   inside the square (within the reach 0.05 x the body's 15) and on the edges patch the
//!   square's plane, of area 100; a pick 1 from every edge is refused by name;
//! - `a_patch_with_straight_corners_measures_its_own_area` and
//!   `a_network_patch_with_flat_corners_measures_its_own_area`
//!   (`boundary_network.rs`, #23407): the stadium of two half-circle arcs bulging out of the
//!   10 x 8 rectangle between two lines has area `80 + 25 pi` by its face and by its mesh. The
//!   second SolidCraft test builds the same stadium through the network's own route (which
//!   counts four flat corners); scx has one route, `boundary_surface`, so both are this test;
//! - `a_two_sided_patch_meets_its_walls_up_to_the_curvature` (`boundary_tests.rs`): the patch
//!   between two walls of one cylinder, at G0, G1 and G2, read back at every station off the
//!   surface (finite differences across the boundary, as SolidCraft reads them).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_curve::{Circle, Curve, Line};
use scx_make::{EndOrder, PatchSide, SectionFrame, Span, extrude_sheet};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Segment};
use scx_repair::Fill;
use scx_stitch::{Want, open_edges, stitch};
use scx_surfacing::bridge::{
    Boundary, BoundaryCurve, Bridged, CurveSource, boundary_patch, boundary_surface,
};
use scx_surfacing::fill::{FillCause, Filled, PatchSpec, patch_edges};
use scx_surfacing::{FeatureError, Stage};
use scx_tess::{TessSpec, tessellate};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn total_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A wall of lines through the corners `c`, swept from z = 0 to 5.
fn wall(c: &[[f64; 2]]) -> Brep {
    let segments = c
        .windows(2)
        .map(|w| Segment::line(p2(w[0][0], w[0][1]), p2(w[1][0], w[1][1])))
        .collect();
    let chain = Polycurve::new(segments, Resolution::DEFAULT).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    extrude_sheet(
        &chain,
        &frame,
        Span::new(mm(0.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The walls stitched as the pin sews them for the fill: one sheet tube, open at both ends.
fn tube(walls: &[&Brep], d: Document) -> Brep {
    let sewn = stitch(walls, Want::Sheets, &mut PlainCx::new().cx(&d))
        .unwrap()
        .done
        .body;
    assert_eq!(sewn.faces().len(), 4, "the square tube's four walls");
    assert_eq!(open_edges(&sewn).len(), 8, "two open loops of four");
    sewn
}

/// The square loop of `walls`' tube picked at `at` patched by its plane, of area 100: the
/// tube stays a sheet (the walls' 200 and the lid's 100, five faces) with the other loop's
/// four edges still open.
fn lid(walls: &[&Brep], at: &[Point3]) -> Brep {
    let d = doc();
    let sewn = tube(walls, d);
    let patched = patch_edges(&sewn, at, &PatchSpec::default(), &mut PlainCx::new().cx(&d))
        .unwrap_or_else(|e| panic!("patch: {e:?}"));
    assert_eq!(patched.hole.fill, Fill::Plane, "the square's plane");
    assert_eq!(patched.hole.edges.len(), 4, "the four edges of the loop");
    assert_eq!(patched.hole.faces.len(), 1, "one face");
    let Filled::Sheet(done) = patched.body else {
        panic!("a tube with one end left open is a sheet");
    };
    let body = done.body;
    assert!(
        (total_area(&body) - 300.0).abs() < 1e-8,
        "area {}",
        total_area(&body)
    );
    assert_eq!(body.faces().len(), 5);
    assert_eq!(open_edges(&body).len(), 4, "the other loop");
    body
}

/// SolidCraft's `a_loop_across_two_surfaces_follows_edges_that_moved_within_the_picks_reach`
/// (row PF3221): picks 0.3 inside the square, within the reach (0.05 of the tube's 15), and
/// on its edges, either wall first, top loop or bottom loop; a tube of three walls; both
/// ends in turn close a solid of volume 500; a pick 1 from every edge is refused by name.
#[test]
fn a_loop_across_two_surfaces_follows_edges_that_moved_within_the_picks_reach() {
    let first = wall(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]]);
    let second = wall(&[[10.0, 10.0], [0.0, 10.0], [0.0, 0.0]]);
    let at = |z: f64, inset: f64| {
        [
            Point3::new(5.0, inset, z),
            Point3::new(10.0 - inset, 5.0, z),
            Point3::new(5.0, 10.0 - inset, z),
            Point3::new(inset, 5.0, z),
        ]
    };
    let moved = at(5.0, 0.3);
    lid(&[&first, &second], &moved);
    // the same loop with the other wall first, and picked on the edges themselves
    lid(&[&second, &first], &moved);
    lid(&[&first, &second], &at(5.0, 0.0));
    // the other loop, at the bottom
    lid(&[&first, &second], &at(0.0, 0.3));
    lid(&[&second, &first], &at(0.0, 0.0));
    // a tube of three walls: the L and two single walls
    let third = wall(&[[10.0, 10.0], [0.0, 10.0]]);
    let fourth = wall(&[[0.0, 10.0], [0.0, 0.0]]);
    lid(&[&first, &third, &fourth], &moved);
    lid(&[&fourth, &first, &third], &at(0.0, 0.3));
    // the capped tube's other end closes it: a solid, the box 10 x 10 x 5
    let d = doc();
    let capped = lid(&[&first, &second], &moved);
    let closed = patch_edges(
        &capped,
        &at(0.0, 0.3),
        &PatchSpec::default(),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap_or_else(|e| panic!("close: {e:?}"));
    let solid = closed
        .body
        .solid()
        .expect("the last hole closed is a solid");
    let v = solid.body.volume();
    assert!(v.lo <= 500.0 && 500.0 <= v.hi, "{v:?}");
    assert!(
        (total_area(solid.body.body()) - 400.0).abs() < 1e-8,
        "area {}",
        total_area(solid.body.body())
    );
    // a pick 1 from the nearest edge is past the reach of every wall: refused by name
    let sewn = tube(&[&first, &second], d);
    let far = [Point3::new(5.0, 1.0, 5.0), moved[1], moved[2], moved[3]];
    let refused = patch_edges(
        &sewn,
        &far,
        &PatchSpec::default(),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap_err();
    match refused {
        FeatureError::Op { step, cause } => {
            assert_eq!(step.stage, Stage::Params, "{step:?}");
            assert!(
                matches!(cause, FillCause::NoEdgeAt { at } if (at.x - 5.0).abs() < 1e-12 && (at.y - 1.0).abs() < 1e-12),
                "{cause:?}"
            );
        }
        other => panic!("{other:?}"),
    }
}

fn side(curve: Curve, lo: f64, hi: f64) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, Extent1d::new(lo, hi).unwrap())),
        order: EndOrder::G0,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    side(Curve::Line(Line::new(a, b - a).unwrap()), 0.0, 1.0)
}

/// A stadium: two half-circle arcs (radius 5) bulging out of the 10 x 8 rectangle between two
/// lines, in the plane z = 3. Each arc meets its lines at 180 degrees, so the patch is
/// singular at its corners. Its area is the stadium's, `80 + 25 pi`.
#[test]
fn a_patch_with_straight_corners_measures_its_own_area() {
    let z = 3.0;
    // below: about (5, 0), from (0, 0) through (5, -5) to (10, 0)
    let f = Frame::new(Point3::new(5.0, 0.0, z), Vec3::Z, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
    let low = side(
        Curve::Circle(Circle::new(f, mm(5.0), Sense::Forward).unwrap()),
        0.0,
        PI,
    );
    // above: about (5, 8), from (0, 8) through (5, 13) to (10, 8)
    let f = Frame::new(
        Point3::new(5.0, 8.0, z),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let high = side(
        Curve::Circle(Circle::new(f, mm(5.0), Sense::Forward).unwrap()),
        0.0,
        PI,
    );
    let left = line(Point3::new(0.0, 0.0, z), Point3::new(0.0, 8.0, z));
    let right = line(Point3::new(10.0, 0.0, z), Point3::new(10.0, 8.0, z));
    let made = boundary_surface(&[low, high], &[left, right], &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("boundary surface: {e:?}"));
    let body = made.body;
    assert_eq!(body.faces().len(), 1);
    let want = 80.0 + 25.0 * PI;
    // chords of the arcs at 0.01 mm sag cut off up to (2/3) sag length = 0.21 mm^2
    let near = |a: f64| (a - want).abs() < 0.25;
    let by_face = total_area(&body);
    assert!(near(by_face), "face: {by_face} vs {want}");
    // the face itself holds the stadium to the integral's own accuracy
    assert!((by_face - want).abs() < 1e-6 * want, "{by_face}");
    let spec = TessSpec::new(mm(0.01), Resolution::DEFAULT).unwrap();
    let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let by_mesh: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum();
    assert!(near(by_mesh), "measuring mesh: {by_mesh} vs {want}");
    // the mesh stays on the plane the patch lies in
    assert!(
        mesh.positions.iter().all(|q| (q.z - z).abs() < 1e-6),
        "a mesh point left the plane"
    );
}

fn at(out: &Bridged, u: f64, w: f64) -> Point3 {
    Point3::from_array(out.surface.point([u, w], [Approach::Above; 2]).unwrap())
}

fn stations(n: usize) -> Vec<f64> {
    (0..n).map(|i| i as f64 / (n - 1) as f64).collect()
}

/// Two walls 20 mm apart, each leaving towards the other, both walls of one cylinder of radius
/// `r` (SolidCraft's `two_walls`).
fn two_walls(n: usize, r: f64) -> (Vec<SectionFrame>, Vec<SectionFrame>) {
    stations(n)
        .into_iter()
        .map(|t| {
            let y = 20.0 * t;
            (
                SectionFrame {
                    p: Point3::new(0.0, y, 0.0),
                    leave: Vec3::new(0.0, 1.0, 0.0),
                    bend: Vec3::new(0.0, 0.0, 1.0 / r),
                    bend_change: Vec3::new(0.0, -1.0 / (r * r), 0.0),
                },
                SectionFrame {
                    p: Point3::new(0.0, y + 20.0, 0.0),
                    leave: Vec3::new(0.0, -1.0, 0.0),
                    bend: Vec3::new(0.0, 0.0, 1.0 / r),
                    bend_change: Vec3::new(0.0, 1.0 / (r * r), 0.0),
                },
            )
        })
        .unzip()
}

/// Across a boundary at `w`: five samples a step `h` apart from `u0` along `du`, read back as
/// the position, the unit tangent and the curvature vector along that direction.
fn across(out: &Bridged, u0: f64, du: f64, w: f64, h: f64) -> (Point3, Vec3, Vec3) {
    let q: Vec<Vec3> = (0..5)
        .map(|k| at(out, u0 + du * f64::from(k) * h, w).to_vec())
        .collect();
    let d1 = (q[0] * -25.0 + q[1] * 48.0 + q[2] * -36.0 + q[3] * 16.0 + q[4] * -3.0)
        * (1.0 / (12.0 * h));
    let d2 = (q[0] * 35.0 + q[1] * -104.0 + q[2] * 114.0 + q[3] * -56.0 + q[4] * 11.0)
        * (1.0 / (12.0 * h * h));
    let s = d1.length();
    let t = d1 * (1.0 / s);
    let bend = (d2 - t * d2.dot(t)) * (1.0 / (s * s));
    (Point3::ORIGIN + q[0], t, bend)
}

fn angle_deg(a: Vec3, b: Vec3) -> f64 {
    let c = a.dot(b) / (a.length() * b.length());
    fmath::acos(c.clamp(-1.0, 1.0)).to_degrees()
}

/// The patch between the two walls states what its order asks: G0 the boundary curve, G1 also
/// the tangent plane across it, G2 also the curvature (SolidCraft's `ANGLE_TOL` 0.01 degrees,
/// `CURV_TOL` 1e-3 of the wall's own curvature).
#[test]
fn a_two_sided_patch_meets_its_walls_up_to_the_curvature() {
    let (n, r) = (11, 10.0);
    let (a, b) = two_walls(n, r);
    let s = stations(n);
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
        let out = boundary_patch(
            &[
                Boundary {
                    frames: a.clone(),
                    order,
                },
                Boundary {
                    frames: b.clone(),
                    order,
                },
            ],
            0.0,
            n,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        // each side: the boundary curve always, the tangent from G1, the curvature from G2
        for (frames, u0, du) in [(&a, 0.0, 1.0), (&b, 1.0, -1.0)] {
            for (i, f) in frames.iter().enumerate() {
                let (p, t, bend) = across(&out, u0, du, s[i], 1e-3);
                let gap = p.distance(f.p);
                assert!(
                    gap < 1e-9,
                    "{order:?} station {i}: {p:?} vs {:?} ({gap:.2e})",
                    f.p
                );
                if order == EndOrder::G0 {
                    continue;
                }
                let ang = angle_deg(t, f.leave);
                assert!(
                    ang < 0.01,
                    "{order:?} station {i}: leaves {t:?}, not {:?}",
                    f.leave
                );
                if order == EndOrder::G1 {
                    continue;
                }
                let off = (bend - f.bend).length() / f.bend.length();
                assert!(
                    off < 1e-3,
                    "{order:?} station {i}: curvature {bend:?} vs the wall's {:?}",
                    f.bend
                );
            }
        }
    }
}
