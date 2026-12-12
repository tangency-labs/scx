// Written for solidcorex. Apache-2.0.
//! SolidCraft's `solid.sweep` tests as [`sweep`]: the profile is the region in its plane,
//! the path the lines and arcs the app reads from the picked sketch curves or body edges,
//! begun where the profile stands (the app's choice of where a closed path starts, and which
//! way it is read). Truths: Pappus (the profile's area times the length its centroid runs,
//! the centroid on the path), the box, face counts and the Full check.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::Brep;
use scx_make::{
    Made, Orientation, Path, PathFrame, Piece, Shape, Span, SweepFaces, extrude, sweep,
};
use scx_num::frame::Frame;
use scx_num::vector3d::UnitVec3;
use scx_planar::Region;
use scx_surface::Surface;

use super::{bbox, circle, clean, doc, frame, mm, p3, rect, region, rel, volume, with_cx, xy};

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap_or_else(|e| panic!("path: {e:?}"))
}

fn swept_by(r: &Region, plane: &Frame, along: &Path, f: &PathFrame) -> Made<SweepFaces> {
    with_cx(|cx| sweep(r, plane, along, f, cx)).unwrap_or_else(|e| panic!("sweep: {e:?}"))
}

fn swept(r: &Region, plane: &Frame, along: &Path) -> Brep {
    swept_by(r, plane, along, &PathFrame::Shaped(Shape::PLAIN)).body
}

fn line(a: [f64; 3], b: [f64; 3]) -> Piece {
    Piece::Line {
        from: p3(a[0], a[1], a[2]),
        to: p3(b[0], b[1], b[2]),
    }
}

/// The quarter turn counter-clockwise about +Z round `centre` from `start`.
fn quarter(centre: [f64; 3], start: [f64; 3]) -> Piece {
    Piece::Arc {
        centre: p3(centre[0], centre[1], centre[2]),
        axis: UnitVec3::checked(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0)).unwrap(),
        start: p3(start[0], start[1], start[2]),
        angle: FRAC_PI_2,
    }
}

/// The rounded rectangle of half sides `hx`, `hy` and corner radius `r` at height `z`, as
/// lines and quarter arcs counter-clockwise about +Z, begun at `(x0, -hy)` on its bottom side
/// and, for `closed`, back there; open, it runs from the bottom side's start to the top
/// side's end (SolidCraft's `l1`..`l3`).
fn rounded(hx: f64, hy: f64, r: f64, z: f64, x0: f64, closed: bool) -> Vec<Piece> {
    let (ax, ay) = (hx - r, hy - r);
    let first = if closed { x0 } else { -ax };
    let mut p = vec![
        line([first, -hy, z], [ax, -hy, z]),
        quarter([ax, -ay, z], [ax, -hy, z]),
        line([hx, -ay, z], [hx, ay, z]),
        quarter([ax, ay, z], [hx, ay, z]),
        line([ax, hy, z], [-ax, hy, z]),
    ];
    if closed {
        p.extend([
            quarter([-ax, ay, z], [-ax, hy, z]),
            line([-hx, ay, z], [-hx, -ay, z]),
            quarter([-ax, -ay, z], [-hx, -ay, z]),
            line([-ax, -hy, z], [x0, -hy, z]),
        ]);
    }
    p
}

/// The plane square to the path at `(x, y, z)` heading +X: its x along +Y, y up.
fn heading_x(x: f64, y: f64, z: f64) -> Frame {
    frame([x, y, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// SolidCraft `a_closed_sweep_whose_inner_edge_lies_1e_6_inside_the_corner_centres_builds`
/// and `an_open_sweep_whose_inner_edge_lies_on_the_corner_centres_builds`
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`): a `2w x 1` profile on the bottom
/// side of the rounded rectangle 40 x 20 (corners of 2), its inner edge on the corners'
/// centres (`w = 2`) or 1e-6 inside them, swept round all of it, `(2 w) (104 + 4 pi)`, and
/// along the open run of two corners, `4 (36 + 16 + 36 + 2 pi)`.
#[test]
fn a_sweep_whose_inner_edge_lies_on_the_corner_centres_builds() {
    for w in [2.0, 2.0 - 1e-6] {
        let r = region(rect([-w, 0.0], [w, 1.0]), vec![]);
        let b = swept(
            &r,
            &heading_x(0.0, -10.0, 0.0),
            &path(&rounded(20.0, 10.0, 2.0, 0.0, 0.0, true)),
        );
        clean(&b, "closed sweep");
        let want = 2.0 * w * (104.0 + 4.0 * PI);
        assert!(
            rel(volume(&b), want) < 1e-9,
            "w {w}: {} vs {want}",
            volume(&b)
        );
    }
    let r = region(rect([-2.0, 0.0], [2.0, 1.0]), vec![]);
    let b = swept(
        &r,
        &heading_x(-18.0, -10.0, 0.0),
        &path(&rounded(20.0, 10.0, 2.0, 0.0, 0.0, false)),
    );
    clean(&b, "open sweep");
    let want = 4.0 * (36.0 + 16.0 + 36.0 + 2.0 * PI);
    assert!(rel(volume(&b), want) < 1e-9, "{} vs {want}", volume(&b));
}

/// SolidCraft `a_sweep_round_a_closed_path_starts_where_the_profile_is` (#3345) and
/// `a_sweep_round_a_closed_body_edge_path_starts_where_the_profile_is` (#2216)
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`): a 4 x 3 profile at the middle of
/// the bottom side of the rounded rectangle 60 x 40 (corners of 8), swept round all of it
/// from there: `12 (88 + 48 + 16 pi)`, the tube within the profile's half width of the path,
/// the box -32..32 by -22..22 and the profile's 3 high about the path's plane. The body-edge
/// form is the same loop at the top of a slab 10 high: the app reads the slab's edges into the
/// path; here the loop is drawn there.
#[test]
fn a_sweep_round_a_closed_path_starts_where_the_profile_is() {
    for z in [0.0, 10.0] {
        let r = region(rect([-2.0, -1.5], [2.0, 1.5]), vec![]);
        let b = swept(
            &r,
            &heading_x(0.0, -20.0, z),
            &path(&rounded(30.0, 20.0, 8.0, z, 0.0, true)),
        );
        clean(&b, "tube");
        let want = 12.0 * (88.0 + 48.0 + 16.0 * PI);
        assert!(
            rel(volume(&b), want) < 1e-9,
            "z {z}: {} vs {want}",
            volume(&b)
        );
        let [lo, hi] = bbox(&b);
        let (want_lo, want_hi) = ([-32.0, -22.0, z - 1.5], [32.0, 22.0, z + 1.5]);
        for i in 0..3 {
            assert!((lo[i] - want_lo[i]).abs() < 1e-6, "z {z}: {lo:?}");
            assert!((hi[i] - want_hi[i]).abs() < 1e-6, "z {z}: {hi:?}");
        }
    }
}

/// SolidCraft `a_sweep_round_a_circle_edge_begun_at_a_joint_of_its_pieces_builds`
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`, solidcore#3450): the rim of radius
/// 60 s at height 30 s, four quarter turns, begun at 90, 180 and 270 degrees where a 12 s x
/// 24 s rectangle stands square to it (radially 48 s..60 s, 30 s..54 s high), swept round once,
/// at scales 1 and 10: Pappus `2 pi 54 288 s^3`, clean; along the rim as the one arc it lies on,
/// a ring of two cylinders and two flat rings (4 faces; for the four pieces, PF3060).
#[test]
fn a_sweep_round_a_circle_edge_begun_at_a_joint_of_its_pieces_builds() {
    for s in [1.0, 10.0] {
        let want = TAU * 54.0 * 288.0 * s * s * s;
        for k in 1..4 {
            let a = f64::from(k) * FRAC_PI_2;
            let (c, si) = (a.cos(), a.sin());
            let pieces: Vec<Piece> = (0..4)
                .map(|j| {
                    let t = a + f64::from(j) * FRAC_PI_2;
                    Piece::Arc {
                        centre: p3(0.0, 0.0, 30.0 * s),
                        axis: UnitVec3::checked(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0))
                            .unwrap(),
                        start: p3(60.0 * s * t.cos(), 60.0 * s * t.sin(), 30.0 * s),
                        angle: FRAC_PI_2,
                    }
                })
                .collect();
            // The plane through the axis at angle a, square to the rim: z the rim's tangent,
            // x toward the axis, y up.
            let plane = frame([0.0; 3], [-si, c, 0.0], [-c, -si, 0.0]);
            let r = region(rect([-60.0 * s, 30.0 * s], [-48.0 * s, 54.0 * s]), vec![]);
            let b = swept(&r, &plane, &path(&pieces));
            clean(&b, "ring");
            assert!(
                rel(volume(&b), want) < 1e-9,
                "x{s} at {k}: {} vs {want}",
                volume(&b)
            );
            // The rim's pieces read as the one circle they lie on: two cylinders and two
            // flat rings.
            let whole = Piece::Arc {
                centre: p3(0.0, 0.0, 30.0 * s),
                axis: UnitVec3::checked(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0)).unwrap(),
                start: p3(60.0 * s * c, 60.0 * s * si, 30.0 * s),
                angle: TAU,
            };
            let ring = swept(&r, &plane, &path(&[whole]));
            clean(&ring, "ring of one arc");
            assert!(
                rel(volume(&ring), want) < 1e-9,
                "x{s} at {k}: {}",
                volume(&ring)
            );
            assert_eq!(ring.faces().len(), 4, "x{s} at {k}, one arc");
        }
    }
}

/// The faces of SolidCraft's ring for `a_sweep_round_a_circle_edge_begun_at_a_joint_of_its_pieces_builds`
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`): the rim's four quarter arcs, one
/// circle, give the ring of two cylinders and two flat rings, 4 faces.
#[test]
#[ignore = "PF3060: a face column per path piece, 16 faces"]
fn a_sweep_round_four_arcs_of_one_circle_makes_whole_walls() {
    let pieces: Vec<Piece> = (1..5)
        .map(|j| {
            let t = f64::from(j) * FRAC_PI_2;
            Piece::Arc {
                centre: p3(0.0, 0.0, 30.0),
                axis: UnitVec3::checked(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0)).unwrap(),
                start: p3(60.0 * t.cos(), 60.0 * t.sin(), 30.0),
                angle: FRAC_PI_2,
            }
        })
        .collect();
    let plane = frame([0.0; 3], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let r = region(rect([-60.0, 30.0], [-48.0, 54.0]), vec![]);
    let b = swept(&r, &plane, &path(&pieces));
    assert_eq!(b.faces().len(), 4);
}

/// SolidCraft `a_sweep_from_a_body_face_works_with_construction_projections`
/// (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`): the top face of the 10 x 10 x 10
/// block at z = 10, its boundary the profile, swept up 40: `10 10 40 = 4000`. Reading the
/// face's boundary as a profile (with construction projections on) is the app's; the face
/// is checked to be the plane z = 10 and the square swept from it.
#[test]
fn a_sweep_from_a_body_face_works_with_construction_projections() {
    let blk = super::block([-5.0, -5.0, 0.0], [10.0, 10.0, 10.0]);
    let top = blk
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 10.0).abs() < 1e-12 && p.frame().z().z.abs() > 0.5))
        .is_some();
    assert!(top, "the block has its top face at z = 10");
    let r = region(rect([-5.0, -5.0], [5.0, 5.0]), vec![]);
    let b = swept(
        &r,
        &frame([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        &path(&[line([0.0, 0.0, 10.0], [0.0, 0.0, 50.0])]),
    );
    clean(&b, "column");
    assert!(rel(volume(&b), 4000.0) < 1e-9, "{}", volume(&b));
}

/// SolidCraft `orientations` (`crates/engine/tests/unit/cmd/sweep_options_tests.rs`): the
/// square -5..5 on XY swept along the straight path from the origin to (20, 0, 40), leaning
/// out of the profile's plane. Parallel, it is the sheared prism of the upright one's volume,
/// 4000, its ends level at z = 0 and 40; by a direction (Y), every frame along a line is the
/// first, square to the path, the volume again 4000 and the square's y kept within 5.
#[test]
fn orientations() {
    let r = || region(rect([-5.0, -5.0], [5.0, 5.0]), vec![]);
    let lean = path(&[line([0.0; 3], [20.0, 0.0, 40.0])]);
    let shape = |orientation| {
        PathFrame::Shaped(Shape {
            orientation,
            ..Shape::PLAIN
        })
    };
    let sheared = swept_by(
        &r(),
        &xy(),
        &lean,
        &shape(Orientation::Parallel {
            least_crossing: 5f64.to_radians(),
        }),
    )
    .body;
    clean(&sheared, "sheared");
    assert!(rel(volume(&sheared), 4000.0) < 1e-9, "{}", volume(&sheared));
    let [lo, hi] = bbox(&sheared);
    assert!(
        lo[2].abs() < 1e-6 && (hi[2] - 40.0).abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
    // A direction: the profile as drawn on XY, carried rigidly along the line.
    let directed = swept_by(
        &r(),
        &xy(),
        &lean,
        &shape(Orientation::Direction {
            along: UnitVec3::checked(scx_num::vector3d::Vec3::new(0.0, 1.0, 0.0)).unwrap(),
            least_sine: 1e-3,
        }),
    )
    .body;
    clean(&directed, "directed");
    assert!(
        rel(volume(&directed), 4000.0) < 1e-9,
        "{}",
        volume(&directed)
    );
    let [lo, hi] = bbox(&directed);
    assert!(hi[1] <= 5.0 + 1e-6 && lo[1] >= -5.0 - 1e-6, "{lo:?} {hi:?}");
}

/// SolidCraft `sweeping_a_ring_without_profiles_keeps_the_hole`
/// (`crates/engine/tests/unit/cmd/ring_default_tests.rs`, #14395): the ring of radii 10 and 5
/// on XY swept up 40 is the pipe `pi (10^2 - 5^2) 40`; which loops a sketch's profiles take is
/// the app's. The extrusion of the same ring is the cross-check.
#[test]
fn sweeping_a_ring_keeps_the_hole() {
    let ring = || region(circle([0.0, 0.0], 10.0), vec![circle([0.0, 0.0], 5.0)]);
    let b = swept(&ring(), &xy(), &path(&[line([0.0; 3], [0.0, 0.0, 40.0])]));
    clean(&b, "pipe");
    assert!(rel(volume(&b), PI * 75.0 * 40.0) < 1e-9, "{}", volume(&b));
    let e = with_cx(|cx| extrude(&ring(), &xy(), Span::new(mm(0.0), mm(40.0)), cx))
        .unwrap()
        .body;
    assert!(rel(volume(&e), volume(&b)) < 1e-9);
}
