// Written for solidcorex. Apache-2.0.
//! SolidCraft's `solid.loft` tests as [`loft`], [`loft_capped_loops`] (ring sections: the app
//! lofts a ring's outer loop and its hole together) and [`loft_centerline`]. Truths: frusta
//! and the solids between them, the torus a circle swept round an arc makes (a loft through
//! circles on the arc stays within the tolerance SolidCraft holds it to), Booleans with
//! closed-form parts, and the Full check.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_curve::{Circle, Curve};
use scx_make::loft::{
    Loft, LoftEnd, LoftRules, Section, loft, loft_capped_loops, loft_centerline, loft_to_point,
};
use scx_make::{PatchSide, Path, Piece, Span};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    arc3, bbox, block, circle, clean, cylinder, doc, frame, mm, op, p2, p3, poly, region, rel,
    solids, v3, volume, with_cx,
};

fn lofted(sections: &[Section]) -> Brep {
    super::body(
        with_cx(|cx| loft(sections, &Loft::new(LoftRules::as_saved()), cx)),
        "loft",
    )
}

/// A circle of radius `r` about the z axis at height `z`, as a loft section.
fn round(r: f64, z: f64) -> Section {
    Section::new(
        frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        circle([0.0, 0.0], r),
    )
}

/// The ring section of radii `outer` and `inner` about the z axis at height `z`: its outer
/// circle and its hole, as [`loft_capped_loops`] takes them.
fn ring(outer: f64, inner: f64, z: f64) -> Vec<Vec<PatchSide>> {
    let c = |r: f64, sense: Sense| {
        let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        vec![PatchSide::new(
            Curve::Circle(Circle::new(f, mm(r), sense).unwrap()),
            Extent1d::new(0.0, TAU).unwrap(),
        )]
    };
    vec![c(outer, Sense::Forward), c(inner, Sense::Reversed)]
}

fn ring_loft(sections: &[Vec<Vec<PatchSide>>]) -> Brep {
    super::body(
        with_cx(|cx| loft_capped_loops(sections, 1, LoftRules::as_saved(), cx)),
        "ring loft",
    )
}

/// SolidCraft `a_loft_between_round_faces_of_two_bodies_is_the_frustum_between_them`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #17066): from the top of a cylinder of
/// radius 25 (z = 10) to the bottom of one of radius 10 standing 10 above it (z = 20), the loft
/// is the frustum `pi 10 / 3 (25^2 + 25 * 10 + 10^2)`; joined to the lower cylinder it adds
/// `pi 25^2 10`. The faces SolidCraft picks are these circles.
#[test]
fn a_loft_between_round_faces_of_two_bodies_is_the_frustum_between_them() {
    let frustum = PI * 10.0 / 3.0 * (625.0 + 250.0 + 100.0);
    let neck = lofted(&[round(25.0, 10.0), round(10.0, 20.0)]);
    clean(&neck, "neck");
    assert!(rel(volume(&neck), frustum) < 1e-9, "{}", volume(&neck));
    let low = cylinder([0.0, 0.0, 0.0], 25.0, 10.0);
    let joined = op(&low, &neck, BooleanOp::Union);
    clean(&joined, "joined");
    assert_eq!(solids(&joined), 1);
    let want = PI * 625.0 * 10.0 + frustum;
    assert!(rel(volume(&joined), want) < 1e-9, "{}", volume(&joined));
}

/// SolidCraft `loft_intersect_that_trims_one_edge_changes_the_body`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #443): a cylinder of radius 35 and height
/// 10 intersected with the loft from a circle of radius 45 at z = -1 to one of 33 at z = 11,
/// the cone `r = 44 - z`, which takes a 1 mm chamfer off the top edge: radius 35 up to z = 9,
/// then the frustum to 34 at z = 10, one face of the loft's wall.
#[test]
fn loft_intersect_that_trims_one_edge_changes_the_body() {
    let body = cylinder([0.0, 0.0, 0.0], 35.0, 10.0);
    let cone = lofted(&[round(45.0, -1.0), round(33.0, 11.0)]);
    let cut = op(&body, &cone, BooleanOp::Intersect);
    clean(&cut, "chamfered");
    let want = PI * (35.0 * 35.0 * 9.0 + (35.0 * 35.0 + 35.0 * 34.0 + 34.0 * 34.0) / 3.0);
    assert!(rel(volume(&cut), want) < 1e-9, "{} vs {want}", volume(&cut));
    // The chamfer is one face, neither flat nor the cylinder: the loft's wall, which scx keeps
    // as the ruled surface it built (SolidCraft reads it back as a cone).
    let band = cut
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .count();
    assert_eq!(band, 1);
}

/// SolidCraft `a_ring_loft_joins_cuts_and_intersects_without_filling_the_hole`
/// (`crates/engine/src/tests/loft_ring.rs`, #2435): the ring of radii 20 and 12 lofted from
/// z = 0 to z = 20 against the 50 x 50 x 10 block at z -5..5: joined it adds the ring's 15
/// above the block, cut it takes the 5 inside, intersected it is that 5; the hole stays
/// open each way.
#[test]
fn a_ring_loft_joins_cuts_and_intersects_without_filling_the_hole() {
    let tube = ring_loft(&[ring(20.0, 12.0, 0.0), ring(20.0, 12.0, 20.0)]);
    clean(&tube, "ring loft");
    let area = PI * (400.0 - 144.0);
    assert!(rel(volume(&tube), area * 20.0) < 1e-9);
    let stock = block([-25.0, -25.0, -5.0], [50.0, 50.0, 10.0]);
    for (which, want) in [
        (BooleanOp::Union, 25000.0 + area * 15.0),
        (BooleanOp::Subtract, 25000.0 - area * 5.0),
        (BooleanOp::Intersect, area * 5.0),
    ] {
        let b = op(&stock, &tube, which);
        clean(&b, "ring and block");
        assert!(rel(volume(&b), want) < 1e-9, "{which:?}: {}", volume(&b));
    }
}

/// SolidCraft `tapered_ring_loft_reproduction` (`crates/engine/src/tests/loft_ring.rs`, the
/// script `examples/regressions/loft_rings.json`, #2435): from radii 20 and 12 at z = 0 to 14
/// and 8 at z = 30, the outer frustum less the inner,
/// `pi 30 / 3 ((20^2 + 20 * 14 + 14^2) - (12^2 + 12 * 8 + 8^2)) = 5720 pi`.
#[test]
fn tapered_ring_loft_reproduction() {
    let b = ring_loft(&[ring(20.0, 12.0, 0.0), ring(14.0, 8.0, 30.0)]);
    clean(&b, "tapered ring");
    let want = PI * 30.0 / 3.0 * ((400.0 + 280.0 + 196.0) - (144.0 + 96.0 + 64.0));
    assert!(rel(volume(&b), want) < 1e-9, "{}", volume(&b));
}

/// SolidCraft `lofting_rings_without_profiles_pairs_the_holes`
/// (`crates/engine/tests/unit/cmd/ring_default_tests.rs`, #14395): rings of radii 10 and 5 at
/// z = 0 and 20 loft to the pipe `pi (10^2 - 5^2) 20`; the app's default of taking each
/// sketch's ring with its hole is the loft through both loops.
#[test]
fn lofting_rings_without_profiles_pairs_the_holes() {
    let b = ring_loft(&[ring(10.0, 5.0, 0.0), ring(10.0, 5.0, 20.0)]);
    clean(&b, "pipe");
    assert!(rel(volume(&b), PI * 75.0 * 20.0) < 1e-9, "{}", volume(&b));
}

/// SolidCraft `circles_on_one_plane_lofted_along_a_half_circle_make_half_a_torus`
/// (`crates/engine/tests/unit/cmd/loft_centerline_tests.rs`, #20229): circles of radius 5 at
/// (20, 0, 0) and (-20, 0, 0), both in the plane y = 0, lofted along the half circle of radius
/// 20 between their middles (two arcs): half the torus, `pi 5^2 * pi 20 = 500 pi^2`, within
/// 1e-3. The plain loft has nothing to build between sections in one plane and is refused.
/// The app's listing of the centerline's curves either way round is its own.
#[test]
fn circles_on_one_plane_lofted_along_a_half_circle_make_half_a_torus() {
    let section = |x: f64| {
        Section::new(
            frame([x, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            circle([0.0, 0.0], 5.0),
        )
    };
    let sections = [section(20.0), section(-20.0)];
    assert!(with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx)).is_err());
    let z = UnitVec3::checked(Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let arc = |from: [f64; 3]| Piece::Arc {
        centre: p3(0.0, 0.0, 0.0),
        axis: z,
        start: p3(from[0], from[1], from[2]),
        angle: PI / 2.0,
    };
    let path = Path::new(
        &[arc([20.0, 0.0, 0.0]), arc([0.0, 20.0, 0.0])],
        doc().resolution(),
    )
    .unwrap();
    let bend = super::body(with_cx(|cx| loft_centerline(&sections, &path, cx)), "bend");
    clean(&bend, "bend");
    let want = 500.0 * PI * PI;
    assert!(
        rel(volume(&bend), want) < 1e-3,
        "{} vs {want}",
        volume(&bend)
    );
}

/// SolidCraft `a_loft_between_sections_sharing_an_edge_on_their_planes_common_line_is_a_wedge`
/// (`crates/engine/tests/unit/loft_sheet_tests.rs`, T-156): two 20 x 10 rectangles on planes 45
/// degrees apart that share a long side on the planes' common line (the x axis) loft to the
/// ruled wedge `20 * 1/2 * 10 * 10 * sin 45` (SolidCraft accepts a refusal by name too; its bare
/// "SMLib failed (status 1001)" was the bug, `bug:loft-wall-of-no-area-on-a-shared-side`).
#[test]
fn a_loft_between_sections_sharing_an_edge_on_their_planes_common_line_is_a_wedge() {
    let rect = |f: Frame| Section::new(f, super::rect([0.0, 0.0], [20.0, 10.0]));
    let a = rect(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    // XY turned 45 degrees about X.
    let b = rect(frame(
        [0.0; 3],
        [0.0, -FRAC_1_SQRT_2, FRAC_1_SQRT_2],
        [1.0, 0.0, 0.0],
    ));
    // PF3059: built, the shared side's wall collapsed onto the edge the caps share.
    let m = with_cx(|cx| loft(&[a, b], &Loft::new(LoftRules::as_saved()), cx)).unwrap();
    clean(&m.body, "wedge");
    let want = 20.0 * 0.5 * 10.0 * 10.0 * FRAC_1_SQRT_2;
    assert!(rel(volume(&m.body), want) < 1e-9, "{}", volume(&m.body));
    // Two caps and three walls: the collapsed wall has no face, nor sources; a pick of it
    // carries to the edge the caps share.
    assert_eq!(m.faces.walls.len(), 3);
    assert!(m.faces.sources.iter().all(|s| s.len() == 3));
    let [(_, e)] = m.faces.collapsed[..] else {
        panic!("{:?}", m.faces.collapsed);
    };
    assert!(on_both_caps(&m, e));
}

/// XY turned `angle` about the x axis (PF3059).
fn tilted(angle: f64) -> Frame {
    frame([0.0; 3], [0.0, -angle.sin(), angle.cos()], [1.0, 0.0, 0.0])
}

/// PF3059: the wedge of the test above, made through the skin: two half discs of radius 10 on
/// the diameter from the origin to (20, 0), on XY and on XY turned 45 degrees about X, share the
/// diameter. Its wall collapses to the edge the caps share and the arc's wall meets it at the
/// two ends. The rulings join points of one `x`, so each cross-section across x is the triangle
/// of sides `h = sqrt(100 - (x - 10)^2)` 45 degrees apart: the volume is
/// `1/2 sin 45 * integral of h^2 dx = 1/2 sin 45 * 4000 / 3`.
#[test]
fn a_loft_between_half_discs_sharing_their_diameter_is_a_wedge_of_the_skin() {
    let half = |f: Frame| {
        Section::new(
            f,
            vec![
                Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
                arc3([20.0, 0.0], [10.0, 10.0], [0.0, 0.0]),
            ],
        )
    };
    let m = with_cx(|cx| {
        loft(
            &[half(super::xy()), half(tilted(PI / 4.0))],
            &Loft::new(LoftRules::as_saved()),
            cx,
        )
    });
    let m = m.unwrap();
    // The arc's wall only: the diameter's has no face, nor sources; its pick carries to the
    // edge the caps share.
    assert_eq!(m.faces.walls.len(), 1);
    let [(0, e)] = m.faces.collapsed[..] else {
        panic!("{:?}", m.faces.collapsed);
    };
    assert!(on_both_caps(&m, e));
    assert!(
        m.faces.sources.iter().all(|s| s == &[vec![1]]),
        "{:?}",
        m.faces.sources
    );
    let b = m.body;
    clean(&b, "half disc wedge");
    let want = 0.5 * FRAC_1_SQRT_2 * 4000.0 / 3.0;
    assert!(rel(volume(&b), want) < 1e-9, "{} vs {want}", volume(&b));
}

/// PF3059: two triangles that share one corner only: (0, 0, 0), (10, 0, 0), (0, 10, 0) and the
/// same turned 45 degrees about the line through the origin along the far side, so that the
/// far sides stay parallel and every wall is flat. The walls from the shared corner are
/// triangles; the body is the polyhedron on the five corners, its volume by the divergence
/// theorem from the shared corner (only the far side's wall is off it).
#[test]
fn a_loft_between_triangles_sharing_one_corner_is_the_polyhedron_on_them() {
    let axis = Vec3::new(-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0);
    let (c, s) = (FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    // Rodrigues: p turned by 45 degrees about `axis` through the origin.
    let turn = |p: Vec3| p * c + axis.cross(p) * s + axis * (axis.dot(p) * (1.0 - c));
    let tri = poly(&[[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]]);
    let x = turn(Vec3::new(1.0, 0.0, 0.0));
    let z = turn(Vec3::new(0.0, 0.0, 1.0));
    let b = lofted(&[
        Section::new(super::xy(), tri.clone()),
        Section::new(frame([0.0; 3], z.to_array(), x.to_array()), tri),
    ]);
    clean(&b, "corner-sharing triangles");
    let (a1, a2) = (Vec3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 10.0, 0.0));
    let (b1, b2) = (turn(a1), turn(a2));
    let det = |p: Vec3, q: Vec3, r: Vec3| p.dot(q.cross(r));
    let want = ((det(a1, a2, b2) + det(a1, b2, b1)) / 6.0).abs();
    assert!(rel(volume(&b), want) < 1e-9, "{} vs {want}", volume(&b));
}

/// Sections touching at one point inside their one wall: circles of radius 10 on XY and on XY
/// turned about X, tangent to that axis at the origin (PF3286). Every ruling joins points of
/// one `x`, so the section across `x` lies between the rays at 0 and `a` from the axis, from
/// `y0(x)` to `y1(x)` out along both: its area is `1/2 sin a (y1^2 - y0^2)`, and the volume
/// `sin a` times the disc's area times its centre's distance from the axis, `1000 pi sin a`.
/// The wall is cut at the touch, wherever round
/// the circle its curve starts (the touch at a knot of it, or between two), so the body is
/// two caps and a wall from the start round to the touch and one from it back.
///
/// Where the touch lies between knots, the check finds nothing wrong but may leave the walls'
/// contact beside it undecided (`SsiRefused`, `Unresolved`: at 90 degrees, start 0.3), as it
/// does for a sheet's walls that meet at a point (PF946); only the touch at a knot is held to
/// a check with nothing undecided.
#[test]
fn a_loft_between_circles_touching_the_hinge_is_cut_at_the_touch() {
    for start in [0.0, 0.3, 2.0] {
        let disc = |f: Frame| {
            let seam = p2(10.0 * f64::cos(start), 10.0 + 10.0 * f64::sin(start));
            let c = Segment::circle_seamed_at(p2(0.0, 10.0), 10.0, seam, Sense::Forward);
            Section::new(f, vec![c.unwrap()])
        };
        for degrees in [30.0_f64, 45.0, 90.0] {
            let angle = degrees.to_radians();
            let what = format!("hinged discs, start {start}, {degrees} degrees");
            let sections = [disc(super::xy()), disc(tilted(angle))];
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let d = doc();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                let m = loft(&sections, &Loft::new(LoftRules::as_saved()), &mut cx).unwrap();
                assert_eq!(m.faces.walls.len(), 2, "{what}");
                assert!(
                    m.faces.sources.iter().all(|s| s == &[vec![0], vec![0]]),
                    "{what}: {:?}",
                    m.faces.sources
                );
                let r = scx_check::check(&m.body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(r.list.is_empty(), "{what}: {:?}", r.list);
                assert!(
                    start != 0.0 || r.undecided.is_empty(),
                    "{what}: {:?}",
                    r.undecided
                );
                let want = 1000.0 * PI * angle.sin();
                let got = volume(&m.body);
                assert!(rel(got, want) < 1e-9, "{what}: {got} vs {want}");
            }
        }
    }
}

/// A 20 x 10 rectangle on XY and one like it on XY turned 45 degrees about the line `y = g`
/// (PF3287). At `g = 0` they share a side and the loft is the wedge `20 * 1/2 * 100 sin 45`.
/// With the second's side inside the first the ruled wall between the two sides lies on the
/// bottom cap: refused by name, where the pin builds a body its own check fails
/// (`bug:loft-folds-back-on-its-cap`). Before the
/// near side the wall runs on from the cap outside it, and the loft is a solid. The second
/// section's corners are `(y, z) = (g, 0)` and `(g + 5 sqrt 2, 5 sqrt 2)`, the first's `(0, 0)`
/// and `(10, 0)`, so the section across x is the triangle `(g, 0)`, `(10, 0)`, `(g + 5 sqrt 2, 5 sqrt 2)`.
#[test]
fn a_loft_whose_wall_lies_back_on_its_cap_is_refused() {
    let side = || super::rect([0.0, 0.0], [20.0, 10.0]);
    let pair = |g: f64| {
        let (s, c) = (PI / 4.0).sin_cos();
        let turned = frame([0.0, g, 0.0], [0.0, -s, c], [1.0, 0.0, 0.0]);
        let sections = [
            Section::new(super::xy(), side()),
            Section::new(turned, side()),
        ];
        with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
    };
    let r = 50.0_f64.sqrt();
    for g in [0.0, -1.0, -5.0] {
        let b = pair(g).unwrap().body;
        clean(&b, "wedge");
        let ring = [[g, 0.0], [10.0, 0.0], [g + r, r]];
        let twice: f64 = (0..3)
            .map(|i| {
                let ([a, b], [c, d]) = (ring[i], ring[(i + 1) % 3]);
                a * d - b * c
            })
            .sum();
        let want = 10.0 * twice;
        assert!(
            rel(volume(&b), want) < 1e-9,
            "{g}: {} vs {want}",
            volume(&b)
        );
    }
    for g in [2e-5, 1.0, 5.0] {
        let e = pair(g).err();
        assert!(
            matches!(
                e,
                Some(scx_make::MakeError::Loft(
                    scx_make::loft::LoftError::Refused(scx_make::loft::LoftRefusal::BackOnCap {
                        section: 1,
                        end: 0
                    })
                ))
            ),
            "{g}: {e:?}"
        );
    }
}

/// Two rectangles whose near sides are `h` apart, the second's corners over the first
/// (PF3287, t2's control on batch 1222mF): 20 x 20 on the plane of normal (0.6, 0.8, 0) through
/// the origin, and 20 x 10 on the plane of normal +Y through (1, 3, 0) and `h` off along the
/// first's normal. With `h` over the zone the loft is a solid, the ruled one on its corners;
/// with `h` under it its wall lies on the cap, and a second section 16 long pushed through the
/// first crosses its plane inside it: both are refused. The
/// first's frame moved `5 r` along its own plane, its rectangle moved back, is the same sketch:
/// the same corners, and the same answer. A height over that frame's origin rounds by 7e-9 at
/// `r = 2^25`, more than `h` clears the zone by.
#[test]
fn a_loft_section_whose_frame_is_far_off_in_its_plane_is_judged_where_it_is() {
    use scx_make::loft::{LoftError, LoftRefusal};
    let (n, z) = ([0.6, 0.8, 0.0], [0.0, 0.0, 1.0]);
    let made = |r: f64, h: f64, long: f64| {
        let first = frame([-4.0 * r, 3.0 * r, 0.0], n, z);
        let second = frame([1.0 + 0.6 * h, 3.0 + 0.8 * h, 0.0], [0.0, 1.0, 0.0], z);
        let sections = [
            Section::new(
                first,
                super::rect([-10.0, 5.0 * r - 10.0], [10.0, 5.0 * r + 10.0]),
            ),
            Section::new(second, super::rect([-long, -5.0], [long, 5.0])),
        ];
        with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx)).map(|m| m.body)
    };
    let corners = |b: &Brep| {
        let mut at: Vec<_> = b.vertices().map(|v| v.point().to_array()).collect();
        at.sort_by(|p, q| p.partial_cmp(q).unwrap());
        at
    };
    for r in [2f64.powi(20), 2f64.powi(25), 2f64.powi(31)] {
        let over = |r: f64| 1e-5 + 0.75 * r * 2f64.powi(-51);
        let h = over(r);
        let (home, far) = (made(0.0, h, 10.0).unwrap(), made(r, h, 10.0).unwrap());
        assert_eq!(corners(&home), corners(&far), "{r}");
        let a = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]
            .map(|[x, y]| Vec3::new(0.8 * y, -0.6 * y, x));
        let b = [[-10.0, -5.0], [10.0, -5.0], [10.0, 5.0], [-10.0, 5.0]]
            .map(|[x, y]| Vec3::new(1.0 + 0.6 * h + y, 3.0 + 0.8 * h, x));
        let want = ruled_volume(&a, &b);
        for (b, what) in [(&home, "at home"), (&far, "far off")] {
            clean(b, &format!("{what} {r}"));
            assert!(rel(volume(b), want) < 1e-9, "{what} {r}: {}", volume(b));
        }
        for (h, long) in [(5e-6, 10.0), (0.0, 10.0), (-1.0, 8.0)] {
            for r in [0.0, r] {
                let e = made(r, h, long).err();
                assert!(
                    matches!(
                        e,
                        Some(scx_make::MakeError::Loft(LoftError::Refused(
                            LoftRefusal::BackOnCap { .. }
                        )))
                    ),
                    "{r} {h}: {e:?}"
                );
            }
        }
    }
}

/// Three 20 x 10 rectangles, the first two sharing a side (0 and 45 degrees about it), the
/// third's off it by `z` (PF3287): the skin through them leaves the shared side and comes back
/// to it before it goes on to the third, so its wall there lies on itself. Refused by name; the
/// pin builds it (`bug:loft-folds-back-on-its-cap`).
#[test]
fn a_loft_of_three_sections_of_which_two_share_a_side_is_refused() {
    for z in [1.0, 20.0] {
        for third in [PI / 3.0, PI / 2.0] {
            let side = || super::rect([0.0, 0.0], [20.0, 10.0]);
            let (s, c) = third.sin_cos();
            let off = frame([0.0, -z, 0.0], [0.0, -s, c], [1.0, 0.0, 0.0]);
            let sections = [
                Section::new(super::xy(), side()),
                Section::new(tilted(PI / 4.0), side()),
                Section::new(off, side()),
            ];
            let e = with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx)).err();
            assert!(
                matches!(
                    e,
                    Some(scx_make::MakeError::Loft(
                        scx_make::loft::LoftError::Refused(
                            scx_make::loft::LoftRefusal::SectionsMeet { .. }
                        )
                    ))
                ),
                "{z}, {third}: {e:?}"
            );
        }
    }
}

/// Whether `e` is an edge of both caps of `m` (PF3059: a collapsed wall's pick carries there).
fn on_both_caps(m: &scx_make::Made<scx_make::loft::LoftFaces>, e: scx_brep::EdgeId) -> bool {
    [m.faces.start, m.faces.end].iter().all(|cap| {
        cap.and_then(|f| m.body.face(f)).is_some_and(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .any(|u| u.edge().id() == e)
        })
    })
}

/// The volume of the ruled solid between the polygons `a` and `b` (corner `j` of one ruled to
/// corner `j` of the other): the divergence theorem over its two plane caps and its bilinear
/// walls. A wall's `x . (P_s x P_t)` has degree 2 in `s` and in `t`, so the 2-point
/// Gauss-Legendre rule on each is exact.
fn ruled_volume(a: &[Vec3], b: &[Vec3]) -> f64 {
    let n = a.len();
    let det = |p: Vec3, q: Vec3, r: Vec3| p.dot(q.cross(r));
    let fan = |ring: &[Vec3]| -> f64 {
        (1..n - 1)
            .map(|i| det(ring[0], ring[i], ring[i + 1]))
            .sum::<f64>()
            / 6.0
    };
    let g = 0.5 / 3f64.sqrt();
    let nodes = [0.5 - g, 0.5 + g];
    let mut walls = 0.0;
    for j in 0..n {
        let (a0, a1, b0, b1) = (a[j], a[(j + 1) % n], b[j], b[(j + 1) % n]);
        for &u in &nodes {
            for &t in &nodes {
                let x = (a0 * (1.0 - u) + a1 * u) * (1.0 - t) + (b0 * (1.0 - u) + b1 * u) * t;
                let du = (a1 - a0) * (1.0 - t) + (b1 - b0) * t;
                let dt = (b0 * (1.0 - u) + b1 * u) - (a0 * (1.0 - u) + a1 * u);
                walls += 0.25 * x.dot(du.cross(dt)) / 3.0;
            }
        }
    }
    let bottom: Vec<Vec3> = a.iter().rev().copied().collect();
    (fan(&bottom) + fan(b) + walls).abs()
}

/// PF3059 review: the half-disc wedge above with the second section moved `d` along y or z, so
/// that the diameters are shared only to within the zone (1e-5 mm by default). The skin's lines
/// across the shared diameter are one point within the zone, and are moved to it, so the
/// diameter's wall collapses exactly and the arc's wall has no sliver of the gap (before the
/// fix: built, but the Full check found the arc's wall near-singular). The surface moves by at
/// most `d`, so the volume is within `d` times the body's area (under 1000 mm^2) of the wedge's.
#[test]
fn half_discs_sharing_their_diameter_to_within_the_zone_are_the_wedge() {
    let half = |f: Frame| {
        Section::new(
            f,
            vec![
                Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
                arc3([20.0, 0.0], [10.0, 10.0], [0.0, 0.0]),
            ],
        )
    };
    let (s, c) = (FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let want = 0.5 * FRAC_1_SQRT_2 * 4000.0 / 3.0;
    for d in [1e-9, 1e-6, 5e-6] {
        for off in [[0.0, d, 0.0], [0.0, 0.0, d]] {
            let top = half(frame(off, [0.0, -s, c], [1.0, 0.0, 0.0]));
            let m = with_cx(|cx| {
                loft(
                    &[half(super::xy()), top],
                    &Loft::new(LoftRules::as_saved()),
                    cx,
                )
            })
            .unwrap();
            let what = format!("half discs {d} along {off:?}");
            clean(&m.body, &what);
            assert_eq!(m.faces.walls.len(), 1, "{what}");
            let [(0, e)] = m.faces.collapsed[..] else {
                panic!("{what}: {:?}", m.faces.collapsed);
            };
            assert!(on_both_caps(&m, e), "{what}");
            let v = volume(&m.body);
            assert!((v - want).abs() <= d * 1000.0, "{what}: {v} vs {want}");
        }
    }
}

/// PF3059 review: two 10 mm squares that share corner 0 only to within the zone: one on XY,
/// the other turned 30 degrees in its plane about that corner, on XY turned 45 degrees about X
/// and moved `d` along y. No wall is flat, so the loft goes through the skin; its lines across
/// the sections at the near-shared corner are moved to one point (before the fix: built, but
/// walls 0 and 1 crossed deeper than the zone). Truth: the ruled solid on the corners as given
/// ([`ruled_volume`]); the surface moves by at most `d`, so within `d` times its area (under
/// 1000 mm^2). At `d = 0` it is the ruled solid to rounding.
#[test]
fn twisted_squares_sharing_a_corner_to_within_the_zone_are_the_ruled_solid() {
    let square = poly(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let (s, c) = (FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let z = Vec3::new(0.0, -s, c);
    let y0 = Vec3::new(0.0, c, s);
    let (c30, s30) = ((PI / 6.0).cos(), (PI / 6.0).sin());
    let x = Vec3::new(c30, 0.0, 0.0) + y0 * s30;
    let y = z.cross(x);
    let corners = |o: Vec3, x: Vec3, y: Vec3| -> Vec<Vec3> {
        [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
            .iter()
            .map(|&[u, v]| o + x * u + y * v)
            .collect()
    };
    let a = corners(
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    for d in [0.0, 1e-9, 1e-6, 9e-6] {
        let o = Vec3::new(0.0, d, 0.0);
        let top = Section::new(
            frame(o.to_array(), z.to_array(), x.to_array()),
            square.clone(),
        );
        let m = with_cx(|cx| {
            loft(
                &[Section::new(super::xy(), square.clone()), top],
                &Loft::new(LoftRules::as_saved()),
                cx,
            )
        })
        .unwrap();
        let what = format!("twisted squares {d} along y");
        clean(&m.body, &what);
        assert!(m.faces.collapsed.is_empty(), "{what}");
        let want = ruled_volume(&a, &corners(o, x, y));
        let v = volume(&m.body);
        assert!(
            (v - want).abs() <= (d * 1000.0).max(want * 1e-9),
            "{what}: {v} vs {want}"
        );
    }
}

/// PF3059: a 20 x 10 rectangle on XY and a 15 x 10 one on XY turned 45 degrees about X, both
/// from the origin along x: they share the side from the origin to (15, 0, 0) only, and the
/// ruled wall between their sides on the x axis has no area (it runs along the line from
/// (15, 0, 0) on to (20, 0, 0) and back). That wall is no face of a solid: it is left out, and the
/// first cap's side is split where the second's ends (issue 1477, `loft_shared_side.rs`; before
/// that the loft was refused by name). The pin builds it with that wall as a face of no area, which
/// its own check fails (`bug:loft-wall-of-no-area-on-a-shared-side`). The solid between them is
/// 618.71843353823: 10 * 10 * sin(45) / 2 of cross-section by the mean width 17.5, and the same by
/// the divergence theorem over the ruled walls.
#[test]
fn a_loft_between_rectangles_sharing_part_of_a_side_leaves_out_the_wall_of_no_area() {
    let a = Section::new(super::xy(), super::rect([0.0, 0.0], [20.0, 10.0]));
    let b = Section::new(tilted(PI / 4.0), super::rect([0.0, 0.0], [15.0, 10.0]));
    let body = with_cx(|cx| loft(&[a, b], &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body;
    assert_eq!(body.faces().count(), 5);
    let v = volume(&body);
    assert!((v - 618.718_433_538_23).abs() < 1e-9, "{v}");
}

/// `sections` circles of radius `radius` centred on an arc of radius `path` about Z turning
/// `angle`, in planes square to it, with one more `over` past each end along the tangent:
/// SolidCraft's `tube` of `crates/engine/src/tests/loft_spacing.rs`.
fn spaced_tube(radius: f64, path: f64, angle: f64, sections: usize, over: f64) -> Brep {
    let mut stations: Vec<[f64; 4]> = (0..sections)
        .map(|i| {
            let t = angle * i as f64 / (sections - 1) as f64;
            [path * t.cos(), path * t.sin(), -t.sin(), t.cos()]
        })
        .collect();
    if over > 0.0 {
        let (a, b) = (stations[0], stations[sections - 1]);
        stations.insert(0, [a[0] - over * a[2], a[1] - over * a[3], a[2], a[3]]);
        stations.push([b[0] + over * b[2], b[1] + over * b[3], b[2], b[3]]);
    }
    let list: Vec<Section> = stations
        .iter()
        .map(|&[x, y, tx, ty]| {
            // The app's sketch: x along Z, y = (ty, -tx, 0); its normal is the tangent.
            Section::new(
                frame([x, y, 0.0], [tx, ty, 0.0], [0.0, 0.0, 1.0]),
                circle([0.0, 0.0], radius),
            )
        })
        .collect();
    lofted(&list)
}

/// SolidCraft `a_bore_with_a_short_overrun_stays_inside_its_tube`
/// (`crates/engine/src/tests/loft_spacing.rs`): 14 circles of radius 18 on a quarter arc of
/// radius 100 and one more 5 past each end: the bore stays within its radius of the arc's
/// plane (it used to reach z = 88) and is the torus quarter and the two straight runs,
/// `pi 18^2 (100 pi / 2 + 10)`, within 2e-3.
#[test]
fn a_bore_with_a_short_overrun_stays_inside_its_tube() {
    let b = spaced_tube(18.0, 100.0, PI / 2.0, 14, 5.0);
    clean(&b, "bore");
    let [lo, hi] = bbox(&b);
    assert!(
        hi[2] < 18.0 + 0.1 && lo[2] > -18.0 - 0.1,
        "z {} to {}",
        lo[2],
        hi[2]
    );
    let want = PI * 18.0 * 18.0 * (100.0 * PI / 2.0 + 10.0);
    assert!(rel(volume(&b), want) < 2e-3, "{} vs {want}", volume(&b));
}

/// SolidCraft `a_hollow_elbow_is_cut_for_any_number_of_sections`
/// (`crates/engine/src/tests/loft_spacing.rs`): an elbow of radius 30 lofted round an arc of 100
/// through 5 to 14 sections, less the bore of radius 18 (5 past each end), is one body, the
/// torus part `pi (30^2 - 18^2) 100 angle` within 3e-3 for each count.
#[test]
fn a_hollow_elbow_is_cut_for_any_number_of_sections() {
    for (degrees, sections) in [
        (60.0, 5),
        (60.0, 7),
        (90.0, 10),
        (90.0, 14),
        (120.0, 7),
        (120.0, 13),
    ] {
        let angle = f64::to_radians(degrees);
        let outer = spaced_tube(30.0, 100.0, angle, sections, 0.0);
        let inner = spaced_tube(18.0, 100.0, angle, sections, 5.0);
        let hollow = op(&outer, &inner, BooleanOp::Subtract);
        clean(&hollow, "hollow elbow");
        assert_eq!(solids(&hollow), 1, "{degrees} degrees, {sections} sections");
        let want = PI * (900.0 - 324.0) * 100.0 * angle;
        assert!(
            rel(volume(&hollow), want) < 3e-3,
            "{degrees} degrees, {sections} sections: {} vs {want}",
            volume(&hollow)
        );
    }
}

/// The bend of `flush_join_loft.rs`: radius 300, turning 20 degrees.
const BEND: f64 = 300.0;
const TURN: f64 = 20.0 * PI / 180.0;

/// Sketch coordinates to nine decimals, as a design's own are (`flush_join_loft.rs`'s `r9`).
fn r9(x: f64) -> f64 {
    (x * 1e9).round() / 1e9
}

/// The section plane at bend angle `a`, `over` along the axis past it: x up (Z), y across.
fn bend_plane(a: f64, over: f64) -> Frame {
    let (tx, ty) = (a.cos(), a.sin());
    frame(
        [
            r9(BEND * a.sin() + over * tx),
            r9(BEND * (1.0 - a.cos()) + over * ty),
            0.0,
        ],
        [tx, ty, 0.0],
        [0.0, 0.0, 1.0],
    )
}

/// The half annulus above z = 0 between `r_in` and `r_out`, in a bend plane's coordinates.
fn half_annulus(r_in: f64, r_out: f64) -> Vec<Segment> {
    let (ri, ro) = (r9(r_in), r9(r_out));
    vec![
        arc3([0.0, -ro], [ro, 0.0], [0.0, ro]),
        Segment::line(p2(0.0, ro), p2(0.0, ri)),
        arc3([0.0, ri], [ri, 0.0], [0.0, -ri]),
        Segment::line(p2(0.0, -ri), p2(0.0, -ro)),
    ]
}

/// SolidCraft `a_flange_flush_with_the_end_of_a_bent_tapered_tube_joins`
/// (`crates/engine/src/tests/flush_join_loft.rs`, #1391): a half tube lofted through three
/// sections along a bend of 300 turning 20 degrees, its bore growing from 60 to 75 (wall 6),
/// and a flange (3 into the wall, 25 beyond it, 8 thick) extruded back from the tube's end
/// plane and joined: its front face is coplanar with the tube's end face, whose neighbours
/// are the loft's curved, leaning walls ("Union: no result" in SolidCraft). The reference is
/// the same flange standing 2 past the end plane, less what it adds beyond that plane (the
/// half annulus 2 deep): the flush join is that within 3e-4, one clean body with nothing
/// past the end plane (its vertices, within the resolution).
#[test]
fn a_flange_flush_with_the_end_of_a_bent_tapered_tube_joins() {
    let (r0, r1, wall) = (60.0, 75.0, 6.0);
    let sections: Vec<Section> = (0..3)
        .map(|i| {
            let t = f64::from(i) / 2.0;
            let r_in = r0 + (r1 - r0) * t;
            Section::new(bend_plane(TURN * t, 0.0), half_annulus(r_in, r_in + wall))
        })
        .collect();
    let tube = lofted(&sections);
    clean(&tube, "tube");
    let (r_in, r_out) = (r1 + 3.0, r1 + wall + 25.0);
    let joined = |over: f64| {
        let f = bend_plane(TURN, over);
        let flange = super::body(
            with_cx(|cx| {
                scx_make::extrude(
                    &region(half_annulus(r_in, r_out), vec![]),
                    &f,
                    Span::new(mm(-(8.0 + over)), mm(0.0)),
                    cx,
                )
            }),
            "flange",
        );
        op(&tube, &flange, BooleanOp::Union)
    };
    let footprint = PI / 2.0 * (r_out * r_out - r_in * r_in);
    let reference = volume(&joined(2.0)) - 2.0 * footprint;
    let flush = joined(0.0);
    clean(&flush, "flush join");
    assert_eq!(solids(&flush), 1);
    let v = volume(&flush);
    assert!(rel(v, reference) < 3e-4, "{v} against {reference}");
    let (o, n) = (
        v3(BEND * TURN.sin(), BEND * (1.0 - TURN.cos()), 0.0),
        v3(TURN.cos(), TURN.sin(), 0.0),
    );
    let beyond = flush
        .vertices()
        .map(|v| {
            let q = v.point() - scx_num::vector3d::Point3::ORIGIN - o;
            q.dot(n)
        })
        .fold(f64::MIN, f64::max);
    assert!(
        beyond < 1e-6,
        "the join reaches {beyond} past the end plane"
    );
}

/// A section of the grid PF6872 was found on: a 20 x 10 rectangle or a circle of radius 10,
/// `k` times as large, centred at `o` on XY turned `tilt` degrees about x.
fn grid_section(round: bool, o: [f64; 3], tilt: f64, k: f64) -> Section {
    let (s, c) = tilt.to_radians().sin_cos();
    let sides = if round {
        circle([0.0; 2], 10.0 * k)
    } else {
        super::rect([-10.0 * k, -5.0 * k], [10.0 * k, 5.0 * k])
    };
    Section::new(frame(o, [0.0, -s, c], [1.0, 0.0, 0.0]), sides)
}

/// Lofts on level sections, 10 apart, to a point 40 to the side (PF6872). At their chord
/// lengths the skin rises past the point and comes back down through itself, so the sections are
/// placed at their heights: the slice at height `h v` is the first section `s(v)` times as large,
/// `s` the quadratic through 1, `k` and 0 at 0, `10 / h` and 1, and the volume is
/// `area h (integral of s^2)`, which five even places give exactly. With the point overhead the
/// skin rises past it too and comes back inside itself, a dimple: it stays the pin's.
#[test]
fn a_loft_to_a_point_that_would_sink_into_itself_is_placed_by_height() {
    let made = |round, k, apex: [f64; 3]| {
        let sections = [
            grid_section(round, [0.0; 3], 0.0, 1.0),
            grid_section(round, [0.0, 0.0, 10.0], 0.0, k),
        ];
        let to = scx_num::vector3d::Point3::from_array(apex);
        with_cx(|cx| loft_to_point(&sections, to, LoftEnd::Free, cx)).unwrap()
    };
    for (round, k, h) in [
        (false, 0.3, 12.0),
        (false, 1.0, 12.0),
        (false, 2.0, 12.0),
        (false, 1.0, 30.0),
        (true, 0.3, 12.0),
        (true, 1.0, 12.0),
        (true, 2.0, 12.0),
    ] {
        let b = made(round, k, [40.0, 0.0, h]).body;
        let m = 10.0 / h;
        let s = |v: f64| {
            let (first, second) = ((v - m) * (v - 1.0) / m, v * (v - 1.0) / (m * (m - 1.0)));
            (first + k * second).powi(2)
        };
        let boole = 7.0 * (s(0.0) + s(1.0)) + 32.0 * (s(0.25) + s(0.75)) + 12.0 * s(0.5);
        let area = if round { 100.0 * PI } else { 200.0 };
        let want = area * h * boole / 90.0;
        clean(&b, &format!("{round} {k} {h}"));
        assert!(
            rel(volume(&b), want) < 1e-6,
            "{round} {k} {h}: {} vs {want}",
            volume(&b)
        );
    }
    for (round, want) in [(false, 2642.232738), (true, 4144.284510)] {
        let b = made(round, 1.0, [0.0, 0.0, 12.0]).body;
        assert!(rel(volume(&b), want) < 1e-6, "{round}: {}", volume(&b));
    }
}

/// The slices of a loft to a point placed by height that thin to nothing on the way (PF6872): with a
/// second section `k = 0.01` times the first and the point at `h = 12` its scale is
/// `(1 - v)(1 - 141 v / 125)`, so the loft is one point at `v = 125 / 141`, and two lobes that share a
/// vertex there (`loft_neck`). Narrowed one way alone it is a segment there, along which the wall
/// meets itself: refused.
#[test]
fn a_loft_to_a_point_that_thins_to_nothing_on_the_way_is_refused() {
    use scx_make::loft::{LoftError, LoftRefusal};
    let rect = |a: f64, b: f64| super::rect([-a, -b], [a, b]);
    let level = |z: f64, sides| {
        Section::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            sides,
        )
    };
    let to = scx_num::vector3d::Point3::new(40.0, 0.0, 12.0);
    let sections = [level(0.0, rect(10.0, 5.0)), level(10.0, rect(10.0, 0.05))];
    match with_cx(|cx| loft_to_point(&sections, to, LoftEnd::Free, cx)) {
        Err(scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Pinched { at }))) => {
            assert!((at - 125.0 / 141.0).abs() < 1e-9, "{at}");
        }
        other => panic!("{other:?}"),
    }
    // The same at the chord lengths, the point overhead or a little to the side.
    for (a, b, x, want) in [
        (0.1, 5.0, 5.0, 0.676200),
        (10.0, 0.05, 5.0, 0.535697),
        (0.1, 5.0, 0.0, 0.750295),
        (10.0, 0.05, 0.0, 0.533649),
    ] {
        let sections = [level(0.0, rect(10.0, 5.0)), level(10.0, rect(a, b))];
        let to = scx_num::vector3d::Point3::new(x, 0.0, 12.0);
        match with_cx(|cx| loft_to_point(&sections, to, LoftEnd::Free, cx)) {
            Err(scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Pinched { at }))) => {
                assert!((at - want).abs() < 1e-6, "{a} {b} {x}: {at}");
            }
            other => panic!("{a} {b} {x}: {other:?}"),
        }
    }
    // The second circle turned 30 degrees: one slice is a segment 2.2 to 4.4 mm long, which the wall
    // passes through itself along. Beside it the winding number about points within the loft is
    // -1 with free ends, and 2 with a square start.
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    for (end, x, h, want) in [
        (LoftEnd::Free, 0.0, 30.0, 0.780172),
        (LoftEnd::Free, 5.0, 30.0, 0.761198),
        (LoftEnd::Free, 40.0, 30.0, 0.374494),
        (LoftEnd::Free, 40.0, 12.0, 0.415071),
        (square, 0.0, 30.0, 0.510726),
        (square, 5.0, 30.0, 0.501880),
        (square, 40.0, 30.0, 0.282793),
        (square, 40.0, 12.0, 0.309381),
    ] {
        let sections = [
            level(0.0, circle([0.0; 2], 10.0)),
            grid_section(true, [0.0, 0.0, 10.0], 30.0, 0.3),
        ];
        let to = scx_num::vector3d::Point3::new(x, 0.0, h);
        match with_cx(|cx| loft_to_point(&sections, to, end, cx)) {
            Err(scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Pinched { at }))) => {
                assert!((at - want).abs() < 1e-6, "{end:?} {x} {h}: {at}");
            }
            other => panic!("{end:?} {x} {h}: {other:?}"),
        }
    }
    // With the point overhead the skin at the chord lengths has such a neck: two lobes, where the pin
    // builds one wall through the point.
    let sections = [
        level(0.0, circle([0.0; 2], 10.0)),
        level(10.0, circle([0.0; 2], 0.1)),
    ];
    let over = scx_num::vector3d::Point3::new(0.0, 0.0, 12.0);
    let b = with_cx(|cx| loft_to_point(&sections, over, LoftEnd::Free, cx)).unwrap();
    assert!(volume(&b.body) > 0.0);
}

/// A rectangle, a thin section above it and a point: by the heights the width goes through 0 between
/// the section and the point, so the solid would be inside out from there on. Where the section's
/// two ends differ, no slice is thin when it turns over, and the loft is refused all the same
/// (PF6872). By height the half width is `5 L0 + w L1` over the heights 0, 10 and 12, below 0 near
/// the point for `w = 0.05` and above it all the way for `w = 1.5`, whose volume is that of the
/// product of the two half widths.
#[test]
fn a_loft_that_turns_over_on_its_way_to_the_point_is_refused() {
    use scx_make::loft::{LoftError, LoftRefusal};
    let made = |x: f64, a: f64, w: f64, e: f64| {
        let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let thin = [[-a, -w - e], [a, e - w], [a, w - e], [-a, w + e]];
        let sections = [
            Section::new(at(0.0), super::rect([-10.0, -5.0], [10.0, 5.0])),
            Section::new(at(10.0), poly(&thin)),
        ];
        let to = scx_num::vector3d::Point3::new(x, 0.0, 12.0);
        with_cx(|cx| loft_to_point(&sections, to, LoftEnd::Free, cx))
    };
    let wide = [10.0, 1.0].into_iter();
    for (a, e) in wide.flat_map(|a| [4.4840e-6, 6.0534e-6, 1.2171e-4, 1.0e-2].map(|e| (a, e))) {
        match made(40.0, a, 0.05, e) {
            Err(scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::TurnsOver { at }))) => {
                assert!(at > 0.8 && at < 1.0, "{e}: {at}");
            }
            other => panic!("{a} {e}: {other:?}"),
        }
    }
    // With the point overhead or near it the skin keeps the chord lengths, whose slices are level
    // too, and a section ten times as wide turns over as well.
    for (x, w, e) in [0.0, 5.0]
        .into_iter()
        .flat_map(|x| [0.05, 0.5].map(|w| (x, w)))
        .flat_map(|(x, w)| [4.4840e-6, 1.2171e-4].map(|e| (x, w, e)))
    {
        match made(x, 10.0, w, e) {
            Err(scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::TurnsOver {
                ..
            }))) => {}
            other => panic!("{x} {w} {e}: {other:?}"),
        }
        assert!(made(x, 10.0, 1.5, e).is_ok(), "{x} {e}");
    }
    for e in [0.0, 1.0e-2] {
        let b = made(40.0, 10.0, 1.5, e).unwrap();
        // 4 a(z) b(z), a and b through (10, 10, 0) and (5, 1.5, 0) at 0, 10 and 12
        let through = |[p, q]: [f64; 2], z: f64| {
            p * (z - 10.0) * (z - 12.0) / 120.0 - q * z * (z - 12.0) / 20.0
        };
        let area = |z: f64| 4.0 * through([10.0, 10.0], z) * through([5.0, 1.5], z);
        // of degree 4: Simpson's rule on many parts
        let n = 2000;
        let h = 12.0 / f64::from(n);
        let want: f64 = (0..n)
            .map(|i| {
                let z = f64::from(i) * h;
                (area(z) + 4.0 * area(z + 0.5 * h) + area(z + h)) * h / 6.0
            })
            .sum();
        assert!((volume(&b.body) - want).abs() < 1e-6, "{e}: {want}");
    }
}

/// An L is seen whole from no point near its middle, so a loft to a point that goes by height
/// owes that its slices are free of themselves (PF6872). A circle's owes that they are apart: its
/// stored rows are level but for rounding, which is no proof. A rectangle's is proved.
#[test]
fn a_loft_placed_by_height_owes_only_what_is_not_proved_of_its_slices() {
    use scx_num::cert::Owed;
    let corners = [
        [-10.0, -5.0],
        [10.0, -5.0],
        [10.0, 5.0],
        [9.0, 5.0],
        [9.0, -4.0],
        [-10.0, -4.0],
    ];
    let ell = || poly(&corners);
    let to = scx_num::vector3d::Point3::new(40.0, 0.0, 12.0);
    let owed = |sides: [Vec<Segment>; 2]| {
        let [a, b] = sides;
        let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sections = [Section::new(at(0.0), a), Section::new(at(10.0), b)];
        let made = with_cx(|cx| loft_to_point(&sections, to, LoftEnd::Free, cx)).unwrap();
        made.body.noted().contains(&scx_num::cert::Basis::Sampled {
            owed: Owed::HeightSlices,
        })
    };
    assert!(owed([ell(), ell()]));
    let rect = || super::rect([-10.0, -5.0], [10.0, 5.0]);
    assert!(!owed([rect(), rect()]));
    let round = || circle([0.0; 2], 10.0);
    assert!(owed([round(), round()]));
}

/// Lofts whose wall comes back through an end face between their sections, or whose
/// neighbouring walls change places along the rail between them (PF6872), refused by name; the
/// pin builds each (`bug:loft-walls-cross-between-sections`). Beside each stands a loft of the
/// same kind that is a solid, one with flat walls whose skin alone changes places.
#[test]
fn a_loft_whose_walls_cross_between_its_sections_is_refused() {
    use scx_make::loft::{LoftError, LoftRefusal};
    let two = |round, tilt, y, z, k| {
        vec![
            grid_section(round, [0.0; 3], 0.0, 1.0),
            grid_section(round, [0.0, y, z], tilt, k),
        ]
    };
    let three = |round, [h, y, k, t1, t2, z]: [f64; 6]| {
        vec![
            grid_section(round, [0.0; 3], 0.0, 1.0),
            grid_section(round, [0.0, y, h], t1, k),
            grid_section(round, [0.0, -20.0, z], t2, 1.0),
        ]
    };
    let made = |s: &[Section]| {
        with_cx(|cx| loft(s, &Loft::new(LoftRules::as_saved()), cx)).map(|m| m.body)
    };
    let refused = |s: &[Section]| match made(s) {
        Err(scx_make::MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("{other:?}"),
    };
    for s in [
        two(true, 90.0, -12.0, 2.0, 0.3),
        three(true, [0.5, 0.0, 0.4, 0.0, 30.0, 20.0]),
        three(true, [0.5, 20.0, 1.0, 20.0, 30.0, 20.0]),
    ] {
        assert!(matches!(refused(&s), LoftRefusal::BackThroughEnd { .. }));
    }
    let s = three(false, [0.5, 20.0, 0.4, 0.0, 30.0, 20.0]);
    assert!(matches!(refused(&s), LoftRefusal::WallsCross { .. }));
    for s in [
        two(true, 15.0, -30.0, 2.0, 0.3),
        two(false, 45.0, -30.0, 2.0, 1.0),
        three(true, [0.5, 0.0, 1.0, 0.0, 30.0, 20.0]),
        three(false, [0.5, 0.0, 1.0, 20.0, 30.0, 20.0]),
    ] {
        clean(&made(&s).unwrap(), "a solid");
    }
}
