// Written for solidcorex. Apache-2.0.
//! SolidCraft's round tests on boxes, pins and rings (`crates/kernel-solidcore/src/tests.rs`,
//! `issue_871_tests.rs`, `surface_kind.rs`, `smooth_edges.rs` and `placement_tests.rs` at
//! 3ca17ff6e4), each against a closed form, a refusal or the body's own reads.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_num::fmath;

use scx_bodyq::{JoinTolerances, join};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::Surface;

use scx_blend::{BlendOptions, GeomError, InsertError, TurnChoice};
use scx_num::error::ErrorKind;

use super::{
    BlendAsk, blend, block, chain, cut, cylinder, edges_at, extrude_on, faces, fillet, full_clean,
    mm, p2, p3, round_ask, union, vol, with_cx,
};
use super::{close_abs, moved, no_findings};

/// `tests.rs::box_fillet_cut_volume`. A 40 × 30 × 20 box with one upright edge rounded 3 takes
/// off (9 − 9π/4) of section along 20, seven faces; a Ø10 hole through it takes π 25 · 20 more.
#[test]
fn box_fillet_cut_volume() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let f = fillet(&b, &[p3(0.0, 0.0, 10.0)], 3.0).unwrap();
    full_clean(&f, "rounded");
    let want = 24000.0 - (9.0 - PI * 9.0 / 4.0) * 20.0;
    close_abs(vol(&f), want, 1e-9 * want, "rounded");
    assert_eq!(faces(&f), 7);
    let hole = cylinder([20.0, 15.0, -5.0], [0.0, 0.0, 1.0], 5.0, 30.0);
    let c = cut(&f, &hole);
    full_clean(&c, "holed");
    let want = want - PI * 25.0 * 20.0;
    close_abs(vol(&c), want, 1e-9 * want, "holed");
}

/// `tests.rs::a_small_rim_round_builds_on_a_primitive_cylinder_as_on_an_extruded_one` (#16748).
/// A small round of a Ø20 × 20 cylinder's rim builds whether the cylinder is the primitive or an
/// extruded circle. Pappus: π R² h − 2π (R − r (10 − 3π) / (3 (4 − π))) (1 − π/4) r²
/// (SolidCraft's 6283.050770054479 and 6279.851997607429).
#[test]
fn a_small_rim_round_builds_on_a_primitive_cylinder_as_on_an_extruded_one() {
    let (big, height) = (10.0, 20.0);
    let primitive = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, height);
    let circle = vec![Segment::circle(p2(0.0, 0.0), big, Sense::Forward)];
    let extruded = extrude_on(&Frame::WORLD, circle, vec![], 0.0, height);
    let rim = p3(
        big * fmath::cos(FRAC_PI_4),
        big * fmath::sin(FRAC_PI_4),
        height,
    );
    for r in [0.1f64, 0.5] {
        let xbar = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        let want = PI * big * big * height - 2.0 * PI * (big - xbar) * (1.0 - FRAC_PI_4) * r * r;
        for (name, body) in [("primitive", &primitive), ("extruded", &extruded)] {
            let round =
                fillet(body, &[rim], r).unwrap_or_else(|e| panic!("{name}, round {r}: {e:?}"));
            full_clean(&round, &format!("{name}, round {r}"));
            close_abs(
                vol(&round),
                want,
                1e-9 * want,
                &format!("{name}, round {r}"),
            );
        }
    }
}

/// The 20 mm cube less the R21 round of one edge, wider than its faces: the round runs past
/// both faces onto their tangent sides. In the section, the disc of radius 21 about the far
/// corner, inside the square: 20 ∫₁^√440 (√(441 − u²) − 1) du (SolidCraft's 6107.529370).
fn round_wider_than_its_faces() -> f64 {
    let f = |u: f64| 0.5 * (u * (441.0 - u * u).sqrt() + 441.0 * fmath::asin(u / 21.0));
    let w = 440f64.sqrt();
    20.0 * (f(w) - f(1.0) - (w - 1.0))
}

/// `tests.rs::a_round_wider_than_its_faces_overflows_onto_its_tangent_sides`.
#[test]
fn a_round_wider_than_its_faces_overflows_onto_its_tangent_sides() {
    let want = round_wider_than_its_faces();
    let b = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let out = fillet(&b, &[p3(10.0, 0.0, 0.0)], 21.0).unwrap();
    full_clean(&out, "R21");
    close_abs(vol(&out), want, 1e-9 * want, "R21");
}

/// `tests.rs::a_corner_round_wider_than_its_faces_overflows_and_takes_the_corners_other_edges`.
/// R21 with R5 on the other two edges at the corner, one blend: the R21 overflows and takes
/// both faces beside its edge, with the R5 edges on them. SolidCraft drops the R5 picks (the
/// body is R21's alone); scx carries their intent onto what takes the faces' place (the
/// selection-intent ruling, PF2689/PF2797), so it removes more than R21 alone, and no more
/// than two whole R5 rounds of the cube's edges besides.
#[test]
fn a_corner_round_wider_than_its_faces_overflows_and_takes_the_corners_other_edges() {
    let b = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let asks: Vec<BlendAsk> = [
        (p3(10.0, 0.0, 0.0), 21.0),
        (p3(0.0, 10.0, 0.0), 5.0),
        (p3(0.0, 0.0, 10.0), 5.0),
    ]
    .iter()
    .map(|(p, r)| round_ask(edges_at(&b, &[*p]), *r))
    .collect();
    let out = blend(&b, &asks).unwrap();
    full_clean(&out, "R21 with R5s");
    let alone = round_wider_than_its_faces();
    let r5 = 20.0 * 25.0 * (1.0 - FRAC_PI_4);
    let v = vol(&out);
    assert!(
        v < alone - 1e-6 && v > alone - 2.0 * r5,
        "R21 with R5s: {v}, R21 alone {alone}"
    );
}

/// The part from #871: a plate with a narrower block on top and a window through both.
fn part_871() -> Brep {
    let (a, b) = (12.744_373_655_385_26, 22.692_759_633_669_36);
    let base = block([9.5, 8.0, 0.0], [23.5, 29.5, 10.0]);
    let top = block([9.5, a, 10.0], [23.5, b, 20.0]);
    let window = block([9.5, 14.0, 7.0], [23.5, 19.2, 14.1]);
    cut(&union(&base, &top), &window)
}

/// Every edge of both end faces of [`part_871`].
fn edges_871() -> Vec<Point3> {
    let yz = [
        (12.744_373_655_385_26, 15.0),
        (10.372_186_827_692_63, 10.0),
        (8.0, 5.0),
        (18.75, 0.0),
        (29.5, 5.0),
        (26.096_379_816_834_68, 10.0),
        (22.692_759_633_669_36, 15.0),
        (17.718_566_644_527_31, 20.0),
        (16.6, 7.0),
        (14.0, 10.55),
        (16.6, 14.100_000_000_000_001),
        (19.200_000_000_000_003, 10.55),
    ];
    [23.5, 9.5]
        .iter()
        .flat_map(|x| yz.iter().map(move |(y, z)| p3(*x, *y, *z)))
        .collect()
}

/// `issue_871_tests.rs::overlapping_rounds_are_refused`. Radius 1 on both the window's edges
/// and the block's sides: the wall between them is 1.26 mm thick, so the rounds overlap. Refused
/// (SolidCraft's corner build made a body whose end faces' loops crossed, #871). Below half the
/// wall, r 0.5, they fit: each end face's outline moved in, the corner terms cancelling, both
/// ends removing 2 L r² (1 − π/4), L = 2 (21.5 + 20) + 2 (5.2 + 7.1) (SolidCraft's
/// `rounds_that_fit_are_closed`).
#[test]
fn overlapping_rounds_are_refused() {
    let p = part_871();
    let (a, top) = (12.744_373_655_385_26, 22.692_759_633_669_36);
    let part_volume = 14.0 * (21.5 * 10.0 + (top - a) * 10.0 - 5.2 * 7.1);
    full_clean(&p, "part");
    close_abs(vol(&p), part_volume, 1e-9 * part_volume, "part");
    match fillet(&p, &edges_871(), 1.0) {
        Ok(b) => panic!("a fillet whose rounds overlap built: {} faces", faces(&b)),
        Err(e) => assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}"),
    }
    // SolidCraft's corners are mitred (its owner's ruling of 2026-10-30); scx's default
    // swings the concave turns on the ball, so the closed form is asked for by its turn.
    let r = 0.5;
    let ask = round_ask(edges_at(&p, &edges_871()), r);
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let b = with_cx(|cx| scx_blend::blend_with(&p, &[ask], &opts, cx))
        .unwrap()
        .done
        .body;
    full_clean(&b, "r 0.5");
    let length = 2.0 * (21.5 + 20.0) + 2.0 * (5.2 + 7.1);
    let want = part_volume - 2.0 * length * r * r * (1.0 - FRAC_PI_4);
    close_abs(vol(&b), want, 1e-7 * part_volume, "r 0.5");
}

/// `issue_871_tests.rs::a_small_round_on_a_long_pin_is_not_refused_as_crossed` (#19687). A
/// 0.05 mm round of the top rim of a Ø1 × 1000 mm pin, with a 0.12 mm square notch on the rim
/// and a Ø0.1 mm boss in the middle, fits. It removes what the round of the unnotched rim
/// would, 2π (R − x̄) A (A = (1 − π/4) r², x̄ the section's centroid in from the rim), less the
/// notch's 0.12 mm of rim and plus its three edges' 0.24 mm, each at A per length; the corners
/// make up the rest (within 1 %).
#[test]
fn a_small_round_on_a_long_pin_is_not_refused_as_crossed() {
    let pin = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.5, 1000.0);
    let notch = block([-0.06, 0.44, 999.5], [0.06, 0.56, 1000.0]);
    let boss = cylinder([0.0, 0.0, 1000.0], [0.0, 0.0, 1.0], 0.05, 0.4);
    let p = union(&cut(&pin, &notch), &boss);
    let y = (0.5f64 * 0.5 - 0.06 * 0.06).sqrt();
    let picks = [
        p3(0.0, -0.5, 1000.0),
        p3(0.0, 0.44, 1000.0),
        p3(-0.06, (0.44 + y) / 2.0, 1000.0),
        p3(0.06, (0.44 + y) / 2.0, 1000.0),
    ];
    let r = 0.05;
    let b = fillet(&p, &picks, r).unwrap();
    full_clean(&b, "rounded pin");
    let area = (1.0 - FRAC_PI_4) * r * r;
    let xbar = (r * r * r / 2.0 - PI * r * r / 4.0 * (r - 4.0 * r / (3.0 * PI))) / area;
    let expected = 2.0 * PI * (0.5 - xbar) * area + (0.24 - 0.12) * area;
    let removed = vol(&p) - vol(&b);
    close_abs(removed, expected, 0.01 * expected, "removed");
}

/// The upper half of a torus (centre circle radius `major`, tube Ø1) turned 90° about z, a
/// Ø0.12 mm notch 0.25 mm deep centred on the outer rim of its flat face at +x, and that rim
/// and the notch's edge rounded at 0.05 mm (#24998).
fn notched_half_ring_rounded(major: f64) -> Brep {
    let t = with_cx(|cx| scx_make::torus(&Frame::WORLD, mm(major), mm(0.5), cx))
        .unwrap()
        .body;
    let t = moved(
        &t,
        &Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), FRAC_PI_2).unwrap(),
    );
    let m = major + 2.0;
    let half = cut(&t, &block([-m, -m, -1.5], [m, m, 0.0]));
    let notch = cylinder([major + 0.5, 0.0, 0.0], [0.0, 0.0, 1.0], 0.06, 0.25);
    let p = cut(&half, &notch);
    full_clean(&p, "notched half ring");
    let b = fillet(
        &p,
        &[p3(0.0, -(major + 0.5), 0.0), p3(major + 0.44, 0.0, 0.0)],
        0.05,
    )
    .unwrap_or_else(|e| panic!("ring {major}: {e:?}"));
    no_findings(&b, "rounded half ring", "PF3031");
    b
}

/// `issue_871_tests.rs::a_small_round_on_a_large_thin_ring_is_not_refused_as_crossed`
/// (#24998). Only the ring's length changes with its centre circle's radius R, so the volume is
/// a R + b, a the half tube's section swept round the axis, π² r², less the rim round's section
/// S swept round it, 2π S: S = r² θ / 2 − c ρ / 2 − ρ² (π/2 + θ) / 2 with ρ = 0.05,
/// c = √((r − ρ)² − ρ²), θ = atan(ρ / c). The Ø1000 body is 400 a more than the Ø200 one.
#[test]
fn a_small_round_on_a_large_thin_ring_is_not_refused_as_crossed() {
    let (r, rho) = (0.5f64, 0.05f64);
    let c = ((r - rho) * (r - rho) - rho * rho).sqrt();
    let theta = fmath::atan(rho / c);
    let s = r * r * theta / 2.0 - c * rho / 2.0 - rho * rho * (FRAC_PI_2 + theta) / 2.0;
    let a = PI * PI * r * r - 2.0 * PI * s;
    let small = vol(&notched_half_ring_rounded(100.0));
    let large = vol(&notched_half_ring_rounded(500.0));
    close_abs(large - small, 400.0 * a, 1e-3, "large less small");
}

/// PF3031: the rounded half ring of
/// [`a_small_round_on_a_large_thin_ring_is_not_refused_as_crossed`] checks clean in full: the
/// mitre at the notch, where the crease closes to the flat face's plane, is decided by a ball
/// at the crease's unbanded end.
#[test]
fn a_rounded_half_ring_checks_clean() {
    for major in [100.0, 500.0] {
        full_clean(&notched_half_ring_rounded(major), "rounded half ring");
    }
}

/// `surface_kind.rs::a_fillet_face_is_recognized_as_a_torus` (#11876). The top rim of a
/// Ø10 × 10 cylinder rounded 2: one face is a torus, major radius 3 and minor 2.
#[test]
fn a_fillet_face_is_recognized_as_a_torus() {
    let cyl = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    let rounded = fillet(&cyl, &[p3(5.0, 0.0, 10.0)], 2.0).unwrap();
    full_clean(&rounded, "rounded rim");
    let tori: Vec<(Length, Length)> = rounded
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.major(), t.minor())),
            _ => None,
        })
        .collect();
    assert_eq!(tori.len(), 1, "found: {tori:?}");
    close_abs(tori[0].0.mm(), 3.0, 1e-9, "major radius");
    close_abs(tori[0].1.mm(), 2.0, 1e-9, "minor radius");
}

/// `smooth_edges.rs::a_filleted_boxs_tangent_joins_are_drawn_and_its_corners_creases`. A
/// 20 × 20 × 10 box with its top edges and one upright edge rounded 3: every round meets its
/// faces and its neighbours tangentially, so those joins are no crease; the box's own edges
/// (the bottom rim and the three square uprights) and the mitres where two top rounds meet over
/// a square corner are creases. (SolidCraft read its display mesh's edge flags; here each edge's
/// join is proved on the faces.)
#[test]
fn a_filleted_boxs_tangent_joins_are_drawn_and_its_corners_creases() {
    let b = block([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let picks = [
        p3(10.0, 0.0, 10.0),
        p3(20.0, 10.0, 10.0),
        p3(10.0, 20.0, 10.0),
        p3(0.0, 10.0, 10.0),
        p3(20.0, 20.0, 5.0),
    ];
    let rounded = fillet(&b, &picks, 3.0).unwrap();
    full_clean(&rounded, "rounded box");
    let tol = JoinTolerances {
        gap: mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
    };
    let corner = |p: Point3| {
        [p.x, p.y]
            .iter()
            .all(|c| c.abs() < 1e-6 || (c - 20.0).abs() < 1e-6)
    };
    let (mut creases, mut tangent) = (0, 0);
    for e in rounded.edges() {
        let (a, z) = (e.start().point(), e.end().point());
        let bottom = a.z.abs() < 1e-6 && z.z.abs() < 1e-6;
        let square_upright = corner(a) && corner(z) && (a.z - z.z).abs() > 1.0;
        let mitre =
            (corner(a) && (z.z - 10.0).abs() < 1e-6) || (corner(z) && (a.z - 10.0).abs() < 1e-6);
        let j = join(
            &rounded,
            e.id(),
            &tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let want = bottom || square_upright || mitre;
        assert_eq!(
            j.crease(1e-6),
            want,
            "edge {a:?}..{z:?}: only the box's edges and the mitres are creases: {j:?}"
        );
        if want {
            creases += 1;
        } else {
            assert!(
                j.tangent(),
                "edge {a:?}..{z:?}: a round's join is tangent: {j:?}"
            );
            tangent += 1;
        }
    }
    assert!(
        creases > 0 && tangent > 0,
        "{creases} creases, {tangent} tangent joins"
    );
}

/// The bodies [`a_rounded_body_moves_exactly_as_the_kernel_moves_it`] moves: a block with a
/// round of one edge, and a cylinder with its rim rounded.
fn rounded_bodies() -> Vec<(&'static str, Brep)> {
    let b = block([0.0, 0.0, 0.0], [30.0, 20.0, 10.0]);
    let c = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    vec![
        (
            "rounded block",
            fillet(&b, &[p3(15.0, 0.0, 10.0)], 3.0).unwrap(),
        ),
        (
            "rounded cylinder",
            fillet(&c, &[p3(5.0, 0.0, 10.0)], 2.0).unwrap(),
        ),
        (
            "rounded block corner",
            fillet(
                &b,
                &[
                    p3(15.0, 20.0, 10.0),
                    p3(30.0, 10.0, 10.0),
                    p3(30.0, 20.0, 5.0),
                ],
                3.0,
            )
            .unwrap(),
        ),
    ]
}

/// `placement_tests.rs::a_rounded_body_moves_exactly_as_the_kernel_moves_it`. A rounded body
/// moved by a translation and by a turn with a translation: the same topology, each vertex the
/// map of the source's, clean, the same volume; cut by the moved box it measures what the source
/// cut by the box does. (SolidCraft's own exact move of its records, and its procedural rounds'
/// bounds, are the app's; the move here is the kernel's.)
#[test]
fn a_rounded_body_moves_exactly_as_the_kernel_moves_it() {
    let maps = [
        Affine::translation(Vec3::new(290.0, 290.0, 0.0)),
        Affine::translation(Vec3::new(10.0, -20.0, 30.0))
            * Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), 0.7).unwrap(),
    ];
    let corner = block([-50.0, -50.0, 3.0], [50.0, 1.0, 50.0]);
    for (what, body) in rounded_bodies() {
        full_clean(&body, what);
        let before = vol(&body);
        let cut_before = vol(&cut(&body, &corner));
        for m in &maps {
            let placed = moved(&body, m);
            full_clean(&placed, what);
            assert_eq!(
                (
                    faces(&placed),
                    placed.edges().count(),
                    placed.vertices().count()
                ),
                (faces(&body), body.edges().count(), body.vertices().count()),
                "{what}"
            );
            for (a, b) in body.vertices().zip(placed.vertices()) {
                assert!((m.apply(a.point()) - b.point()).length() < 1e-9, "{what}");
            }
            close_abs(vol(&placed), before, 1e-9 * before, what);
            let moved_cut = vol(&cut(&placed, &moved(&corner, m)));
            close_abs(
                moved_cut,
                cut_before,
                1e-9 * before,
                &format!("{what}: cut"),
            );
        }
    }
}

/// The bulged bar of [`a_foot_round_wider_than_a_narrow_concave_round_on_its_chain_is_refused_naming_it`]:
/// SolidCraft's profile in the plane through (0, 0, 3) spanned by x and z, turned a whole turn
/// about the x axis through that point. scx turns about the frame's y axis, so the frame's y
/// is world x and its x is world z: SolidCraft's (u, v) is (v, u) here.
fn bulged_bar() -> Brep {
    let f = Frame::new(
        p3(0.0, 0.0, 3.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    // Counter-clockwise: the axis side from (0, 30) down to (0, -30), out to the bulge, and up
    // round the arc through (22.5, 0) about (-70, 0), radius 92.5.
    let outer = vec![
        Segment::line(p2(0.0, 30.0), p2(0.0, -30.0)),
        Segment::line(p2(0.0, -30.0), p2(17.5, -30.0)),
        Segment::arc(
            p2(-70.0, 0.0),
            p2(17.5, -30.0),
            p2(17.5, 30.0),
            Sense::Forward,
        ),
        Segment::line(p2(17.5, 30.0), p2(0.0, 30.0)),
    ];
    let region = scx_planar::Region::new(
        outer,
        Vec::new(),
        scx_brep::Document::default().resolution(),
    )
    .unwrap();
    with_cx(|cx| scx_make::revolve(&region, &f, scx_make::Turn::Full, cx))
        .unwrap()
        .body
}

/// PF3036: the bulged bar's face is a lemon of a spindle torus (the whole turn of its arc, a
/// procedural revolution), read through the torus's closed-form normal field: each rim where
/// it meets an end disc is a crease of acos(30 / 92.5) (the arc's normal at (17.5, 30) about
/// (-70, 0) against the disc's), not smooth, and convex; the seam across the face is smooth.
#[test]
fn the_bulged_bar_s_rims_are_read_on_its_spindle_face() {
    use scx_bodyq::{Convexity, Tangency, convex_mid, tangent_all_along};
    let bar = bulged_bar();
    let smooth = 0.5f64.to_radians();
    let want = fmath::acos(30.0 / 92.5);
    for x in [-30.0, 30.0] {
        // off the seam (the generator at y 0 above the axis)
        let rim = super::edge_at(&bar, p3(x, 17.5, 3.0));
        match tangent_all_along(&bar, rim, smooth, &mut Budget::unlimited(), &Stop::new()) {
            Ok(Tangency::NotTangent { angle, .. }) => {
                assert!(
                    angle.lo - 1e-9 <= want && want <= angle.hi + 1e-9,
                    "rim at x {x}: {angle:?} against {want}"
                );
            }
            other => panic!("rim at x {x}: {other:?}"),
        }
        assert_eq!(
            convex_mid(&bar, rim, smooth).unwrap(),
            Convexity::Convex,
            "rim at x {x}"
        );
    }
}

/// The stem of [`a_foot_round_wider_than_a_narrow_concave_round_on_its_chain_is_refused_naming_it`]
/// joined into the bulged bar, its six upright corners rounded 2.
fn stem_on_bar() -> Brep {
    let corners = [
        [21.54, -6.4],
        [13.71, 13.47],
        [-12.17, 14.52],
        [-21.5, -5.01],
        [-15.57, -15.06],
        [13.88, -15.91],
    ];
    // SolidCraft's arcs, each through three sketched points: (centre, radius) from corner k
    // to corner k + 1, counter-clockwise; the side from corner 4 to 5 is a line.
    let arcs = [
        Some(([-23.764857456221563, -12.77514513750452], 45.75120309514059)),
        Some((
            [-0.020515226704094107, -5.489318159144774],
            23.409032304869626,
        )),
        Some(([39.13116330153082, -21.98152348199092], 62.96165954449315)),
        Some(([-14.535971623535861, -7.675374301250519], 7.456668920769142)),
        None,
        Some(([14.49239208224037, -8.563320015768795], 7.372159171714493)),
    ];
    let outer: Vec<Segment> = (0..6)
        .map(|k| {
            let (a, b) = (corners[k], corners[(k + 1) % 6]);
            let (pa, pb) = (p2(a[0], a[1]), p2(b[0], b[1]));
            match arcs[k] {
                Some((c, r)) => {
                    for q in [a, b] {
                        let d = (fmath::powi(q[0] - c[0], 2) + fmath::powi(q[1] - c[1], 2)).sqrt();
                        assert!((d - r).abs() < 1e-9, "corner {q:?} off arc {k}: {d} vs {r}");
                    }
                    Segment::arc(p2(c[0], c[1]), pa, pb, Sense::Forward)
                }
                None => Segment::line(pa, pb),
            }
        })
        .collect();
    let stem = extrude_on(&Frame::WORLD, outer, Vec::new(), 10.0, 65.0);
    let body = union(&bulged_bar(), &stem);
    full_clean(&body, "bar and stem");
    let uprights: Vec<Point3> = corners.iter().map(|c| p3(c[0], c[1], 45.0)).collect();
    let body = fillet(&body, &uprights, 2.0).unwrap();
    full_clean(&body, "the stem's corners rounded");
    body
}

/// `tests.rs::a_foot_round_wider_than_a_narrow_concave_round_on_its_chain_is_refused_naming_it`.
/// A stem whose outline has three slight inward kinks (where its arcs meet) joined into the
/// bulged bar, its six upright corners rounded 2: at the kinks those rounds are concave faces a
/// fraction of a millimetre wide. A ball of 8 or of 5 does not roll inside a concave round of 2,
/// so the round of the stem's foot is refused as too large; any size scx names instead is under
/// 2 and builds. The foot's chain runs across the bar's spindle face (PF3036). A round of 2
/// itself is the next test.
#[test]
fn a_foot_round_wider_than_a_narrow_concave_round_on_its_chain_is_refused_naming_it() {
    let body = stem_on_bar();
    // SolidCraft's pick (-0.85, -15.48, 19.32) is 0.005 off the foot; its nearest point.
    let foot = chain(&body, &[p3(-0.850_162, -15.484_851, 19.318_505)]);
    assert_eq!(
        foot.len(),
        14,
        "the foot: six sides, six corner rounds and the bar's seam twice"
    );
    for r in [8.0, 5.0] {
        foot_round_refused(&body, &foot, r);
    }
}

/// [`a_foot_round_wider_than_a_narrow_concave_round_on_its_chain_is_refused_naming_it`] at 2,
/// the narrow round's own size: the pin refuses it as too large, naming no size. On the foot's
/// 0.1-long piece between the bar's spindle face and a concave corner round of 2 the ball's
/// centre is on the corner round's axis: it stands still there, touching the round along a
/// whole circle, and is refused by name before the march (row PF3263), naming no size.
#[test]
fn a_foot_round_as_wide_as_the_narrow_concave_round_on_its_chain_is_refused() {
    use scx_blend::{PlanError, TraceError};
    let body = stem_on_bar();
    let foot = chain(&body, &[p3(-0.850_162, -15.484_851, 19.318_505)]);
    match blend(&body, &[round_ask(foot.clone(), 2.0)]) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::StandsStill { edge, face },
            ..
        })) => {
            assert!(foot.contains(&edge), "{edge:?} is the foot's");
            let round = body.face(face).expect("the face named");
            match round.surface() {
                Surface::Cylinder(c) => assert!(
                    (c.radius().mm() - 2.0).abs() <= 1e-12,
                    "a corner round of 2: {c:?}"
                ),
                other => panic!("a corner round: {other:?}"),
            }
        }
        other => panic!("refused as a ball standing still: {other:?}"),
    }
}

/// A round of `r` on the foot of [`stem_on_bar`] refused as too large, naming a size under the
/// narrow round's 2 that builds, or refused outright, naming no size. A face curving tighter
/// than the ball names its fit only where the round builds at it (row PF3315): the narrow
/// round's own 2 stands still (row PF3263), so no size is named, as the pin names none.
fn foot_round_refused(body: &Brep, foot: &[scx_brep::EdgeId], r: f64) {
    use scx_blend::{PlanError, TraceError};
    let ask = round_ask(foot.to_vec(), r);
    match blend(body, &[ask]) {
        Err(
            InsertError::TooLarge { fits, .. }
            | InsertError::Plan(PlanError::Trace {
                cause: TraceError::TooTight { fits, .. },
                ..
            }),
        ) if fits > 0.0 => {
            assert!(
                fits < 2.0,
                "r {r}: names {fits}, not under the narrow round's 2"
            );
            let made = blend(body, &[round_ask(foot.to_vec(), fits)])
                .unwrap_or_else(|e| panic!("r {r}: the size named, {fits}, does not build: {e:?}"));
            full_clean(&made, "the size named");
        }
        Err(e) => assert_eq!(
            e.kind(),
            ErrorKind::Refused,
            "r {r}: refused, not failed: {e:?}"
        ),
        Ok(_) => panic!("r {r}: a foot round wider than the narrow concave round built"),
    }
}

/// `cylinder_clear.rs::distant_cylindrical_lugs_leave_run_on_column_clear`, its kernel half.
/// An 80 x 60 x 8 plate with its four upright edges rounded 4 and two lugs (r 5, 12 high) on
/// it at (65, 15) and (65, 45): the column a hole run-on 15 mm off both lugs would take is
/// outside the body, one overlapping a lug is inside it, and one engulfed in a wide lug (r 12
/// at (25, 20)) is inside. (SolidCraft's face-clearance screen of the column is its own hole
/// tool's, not ported.)
#[test]
fn distant_cylindrical_lugs_leave_run_on_column_clear() {
    use scx_bodyq::{PointClass, classify_point};
    let plate = block([0.0, 0.0, 0.0], [80.0, 60.0, 8.0]);
    let uprights = [
        p3(0.0, 0.0, 4.0),
        p3(80.0, 0.0, 4.0),
        p3(80.0, 60.0, 4.0),
        p3(0.0, 60.0, 4.0),
    ];
    let rounded = fillet(&plate, &uprights, 4.0).unwrap();
    let lug = |x: f64, y: f64, r: f64| cylinder([x, y, 8.0], [0.0, 0.0, 1.0], r, 12.0);
    let body = union(
        &union(&rounded, &lug(65.0, 15.0, 5.0)),
        &lug(65.0, 45.0, 5.0),
    );
    full_clean(&body, "plate and lugs");
    let engulfed = union(&rounded, &lug(25.0, 20.0, 12.0));
    full_clean(&engulfed, "plate and wide lug");
    let class =
        |b: &Brep, q: Point3| classify_point(b, q, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let outside =
        |c: PointClass| matches!(c, PointClass::In(r) if r == scx_brep::RegionId::OUTSIDE);
    let inside = |c: PointClass| matches!(c, PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE);
    // The column's upper middle, just above the plate's top.
    let far = p3(25.0, 20.0, 8.5);
    assert!(outside(class(&body, far)), "the far run-on is clear");
    for q in [
        p3(25.0, 15.0, 8.5),
        p3(25.0, 25.0, 8.5),
        p3(20.0, 20.0, 8.5),
        p3(30.0, 20.0, 8.5),
    ] {
        assert!(
            outside(class(&body, q)),
            "{q:?}: the far column's rim is clear"
        );
    }
    assert!(
        inside(class(&body, p3(62.0, 15.0, 8.5))),
        "the run-on into the lug is not clear"
    );
    assert!(
        inside(class(&engulfed, far)),
        "the engulfed column is in material"
    );
}

/// [`a_small_round_on_a_long_pin_is_not_refused_as_crossed`]'s notch: its side edges are
/// 0.0564 long, more than the radius, but the rim round's rail on the top crosses theirs
/// 0.06 back from the rim, past the notch's inner corners. Auto refuses the swept turn there
/// up front (`SweptRefusal::ShortRound`, PF3030) and mitres every corner, as SolidCraft's
/// mitred `fillet` and the pin do (the pin's 14 faces, 13 here, the rim's round one face
/// across the pin's seam, row `PF7072`): the same body as every turn mitred.
#[test]
fn a_notch_side_shorter_than_the_rims_reach_is_mitred_by_auto() {
    let pin = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.5, 1000.0);
    let notch = block([-0.06, 0.44, 999.5], [0.06, 0.56, 1000.0]);
    let boss = cylinder([0.0, 0.0, 1000.0], [0.0, 0.0, 1.0], 0.05, 0.4);
    let p = union(&cut(&pin, &notch), &boss);
    let y = (0.5f64 * 0.5 - 0.06 * 0.06).sqrt();
    let picks = [
        p3(0.0, -0.5, 1000.0),
        p3(0.0, 0.44, 1000.0),
        p3(-0.06, (0.44 + y) / 2.0, 1000.0),
        p3(0.06, (0.44 + y) / 2.0, 1000.0),
    ];
    let auto = fillet(&p, &picks, 0.05).unwrap();
    let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.05, TurnChoice::Mitre).unwrap();
    full_clean(&mitred, "mitred pin");
    assert_eq!(auto.faces().count(), 13);
    assert_eq!(vol(&auto).to_bits(), vol(&mitred).to_bits());
}

/// An oval pin 10 tall, its section the ellipse of semi-axes 0.6 along x and 0.5 along y,
/// held as four exact quarter conics (an ellipse rim, its wall an elliptic extrusion) or as
/// four cubic Beziers, the usual quarter-circle fit stretched (a spline rim), with a notch
/// 0.12 wide cut 0.5 deep into its top from the rim at +y back to `y = back`; and the picks of
/// its four rim edges, the notch's back edge and its two side edges on the top.
fn notched_oval(spline: bool, back: f64) -> (Brep, Vec<Point3>) {
    let (a, b, h) = (0.6, 0.5, 10.0);
    let ends = [(a, 0.0), (0.0, b), (-a, 0.0), (0.0, -b)];
    let quarters = (0..4)
        .map(|i| {
            let (p, q) = (ends[i], ends[(i + 1) % 4]);
            // the quarter's apex, its bounding box's corner
            let apex = if p.1 == 0.0 { (p.0, q.1) } else { (q.0, p.1) };
            if spline {
                let k = 0.552_284_749_8;
                let c1 = p2(p.0 + k * (apex.0 - p.0), p.1 + k * (apex.1 - p.1));
                let c2 = p2(q.0 + k * (apex.0 - q.0), q.1 + k * (apex.1 - q.1));
                Segment::cubic(p2(p.0, p.1), c1, c2, p2(q.0, q.1))
            } else {
                Segment::conic(
                    p2(p.0, p.1),
                    p2(apex.0, apex.1),
                    p2(q.0, q.1),
                    core::f64::consts::FRAC_1_SQRT_2,
                )
                .unwrap()
            }
        })
        .collect();
    let pin = extrude_on(&super::plane_xy(), quarters, vec![], 0.0, h);
    let p = cut(&pin, &block([-0.06, back, h - 0.5], [0.06, 0.6, h]));
    let rim = b * (1.0 - (0.06 / a) * (0.06 / a)).sqrt();
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let picks = vec![
        p3(a * s, b * s, h),
        p3(-a * s, b * s, h),
        p3(-a * s, -b * s, h),
        p3(a * s, -b * s, h),
        p3(0.0, back, h),
        p3(-0.06, (back + rim) / 2.0, h),
        p3(0.06, (back + rim) / 2.0, h),
    ];
    (p, picks)
}

/// [`a_notch_side_shorter_than_the_rims_reach_is_mitred_by_auto`] on an oval pin whose rim is
/// an ellipse or a spline (row `PF3352`): the notch's side edges are 0.0525 long, more than the
/// radius 0.05, but the rim round's rail on the top lies 0.0459 from the rim at the swept
/// turn's section through the notch's inner corner, within its 0.05 band, so the rim's mitre
/// crosses the side round's rail before that section. Auto refuses the swept turn up front
/// (`SweptRefusal::ShortRound`) and mitres every corner: the same body as every turn mitred,
/// 17 faces and Full-clean, as the pin builds it (its Auto falls back to the mitre after the
/// swept turn fails). Main refused `CornerSolve { Trim }`.
#[test]
fn a_notch_side_short_of_an_oval_rims_reach_is_mitred_by_auto() {
    // the pin's removed volume: the ellipse's, the spline's
    for (spline, pin) in [(false, 0.001_875_157_131), (true, 0.001_875_476_450)] {
        let what = if spline { "spline rim" } else { "ellipse rim" };
        let (p, picks) = notched_oval(spline, 0.445);
        let auto = fillet(&p, &picks, 0.05).unwrap();
        let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.05, TurnChoice::Mitre).unwrap();
        full_clean(&auto, what);
        assert_eq!(auto.faces().count(), 17, "{what}");
        assert_eq!(vol(&auto).to_bits(), vol(&mitred).to_bits(), "{what}");
        super::close(vol(&p) - vol(&auto), pin, 1e-6, what);
    }
}

/// A prism 3 tall whose top is the polygon (0,0) (L,0), then the edge turning `180 - phi`
/// left 2 long, back to x = -2 and down to (0,-1): a reflex corner at the origin, where the
/// edges (0,0)-(L,0) and (0,-1)-(0,0) are rounded 0.02 (a swept turn there), and an obtuse
/// far corner at (L,0) whose next edge is rounded `ro`, wider.
fn obtuse_far_corner(phi: f64, ro: f64, l: f64) -> (Brep, Vec<BlendAsk>) {
    let ang = (180.0 - phi).to_radians();
    let q = [l + fmath::cos(ang) * 2.0, fmath::sin(ang) * 2.0];
    let pts = [
        [0.0, 0.0],
        [l, 0.0],
        q,
        [-2.0, q[1]],
        [-2.0, -1.0],
        [0.0, -1.0],
    ];
    let b = extrude_on(&super::plane_xy(), super::polygon(&pts), vec![], 0.0, 3.0);
    let mid = |a: [f64; 2], q: [f64; 2]| p3((a[0] + q[0]) / 2.0, (a[1] + q[1]) / 2.0, 3.0);
    let asks = vec![
        round_ask(
            edges_at(&b, &[mid(pts[0], pts[1]), mid(pts[5], pts[0])]),
            0.02,
        ),
        round_ask(edges_at(&b, &[mid(pts[1], pts[2])]), ro),
    ];
    (b, asks)
}

/// The far mitre's reach past a swept turn read against the far round's extension (row
/// `PF3352`, review F1): at an obtuse far corner the mitre runs `o`'s round on past its
/// edge's end, so `e`'s rail at the swept turn's section is read against `o`'s line there,
/// not its end. Phi 150, `ro` 0.2: the rails cross (0.2 - 0.02 cos 30) / sin 30 = 0.365 from
/// the far corner along `e`, past its length 0.35, so the mitre's trim runs past the turn's
/// section and Auto refuses the swept turn up front (`ShortRound`) and mitres: the body every
/// turn mitred gives, 11 faces and Full-clean, the pin's volume (it builds both, valid; its
/// Auto falls back to the mitre). Reading the clamped end read 0.39 > 0.2, took the swept
/// turn and refused `CornerSolve { Apart }`.
#[test]
fn an_obtuse_far_mitre_past_a_swept_turn_is_read_on_its_extension() {
    // phi, ro, L, the pin's volume
    for (phi, ro, l, pin) in [
        (135.0, 0.3, 0.4, 19.143_618_769_200),
        (150.0, 0.2, 0.35, 15.630_818_588_017),
    ] {
        let what = format!("phi {phi} ro {ro} L {l}");
        let (b, asks) = obtuse_far_corner(phi, ro, l);
        let auto = crate::sc::b4::blend_turn(&b, &asks, TurnChoice::Auto)
            .unwrap()
            .done
            .body;
        let mitred = crate::sc::b4::blend_turn(&b, &asks, TurnChoice::Mitre)
            .unwrap()
            .done
            .body;
        full_clean(&auto, &what);
        assert_eq!(auto.faces().count(), 11, "{what}");
        assert_eq!(vol(&auto).to_bits(), vol(&mitred).to_bits(), "{what}");
        super::close(vol(&auto), pin, 1e-9, &what);
    }
}

/// Review N1 of row `PF3352`: an acute far corner (15 degrees) whose round is narrower than
/// the turn's, top polygon (0,0) (0.06,0) (0.06 - cos 15, sin 15) (.., -1) (0,-1), 1 tall,
/// the edges at the origin rounded 0.05 and the far edge 0.02. `e`'s rail at the turn's
/// section lies 0.033 beyond the far round's edge, so the crossing is behind the section:
/// the signed reading says so (the unsigned one read 0.033 > 0.02 as before it).
///
/// The far edge ends at x = -0.05, where the turn's section begins tangent to the top. Up to there the
/// top and the wall are whole, so the far round takes at least its plain section, `r² (1 - pi/4)`,
/// over the edge's length `L`, less the section's moment about the wall, `r³ (5/6 - pi/4)`, by
/// `tan 15` for the slant of the far end: 7.5962e-5. It is built so, or refused by name (row `PF9719`).
/// The body this test held before stopped the round 0.041 short of the edge's end, on the
/// turn's surface carried back over the top, and took 7.4424e-5. The pin refuses it (`NoRoom`).
#[test]
fn an_acute_far_round_behind_a_swept_turn_is_whole_or_refused() {
    let (c, s) = (
        fmath::cos(15f64.to_radians()),
        fmath::sin(15f64.to_radians()),
    );
    let l = 0.06;
    let pts = [[0.0, 0.0], [l, 0.0], [l - c, s], [l - c, -1.0], [0.0, -1.0]];
    let b = extrude_on(&super::plane_xy(), super::polygon(&pts), vec![], 0.0, 1.0);
    let mid = |a: [f64; 2], q: [f64; 2]| p3((a[0] + q[0]) / 2.0, (a[1] + q[1]) / 2.0, 1.0);
    let r: f64 = 0.02;
    let asks = vec![
        round_ask(
            edges_at(&b, &[mid(pts[0], pts[1]), mid(pts[4], pts[0])]),
            0.05,
        ),
        round_ask(edges_at(&b, &[mid(pts[1], pts[2])]), r),
    ];
    let length = (c - l - 0.05) / c;
    let least = r * r * ((1.0 - FRAC_PI_4) * length - r * (5.0 / 6.0 - FRAC_PI_4) * s / c);
    for turn in [TurnChoice::Auto, TurnChoice::Mitre] {
        let near = crate::sc::b4::blend_turn(&b, &asks[..1], turn)
            .unwrap()
            .done
            .body;
        match crate::sc::b4::blend_turn(&b, &asks, turn) {
            Ok(made) => {
                full_clean(&made.done.body, "acute");
                let took = vol(&near) - vol(&made.done.body);
                assert!(took >= least * (1.0 - 1e-6), "{turn:?}: {took} of {least}");
            }
            Err(e) => assert!(
                matches!(
                    e,
                    InsertError::Geom {
                        cause: GeomError::PastSideEdge { .. },
                        ..
                    }
                ),
                "{turn:?}: {e}"
            ),
        }
    }
}

/// A round pin 10 tall, its section the circle of radius 0.5 held as four exact quarter
/// conics, with a disk notch 0.5 deep in its top: the disk of radius `rho` about (0, 0.6), cut
/// by `y >= back` so that its back is a chord 0.12 wide; and the picks of the rim's four
/// quarters, the notch's back, its two arc sides on the top and, with `uprights`, the notch's
/// two outer upright edges, where its wall leaves the pin's. With `turned` the quarters are
/// turned 45 degrees about the axis, so that no seam vertex of the wall lies under the notch
/// (the quarter about +y runs whole along the notch's floor) and the rim has five arcs.
fn disk_notched(back: f64, uprights: bool, turned: bool) -> (Brep, Vec<Point3>) {
    let (a, h, c) = (0.5f64, 10.0f64, 0.6f64);
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let ends = if turned {
        [
            (a * s, a * s),
            (-a * s, a * s),
            (-a * s, -a * s),
            (a * s, -a * s),
        ]
    } else {
        [(a, 0.0), (0.0, a), (-a, 0.0), (0.0, -a)]
    };
    let quarters = (0..4)
        .map(|i| {
            let (p, q) = (ends[i], ends[(i + 1) % 4]);
            // the quarter's apex, where its end tangents meet
            let apex = match (turned, p.1 == 0.0) {
                (true, _) => [(0.0, a / s), (-a / s, 0.0), (0.0, -a / s), (a / s, 0.0)][i],
                (false, true) => (p.0, q.1),
                (false, false) => (q.0, p.1),
            };
            Segment::conic(
                p2(p.0, p.1),
                p2(apex.0, apex.1),
                p2(q.0, q.1),
                core::f64::consts::FRAC_1_SQRT_2,
            )
            .unwrap()
        })
        .collect();
    let pin = extrude_on(&super::plane_xy(), quarters, vec![], 0.0, h);
    let rho = (0.06 * 0.06 + (c - back) * (c - back)).sqrt();
    let disk = cylinder([0.0, c, h - 0.5], [0.0, 0.0, 1.0], rho, 0.5);
    let half = block([-1.0, back, h - 0.5], [1.0, back + 1.0, h]);
    let p = cut(&pin, &crate::sc::common(&disk, &half));
    // the disk's circle meets the rim at y = rim; each arc side is picked at its middle
    let rim = (c * c - rho * rho + a * a) / (2.0 * c);
    let t0 = fmath::asin(0.06 / rho);
    let t1 = fmath::asin((a * a - rim * rim).sqrt() / rho);
    let t = (t0 + t1) / 2.0;
    let on_rim = |deg: f64| {
        let r = deg.to_radians();
        p3(a * fmath::cos(r), a * fmath::sin(r), h)
    };
    let rims: &[f64] = if turned {
        &[60.0, 120.0, 180.0, 270.0, 0.0]
    } else {
        &[45.0, 135.0, 225.0, 315.0]
    };
    let mut picks: Vec<Point3> = rims.iter().map(|&d| on_rim(d)).collect();
    picks.extend([
        p3(0.0, back, h),
        p3(-rho * fmath::sin(t), c - rho * fmath::cos(t), h),
        p3(rho * fmath::sin(t), c - rho * fmath::cos(t), h),
    ]);
    if uprights {
        let x = (a * a - rim * rim).sqrt();
        picks.extend([p3(x, rim, h - 0.25), p3(-x, rim, h - 0.25)]);
    }
    (p, picks)
}

/// The disk-notched pin with the notch's two outer upright edges rounded too, every edge 0.05
/// (row `PF3369`): each upright round runs out on the notch's floor, its rail on the pin's
/// wall still on that face, and the two ends lie apart on the floor (their sections there
/// are proved apart), so each is capped on the floor's plane as a lone run-out; three rounds
/// meet at each corner where the arc side reaches the rim, closed by a sphere. Main took the
/// two run-outs for the meeting ends of row `PF978` and refused the crease trim
/// (`Unrolled { End, Corner }`) under Auto and the mitre alike. Mitred, the body is the pin's
/// (removed within 1e-6 of its volume) with 17 faces: the pin's 21 keep the wall's four
/// quarter faces and the rim round's, which scx joins across their smooth seams (13 against the pin's 17 without
/// the uprights, as on main). Auto builds too; it sweeps the notch's inner turns where their
/// sides are long enough (backs 0.43 and 0.445), within 3e-5 of the pin, whose body is
/// the mitred one there (row `PF3370`).
#[test]
fn a_disk_notch_with_its_upright_edges_rounded_builds_as_the_pin() {
    // the notch's back, the pin's removed volume
    for (back, pin) in [
        (0.43, 0.001_800_278_278),
        (0.445, 0.001_767_520_215),
        (0.47, 0.001_715_871_508),
    ] {
        let what = format!("back {back}");
        let (p, picks) = disk_notched(back, true, false);
        let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.05, TurnChoice::Mitre).unwrap();
        full_clean(&mitred, &what);
        assert_eq!(mitred.faces().count(), 17, "{what}");
        super::close(vol(&p) - vol(&mitred), pin, 1e-6, &what);
        let auto = fillet(&p, &picks, 0.05).unwrap();
        full_clean(&auto, &what);
        let swept = back < 0.46;
        assert_eq!(auto.faces().count(), if swept { 19 } else { 17 }, "{what}");
        super::close(vol(&p) - vol(&auto), pin, 3e-5, &what);
    }
}

/// Row `PF3369`: the same pin with its quarters turned 45 degrees, so that the quarter about +y
/// runs whole along the notch's floor (no seam vertex there, one edge of the floor's boundary
/// between the two upright rounds' run-out vertices). The two run-outs are apart all the same
/// (rounds of 0.05 about 0.2 apart on the floor), which is what decides it, not how the floor's
/// boundary is cut into edges: each is capped on the floor's plane as a lone run-out and the
/// body is the unturned one's. Main took the two for row `PF978`'s meeting ends and refused
/// (`Unrolled { End { chain 4 }, Crowded }`). The pin builds it (22 faces) with the unturned
/// pin's removed volume; scx's bodies have the unturned ones' volumes (within 1e-12 as
/// measured), mitred and Auto.
#[test]
fn the_disk_notch_on_a_turned_pin_builds_as_the_unturned_one() {
    for (back, pin) in [
        (0.43, 0.001_800_278_278),
        (0.445, 0.001_767_520_215),
        (0.47, 0.001_715_871_508),
    ] {
        let what = format!("back {back}");
        let (p, picks) = disk_notched(back, true, true);
        let (q, unturned) = disk_notched(back, true, false);
        let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.05, TurnChoice::Mitre).unwrap();
        full_clean(&mitred, &what);
        super::close(vol(&p) - vol(&mitred), pin, 1e-6, &what);
        let flat = crate::sc::b4::fillet_turn(&q, &unturned, 0.05, TurnChoice::Mitre).unwrap();
        close_abs(vol(&mitred), vol(&flat), 1e-9, &what);
        let auto = fillet(&p, &picks, 0.05).unwrap();
        full_clean(&auto, &what);
        super::close(vol(&p) - vol(&auto), pin, 3e-5, &what);
        let flat = fillet(&q, &unturned, 0.05).unwrap();
        close_abs(vol(&auto), vol(&flat), 1e-9, &what);
    }
}

/// Row `PF3446`: the disk-notched pin with every edge rounded 0.03 at back 0.40. Each corner
/// where an arc side's round (a ring torus, tube 0.03) meets a rim round is closed by a sphere
/// of radius 0.03 whose centre lies on the torus's centre circle: the ball is inscribed in the
/// round's tube and tangent to it along the meridian circle through its centre. The Full
/// check asked the general intersector for that pair, which refused it (`SsiRefused
/// Unresolved`); the closed form answers the tangent meridian, so the body is Full-clean,
/// mitred and Auto alike, the removed volume within 1e-6 of the pin's (0.000683076351) mitred
/// and 1e-5 under Auto (5e-9 off it there).
#[test]
fn a_disk_notch_rounded_where_its_corner_ball_is_inscribed_in_the_arc_round_is_full_clean() {
    let pin = 0.000_683_076_351;
    let (p, picks) = disk_notched(0.40, true, false);
    let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.03, TurnChoice::Mitre).unwrap();
    full_clean(&mitred, "mitre");
    super::close(vol(&p) - vol(&mitred), pin, 1e-6, "mitre");
    let auto = fillet(&p, &picks, 0.03).unwrap();
    full_clean(&auto, "auto");
    super::close(vol(&p) - vol(&auto), pin, 1e-5, "auto");
}

/// Row `PF3422`: the disk-notched pin with its uprights rounded, every edge 0.07, at backs
/// 0.46 to 0.47. Each arc side's round is a closed-form torus, and its rail on the top, run on
/// past the back's vertex (the reach past an open end), follows the arc's circle round under
/// the back and leaves the top across the rim on the notch's far side. That leave lies past
/// where the arc side's rail and the back's cross on the top (the mitre's end there) and past
/// the back's far end, so the mitre ends the rail before it and the leave is no overflow: the
/// plan drops it, as a swept turn's out of its reach (row `PF2594`). Main took it for a rail leaving partway and
/// refused the crease trim (`Unrolled { Leaves, Corner }`); at back 0.45 the far crossing lay
/// just past the march's reach, so the case built. The pin builds them all. The bodies are
/// Full-clean with 17 faces, Auto and the mitre alike (the inner turns are too short to
/// sweep), and within 2e-6 of the pin's removed volume, as main's r 0.07 builds at back 0.48.
#[test]
fn a_disk_notch_rounded_past_its_arc_sides_reach_builds_as_the_pin() {
    // the notch's back, the pin's removed volume
    for (back, pin) in [
        (0.46, 0.003_360_437_930),
        (0.465, 0.003_341_678_390),
        (0.47, 0.003_323_391_812),
    ] {
        let what = format!("back {back}");
        let (p, picks) = disk_notched(back, true, false);
        let mitred = crate::sc::b4::fillet_turn(&p, &picks, 0.07, TurnChoice::Mitre).unwrap();
        full_clean(&mitred, &what);
        assert_eq!(mitred.faces().count(), 17, "{what}");
        super::close(vol(&p) - vol(&mitred), pin, 3e-6, &what);
        let auto = fillet(&p, &picks, 0.07).unwrap();
        full_clean(&auto, &what);
        assert_eq!(auto.faces().count(), 17, "{what}");
        assert_eq!(vol(&auto).to_bits(), vol(&mitred).to_bits(), "{what}");
    }
}
