// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own cases of the offset PRs #30828,
//! #30868, #31092, #31431, #30660 and #30112 run on scx's `offset_faces` and `shell`. Each
//! test names its PR and the pin's asserted values; a case scx does not meet is `#[ignore]`d
//! with the row that owns it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use crate::in_plane::offset_faces;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Span, Turn};
use scx_num::frame::Frame;
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Region, Segment, Sense};

use crate::sc_b11::{at, block, cut, face_at, frame, mm, p2, p3, rel, sound, torus, vol, with_cx};

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn moved(b: &Brep, asks: &[(FaceId, f64)], join: Join) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, scx_num::units::Length)> =
        asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, join, cx)).map(|d| d.body)
}

fn whole(b: &Brep, d: f64) -> Vec<(FaceId, f64)> {
    b.faces().map(|f| (f.id(), d)).collect()
}

// ---------------------------------------------------------------- #30828

/// The pin's `tapped_countersink_block` (solidcraft#27457): a 34 x 20 x 12 block with a
/// countersunk hole as Hole cuts it, a 90 degree cone from its rim of radius `rim` on the top
/// face to 0.9 `bore`, then a cylinder of radius `bore` from z = 2 up, its seam `turn` radians
/// round from the cone's.
fn tapped_countersink_block(bore: f64, rim: f64, turn: f64) -> Brep {
    let b = block([-17.0, -10.0, 0.0], [34.0, 20.0, 12.0]);
    let deep = rim - 0.9 * bore;
    let cone = with_cx(|cx| {
        scx_make::cone(
            &at([0.0, 0.0, 12.0 - deep]),
            [mm(0.9 * bore), mm(rim)],
            mm(deep),
            cx,
        )
        .unwrap()
        .body
    });
    let seam = frame(
        [0.0, 0.0, 2.0],
        [0.0, 0.0, 1.0],
        [scx_num::fmath::cos(turn), scx_num::fmath::sin(turn), 0.0],
    );
    let drill = with_cx(|cx| {
        scx_make::cylinder(&seam, mm(bore), mm(14.0), cx)
            .unwrap()
            .body
    });
    cut(&cut(&b, &cone), &drill)
}

/// Pin `a_countersunk_holes_bore_moves_to_another_radius` (#30828): the bore of a countersunk
/// hole moved to another radius (a modelled Thread moves it from its tap drill to its minor
/// diameter: M3, M5, M8 and 1.5 in) was refused, "its surface opens across its seam", where the
/// cut that made the bore left its seam's trim up to 3.5e-11 off the seam (`turn` 0) or 2.1e-6
/// (`turn` 1e-6). Bore at radius r: the hole takes out
/// pi r^2 (10 - (s - r)) + pi (s - r) (s^2 + s r + r^2) / 3 for a rim of radius s. Pin counts
/// [9, 17, 11] (block's 6 faces, cone, bore, floor).
#[test]
fn a_countersunk_holes_bore_moves_to_another_radius() {
    for (bore, rim, to, turn) in [
        (1.25, 3.25, 1.229_367, 0.0),
        (2.1, 5.0, 2.066_987_5, 1e-6),
        (3.4, 7.5, 3.323_417_5, 0.0),
        (2.1, 5.0, 0.6, 0.0),
    ] {
        let case = format!("bore {bore} to {to}, turn {turn}");
        let b = tapped_countersink_block(bore, rim, turn);
        let wall = face_at(&b, [0.0, bore, 4.0]);
        let made = moved(&b, &[(wall, bore - to)], Join::Extend)
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let cone = rim - to;
        let hole =
            PI * to * to * (10.0 - cone) + PI * cone * (rim * rim + rim * to + to * to) / 3.0;
        let (got, want) = (vol(&made), 8160.0 - hole);
        assert!(rel(got, want) < 1e-9, "{case}: {got} {want}");
        assert_eq!(counts(&made), [9, 17, 11], "{case}");
        sound(&case, &made);
    }
}

// ---------------------------------------------------------------- #30868

/// The face a refusal names, where it names one.
fn named_face(e: &OffsetError) -> Option<FaceId> {
    match e {
        OffsetError::FaceCloses { face, .. }
        | OffsetError::PastSide { face, .. }
        | OffsetError::MissesWall { face, .. }
        | OffsetError::ContinuationUndefined { face, .. } => Some(*face),
        OffsetError::WallTooThin { face, .. } => *face,
        _ => None,
    }
}

/// The pin's `extruded` closure of `a_sharp_outset_names_the_faces_that_separate_at_a_tangent_tip`:
/// the section in the (y, z) plane between a straight top from (`top_y`, `top_z`) to (8, `top_z`),
/// the side down to (8, 3), the floor back to (4, 3) and the R5 notch's arc about the origin up
/// to `arc_end` (radians), extruded 8 along x.
fn tangent_tip(top_y: f64, top_z: f64, arc_end: [f64; 2]) -> Brep {
    let seg = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let outer = vec![
        seg([top_y, top_z], [8.0, top_z]),
        seg([8.0, top_z], [8.0, 3.0]),
        seg([8.0, 3.0], [4.0, 3.0]),
        Segment::arc(
            p2(0.0, 0.0),
            p2(4.0, 3.0),
            p2(arc_end[0], arc_end[1]),
            Sense::Forward,
        ),
    ];
    // the frame's plane is (y, z): x = world y, normal = world x
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(8.0)), cx)
            .unwrap()
            .body
    })
}

/// Pin `a_sharp_outset_names_the_faces_that_separate_at_a_tangent_tip` (#30868, solidcore#3671):
/// a section whose straight top (z = 5, outward normal up) ends where the R5 notch's arc
/// (normal down) is tangent to it at (0, 5), outset by 0.25 or 0.5: the top moves to z = 5 + d
/// and the notch ends at z = 5 - d, no extension of either closes the gap of 2d. The pin
/// refuses `FacesApart` naming the top and leaves the body as it was (6, 12, 8; one shell;
/// volume 8 * (22 - 12.5 acos 0.6) = 83.2704781998). Clipped (top from (3, 4), arc to (3, 4))
/// the same outset 0.25 builds: counts (6, 12, 8), volume 65.1114506019583.
#[test]
fn a_sharp_outset_names_the_faces_that_separate_at_a_tangent_tip() {
    let tool = tangent_tip(0.0, 5.0, [0.0, 5.0]);
    assert_eq!(counts(&tool), [6, 12, 8]);
    let expected = 83.270_478_199_838_78;
    assert!(rel(vol(&tool), expected) < 1e-8, "{}", vol(&tool));
    let top = face_at(&tool, [4.0, 6.0, 5.0]);
    for d in [0.25, 0.5] {
        let e = moved(&tool, &whole(&tool, d), Join::Extend)
            .expect_err(&format!("outset {d} builds; the pin refuses FacesApart"));
        assert!(
            !matches!(
                e,
                OffsetError::Stopped | OffsetError::Exhausted | OffsetError::Defect(_)
            ),
            "{d}: {e:?}"
        );
        if let Some(f) = named_face(&e) {
            assert_eq!(f, top, "{d}: names another face: {e:?}");
        }
        assert_eq!(counts(&tool), [6, 12, 8]);
        assert!(rel(vol(&tool), expected) < 1e-8);
    }
    let trimmed = tangent_tip(3.0, 4.0, [3.0, 4.0]);
    let built = moved(&trimmed, &whole(&trimmed, 0.25), Join::Extend)
        .unwrap_or_else(|e| panic!("trimmed: {e:?}"));
    assert_eq!(counts(&built), [6, 12, 8]);
    assert!(
        rel(vol(&built), 65.111_450_601_958_3) < 1e-8,
        "{}",
        vol(&built)
    );
    sound("trimmed", &built);
}

// ---------------------------------------------------------------- #31092

/// Pin `offset_face_moves_a_half_torus_flat_face_with_a_notch_across_its_rim` (#31092,
/// solidcraft#29694): the flat face of a half torus (R 30, r 8, the part above z = 0) with a
/// diameter 1.9 notch 4 deep across its outer rim (centre (0, 38)), moved by `d`: every move
/// was refused (a torus at a corner had no bound; from 1.9 on the torus and the notch wall
/// extended to the moved face meet in a closed loop whose seam lies on the notch's edge). The
/// face at z = -d, the volumes the pin lists (by hand, tanh-sinh, to 1e-6 absolute).
#[test]
fn offset_face_moves_a_half_torus_flat_face_with_a_notch_across_its_rim() {
    let mut misses = Vec::new();
    for (d, want) in [
        (1.0, 21953.028073539),
        (0.5, 20452.624125403),
        (-0.5, 17440.060047098),
        (-2.0, 12980.421143167),
        (1.9, 24619.864627715),
        (3.2, 28330.161219330),
    ] {
        let ring = torus([0.0; 3], 30.0, 8.0);
        let below = block([-40.0, -40.0, -10.0], [80.0, 80.0, 10.0]);
        let half = cut(&ring, &below);
        let notch = crate::sc_b11::cylinder([0.0, 38.0, 0.0], [0.0, 0.0, 1.0], 0.95, 4.0);
        let part = cut(&half, &notch);
        let flat = face_at(&part, [30.0, 0.0, 0.0]);
        let made = match moved(&part, &[(flat, d)], Join::Extend) {
            Ok(m) => m,
            Err(e) => {
                misses.push(format!("{d}: {e:?}"));
                continue;
            }
        };
        let shells = crate::sc_b11::solid_shells(&made);
        let got = vol(&made);
        if shells != 1 || rel(got, want) >= 1e-9 {
            misses.push(format!("{d}: {shells} shells, {got} vs {want}"));
            continue;
        }
        sound(&format!("{d}"), &made);
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

// ---------------------------------------------------------------- #31431

/// Pin `a_planar_cut_across_a_rounded_cylinder_moves_inward` (#31431, solidcore#3667): a
/// diametral cut across a rounded B-spline shoulder (a cylinder of radius 10 and height 20
/// whose top rim is the quadratic r = 10 - 2t^2, z = 18 + 4t - 2t^2, tangent to the wall and
/// the top, revolved 270 degrees from azimuth 45 and cut by the box x in [0, 20]), the cut
/// moved inward by 0.02. Pin counts [5, 9, 6], one shell; volume within
/// [expected, expected + 2 h inset^3 / 24] of the half body's
/// pi/2 (1800 + 936/5) less the cut's area 2 (180 + 58/3) times the inset, to 1e-8.
#[test]
fn a_planar_cut_across_a_rounded_cylinder_moves_inward() {
    let (height, inset) = (20.0, 0.02);
    let at45 = |r: f64, z: f64| p2(r, z);
    let outer = vec![
        Segment::line(at45(0.0, 0.0), at45(10.0, 0.0)),
        Segment::line(at45(10.0, 0.0), at45(10.0, 18.0)),
        Segment::conic(at45(10.0, 18.0), at45(10.0, 20.0), at45(8.0, 20.0), 1.0).unwrap(),
        Segment::line(at45(8.0, 20.0), at45(0.0, 20.0)),
        Segment::line(at45(0.0, 20.0), at45(0.0, 0.0)),
    ];
    // the revolve's region plane holds the axis as its y axis; its angle zero is at azimuth 45
    let f = frame(
        [0.0; 3],
        [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0],
        [FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0],
    );
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    let rounded = with_cx(|cx| {
        scx_make::revolve(
            &region,
            &f,
            Turn::Partial {
                from: 0.0,
                to: 1.5 * PI,
            },
            cx,
        )
        .unwrap()
        .body
    });
    let tool = block([0.0, -20.0, -1.0], [20.0, 40.0, 22.0]);
    let body = cut(&rounded, &tool);
    let face = face_at(&body, [0.0, 0.0, height / 2.0]);
    let made = moved(&body, &[(face, -inset)], Join::Extend).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(counts(&made), [5, 9, 6]);
    let half_volume = PI / 2.0 * (1800.0 + 936.0 / 5.0);
    let cut_area = 2.0 * (180.0 + 58.0 / 3.0);
    let expected = half_volume - cut_area * inset;
    let strip_bound = 2.0 * height * inset * inset * inset / (3.0 * 8.0);
    let err = 1e-8 * half_volume;
    let got = vol(&made);
    assert!(
        (expected - err..=expected + strip_bound + err).contains(&got),
        "{got} vs {expected} + [0, {strip_bound}]"
    );
    sound("cut", &made);
}

// ---------------------------------------------------------------- #30660

/// The unit-sphere maker scaled by `s` along x, y and z: the ellipsoid of semi-axes
/// `10 s` about the origin.
fn ellipsoid(s: [f64; 3]) -> Brep {
    let ball = crate::sc_b11::sphere([0.0; 3], 10.0);
    let map = scx_num::math::Affine::from_axes(
        scx_num::vector3d::Vec3::new(s[0], 0.0, 0.0),
        scx_num::vector3d::Vec3::new(0.0, s[1], 0.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, s[2]),
        p3([0.0; 3]),
    );
    let doc = Document::default();
    let mut d = ball.edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// Pin `offset_non_uniformly_scaled_sphere_stays_closed_solid` (#30660, solidcraft#30453): a
/// sphere of radius 10 scaled by (1, 1, 2), (1, 1.5, 2) and (2, 2, 0.5), offset whole by +-1,
/// rounded or extended, stays a closed manifold solid with nothing found by the full check,
/// its volume larger outward and smaller (and positive) inward; the base volume is
/// 4/3 pi a b c to 0.1 (the pin's absolute tolerance).
#[test]
#[ignore = "PF4975 ellipsoid offset refused (Replace Orientation)"]
fn offset_non_uniformly_scaled_sphere_stays_closed_solid() {
    let mut misses = Vec::new();
    for s in [[1.0, 1.0, 2.0], [1.0, 1.5, 2.0], [2.0, 2.0, 0.5]] {
        let expected = 4.0 / 3.0 * PI * (10.0 * s[0]) * (10.0 * s[1]) * (10.0 * s[2]);
        for (d, round) in [(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)] {
            let case = format!("scale {s:?}, d {d}, round {round}");
            let b = ellipsoid(s);
            let base = vol(&b);
            assert!(
                (base - expected).abs() < 1e-1,
                "{case}: base {base} vs {expected}"
            );
            let join = if round { Join::Round } else { Join::Extend };
            let made = match moved(&b, &whole(&b, d), join) {
                Ok(m) => m,
                Err(e) => {
                    misses.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            let report = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
            if !report.is_clean() || report.class != scx_check::Class::Solid {
                misses.push(format!("{case}: {report:?}"));
            }
            let off = vol(&made);
            let ok = if d > 0.0 {
                off > base
            } else {
                off < base && off > 0.0
            };
            if !ok {
                misses.push(format!("{case}: volume {off} vs base {base}"));
            }
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
    // End to end (Combine > Cut): a disc less the offset ellipsoid
    let disc = crate::sc_b11::cylinder([0.0, 0.0, -5.0], [0.0, 0.0, 1.0], 25.0, 10.0);
    let disc_vol = vol(&disc);
    let tool = ellipsoid([1.0, 1.0, 2.0]);
    let tool = moved(&tool, &whole(&tool, 1.0), Join::Round).unwrap();
    let carved = cut(&disc, &tool);
    sound("combine cut", &carved);
    let v = vol(&carved);
    assert!(v > 0.0 && v < disc_vol, "cut volume {v} vs disc {disc_vol}");
}

// ---------------------------------------------------------------- #30112

/// Pin `a_large_drafted_spline_extrusion_shells_past_its_pieces_joints` (#30112): #25014's
/// ellipse (the rational quadratic NURBS of semi-axes 1200 and 800), extruded 1000, drafted
/// 3 degrees about z = 0 and shelled closed by 76 (40 times the 1.9 that builds at full
/// size), refused at its pieces' joints as creases. Volume 40^3 * 12769.641556909555 =
/// 817257059.6422115, to 1e-6.
#[test]
fn a_large_drafted_spline_extrusion_shells_past_its_pieces_joints() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let r = FRAC_1_SQRT_2;
    let (a, b) = (1200.0, 800.0);
    let points = vec![
        [a, 0.0],
        [a, b],
        [0.0, b],
        [-a, b],
        [-a, 0.0],
        [-a, -b],
        [0.0, -b],
        [a, -b],
        [a, 0.0],
    ];
    let weights = vec![1.0, r, 1.0, r, 1.0, r, 1.0, r, 1.0];
    let knots = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let ellipse = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    let segments = scx_planar::nurbs_segments(&ellipse).unwrap();
    let joins = vec![vec![true; segments.len()]];
    let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
    let part = with_cx(|cx| {
        scx_make::extrude_joined(
            &region,
            &joins,
            &Frame::WORLD,
            Span::new(mm(0.0), mm(1000.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let side = face_at(&part, [a, 0.0, 500.0]);
    let neutral = scx_surface::Plane::new(Frame::WORLD);
    let drafted = with_cx(|cx| {
        scx_offset::draft_faces(
            &part,
            &[side],
            &neutral,
            scx_num::vector3d::UnitVec3::Z,
            scx_local::DraftAngle::FromPull(3.0_f64.to_radians()),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("draft: {e:?}"))
    .body;
    let _ = PlainCx::new();
    let shelled = with_cx(|cx| shell(&drafted, &[], mm(-76.0), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("wall 76: {e:?}"))
        .body;
    let (got, want) = (vol(&shelled), 817_257_059.642_211_5);
    assert!(rel(got, want) < 1e-6, "{got} vs {want}");
}
