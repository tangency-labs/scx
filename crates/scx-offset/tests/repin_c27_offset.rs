// Written for solidcorex. Apache-2.0.
//! Offsets, shells and drafts of the pin's repin-c27 range (6fc7c8262c), each its own test there,
//! as geometry checks against closed forms: #33153, #35224, #35793, #33053, #33076, #36366.
//! Each body passes the full check.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, SQRT_2};

use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::LocalError;
use scx_make::Turn;
use scx_num::fmath::{acos, asin, atan, cos, hypot, sin};
use scx_num::vector3d::{Point3, UnitVec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, draft_faces, offset_faces, offset_sheet};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Plane;

use crate::sc_b12::{
    block, counts, cut, cylinder, extrude_in, faces_at, fillet, frame, mm, offset_at, p2, polygon,
    rel, shelled, union, vol, with_cx,
};

const FAR: [f64; 3] = [100_000.0, -200_000.0, 50_000.0];

/// `p + d`.
fn plus(p: [f64; 3], d: [f64; 3]) -> [f64; 3] {
    [p[0] + d[0], p[1] + d[1], p[2] + d[2]]
}

/// What is wrong with `made`: its refusal, what the full check found, a volume off `want` by
/// more than `tol` of it, or other than `faces` faces.
fn wrong<E: core::fmt::Debug>(
    made: Result<Brep, E>,
    want: f64,
    tol: f64,
    faces: Option<usize>,
) -> Option<String> {
    let b = match made {
        Ok(b) => b,
        Err(e) => return Some(format!("refused: {e:?}")),
    };
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("not a clean solid: {report:?}"));
    }
    let (got, n) = (vol(&b), counts(&b));
    if rel(got, want) > tol {
        return Some(format!("volume {got} for {want}, counts {n:?}"));
    }
    faces
        .filter(|&f| f != n[0])
        .map(|f| format!("{} faces for {f}, counts {n:?}", n[0]))
}

/// Fails with every case of `found` that has something wrong.
fn none_wrong(found: Vec<(String, Option<String>)>) {
    let bad: Vec<String> = found
        .into_iter()
        .filter_map(|(case, w)| w.map(|w| format!("{case}: {w}")))
        .collect();
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// The polyhedron of `points` and `rings`, each counter-clockwise from outside.
fn solid(points: &[[f64; 3]], rings: &[Vec<usize>]) -> Brep {
    let points: Vec<Point3> = points
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    with_cx(|cx| scx_make::polyhedron(&points, rings, cx))
        .unwrap()
        .body
}

/// The pin's #33153 (`a_rounded_offset_rounds_corners_where_four_edges_meet`): everything within
/// 1 of a convex polyhedron is `V + S + sum of L theta / 2 + 4 pi / 3` (Steiner), `theta` the
/// angle between the normals of an edge's two faces; one plane a face, one cylinder an edge, one
/// ball piece a corner.
/// - The square pyramid, base 8 x 8, apex 4 above its middle: `V = 256 / 3`, `S = 64 + 64 √2`,
///   four base edges of 8 through `3 pi / 4`, four slant ones of `4 √3` through `pi / 3`.
/// - The octahedron `|x| + |y| + |z| <= 4`: `V = 256 / 3`, `S = 64 √3`, twelve edges of `4 √2`
///   through `acos(1 / 3)`.
/// - The box 8 x 4 x 2 slid along `(8, 5, 3)`: 12 faces, 24 edges, 14 corners, six of them of
///   four edges. `V = 64 + 8 * 8 + 5 * 16 + 3 * 32`, and `S` the box's faces and two
///   parallelograms on each edge direction. The edges in one direction turn through a whole
///   circle between them, so their term is `pi (8 + 4 + 2 + |t|)`.
#[test]
fn a_rounded_offset_rounds_corners_where_four_edges_meet() {
    let ball = 4.0 * PI / 3.0;
    let pyramid = solid(
        &[
            [-4.0, -4.0, 0.0],
            [4.0, -4.0, 0.0],
            [4.0, 4.0, 0.0],
            [-4.0, 4.0, 0.0],
            [0.0, 0.0, 4.0],
        ],
        &[
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let octahedron = solid(
        &[
            [4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [-4.0, 0.0, 0.0],
            [0.0, -4.0, 0.0],
            [0.0, 0.0, 4.0],
            [0.0, 0.0, -4.0],
        ],
        &[
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
            vec![1, 0, 5],
            vec![2, 1, 5],
            vec![3, 2, 5],
            vec![0, 3, 5],
        ],
    );
    // The box and what its three leading faces sweep along the slide, joined.
    let t = [8.0, 5.0, 3.0];
    let mut slid = block([1.0; 3], [8.0, 4.0, 2.0]);
    let swept = |p: [f64; 3], u: [f64; 3], v: [f64; 3]| {
        let q = [p, plus(p, u), plus(plus(p, u), v), plus(p, v)];
        let points: Vec<[f64; 3]> = q.iter().copied().chain(q.map(|c| plus(c, t))).collect();
        solid(
            &points,
            &[
                vec![3, 2, 1, 0],
                vec![4, 5, 6, 7],
                vec![0, 1, 5, 4],
                vec![1, 2, 6, 5],
                vec![2, 3, 7, 6],
                vec![3, 0, 4, 7],
            ],
        )
    };
    for (p, u, v) in [
        ([9.0, 1.0, 1.0], [0.0, 4.0, 0.0], [0.0, 0.0, 2.0]),
        ([1.0, 5.0, 1.0], [0.0, 0.0, 2.0], [8.0, 0.0, 0.0]),
        ([1.0, 1.0, 3.0], [8.0, 0.0, 0.0], [0.0, 4.0, 0.0]),
    ] {
        slid = union(&slid, &swept(p, u, v));
    }
    let across = |p: f64, q: f64| (p * p + q * q).sqrt();
    let slid_area =
        112.0 + 2.0 * (8.0 * across(5.0, 3.0) + 4.0 * across(8.0, 3.0) + 2.0 * across(8.0, 5.0));
    let bodies = [
        (
            "pyramid",
            pyramid,
            256.0 / 3.0
                + 64.0
                + 64.0 * SQRT_2
                + 4.0 * 8.0 * (3.0 * PI / 4.0) / 2.0
                + 4.0 * 4.0 * 3_f64.sqrt() * (PI / 3.0) / 2.0
                + ball,
            [5, 8, 5],
        ),
        (
            "octahedron",
            octahedron,
            256.0 / 3.0 + 64.0 * 3_f64.sqrt() + 12.0 * 4.0 * SQRT_2 * acos(1.0 / 3.0) / 2.0 + ball,
            [8, 12, 6],
        ),
        (
            "slid box",
            slid,
            304.0 + slid_area + PI * (14.0 + 98_f64.sqrt()) + ball,
            [12, 24, 14],
        ),
    ];
    none_wrong(
        bodies
            .into_iter()
            .map(|(name, b, want, n)| {
                assert_eq!(counts(&b), n, "{name}");
                let grown = with_cx(|cx| offset_sheet(&b, mm(1.0), Join::Round, cx));
                let faces = Some(n.iter().sum());
                let found = wrong(grown.map(|d| d.body), want, 1e-9, faces);
                (name.to_owned(), found)
            })
            .collect(),
    );
}

/// A plate `[-1, 10]² x [-2, 0]` with a block `[0, 10]² x [0, 2]` on it, their sides at 10 flush.
/// Each of the block's two inner edges with the plate has the plate's top on one side out to -1
/// and, by the L's other arm, on the other out to 10. Grown by `d` with round joins it is the
/// two boxes `[0, 10]² x [-2, 2]` and the plate grown, whose sections at a height differ by:
/// - `21 + 4 d` beside the plate (2 high);
/// - in all `21 d + pi d²` below it, the two rounded undersides' difference;
/// - over it at `z = d sin u`, with `r = d cos u`,
///   `21 + 24 r - 20 d + 3 pi r² / 4 - pi d² / 4 - r z - d² asin(r / d)`: in all
///   `21 d + (6 pi - 20) d² + (pi / 4 - 4 / 3) d³`.
#[test]
fn a_block_on_a_wider_plate_is_not_grown_as_convex() {
    let points = [
        [-1.0, -1.0, -2.0],
        [10.0, -1.0, -2.0],
        [10.0, 10.0, -2.0],
        [-1.0, 10.0, -2.0],
        [-1.0, -1.0, 0.0],
        [10.0, -1.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [-1.0, 10.0, 0.0],
        [0.0, 0.0, 2.0],
        [10.0, 0.0, 2.0],
        [10.0, 10.0, 2.0],
        [0.0, 10.0, 2.0],
    ];
    // The outer faces, the two risers, and the plate's top last.
    let mut rings = vec![
        vec![3, 2, 1, 0],
        vec![10, 11, 12, 13],
        vec![0, 1, 5, 4],
        vec![3, 0, 4, 9],
        vec![1, 2, 12, 11, 6, 5],
        vec![2, 3, 9, 8, 13, 12],
        vec![7, 6, 11, 10],
        vec![8, 7, 10, 13],
        vec![4, 5, 6, 7, 8, 9],
    ];
    let mut found = Vec::new();
    for order in ["top last", "top first"] {
        let b = solid(&points, &rings);
        assert_eq!(counts(&b), [9, 21, 14]);
        assert!(rel(vol(&b), 442.0) < 1e-12);
        for d in [0.05_f64, 0.25] {
            let block = 400.0 + 360.0 * d + 24.0 * PI * d * d + 4.0 / 3.0 * PI * d * d * d;
            let beside = 2.0 * (21.0 + 4.0 * d) + 21.0 * d + PI * d * d;
            let over = 21.0 * d + (6.0 * PI - 20.0) * d * d + (PI / 4.0 - 4.0 / 3.0) * d * d * d;
            let grown = with_cx(|cx| offset_sheet(&b, mm(d), Join::Round, cx));
            let w = wrong(grown.map(|g| g.body), block + beside + over, 1e-9, None);
            found.push((format!("{order}, by {d}"), w));
        }
        rings.reverse();
    }
    none_wrong(found);
}

/// Six asks of a cube's six faces with one face twice, or one the cube has not, are refused by
/// name, not grown as if every face were asked.
#[test]
fn a_cube_asked_with_a_face_twice_or_a_strange_one_is_refused() {
    let b = block([0.0; 3], [10.0; 3]);
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let grown = |faces: &[FaceId]| {
        let asks: Vec<_> = faces.iter().map(|&f| (f, mm(1.0))).collect();
        with_cx(|cx| offset_faces(&b, &asks, Join::Round, cx)).map(|d| d.body)
    };
    let want = 1000.0 + 600.0 + 30.0 * PI + 4.0 / 3.0 * PI;
    assert_eq!(wrong(grown(&faces), want, 1e-9, Some(26)), None);
    let mut twice = faces.clone();
    twice[5] = faces[0];
    assert!(matches!(
        grown(&twice),
        Err(OffsetError::Faces(OffsetFacesError::Repeated { face })) if face == faces[0]
    ));
    assert!(matches!(
        grown(&[faces[0]; 6]),
        Err(OffsetError::Faces(OffsetFacesError::Repeated { face })) if face == faces[0]
    ));
    // a face of a body made by cutting the cube, which the cube has not
    let cut = cut(&b, &block([4.0, 4.0, 4.0], [2.0, 2.0, 20.0]));
    let stale = cut
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| b.face(f).is_none())
        .unwrap();
    let mut other = faces;
    other[5] = stale;
    assert!(matches!(
        grown(&other),
        Err(OffsetError::Faces(OffsetFacesError::NoFace { face })) if face == stale
    ));
}

/// The pin's #35224 (`a_shell_slot_floor_just_past_an_exact_round_builds_in_every_face_order`;
/// scx has no face order to set): a 60 x 40 x 12 plate, its bottom front edge a quarter cylinder
/// of radius 3.5, a 15 x 8 slot from the front down to 5.5, opened at the top. For walls just past
/// 2 the slot's inner floor, at `5.5 - t`, cuts the inner round 2e-5 to 3e-5 from its top line.
/// The cavity is the inner plate less the grown slot, `(15 + 2t)` wide; what the slot's section
/// has outside the round is `ri dz` less the round's part, `ri = 3.5 - t`, `dz = t - 2`.
#[test]
fn a_slot_floor_just_past_a_round_shells() {
    let quarter = 1.0 - 0.25 * PI;
    let plate = extrude_in(
        &frame([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        vec![
            Segment::line(p2(-16.5, 0.0), p2(20.0, 0.0)),
            Segment::line(p2(20.0, 0.0), p2(20.0, 12.0)),
            Segment::line(p2(20.0, 12.0), p2(-20.0, 12.0)),
            Segment::line(p2(-20.0, 12.0), p2(-20.0, 3.5)),
            Segment::arc(
                p2(-16.5, 3.5),
                p2(-20.0, 3.5),
                p2(-16.5, 0.0),
                Sense::Forward,
            ),
        ],
        Vec::new(),
        0.0,
        60.0,
    );
    let slotted = cut(&plate, &block([-7.5, -24.0, 5.5], [15.0, 12.0, 7.0]));
    let outer = 28_800.0 - quarter * 12.25 * 60.0 - 15.0 * 8.0 * 6.5;
    assert!(rel(vol(&slotted), outer) < 1e-12);
    none_wrong(
        [2.008, 2.009, 2.0094, 2.0096, 2.012]
            .into_iter()
            .map(|t| {
                let (ri, dz): (f64, f64) = (3.5 - t, t - 2.0);
                let past =
                    ri * dz - 0.5 * (dz * (ri * ri - dz * dz).sqrt() + ri * ri * asin(dz / ri));
                let slot = (15.0 + 2.0 * t) * (8.0 * (6.5 + t) - past);
                let (l, w) = (60.0 - 2.0 * t, 40.0 - 2.0 * t);
                let cavity = l * w * (12.0 - t) - quarter * ri * ri * l - slot;
                let made = shelled(&slotted, &[[0.0, 10.0, 12.0]], t);
                (format!("wall {t}"), wrong(made, outer - cavity, 1e-9, None))
            })
            .collect(),
    );
}

/// The pin's #35793 (`shell_with_both_upright_and_top_rounds_thinner_than_the_wall`): a
/// 60 x 40 x 25 block, its uprights rounded 4 and then its top rim 2, opened at the bottom with a
/// wall past both. The cavity is a sharp box; the outside, by its sections, is
/// `57728 + 1648 pi / 3 + 4 pi²`. Five outer planes, twelve rounds, the rim and five inner planes.
#[test]
fn a_block_with_both_rounds_thinner_than_the_wall_shells() {
    let b = block([0.0; 3], [60.0, 40.0, 25.0]);
    let uprights = [
        [0.0, 0.0, 12.5],
        [60.0, 0.0, 12.5],
        [0.0, 40.0, 12.5],
        [60.0, 40.0, 12.5],
    ];
    let b = fillet(&fillet(&b, &uprights, 4.0), &[[30.0, 0.0, 25.0]], 2.0);
    let outer = 57_728.0 + 1648.0 / 3.0 * PI + 4.0 * PI * PI;
    assert!(rel(vol(&b), outer) < 1e-9);
    none_wrong(
        [6.0, 4.0]
            .into_iter()
            .map(|t| {
                let cavity = (60.0 - 2.0 * t) * (40.0 - 2.0 * t) * (25.0 - t);
                let made = shelled(&b, &[[30.0, 20.0, 0.0]], t);
                if let Ok(s) = &made {
                    assert_eq!(counts(s), [23, 52, 32], "wall {t}");
                }
                (format!("wall {t}"), wrong(made, outer - cavity, 1e-9, None))
            })
            .collect(),
    );
}

/// The faces of `b` at `picks` drafted in by `angle` about the plane `z = at[2]`.
fn drafted(b: &Brep, picks: &[[f64; 3]], at: [f64; 3], angle: f64) -> Result<Brep, OffsetError> {
    let faces = faces_at(b, picks);
    let neutral = Plane::new(frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    with_cx(|cx| {
        draft_faces(
            b,
            &faces,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .map(|d| d.body)
}

/// The pin's #33053 (`issue_33018_draft_cutting_shallowly_into_hole_shifted_along_y`): a
/// 60000 x 40000 x 25000 block, a through hole of radius 5000, and the side at `x = 60000` leaned
/// in by `atan 0.2` about the bottom, so that its top edge comes to `x = 55000` and cuts `cut`
/// into the hole. The leaned side's half space and the hole overlap in circle segments of height
/// `s = cut - (25000 - z) / 5`, taken off twice by the block's wedge and the hole: added back.
#[test]
fn a_draft_that_cuts_a_hair_into_a_hole_builds_anywhere() {
    let r: f64 = 5000.0;
    // The segment of height s has the area 4/3 √(2r) s^1.5 (1 - 3 s / (20 r) - ...), and
    // ds = dz / 5.
    let shared = |cut: f64| {
        let c = cut.max(0.0);
        5.0 * 4.0 / 3.0
            * (2.0 * r).sqrt()
            * (0.4 * c * c * c.sqrt() - 3.0 / (70.0 * r) * c * c * c * c.sqrt())
    };
    let base =
        60_000.0 * 40_000.0 * 25_000.0 - 0.5 * 5000.0 * 25_000.0 * 40_000.0 - PI * r * r * 25_000.0;
    let cases = [
        ([0.0; 3], 0.01),
        (FAR, 0.01),
        (FAR, 0.001),
        (FAR, 0.005),
        (FAR, 0.02),
        (FAR, 0.1),
        (FAR, 1.0),
        (FAR, -0.01),
        ([0.0, FAR[1], 0.0], 0.01),
        ([FAR[0], 0.0, 0.0], 0.01),
        ([0.0, 0.0, FAR[2]], 0.01),
    ];
    none_wrong(
        cases
            .into_iter()
            .map(|(o, c)| {
                // the hole's seam at 0.6131 round from x, as the pin's
                let seam = [cos(0.6131), sin(0.6131), 0.0];
                let foot = frame(
                    plus(o, [50_000.0 + c, 20_000.0, 0.0]),
                    [0.0, 0.0, 1.0],
                    seam,
                );
                let hole = with_cx(|cx| {
                    scx_make::cylinder(&foot, mm(r), mm(25_000.0), cx)
                        .unwrap()
                        .body
                });
                let b = cut(&block(o, [60_000.0, 40_000.0, 25_000.0]), &hole);
                let side = plus(o, [60_000.0, 20_000.0, 12_500.0]);
                let made = drafted(&b, &[side], o, 0.197_395_559_849_880_76);
                let found = wrong(made, base + shared(c), 1e-12, None);
                (format!("cut {c} at {o:?}"), found)
            })
            .collect(),
    );
}

/// A block's size, and its tops: each one's width and the angle that leaves it.
type Tops<'a> = ([f64; 3], &'a [(f64, f64)]);

/// The pin's #33076 (`four_sides_drafted_until_the_top_is_a_square_of_about_a_tolerance` and the
/// rows it still refuses, `drafted_tops_still_refused_as_on_main_build`): a block's four sides
/// drafted until its top is a hair wide. `h w a` less what the lean `s` takes:
/// `a w h - s h² (a + w) + 4/3 s² h³`. A top narrower than the resolution is no face (the
/// block ends in a point), a wider one stays.
#[test]
fn four_sides_drafted_until_the_top_is_a_hair_wide() {
    let blocks: [Tops<'_>; 7] = [
        (
            [30.0, 30.0, 20.0],
            &[
                (5.0e-6, 0.643_501_028_793_279_6),
                (9.9e-6, 0.643_500_950_393_265_6),
                (10.0e-6, 0.643_500_948_793_265_1),
                (10.1e-6, 0.643_500_947_193_264_8),
                (12.0e-6, 0.643_500_916_793_256_7),
                (14.14e-6, 0.643_500_882_553_246),
                (14.15e-6, 0.643_500_882_393_246),
                (20.0e-6, 0.643_500_788_793_207_6),
            ],
        ),
        (
            [10.0, 10.0, 10.0],
            &[
                (9.9e-6, 0.463_647_213_000_727_7),
                (10.0e-6, 0.463_647_209_000_726_15),
                (10.1e-6, 0.463_647_205_000_724_5),
                (12.0e-6, 0.463_647_129_000_690_9),
                (14.1e-6, 0.463_647_045_000_647_1),
            ],
        ),
        (
            [40.0, 40.0, 25.0],
            &[
                (9.9e-6, 0.674_740_821_491_833_7),
                (10.0e-6, 0.674_740_820_272_321_2),
                (10.1e-6, 0.674_740_819_052_808_8),
                (12.0e-6, 0.674_740_795_882_072_1),
                (14.1e-6, 0.674_740_770_272_309_5),
            ],
        ),
        (
            [0.3, 0.3, 0.2],
            &[
                (9.9e-6, 0.643_485_268_605_104_2),
                (10.0e-6, 0.643_485_108_601_283_4),
                (10.1e-6, 0.643_484_948_597_424_1),
                (12.0e-6, 0.643_481_908_516_802_6),
                (14.1e-6, 0.643_478_548_411_566_5),
            ],
        ),
        (
            [30_000.0, 30_000.0, 20_000.0],
            &[
                (9.9e-6, 0.643_501_108_634_884_3),
                (10.0e-6, 0.643_501_108_633_284_4),
                (10.1e-6, 0.643_501_108_631_684_4),
                (12.0e-6, 0.643_501_108_601_284_4),
                (14.1e-6, 0.643_501_108_567_684_5),
            ],
        ),
        (
            [30.0, 20.0, 20.0],
            &[
                (9.9e-6, 0.463_647_411_000_786_55),
                (10.0e-6, 0.463_647_409_000_786_16),
                (10.1e-6, 0.463_647_407_000_785_7),
                (12.0e-6, 0.463_647_369_000_777_24),
            ],
        ),
        (
            [30.000_005, 30.0, 20.0],
            &[
                (7.0e-6, 0.643_500_996_793_275),
                (9.9e-6, 0.643_500_950_393_265_6),
                (10.0e-6, 0.643_500_948_793_265_1),
                (10.1e-6, 0.643_500_947_193_264_8),
                (12.0e-6, 0.643_500_916_793_256_7),
            ],
        ),
    ];
    let mut found = Vec::new();
    for ([a, w, h], tops) in blocks {
        for &(top, angle) in tops {
            let s = (w - top) / (2.0 * h);
            let want = a * w * h - s * h * h * (a + w) + 4.0 / 3.0 * s * s * h * h * h;
            // at the resolution itself the coordinates' rounding decides
            let faces = (top != 10.0e-6).then_some(if top < 10.0e-6 { 5 } else { 6 });
            for c in [[0.0; 3], [1000.0, -2000.0, 500.0]] {
                let b = block(c, [a, w, h]);
                let sides = [
                    [0.0, w / 2.0, h / 2.0],
                    [a, w / 2.0, h / 2.0],
                    [a / 2.0, 0.0, h / 2.0],
                    [a / 2.0, w, h / 2.0],
                ]
                .map(|p| plus(c, p));
                let made = drafted(&b, &sides, c, angle);
                found.push((
                    format!("{a} x {w} x {h}, top {top} at {c:?}"),
                    wrong(made, want, 1e-9, faces),
                ));
            }
        }
    }
    none_wrong(found);
}

/// A regular heptagon's prism, 20 high, its sides drafted in by `atan 0.5` until the top's sides
/// are 0.9 of the resolution. Each corner of the top is within the resolution of the next, but
/// all are 1.04 of it from the middle (`0.45 / sin(pi / 7)`): the top is not one point, and the
/// roof may not end in one there. No drafted body of eight faces and no unsound one.
#[test]
fn a_heptagon_top_wider_than_the_resolution_does_not_end_in_a_point() {
    let half = PI / 7.0;
    let made = |side: f64| {
        let r = (10.0 + 0.5 * side / (sin(half) / cos(half))) / cos(half);
        let ring: Vec<[f64; 2]> = (0..7)
            .map(|k| 2.0 * half * f64::from(k))
            .map(|a| [r * cos(a), r * sin(a)])
            .collect();
        let foot = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let b = extrude_in(&foot, polygon(&ring), Vec::new(), 0.0, 20.0);
        let apothem = r * cos(half);
        let sides: Vec<[f64; 3]> = (0..7)
            .map(|k| half * f64::from(2 * k + 1))
            .map(|a| [apothem * cos(a), apothem * sin(a), 10.0])
            .collect();
        // the sections' areas run as the square of the apothem: 7 tan(pi / 7) of it
        let (a, z) = (r * cos(half), 20.0);
        let want = 7.0 * (sin(half) / cos(half)) * (a * a * z - 0.5 * a * z * z + z * z * z / 12.0);
        (drafted(&b, &sides, [0.0; 3], atan(0.5)), want)
    };
    let (closed, want) = made(0.5e-5);
    assert_eq!(wrong(closed, want, 1e-9, Some(8)), None);
    // A side of 0.8 puts the corners at 0.922, but the middle at 0.74 from the drafted planes
    // (`0.4 / tan(pi / 7) cos(atan 0.5)`), past the half an edge may stand off its face.
    for side in [0.8e-5, 0.9e-5] {
        let (open, want) = made(side);
        match open {
            Err(OffsetError::Local(LocalError::Refused(_))) => {}
            other => assert_eq!(wrong(other, want, 1e-9, Some(9)), None, "{side}"),
        }
    }
    let (open, want) = made(2.0e-5);
    assert_eq!(wrong(open, want, 1e-9, Some(9)), None);
}

/// Prisms 20 high whose sides lean in at 45 degrees to a top about the resolution's size, the
/// loop started at each corner. A triangle of inradius 0.4 of it has sides of 1.386: its planes
/// meet within the resolution of the top, but the top stays or the draft is refused by name,
/// never a roof. A rectangle of 1.8 by 0.9 is a ridge, both ends kept (6 vertices and 5 faces).
/// Squares of 0.99 and 1.01 are a point and a top. A triangle on a base of 0.9 with its tip 0.90
/// to 0.95 above it is a point, though its tip is further than 1 from both base corners. A
/// triangle 0.71 wide is a point where its planes meet, and a top of five corners three places. Two tops of
/// four corners are ridges only at their planes' own meeting points, a middle of corners being too
/// far from one or too near the ridge's other end; and one whose sides meet a third of the
/// resolution under a slightly taller prism's top is a ridge there from every start. The
/// section at `z` is the floor's less its perimeter times `z`, more `4 k z^2` (`k`, 1 for four
/// sides; for a triangle of perimeter `l` and area `a`, `l^2 / 16 a`; in all, a quarter of the
/// tangents of half the turns).
#[test]
fn a_tiny_top_is_a_point_or_a_ridge_only_within_the_resolution() {
    let unit = 1e-5;
    let box_top = |a: f64, b: f64| {
        let (x, y) = (0.5 * a * unit, 0.5 * b * unit);
        vec![[-x, -y], [x, -y], [x, y], [-x, y]]
    };
    let (r, x) = (0.4 * unit, 0.4 * unit * 3f64.sqrt());
    let triangle = vec![[-x, -r], [x, -r], [0.0, 2.0 * r]];
    // two sides of a tall triangle on a base of 0.9: its perimeter squared over 16 areas
    let tall = |tip: f64| {
        let round = 0.9 + 2.0 * hypot(tip, 0.45);
        let top = vec![[-0.45 * unit, 0.0], [0.45 * unit, 0.0], [0.0, tip * unit]];
        (top, round * round / (16.0 * 0.45 * tip))
    };
    let [(a, ka), (b, kb), (c, kc)] = [0.90, 0.92, 0.95].map(tall);
    let of = |top: &[[f64; 2]]| -> (Vec<[f64; 2]>, f64) {
        let n = top.len();
        let way = |i: usize| {
            let (p, q) = (top[i % n], top[(i + 1) % n]);
            let l = hypot(q[0] - p[0], q[1] - p[1]);
            [(q[0] - p[0]) / l, (q[1] - p[1]) / l]
        };
        let tangents = (0..n).map(|i| {
            let (e, f) = (way(i), way(i + 1));
            (e[0] * f[1] - e[1] * f[0]) / (1.0 + e[0] * f[0] + e[1] * f[1])
        });
        let k = 0.25 * tangents.sum::<f64>();
        (top.iter().map(|p| p.map(|x| x * unit)).collect(), k)
    };
    let (narrow, kn) = of(&[[-0.213, 0.367], [-1.103, -0.323], [0.531, -0.358]]);
    let (five, kf) = of(&[
        [1.9647, 0.0613],
        [0.9011, 0.0615],
        [-1.5769, -0.0042],
        [-0.0621, -0.1225],
        [1.2815, -0.0229],
    ]);
    let (four, k4) = of(&[
        [1.6229, 0.5748],
        [-2.1366, 0.4404],
        [-2.6690, -0.1146],
        [2.6099, -0.1875],
    ]);
    let (close, kq) = of(&[
        [1.1946, 0.3589],
        [-0.9828, 0.4660],
        [-1.3745, 0.2003],
        [0.7223, -0.5499],
    ]);
    let (under, ku) = of(&[
        [-2.1121, 0.6279],
        [-2.4978, 0.0264],
        [-2.3520, -0.3965],
        [2.4733, -0.1664],
    ]);
    // the prism of the top `under` is taller than its section at 20 by this
    let taller = |what: &str| {
        if what == "just under" {
            0.8284 * unit
        } else {
            0.0
        }
    };
    let mut found = Vec::new();
    for (what, top, k, roof) in [
        ("four corners", four, k4, Some((5, 6))),
        ("planes meet nearer", close, kq, Some((5, 6))),
        ("just under", under, ku, Some((5, 6))),
        ("triangle 0.71 wide", narrow, kn, Some((4, 4))),
        ("five corners", five, kf, Some((6, 8))),
        ("triangle", triangle, 0.75 * 3f64.sqrt(), None),
        ("tip at 0.90", a, ka, Some((4, 4))),
        ("tip at 0.92", b, kb, Some((4, 4))),
        ("tip at 0.95", c, kc, Some((4, 4))),
        ("1.8 by 0.9", box_top(1.8, 0.9), 1.0, Some((5, 6))),
        ("square 0.99", box_top(0.99, 0.99), 1.0, Some((5, 5))),
        ("square 1.01", box_top(1.01, 1.01), 1.0, None),
    ] {
        let n = top.len();
        for first in 0..n {
            let at = |i: usize| -> [f64; 2] { top[(first + i) % n] };
            // each side moved out by 20: a corner goes along its two sides' bisector
            let ring: Vec<[f64; 2]> = (0..n)
                .map(|i| {
                    let [p, q, s] = [at(i + n - 1), at(i), at(i + 1)];
                    let unit = |a: [f64; 2], b: [f64; 2]| {
                        let d = [b[0] - a[0], b[1] - a[1]];
                        let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
                        [d[0] / l, d[1] / l]
                    };
                    let (e, f) = (unit(p, q), unit(q, s));
                    let turn = e[0] * f[1] - e[1] * f[0];
                    let go = |j: usize| q[j] + 20.0 * (e[j] - f[j]) / turn;
                    [go(0), go(1)]
                })
                .collect();
            let next = |i: usize| ring[(i + 1) % n];
            let area = 0.5
                * (0..n)
                    .map(|i| ring[i][0] * next(i)[1] - ring[i][1] * next(i)[0])
                    .sum::<f64>();
            let length = (0..n)
                .map(|i| {
                    let d = [next(i)[0] - ring[i][0], next(i)[1] - ring[i][1]];
                    (d[0] * d[0] + d[1] * d[1]).sqrt()
                })
                .sum::<f64>();
            let z = 20.0 + taller(what);
            let want = z * area - 0.5 * z * z * length + 4.0 * k * z * z * z / 3.0;
            let foot = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let b = extrude_in(&foot, polygon(&ring), Vec::new(), 0.0, z);
            let sides: Vec<[f64; 3]> = (0..n)
                .map(|i| {
                    let (p, q) = (ring[i], next(i));
                    [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 10.0]
                })
                .collect();
            let what = format!("{what} from {first}");
            match (drafted(&b, &sides, [0.0; 3], atan(1.0)), roof) {
                (Err(OffsetError::Local(LocalError::Refused(_))), None) => {}
                (made, None) => found.push((what, wrong(made, want, 1e-9, Some(n + 2)))),
                (made, Some((faces, vertices))) => {
                    if let Ok(b) = &made {
                        assert_eq!(b.vertices().count(), vertices, "{what}");
                    }
                    found.push((what, wrong(made, want, 1e-9, Some(faces))));
                }
            }
        }
    }
    none_wrong(found);
}

/// The pin's #36366 (`a_countersinks_seat_moves_past_its_apex_after_booleans`): a block
/// 40 x 30 x 16, a hole of radius 2, a well of radius 4 up to `z = 1.5` and a 45 degree seat
/// between, each its own cut. The seat moved `d` off the material is `r + z = 5.5 - d √2`: both
/// its circles drop `d √2`, and the ring between gains `12 pi d √2`. At 3.5 the seat has passed
/// the well's foot (`z = -3`) and meets the underside at `R = 8.5 - 3.5 √2`.
#[test]
fn a_countersinks_seat_moves_past_its_apex_and_past_the_well() {
    let whole = 19_200.0 - 64.0 * PI;
    let seat = |r: f64| PI * (r - 2.0) / 3.0 * (r * r + 2.0 * r + 4.0) - 4.0 * PI * (r - 2.0);
    let before = whole - 54.0 * PI - seat(4.0);
    let mut found = Vec::new();
    for o in [[0.0; 3], [123.4, -57.3, 0.0]] {
        let up = [0.0, 0.0, 1.0];
        let b = block(plus(o, [-20.0, -15.0, -3.0]), [40.0, 30.0, 16.0]);
        let b = cut(&b, &cylinder(plus(o, [0.0, 0.0, -5.0]), up, 2.0, 20.0));
        let b = cut(&b, &cylinder(plus(o, [0.0, 0.0, -3.0]), up, 4.0, 4.5));
        // the seat's tool turned about its own axis, as the pin's
        let sink = with_cx(|cx| {
            let half = polygon(&[[0.0, 1.5], [4.0, 1.5], [2.0, 3.5], [0.0, 3.5]]);
            let half = Region::new(half, vec![], cx.doc.resolution()).unwrap();
            let across = frame(o, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            scx_make::revolve(&half, &across, Turn::Full, cx)
                .unwrap()
                .body
        });
        let b = cut(&b, &sink);
        for d in [1.0, 1.4, 1.5, 2.0, 3.0, 3.5] {
            let want = if d < 3.18 {
                before + 12.0 * PI * d * SQRT_2
            } else {
                whole - seat(8.5 - d * SQRT_2)
            };
            let made = offset_at(&b, &[(plus(o, [0.0, 3.0, 2.5]), d)]);
            found.push((format!("{d} at {o:?}"), wrong(made, want, 1e-9, None)));
        }
    }
    none_wrong(found);
}
