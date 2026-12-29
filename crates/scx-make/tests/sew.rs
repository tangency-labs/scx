// Written for solidcorex. Apache-2.0.
//! Truth tests for [`scx_make::sew`] (KC-24): solids sewn from face descriptions, ported from
//! the pin's SolidCraft kernel `sew.rs` tests. Every expected value is a closed form (a box's
//! volume, a circular segment's, a frustum's `area * centroid radius * sweep`, the bulge's
//! `integral (x - 4) dy`) or a named refusal.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_bodyq::PointClass;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Breach, Contacts, ContractError, Scope};
use scx_make::{
    CavityCause, MAX_CHAIN_DEGREE, MAX_CHAIN_POINTS, MakeError, SewEdge, SewFace, SewFault,
    SewSurface, SplineBodyFault, sew, sew_touching,
};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// The pin's coincidence: its key grid and weld, 1e-6 mm.
const NEAR: f64 = 1e-6;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn sewn(faces: &[SewFace]) -> Result<Brep, MakeError> {
    with_cx(|cx| sew(faces, Length::from_mm(NEAR), cx)).map(|m| m.body)
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn fault(r: Result<Brep, MakeError>) -> SewFault {
    match r {
        Err(MakeError::Sew(f)) => f,
        other => panic!("not a sew refusal: {other:?}"),
    }
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> SewEdge {
    SewEdge::Line { a, b }
}

fn plane(loops: Vec<Vec<SewEdge>>) -> SewFace {
    SewFace {
        loops,
        surface: SewSurface::Plane,
        probe: None,
    }
}

fn quad(a: Point3, b: Point3, c: Point3, d: Point3) -> SewFace {
    plane(vec![vec![line(a, b), line(b, c), line(c, d), line(d, a)]])
}

fn box_faces(o: Point3, size: Vec3) -> Vec<SewFace> {
    let q = |x: f64, y: f64, z: f64| o + Vec3::new(x * size.x, y * size.y, z * size.z);
    let (a, b, c, d) = (q(0., 0., 0.), q(1., 0., 0.), q(1., 1., 0.), q(0., 1., 0.));
    let (e, f, g, h) = (q(0., 0., 1.), q(1., 0., 1.), q(1., 1., 1.), q(0., 1., 1.));
    vec![
        quad(a, d, c, b),
        quad(e, f, g, h),
        quad(a, b, f, e),
        quad(b, c, g, f),
        quad(c, d, h, g),
        quad(d, a, e, h),
    ]
}

#[test]
fn a_sewn_box() {
    let faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    let made = with_cx(|cx| sew(&faces, Length::from_mm(NEAR), cx)).unwrap();
    clean(&made.body);
    assert!((volume(&made.body) - 24.0).abs() < 1e-9);
    assert_eq!(made.body.faces().count(), 6);
    // Each face traced to its description.
    assert_eq!(made.faces.faces.len(), 6);
    assert_eq!(fault(sewn(&faces[..5])), SewFault::Open);
    assert!(matches!(
        fault(sewn(&faces[..3])),
        SewFault::FaceCount { count: 3 }
    ));
}

#[test]
fn disconnected_closed_faces_keep_every_material_component() {
    let mut faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    faces.extend(box_faces(p(10., 0., 0.), Vec3::new(2.0, 3.0, 4.0)));
    for reverse in [false, true] {
        if reverse {
            faces.reverse();
        }
        let body = sewn(&faces).unwrap();
        clean(&body);
        assert_eq!(body.lumps().count(), 2);
        assert!((volume(&body) - 48.0).abs() < 1e-9);
    }
}

/// A box's faces turned to face into it: the lining of a cavity.
fn cavity_faces(o: Point3, size: Vec3) -> Vec<SewFace> {
    box_faces(o, size)
        .into_iter()
        .map(|mut f| {
            f.loops = f.loops.into_iter().map(down).collect();
            f
        })
        .collect()
}

fn region_at(b: &Brep, q: Point3) -> scx_brep::RegionId {
    match scx_bodyq::classify_point(b, q, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => r,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// The pin's sewing_preserves_inward_cavity_orientation (first half): a 2 x 3 x 4 box with a
/// 1 x 1.5 x 2 box inside whose faces face into it sews to a solid with a cavity, 24 - 3 = 21,
/// its middle in a void apart from the material and the outside. With two boxes, the cavity
/// goes in the one around it; a lining in no solid is refused.
#[test]
fn a_closed_piece_facing_inward_is_a_cavity_of_the_solid_around_it() {
    let mut faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    faces.extend(cavity_faces(p(0.5, 0.75, 1.0), Vec3::new(1.0, 1.5, 2.0)));
    let body = sewn(&faces).unwrap();
    clean(&body);
    assert!((volume(&body) - 21.0).abs() < 1e-9);
    assert_eq!(body.lumps().count(), 1);
    let (void, material) = (
        region_at(&body, p(1.0, 1.5, 2.0)),
        region_at(&body, p(0.25, 0.25, 0.25)),
    );
    assert_ne!(void, material);
    assert_ne!(void, body.outside().id());
    // A second box first, away from the first: the cavity is still the first one's.
    let mut two = box_faces(p(10., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    two.extend(faces.iter().cloned());
    let body = sewn(&two).unwrap();
    clean(&body);
    assert!((volume(&body) - 45.0).abs() < 1e-9);
    assert_eq!(body.lumps().count(), 2);
    // A lining beside the box, in no solid.
    let mut beside = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    beside.extend(cavity_faces(p(5.0, 0.75, 1.0), Vec3::new(1.0, 1.5, 2.0)));
    assert!(matches!(
        sewn(&beside),
        Err(MakeError::SplineBody(SplineBodyFault::Cavity {
            cause: CavityCause::Outside,
            ..
        }))
    ));
}

#[test]
fn pieces_touching_at_a_vertex_and_hostile_loop_counts_are_refused() {
    let outer = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    let touching = box_faces(p(2., 3., 4.), Vec3::new(2.0, 3.0, 4.0));
    let both: Vec<SewFace> = outer.iter().chain(&touching).cloned().collect();
    assert_eq!(fault(sewn(&both)), SewFault::VertexContact);
    let mut hostile = outer.clone();
    hostile[0].loops = vec![Vec::new(); 500_001];
    assert_eq!(fault(sewn(&hostile)), SewFault::EdgeBudget);
    let mut empty = outer;
    empty[0].loops.push(Vec::new());
    assert_eq!(fault(sewn(&empty)), SewFault::EmptyLoop { face: 0, lp: 1 });
}

#[test]
fn flat_arcs_far_from_the_origin_keep_their_ends_and_their_faces_planes() {
    // A 12 x 30 x 2 slab whose y = 0 side bows out by `bow` (0.00008 mm: a 225 m radius).
    for (o, bow) in [
        (p(1000.0, 500.0, 0.0), 8e-5),
        (p(-1238.4, 4.0, 14.0), 8e-5),
        (p(0., 0., 0.), 0.5),
    ] {
        let at = |x: f64, y: f64, z: f64| o + Vec3::new(x, y, z);
        let (a, b, c, d) = (
            at(0., 0., 0.),
            at(12., 0., 0.),
            at(12., 30., 0.),
            at(0., 30., 0.),
        );
        let up = Vec3::new(0., 0., 2.);
        let (e, f, g, h) = (a + up, b + up, c + up, d + up);
        let (m0, m1) = (at(6., -bow, 0.), at(6., -bow, 2.));
        let wall = SewFace {
            loops: vec![vec![
                SewEdge::Arc { a, b, mid: m0 },
                line(b, f),
                SewEdge::Arc {
                    a: f,
                    b: e,
                    mid: m1,
                },
                line(e, a),
            ]],
            surface: SewSurface::Extruded {
                a,
                b,
                mid: m0,
                dir: up,
            },
            probe: Some((at(6., -bow, 1.), Vec3::new(0., -1., 0.))),
        };
        let faces = vec![
            plane(vec![vec![
                line(a, d),
                line(d, c),
                line(c, b),
                SewEdge::Arc {
                    a: b,
                    b: a,
                    mid: m0,
                },
            ]]),
            plane(vec![vec![
                SewEdge::Arc {
                    a: e,
                    b: f,
                    mid: m1,
                },
                line(f, g),
                line(g, h),
                line(h, e),
            ]]),
            wall,
            quad(b, c, g, f),
            quad(c, d, h, g),
            quad(d, a, e, h),
        ];
        let body = sewn(&faces).unwrap_or_else(|e| panic!("{o:?} {bow}: {e}"));
        clean(&body);
        // The circular segment the bow adds to the slab.
        let r = (36.0 + bow * bow) / (2.0 * bow);
        let half = fmath::asin(6.0 / r);
        let segment = r * r * (half - fmath::sin(half) * fmath::cos(half));
        let want = (360.0 + segment) * 2.0;
        let got = volume(&body);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{o:?} {bow}: {got} vs {want}"
        );
    }
}

/// A 2.0000005 x 3 x 4 box: x = 2.0000005 mm is a border between two cells of the 1e-6 mm
/// grid. The bottom face's edges meet at its corner (x, 3, 0) 2e-9 mm to either side of the
/// border: the ends weld and the box closes. Ends 3e-6 mm apart stay apart.
#[test]
fn edge_ends_a_hair_apart_across_a_grid_border_weld() {
    let x = 2.0000005;
    let (a, b, c, d) = (p(0., 0., 0.), p(x, 0., 0.), p(x, 3., 0.), p(0., 3., 0.));
    let (e, f, g, h) = (p(0., 0., 4.), p(x, 0., 4.), p(x, 3., 4.), p(0., 3., 4.));
    let faces = |into: Point3, from: Point3| {
        let bottom = plane(vec![vec![
            line(a, d),
            line(d, into),
            line(from, b),
            line(b, a),
        ]]);
        vec![
            bottom,
            quad(e, f, g, h),
            quad(a, b, f, e),
            quad(b, c, g, f),
            quad(c, d, h, g),
            quad(d, a, e, h),
        ]
    };
    let (lo, hi) = (p(x - 2e-9, 3., 0.), p(x + 2e-9, 3., 0.));
    assert_ne!((lo.x / NEAR).round(), (hi.x / NEAR).round());
    for (into, from) in [(lo, hi), (hi, lo), (lo, c), (hi, c)] {
        let body = sewn(&faces(into, from)).unwrap_or_else(|e| panic!("{into:?} {from:?}: {e}"));
        clean(&body);
        let v = volume(&body);
        assert!((v - x * 12.0).abs() < 1e-6, "{v}");
    }
    assert!(sewn(&faces(p(x - 2e-6, 3., 0.), p(x + 1e-6, 3., 0.))).is_err());
}

/// A 4 x 3 x 2 box whose +x wall bulges out as the cubic (4,0) (5,0) (5,3) (4,3), given as a
/// chain of its two halves at the bottom (`z = 0`) and the top, the wall ruled between them.
fn bulged_box(bottom: SewEdge, top: SewEdge) -> Vec<SewFace> {
    let (a, b, c, d) = (p(0., 0., 0.), p(4., 0., 0.), p(4., 3., 0.), p(0., 3., 0.));
    let (e, f, g, h) = (p(0., 0., 2.), p(4., 0., 2.), p(4., 3., 2.), p(0., 3., 2.));
    vec![
        plane(vec![vec![
            line(a, d),
            line(d, c),
            bottom.reversed(),
            line(b, a),
        ]]),
        plane(vec![vec![line(e, f), top.clone(), line(g, h), line(h, e)]]),
        quad(a, b, f, e),
        quad(c, d, h, g),
        quad(d, a, e, h),
        SewFace {
            loops: vec![vec![bottom.clone(), line(c, g), top.reversed(), line(f, b)]],
            surface: SewSurface::Ruled { a: bottom, b: top },
            probe: Some((p(4.75, 1.5, 1.0), Vec3::new(1., 0., 0.))),
        },
    ]
}

fn chain(degree: usize, ctrl: Vec<Point3>) -> SewEdge {
    SewEdge::Chain {
        degree,
        ctrl: ctrl.into(),
    }
}

/// The bulge's cubic split at its middle (de Casteljau), at height `z`.
fn bulge(z: f64) -> SewEdge {
    let ctrl = [
        (4.0, 0.0),
        (4.5, 0.0),
        (4.75, 0.75),
        (4.75, 1.5),
        (4.75, 2.25),
        (4.5, 3.0),
        (4.0, 3.0),
    ];
    chain(3, ctrl.iter().map(|(x, y)| p(*x, *y, z)).collect())
}

/// The bulge's cubic raised to degree 5 and split at its middle, at height `z`: the same
/// curve as a quintic chain.
fn quintic_bulge(z: f64) -> SewEdge {
    let raised = [
        (4.0, 0.0),
        (4.6, 0.0),
        (4.9, 0.9),
        (4.9, 2.1),
        (4.6, 3.0),
        (4.0, 3.0),
    ]
    .map(|(x, y)| p(x, y, z));
    let (mut left, mut right, mut w) = (Vec::new(), Vec::new(), raised.to_vec());
    while let (Some(first), Some(last)) = (w.first().copied(), w.last().copied()) {
        left.push(first);
        right.push(last);
        w = w.windows(2).map(|q| q[0].midpoint(q[1])).collect();
    }
    right.reverse();
    left.extend(right.into_iter().skip(1));
    chain(5, left)
}

/// x = 4 + 3t(1 - t), y = 3(3t^2 - 2t^3): the bulge adds integral (x - 4) dy = 1.8 to the
/// 4 x 3 section; the solid is that section 2 high.
const BULGED: f64 = (12.0 + 1.8) * 2.0;

#[test]
fn a_ruled_wall_between_bezier_chains_closes_the_solid() {
    let body = sewn(&bulged_box(bulge(0.0), bulge(2.0))).unwrap();
    assert_eq!(body.faces().count(), 6);
    clean(&body);
    let v = volume(&body);
    assert!((v - BULGED).abs() < 1e-9 * BULGED, "{v}");
}

#[test]
fn a_ruled_wall_between_quintic_chains_closes_the_same_solid() {
    let SewEdge::Chain { ctrl, .. } = quintic_bulge(0.0) else {
        panic!()
    };
    assert_eq!(ctrl.len(), 11);
    let body = sewn(&bulged_box(quintic_bulge(0.0), quintic_bulge(2.0))).unwrap();
    assert_eq!(body.faces().count(), 6);
    clean(&body);
    let v = volume(&body);
    assert!((v - BULGED).abs() < 1e-9 * BULGED, "{v}");
}

#[test]
fn hostile_bezier_chains_are_refused() {
    let SewEdge::Chain { ctrl, .. } = bulge(2.0) else {
        panic!()
    };
    // Not 3n + 1 control points; a control point that is not a number; too many pieces.
    let mut nan = ctrl.to_vec();
    nan[2].x = f64::NAN;
    let long: Vec<Point3> = (0..MAX_CHAIN_POINTS + 3)
        .map(|i| p(4.0, 3.0 * i as f64 / (MAX_CHAIN_POINTS + 2) as f64, 2.0))
        .collect();
    for top in [
        chain(3, ctrl[..6].to_vec()),
        chain(3, ctrl[..3].to_vec()),
        chain(3, Vec::new()),
        chain(3, nan),
        chain(3, long),
    ] {
        assert!(sewn(&bulged_box(bulge(0.0), top)).is_err());
    }
    // A chain of no control point has no ends.
    assert_eq!(chain(3, Vec::new()).ends(), None);
    // A ruled wall needs chains with the same number of pieces.
    let whole = chain(
        3,
        vec![
            p(4.0, 0.0, 2.0),
            p(5.0, 0.0, 2.0),
            p(5.0, 3.0, 2.0),
            p(4.0, 3.0, 2.0),
        ],
    );
    assert_eq!(
        fault(sewn(&bulged_box(bulge(0.0), whole))),
        SewFault::RuledChains { face: 5 }
    );
    // Degree 0, or above the highest, or a count of control points that doesn't fit the
    // degree (11 control points are no chain of quartics).
    let SewEdge::Chain { ctrl: fifth, .. } = quintic_bulge(2.0) else {
        panic!()
    };
    let arch = |n: usize, z: f64| -> Vec<Point3> {
        let at = |i: usize| i as f64 / (n - 1) as f64;
        (0..n)
            .map(|i| {
                p(
                    4.0 + fmath::sin(core::f64::consts::PI * at(i)),
                    3.0 * at(i),
                    z,
                )
            })
            .collect()
    };
    for top in [
        chain(0, ctrl.to_vec()),
        chain(MAX_CHAIN_DEGREE + 1, arch(MAX_CHAIN_DEGREE + 2, 2.0)),
        chain(4, fifth.to_vec()),
    ] {
        assert!(sewn(&bulged_box(bulge(0.0), top)).is_err());
    }
    // A ruled wall needs chains of one degree: 16 control points are five cubic pieces or
    // three quintic ones.
    assert_eq!(
        fault(sewn(&bulged_box(
            chain(3, arch(16, 0.0)),
            chain(5, arch(16, 2.0))
        ))),
        SewFault::RuledChains { face: 5 }
    );
}

#[test]
fn thin_faces_away_from_the_origin_get_their_planes() {
    // Slabs 30 x 2 mm and 0.00013 to 0.1 mm thick, away from the origin and turned off the
    // axes: the plane is fitted about the boundary's mean, so a thin face's short normal holds.
    let turned = |about_z: f64, about_x: f64| {
        let (sz, cz) = fmath::sin_cos(about_z);
        let (sx, cx) = fmath::sin_cos(about_x);
        (
            Vec3::new(cz, sz, 0.0),
            Vec3::new(-sz * cx, cz * cx, sx),
            Vec3::new(sz * sx, -cz * sx, cx),
        )
    };
    let skew_box = |o: Point3, u: Vec3, v: Vec3, w: Vec3| {
        let q = |x: f64, y: f64, z: f64| o + u * x + v * y + w * z;
        let (a, b, c, d) = (q(0., 0., 0.), q(1., 0., 0.), q(1., 1., 0.), q(0., 1., 0.));
        let (e, f, g, h) = (q(0., 0., 1.), q(1., 0., 1.), q(1., 1., 1.), q(0., 1., 1.));
        vec![
            quad(a, d, c, b),
            quad(e, f, g, h),
            quad(a, b, f, e),
            quad(b, c, g, f),
            quad(c, d, h, g),
            quad(d, a, e, h),
        ]
    };
    for o in [
        p(-300.0, -200.0, 5.0),
        p(2500.0, -1800.0, 40.0),
        p(0., 0., 0.),
    ] {
        for width in [1.3e-4, 1e-3, 0.1] {
            for (about_z, about_x) in [
                (0.0, 0.0),
                (0.0, 0.45),
                (0.9, 0.0),
                (-0.65, 0.45),
                (2.2, 1.1),
            ] {
                let tag = format!("{o:?}, {width} wide, turned {about_z} and {about_x}");
                let (u, v, w) = turned(about_z, about_x);
                let body = sewn(&skew_box(o, u * width, v * 2.0, w * 30.0))
                    .unwrap_or_else(|e| panic!("{tag}: {e}"));
                clean(&body);
                assert_eq!(body.faces().count(), 6, "{tag}");
                let (got, want) = (volume(&body), width * 60.0);
                assert!((got - want).abs() < 1e-6 * want, "{tag}: {got} vs {want}");
            }
        }
    }
    // A boundary that leaves its plane is refused: one corner of a face lifted by a thousandth
    // of a millimetre, on a cube and on a sliver.
    for size in [Vec3::new(10.0, 10.0, 10.0), Vec3::new(10.0, 2e-4, 10.0)] {
        let mut warped = box_faces(p(500.0, 300.0, 0.0), size);
        if let SewEdge::Line { b, .. } = &mut warped[1].loops[0][1] {
            b.z += 1e-3;
        }
        if let SewEdge::Line { a, .. } = &mut warped[1].loops[0][2] {
            a.z += 1e-3;
        }
        assert_eq!(fault(sewn(&warped)), SewFault::NotPlanar { face: 1 });
    }
    // So is one with no area.
    let mut flat = box_faces(p(0., 0., 0.), Vec3::new(10.0, 10.0, 10.0));
    let q = p(0.0, 0.0, 10.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    flat[1] = quad(q, q + x * 3.0, q + x * 7.0, q + x * 10.0);
    assert_eq!(fault(sewn(&flat)), SewFault::NotPlanar { face: 1 });
}

/// Pin #21829: coaxial cone faces whose frames start at different azimuths (a cone roll's
/// caps and rim walls at any sweep that is not a quarter) sew whichever comes first.
#[test]
fn coaxial_cones_sharing_circle_edges_sew_at_non_quarter_sweeps() {
    let pt = |r: f64, z: f64, deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        p(r * c, r * s, z)
    };
    let arc = |r: f64, z: f64, a0: f64, a1: f64| SewEdge::Arc {
        a: pt(r, z, a0),
        b: pt(r, z, a1),
        mid: pt(r, z, 0.5 * (a0 + a1)),
    };
    let dir = |q: Point3| Vec3::new(q.x, q.y, q.z);
    let revolved = |a: Point3, b: Point3| SewSurface::Revolved {
        a,
        b,
        axis_origin: p(0., 0., 0.),
        axis: Vec3::new(0., 0., 1.),
    };
    let frustum = |sweep: f64, walls_first: bool| {
        let (a0, a1) = (0.0, sweep);
        let (ob0, ob1) = (pt(60.0, 0.0, a0), pt(60.0, 0.0, a1));
        let (ot0, ot1) = (pt(30.0, 40.0, a0), pt(30.0, 40.0, a1));
        let (ib0, ib1) = (pt(59.2, -0.6, a0), pt(59.2, -0.6, a1));
        let (it0, it1) = (pt(29.2, 39.4, a0), pt(29.2, 39.4, a1));
        let outer = SewFace {
            loops: vec![vec![
                arc(60.0, 0.0, a0, a1),
                line(ob1, ot1),
                arc(30.0, 40.0, a1, a0),
                line(ot0, ob0),
            ]],
            surface: revolved(ob0, ot0),
            probe: Some((pt(45.0, 20.0, 0.5 * a1), dir(pt(0.8, 0.6, 0.5 * a1)))),
        };
        let inner = SewFace {
            loops: vec![vec![
                arc(59.2, -0.6, a1, a0),
                line(ib0, it0),
                arc(29.2, 39.4, a0, a1),
                line(it1, ib1),
            ]],
            surface: revolved(ib0, it0),
            probe: Some((pt(44.2, 19.4, 0.5 * a1), dir(pt(-0.8, -0.6, 0.5 * a1)))),
        };
        let top_rim = SewFace {
            loops: vec![vec![
                arc(30.0, 40.0, a0, a1),
                line(ot1, it1),
                arc(29.2, 39.4, a1, a0),
                line(it0, ot0),
            ]],
            surface: revolved(ot1, it1),
            probe: Some((pt(29.6, 39.7, 0.5 * a1), dir(pt(-0.6, 0.8, 0.5 * a1)))),
        };
        let bot_rim = SewFace {
            loops: vec![vec![
                arc(60.0, 0.0, a1, a0),
                line(ob0, ib0),
                arc(59.2, -0.6, a0, a1),
                line(ib1, ob1),
            ]],
            surface: revolved(ob1, ib1),
            probe: Some((pt(59.6, -0.3, 0.5 * a1), dir(pt(0.6, -0.8, 0.5 * a1)))),
        };
        let end0 = quad(ob0, ot0, it0, ib0);
        let end1 = quad(ob1, ib1, it1, ot1);
        if walls_first {
            vec![top_rim, bot_rim, end0, end1, outer, inner]
        } else {
            vec![outer, inner, top_rim, bot_rim, end0, end1]
        }
    };
    // The section's area times its centroid's radius times the sweep (Pappus), from the
    // section's corners (shoelace and centroid of the quadrilateral in (r, z)).
    let section = [(60.0, 0.0), (30.0, 40.0), (29.2, 39.4), (59.2, -0.6)];
    let (mut area2, mut moment6) = (0.0_f64, 0.0_f64);
    for i in 0..4 {
        let ((r0, z0), (r1, z1)) = (section[i], section[(i + 1) % 4]);
        let cross = r0 * z1 - r1 * z0;
        area2 += cross;
        moment6 += (r0 + r1) * cross;
    }
    let pappus = |deg: f64| (moment6 / 6.0).abs() * deg.to_radians();
    assert!((area2.abs() / 2.0 - 50.0).abs() < 1e-9);
    for deg in [100.0, 200.0, 359.0] {
        for walls_first in [false, true] {
            let tag = format!("{deg} deg, walls first {walls_first}");
            let body = sewn(&frustum(deg, walls_first)).unwrap_or_else(|e| panic!("{tag}: {e}"));
            assert_eq!(body.faces().count(), 6, "{tag}");
            clean(&body);
            let (got, want) = (volume(&body), pappus(deg));
            assert!((got - want).abs() < 1e-8 * want, "{tag}: {got} vs {want}");
        }
    }
}

#[test]
fn a_coincidence_that_is_not_a_length_is_refused() {
    let faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    for near in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let r = with_cx(|cx| sew(&faces, Length::from_mm(near), cx)).map(|m| m.body);
        assert!(matches!(fault(r), SewFault::Coincidence { .. }));
    }
}

#[test]
fn a_chain_read_either_way_by_a_wall_and_its_cap_is_one_edge() {
    // The joining stroke of a script font: its control points' mean lies exactly halfway
    // between two steps of the grid, and summed in order one way and the other rounded to
    // different steps, giving the wall and the cap two edges. Here the cubic is the +x side of
    // a prism 1 high whose cap reads it backwards.
    let ctrl = [
        (34.74439583333333, 11.397236111111111),
        (35.066196759259256, 11.722652777777778),
        (35.32833796296296, 11.885361111111111),
        (35.53081944444444, 11.885361111111111),
    ];
    let at = |z: f64| -> SewEdge { chain(3, ctrl.iter().map(|(x, y)| p(*x, *y, z)).collect()) };
    let (bottom, top) = (at(0.0), at(1.0));
    let (s0, e0) = bottom.ends().unwrap();
    let (s1, e1) = top.ends().unwrap();
    // The far corner, off the chord, closing a triangle-like section.
    let (c0, c1) = (p(34.7, 12.5, 0.0), p(34.7, 12.5, 1.0));
    let faces = vec![
        plane(vec![vec![bottom.reversed(), line(s0, c0), line(c0, e0)]]),
        plane(vec![vec![top.clone(), line(e1, c1), line(c1, s1)]]),
        SewFace {
            loops: vec![vec![
                bottom.clone(),
                line(e0, e1),
                top.reversed(),
                line(s1, s0),
            ]],
            surface: SewSurface::Ruled { a: bottom, b: top },
            probe: Some((p(35.2, 11.6, 0.5), Vec3::new(0.5, -1.0, 0.0))),
        },
        quad(e0, c0, c1, e1),
        quad(c0, s0, s1, c1),
    ];
    let body = sewn(&faces).unwrap();
    clean(&body);
    assert_eq!(body.edges().count(), 9);
}

fn sewn_touching(faces: &[SewFace]) -> Result<Brep, MakeError> {
    with_cx(|cx| sew_touching(faces, Length::from_mm(NEAR), cx)).map(|m| m.body)
}

/// A body touching itself along the line `a`-`b`: one radial edge of four fins there, one
/// vertex at each end, which scx's check admits under `Contacts::Radial` and refuses by the
/// manifold-only default, naming the edge; otherwise clean.
fn radial_along(b: &Brep, a: Point3, z: Point3) {
    let radial: Vec<_> = b.edges().filter(|e| e.fins().len() > 2).collect();
    assert_eq!(radial.len(), 1, "one radial edge");
    let e = radial[0];
    assert_eq!(e.fins().len(), 4);
    let ends: Vec<Point3> = e
        .ends()
        .iter()
        .map(|&v| b.vertex(v).unwrap().point())
        .collect();
    assert!(
        ends == [a, z] || ends == [z, a],
        "the edge runs along the line: {ends:?}"
    );
    for q in [a, z] {
        assert_eq!(
            b.vertices().filter(|v| v.point() == q).count(),
            1,
            "one vertex at {q:?}"
        );
    }
    with_cx(|cx| {
        assert_eq!(
            scx_check::contract(b, cx, Contacts::Refused).unwrap_err(),
            ContractError::Broken(Breach::NonManifoldEdge {
                edge: e.id(),
                fins: 4
            })
        );
        scx_check::contract(b, cx, Contacts::Radial).unwrap();
    });
    clean(b);
}

fn ring(pts: &[(f64, f64)], z: f64) -> Vec<SewEdge> {
    (0..pts.len())
        .map(|i| {
            let ((ax, ay), (bx, by)) = (pts[i], pts[(i + 1) % pts.len()]);
            line(p(ax, ay, z), p(bx, by, z))
        })
        .collect()
}

fn down(l: Vec<SewEdge>) -> Vec<SewEdge> {
    l.into_iter().rev().map(|e| e.reversed()).collect()
}

/// Two boxes sharing a face touch face to face: at each edge of that face two faces leave the
/// same way and lie on each other, so which faces bound which box is ambiguous; the touching
/// sew refuses rather than guess.
#[test]
fn faces_lying_on_each_other_at_an_edge_are_refused_as_ambiguous() {
    let mut faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    faces.extend(box_faces(p(2., 0., 0.), Vec3::new(2.0, 3.0, 4.0)));
    assert_eq!(fault(sewn_touching(&faces)), SewFault::AmbiguousContact);
    // The plain sew refuses the four faces on one edge too.
    assert_eq!(fault(sewn(&faces)), SewFault::Nonmanifold);
}

/// A 10 x 6 x 2 plate with a triangular cut-out whose corner touches the plate's edge x = 0
/// at (0, 3): the plate touches itself along the line of that corner, where four walls meet.
/// The touching sew makes that line one radial edge (PF1548; it refused the pinch before, by
/// the coordinator's ruling 12-06 KC-24, while scx had no edge contact in sew): the plate
/// less the prism of the triangle, 10 6 2 - 1 2 = 118.
#[test]
fn a_cut_out_touching_the_outline_at_a_corner_closes_on_a_radial_edge() {
    let outline = [(0.0, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0), (0.0, 3.0)];
    // Clockwise: a hole.
    let hole = [(0.0, 3.0), (2.0, 3.5), (2.0, 2.5)];
    let mut faces = vec![
        plane(vec![ring(&outline, 2.0), ring(&hole, 2.0)]),
        plane(vec![down(ring(&outline, 0.0)), down(ring(&hole, 0.0))]),
    ];
    for pts in [&outline[..], &hole[..]] {
        for i in 0..pts.len() {
            let ((ax, ay), (bx, by)) = (pts[i], pts[(i + 1) % pts.len()]);
            faces.push(quad(
                p(ax, ay, 0.0),
                p(bx, by, 0.0),
                p(bx, by, 2.0),
                p(ax, ay, 2.0),
            ));
        }
    }
    // The pin builds it with an edge per wedge (each cap one loop through the corner twice),
    // and SMLib's check passes the vertex the wedges share, which is not a manifold (docs/12
    // check-passes-non-manifold-vertex). scx makes the line one radial edge, which its check
    // admits under `Contacts::Radial`.
    let body = sewn_touching(&faces).unwrap();
    radial_along(&body, p(0.0, 3.0, 0.0), p(0.0, 3.0, 2.0));
    assert_eq!(body.faces().count(), 2 + 5 + 3);
    assert!((volume(&body) - 118.0).abs() < 1e-9, "{}", volume(&body));
    // The plain sew refuses it: four faces on one edge.
    assert_eq!(fault(sewn(&faces)), SewFault::Nonmanifold);
}

/// A 40 x 40 x 1 plate with a grid of 400 square holes, as a perforated sheet's caps carry
/// them: the holes touch nothing, so each cap keeps its outline and every hole as a loop of
/// its own.
#[test]
fn a_plate_of_many_holes_keeps_each_hole_a_loop_of_its_own() {
    let n = 20;
    let side = 2.0 * n as f64;
    let outline = vec![(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)];
    let holes: Vec<Vec<(f64, f64)>> = (0..n)
        .flat_map(|i| (0..n).map(move |j| (2.0 * i as f64 + 0.5, 2.0 * j as f64 + 0.5)))
        .map(|(x, y)| vec![(x, y), (x, y + 1.0), (x + 1.0, y + 1.0), (x + 1.0, y)])
        .collect();
    let loops: Vec<&Vec<(f64, f64)>> = std::iter::once(&outline).chain(&holes).collect();
    let mut faces = vec![
        plane(loops.iter().map(|l| ring(l, 1.0)).collect()),
        plane(loops.iter().map(|l| down(ring(l, 0.0))).collect()),
    ];
    for pts in &loops {
        for i in 0..pts.len() {
            let ((ax, ay), (bx, by)) = (pts[i], pts[(i + 1) % pts.len()]);
            faces.push(quad(
                p(ax, ay, 0.0),
                p(bx, by, 0.0),
                p(bx, by, 1.0),
                p(ax, ay, 1.0),
            ));
        }
    }
    let body = sewn_touching(&faces).unwrap();
    clean(&body);
    assert_eq!(body.faces().count(), 2 + 4 + 4 * n * n);
    assert_eq!(
        body.faces()
            .filter(|f| f.record().loops.len() == 1 + n * n)
            .count(),
        2,
        "each cap: the outline and every hole"
    );
    assert_eq!(
        body.vertices().count(),
        8 * (1 + n * n),
        "no vertex shared between loops"
    );
    let want = side * side - (n * n) as f64;
    assert!((volume(&body) - want).abs() < 1e-9 * want);
}

/// Two boxes touching along one edge only make two bodies, which the touching sew refuses.
#[test]
fn boxes_touching_only_along_an_edge_are_refused() {
    let mut faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
    faces.extend(box_faces(p(2., 3., 0.), Vec3::new(2.0, 3.0, 4.0)));
    assert_eq!(fault(sewn_touching(&faces)), SewFault::EdgeContactOnly);
}

/// A unit plan cell `(i, j)` and the heights it is filled between.
type Cell = ((i32, i32), (f64, f64));

/// The faces of a stack of unit plan cells, cell `(i, j)` over `[i, i + 1] x [j, j + 1]`
/// filled from `z` = lo to hi: a top and a bottom each, and the side walls left bare by the
/// neighbour across, cut at every height used so that every edge meets its twin exactly.
fn cell_faces(cells: &[Cell]) -> Vec<SewFace> {
    let mut levels: Vec<f64> = cells.iter().flat_map(|(_, (lo, hi))| [*lo, *hi]).collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    let range = |c: (i32, i32)| cells.iter().find(|(k, _)| *k == c).map(|(_, r)| *r);
    let mut faces = Vec::new();
    for &((i, j), (lo, hi)) in cells {
        let (x0, y0) = (f64::from(i), f64::from(j));
        let (x1, y1) = (x0 + 1.0, y0 + 1.0);
        faces.push(quad(
            p(x0, y0, hi),
            p(x1, y0, hi),
            p(x1, y1, hi),
            p(x0, y1, hi),
        ));
        faces.push(quad(
            p(x0, y0, lo),
            p(x0, y1, lo),
            p(x1, y1, lo),
            p(x1, y0, lo),
        ));
        // each side: the neighbour across it and the side's foot, run with the material on
        // its left seen from outside
        let sides = [
            ((i + 1, j), (x1, y0), (x1, y1)),
            ((i - 1, j), (x0, y1), (x0, y0)),
            ((i, j + 1), (x1, y1), (x0, y1)),
            ((i, j - 1), (x0, y0), (x1, y0)),
        ];
        for (across, (ax, ay), (bx, by)) in sides {
            let hidden = range(across);
            for w in levels.windows(2) {
                let (z0, z1) = (w[0], w[1]);
                let inside = z0 >= lo && z1 <= hi;
                let covered = hidden.is_some_and(|(nlo, nhi)| z0 >= nlo && z1 <= nhi);
                if inside && !covered {
                    faces.push(quad(
                        p(ax, ay, z0),
                        p(bx, by, z0),
                        p(bx, by, z1),
                        p(ax, ay, z1),
                    ));
                }
            }
        }
    }
    faces
}

/// A ring of four blocks whose two ends touch along the line x = y = 1 (test-gaps TG377):
/// the end over `[0, 1]^2` stands from 0 to 2, the end over `[1, 2]^2` from -1 to 3, joined
/// round the far side (volume 2 2 + 2 2 + 2 4 + 4 = 20). Along the line z = 0..2 the four
/// walls meet, a contact; at each of its ends one block's cap meets the other's walls running
/// on. The pin splits the faces there into two fans with an edge per wedge, which lie on each
/// other, ends and all (refused by name before PF1548, ruling 12-06 SEW: SPLIT-END LINE
/// CONTACT); the touching sew makes the line one radial edge with one vertex at each end.
#[test]
fn a_contact_line_whose_ends_meet_other_walls_closes_on_a_radial_edge() {
    let (a, b, c) = ((0.0, 2.0), (-1.0, 3.0), (0.0, 2.0));
    let cells = [
        ((0, -1), a),
        ((0, 0), a),
        ((1, -1), c),
        ((2, -1), c),
        ((2, 0), b),
        ((2, 1), b),
        ((1, 1), b),
    ];
    let faces = cell_faces(&cells);
    // The plain sew refuses the four faces on the contact line.
    assert_eq!(fault(sewn(&faces)), SewFault::Nonmanifold);
    let body = sewn_touching(&faces).unwrap();
    radial_along(&body, p(1.0, 1.0, 0.0), p(1.0, 1.0, 2.0));
    assert!((volume(&body) - 20.0).abs() < 1e-9, "{}", volume(&body));
    // Apart (the second end moved off the line), the ring sews to a clean solid of its cells.
    let apart: Vec<_> = cells
        .iter()
        .copied()
        .filter(|(k, _)| *k != (1, 1))
        .collect();
    let body = sewn_touching(&cell_faces(&apart)).unwrap();
    clean(&body);
    assert!((volume(&body) - 16.0).abs() < 1e-9, "{}", volume(&body));
}

/// A lining that is not wholly inside one solid lines no cavity: on one of the solid's faces,
/// along an edge of it, through it, out of it on either side, or from one solid into the next.
/// No body is made, whichever corner of the lining is listed first: all its faces' orders are
/// tried, before the solid's and after.
#[test]
fn a_cavity_that_touches_or_leaves_its_solid_is_refused() {
    let outer = || {
        let mut faces = box_faces(p(0., 0., 0.), Vec3::new(2.0, 3.0, 4.0));
        faces.extend(box_faces(p(2.5, 0., 0.), Vec3::new(2.0, 3.0, 4.0)));
        faces
    };
    let (touches, leaves) = (
        [CavityCause::Touching].as_slice(),
        [CavityCause::Outside].as_slice(),
    );
    let either = &[CavityCause::Touching, CavityCause::Outside];
    for (what, o, size, want) in [
        (
            "on a side",
            p(0.0, 0.75, 1.0),
            Vec3::new(1.0, 1.5, 2.0),
            touches,
        ),
        (
            "on the far side",
            p(1.0, 0.75, 1.0),
            Vec3::new(1.0, 1.5, 2.0),
            touches,
        ),
        (
            "along an edge",
            p(0.0, 0.0, 1.0),
            Vec3::new(1.0, 1.5, 2.0),
            touches,
        ),
        (
            "on top",
            p(0.5, 0.75, 2.0),
            Vec3::new(1.0, 1.5, 2.0),
            touches,
        ),
        (
            "right through",
            p(0.5, 0.75, 0.0),
            Vec3::new(1.0, 1.5, 4.0),
            touches,
        ),
        (
            "out near",
            p(-1.0, 0.75, 1.0),
            Vec3::new(2.0, 1.5, 2.0),
            leaves,
        ),
        (
            "out far",
            p(1.0, 0.75, 1.0),
            Vec3::new(1.25, 1.5, 2.0),
            leaves,
        ),
        (
            "out on top",
            p(0.5, 0.75, 2.0),
            Vec3::new(1.0, 1.5, 3.0),
            leaves,
        ),
        (
            "into the next",
            p(1.0, 0.75, 1.0),
            Vec3::new(2.5, 1.5, 2.0),
            leaves,
        ),
        (
            "out from a side",
            p(0.0, 0.75, 1.0),
            Vec3::new(2.25, 1.5, 2.0),
            either,
        ),
    ] {
        for turn in 0..6 {
            for first in [false, true] {
                let mut lining = cavity_faces(o, size);
                lining.rotate_left(turn);
                let faces = if first {
                    lining.into_iter().chain(outer()).collect()
                } else {
                    let mut faces = outer();
                    faces.extend(lining);
                    faces
                };
                match sewn(&faces) {
                    Err(MakeError::SplineBody(SplineBodyFault::Cavity { cause, .. }))
                        if want.contains(&cause) => {}
                    got => panic!("{what}, {turn}, {first}: {:?}", got.map(|b| volume(&b))),
                }
            }
        }
    }
    // Sharing a corner, or every corner, with the solid is told before a cavity is looked for.
    let corner = |size| {
        let mut faces = outer();
        faces.extend(cavity_faces(p(0., 0., 0.), size));
        fault(sewn(&faces))
    };
    assert_eq!(corner(Vec3::new(1.0, 1.5, 2.0)), SewFault::VertexContact);
    assert_eq!(corner(Vec3::new(2.0, 3.0, 4.0)), SewFault::Nonmanifold);
}

/// Linings among several solids: each goes in the one around it, whichever pieces come first.
/// Two boxes with a cavity in the second; two cavities in one box; a cavity in each; and a
/// solid standing in a cavity, with a cavity of its own. Every point is in the region the
/// boxes give it, no two voids are one, and the volumes add up.
#[test]
fn each_cavity_is_in_the_solid_around_it() {
    let unit = Vec3::new(1.0, 1.0, 1.0);
    let big = Vec3::new(10.0, 10.0, 10.0);
    let solid = |x: f64| box_faces(p(x, 0., 0.), big);
    // (pieces, volume, the shells of each solid, points of the voids, points of the material)
    type Case = (Vec<Vec<SewFace>>, f64, Vec<usize>, Vec<Point3>, Vec<Point3>);
    let cases: Vec<Case> = vec![
        (
            vec![solid(0.0), solid(20.0), cavity_faces(p(24., 4., 4.), unit)],
            1999.0,
            vec![1, 2],
            vec![p(24.5, 4.5, 4.5)],
            vec![p(4.5, 4.5, 4.5), p(22., 2., 2.)],
        ),
        (
            vec![
                solid(0.0),
                cavity_faces(p(2., 2., 2.), unit),
                cavity_faces(p(6., 6., 6.), unit * 2.0),
            ],
            991.0,
            vec![3],
            vec![p(2.5, 2.5, 2.5), p(7., 7., 7.)],
            vec![p(5., 5., 5.)],
        ),
        (
            vec![
                solid(0.0),
                solid(20.0),
                cavity_faces(p(4., 4., 4.), unit),
                cavity_faces(p(24., 4., 4.), unit * 2.0),
            ],
            1991.0,
            vec![2, 2],
            vec![p(4.5, 4.5, 4.5), p(25., 5., 5.)],
            vec![p(1., 1., 1.), p(21., 1., 1.)],
        ),
        (
            vec![
                solid(0.0),
                cavity_faces(p(1., 1., 1.), unit * 8.0),
                box_faces(p(2., 2., 2.), unit * 6.0),
                cavity_faces(p(4., 4., 4.), unit * 2.0),
            ],
            1000.0 - 512.0 + 216.0 - 8.0,
            vec![2, 2],
            vec![p(1.5, 5., 5.), p(5., 5., 5.)],
            vec![p(0.5, 5., 5.), p(3., 5., 5.)],
        ),
    ];
    for (k, (pieces, want, bounds, voids, material)) in cases.into_iter().enumerate() {
        // every turn of the pieces, forward and back
        for turn in 0..12 {
            let mut order: Vec<usize> = (0..pieces.len()).collect();
            order.rotate_left(turn % pieces.len());
            if turn >= 6 {
                order.reverse();
            }
            let what = format!("case {k}, {order:?}");
            // each piece from another of its faces too: that sets which corner is its first
            let faces: Vec<SewFace> = order
                .iter()
                .flat_map(|&i| {
                    let mut piece = pieces[i].clone();
                    let faces = piece.len();
                    piece.rotate_left((turn + i) % faces);
                    piece
                })
                .collect();
            let body = sewn(&faces).unwrap();
            clean(&body);
            assert!(
                (volume(&body) - want).abs() < 1e-8,
                "{what}: {}",
                volume(&body)
            );
            assert_eq!(body.lumps().count(), bounds.len(), "{what}");
            let outside = body.outside().id();
            let empty: Vec<_> = voids.iter().map(|&q| region_at(&body, q)).collect();
            let full: Vec<_> = material.iter().map(|&q| region_at(&body, q)).collect();
            let solid_at = |r| body.region(r).unwrap().is_solid();
            assert!(
                empty.iter().all(|&r| !solid_at(r) && r != outside),
                "{what}"
            );
            assert!(full.iter().all(|&r| solid_at(r)), "{what}");
            // each solid with its own cavities: its outer shell and one for each of them
            let mut shells: Vec<usize> = body
                .regions()
                .filter(|r| r.is_solid())
                .map(|r| r.shells().count())
                .collect();
            shells.sort_unstable();
            assert_eq!(shells, bounds, "{what}");
            // no two voids are one, and as many materials as solids
            assert_ne!(empty.first(), empty.get(1), "{what}");
            let distinct: std::collections::BTreeSet<_> = full.iter().copied().collect();
            assert_eq!(distinct.len(), bounds.len(), "{what}");
        }
    }
}
