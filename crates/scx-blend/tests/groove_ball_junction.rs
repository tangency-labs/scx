// Written for solidcorex. Apache-2.0.
//! Row PF6362 (the case lab's `torus_groove_rim` with its sphere, Brett's case 13): a 20 mm
//! cube cut to a cylinder of radius 11 about z, less a torus (major 12, minor 5) about z, plus
//! a ball of radius 10 at the centre, which fills the groove's floor. The ball meets the
//! groove's wall in two circles, `rho = 219 / 24`, and the round there rolls in the groove
//! against both.
//!
//! The largest round, in closed form: the ball of radius `r` touching the wall at `q` (`n` the
//! unit normal there, towards the tube's centre) has its centre at `q + r n`, and touches the
//! ball of radius 10 from outside where `|q + r n| = 10 + r`, so
//! `r = (|q|^2 - 100) / (2 (10 - q.n))`. On the groove's rim it is least at the middle of a
//! cube face, `q = (10, 0, sqrt 21)`, `n = (2, 0, -sqrt 21) / 5`: `21 / 20.4 = 35 / 34`. Past
//! it the round's contact runs off the wall over the rim there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, RollWhy, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, UseGeom};
use scx_check::Scope;
use scx_curve::{Curve2, Line2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(Proofs::Sample, |cx| boolean(a, b, how, cx))
        .unwrap()
        .body
}

fn body() -> Brep {
    body_seamed(0.0)
}

/// [`body`] with the ball's seam turned `deg` about z, which cuts each junction circle in two
/// at the groove's own seam.
fn body_seamed(deg: f64) -> Brep {
    body_at(Point3::ORIGIN, deg)
}

/// [`body_seamed`], its centre at `c`.
fn body_at(c: Point3, deg: f64) -> Brep {
    body_turned(c, deg, 0.0)
}

/// [`body_at`], the groove's own seam turned `groove` degrees about z.
fn body_turned(c: Point3, deg: f64, groove: f64) -> Brep {
    let doc = Document::default();
    let at = |z: f64| Frame::new(c + Vec3::Z * z, Vec3::Z, Vec3::X).unwrap();
    let corner = c - Vec3::new(10.0, 10.0, 10.0);
    let cube_at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    let cube = made::block(&cube_at, [mm(20.0); 3], &doc).unwrap().body;
    let cyl = made::cylinder(&at(-11.0), mm(11.0), mm(22.0), &doc)
        .unwrap()
        .body;
    let (gy, gx) = scx_num::fmath::sin_cos(groove.to_radians());
    let ring_at = Frame::new(c, Vec3::Z, Vec3::new(gx, gy, 0.0)).unwrap();
    let ring = made::torus(&ring_at, mm(12.0), mm(5.0), &doc).unwrap().body;
    let (y, x) = scx_num::fmath::sin_cos(deg.to_radians());
    let turned = Frame::new(c, Vec3::Z, Vec3::new(x, y, 0.0)).unwrap();
    let ball = made::sphere(&turned, mm(10.0), &doc).unwrap().body;
    let waist = op(&cube, &cyl, BooleanOp::Intersect);
    op(
        &op(&waist, &ring, BooleanOp::Subtract),
        &ball,
        BooleanOp::Union,
    )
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

fn full_clean(b: &Brep) {
    let report = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// The upper circle's edges: those on the torus with the sphere (`junction`) or with neither
/// the sphere nor the torus (the rim), above z = 0.
fn upper(b: &Brep, junction: bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            let ball = on(|s| matches!(s, Surface::Sphere(_)));
            let other = on(|s| !matches!(s, Surface::Sphere(_) | Surface::Torus(_)));
            on(|s| matches!(s, Surface::Torus(_)))
                && (if junction { ball } else { other })
                && e.start().point().z > 0.0
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    round_with(b, edges, r, EdgeOverflow::KeepEdges, proofs)
}

fn round_with(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = (Size::Radius(mm(r)), Section::Circle);
    sized(b, edges, (size, section), edge_overflow, proofs)
}

/// The equal chamfer `d` of `edges`.
fn chamfer(
    b: &Brep,
    edges: Vec<EdgeId>,
    d: f64,
    how: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    sized(b, edges, (size, Section::Chord), how, proofs)
}

fn sized(
    b: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (Size, Section),
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| {
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        blend_with(b, &[ask], &opts, cx).map(|x| x.done.body)
    })
}

/// Past `35/34` the rim is kept (the default) and the ball rolls on it where the wall has run
/// out. What it adds, by two quadratures of the exact region (the round's flux and ray slices)
/// that agree to 4e-11. At 1.03 the run on the rim is short, and less is added than by the
/// round rolled past.
#[test]
fn past_the_rim_the_ball_rolls_on_it() {
    let b = body();
    let base = volume(&b);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (r, added) in [
            (1.1, 11.730_144_982),
            (1.25, 15.561_031_532),
            (1.5, 22.969_412_883),
        ] {
            let got = round(&b, upper(&b, true), r, proofs)
                .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
            full_clean(&got);
            assert_rim_stands(&b, &got);
            let v = volume(&got) - base;
            assert!(
                (v - added).abs() < 2e-5,
                "{r} {proofs:?}: adds {v}, not {added}"
            );
        }
    }
    let first = round(&b, upper(&b, true), 1.0295, Proofs::Sample).unwrap();
    full_clean(&first);
    let just = round(&b, upper(&b, true), 1.03, Proofs::Sample).unwrap();
    full_clean(&just);
    let past = round_with(
        &b,
        upper(&b, true),
        1.03,
        EdgeOverflow::RollPast,
        Proofs::Sample,
    );
    let past = past.unwrap();
    full_clean(&past);
    let (just, past) = (volume(&just) - base, volume(&past) - base);
    assert!(just <= past + 1e-6 && past - just < 1e-3, "{just} {past}");
}

/// The cube's top and side faces are untouched: every rim point of `b` above z = 0 is still on
/// an edge of `got`.
fn assert_rim_stands(b: &Brep, got: &Brep) {
    assert_stand(b, &upper(b, false), got);
}

/// Every point of the `edges` of `b` is still on an edge of `got`.
fn assert_stand(b: &Brep, edges: &[EdgeId], got: &Brep) {
    let curves = |b: &Brep| -> Vec<(scx_curve::Curve, scx_num::extent1d::Extent1d)> {
        b.edges()
            .filter_map(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
                scx_brep::EdgeShape::Collapsed => None,
            })
            .collect()
    };
    let after = curves(got);
    for &e in edges {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            b.edge(e).map(scx_brep::Edge::shape)
        else {
            panic!("a rim edge with no curve");
        };
        for k in 0..=8 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
            let p = curve.point(t);
            let near = after.iter().any(|(c, over)| {
                c.invert_within(p, Some(over), &mut Budget::unlimited(), &Stop::new())
                    .is_ok_and(|f| f.into_foot().distance < 1e-5)
            });
            assert!(near, "the edge is gone at {p:?}");
        }
    }
}

/// With the rim rounded 1 first the wall ends at that round's contact, reached at the cube
/// faces' middles at `r = 1/2`: past it the ball rolls on over the smooth edge onto the rim's
/// round and back, at each of the four faces (row PF6364). The bodies, by quadrature of the
/// exact region (the ball on `|c| = 10 + r` at `1 + r` from the rim round's centre line).
/// No sharp edge is crossed, so both options give it.
#[test]
fn a_junction_round_runs_on_over_the_rims_round() {
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    for (r, whole) in [
        (0.7, 6_543.975_510),
        (0.75, 6_544.625_134),
        (1.0, 6_548.500_836),
    ] {
        for (proofs, how) in ways(r) {
            let got = round_with(&rim, upper(&rim, true), r, how, proofs)
                .unwrap_or_else(|e| panic!("{r} {how:?} {proofs:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got);
            assert!((v - whole).abs() < 5e-5, "{r} {how:?} {proofs:?}: {v}");
        }
    }
    // just past the size that stays on the wall
    let first = round(&rim, upper(&rim, true), 0.501, Proofs::Sample).unwrap();
    full_clean(&first);
}

/// After the rim's round 1 the contact reaches the round's corners at `r = 29/22`: refused past
/// it under either option, naming a size under it that builds.
#[test]
fn a_junction_round_past_the_rims_rounds_corners_names_29_22() {
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    for how in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let e = round_with(&rim, upper(&rim, true), 1.33, how, Proofs::Sample).unwrap_err();
        let InsertError::TooLarge { fits, .. } = e else {
            panic!("{how:?}: {e:?}");
        };
        let limit = 29.0 / 22.0;
        assert!(fits < limit && limit - fits < 0.0101, "{how:?}: {fits}");
        let again = round_with(&rim, upper(&rim, true), fits, how, Proofs::Sample);
        full_clean(&again.unwrap_or_else(|e| panic!("{how:?} at {fits}: {e:?}")));
    }
}

/// The modes and options a size is built in: all of them at 1, one at the others, each body
/// taking seconds to check.
fn ways(r: f64) -> Vec<(Proofs, EdgeOverflow)> {
    let (keep, past) = (EdgeOverflow::KeepEdges, EdgeOverflow::RollPast);
    if (r - 1.0).abs() > 1e-9 {
        return vec![(Proofs::Sample, keep)];
    }
    vec![
        (Proofs::Sample, keep),
        (Proofs::Sample, past),
        (Proofs::Prove, keep),
        (Proofs::Prove, past),
    ]
}

/// The rim's round `l` and the junction's `r` asked in one blend, on the upper side.
fn together(
    b: &Brep,
    l: f64,
    r: f64,
    how: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let rim = (upper(b, false), l);
    let junction = (upper(b, true), r);
    asked(b, &[rim, junction], how, proofs)
}

fn asked(
    b: &Brep,
    asks: &[(Vec<EdgeId>, f64)],
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(proofs, |cx| {
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        blend_with(b, &asks, &opts, cx).map(|x| x.done.body)
    })
}

/// The rim's round and the junction's in one blend, past where they meet on the wall
/// (0.6687369 at one size): the junction goes first and the rim's ball rolls on its round over
/// the middle of each cube face (row PF6364). What the junction adds to the body with the rim
/// alone rounded, by quadrature outside the kernel: its own section turned about the axis,
/// and what the rim's round takes less for rolling on it (flux through the strips that differ).
#[test]
fn a_rims_round_gives_way_to_the_junctions_in_one_blend() {
    let b = body();
    for (l, r, added) in [
        (0.7, 0.7, 4.330_497_13 + 0.001_391_40),
        (0.8, 0.8, 5.781_563_75 + 0.045_945_78),
        (1.0, 1.0, 9.465_827_44 + 0.396_737_61),
        (1.02, 1.02, 9.896_590_51 + 0.452_600_62),
        (1.0, 0.6, 3.115_338_16 + 0.010_477_71),
        (1.5, 0.8, 5.781_563_75 + 0.651_301_86),
        (0.5, 1.0, 9.465_827_44 + 0.046_527_48),
    ] {
        let rim = volume(&round(&b, upper(&b, false), l, Proofs::Sample).unwrap());
        for (proofs, how) in ways(l.max(r)) {
            let got = together(&b, l, r, how, proofs)
                .unwrap_or_else(|e| panic!("{l} {r} {how:?} {proofs:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got);
            assert!(
                (v - rim - added).abs() < 5e-5,
                "{l} {r} {how:?} {proofs:?}: adds {}, not {added}",
                v - rim
            );
            if (l, r) == (1.0, 1.0) {
                assert!((v - 6_549.563_931).abs() < 5e-5, "{v}");
            }
        }
    }
    // just past where they meet
    let just = together(&b, 0.669, 0.669, EdgeOverflow::KeepEdges, Proofs::Sample).unwrap();
    full_clean(&just);
}

/// The area of a face.
fn face_area(f: scx_brep::Face<'_>) -> f64 {
    scx_mass::face_area(
        f,
        RelAccuracy::new(1e-6).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The upper wall's faces, on the groove's own torus.
fn upper_wall(b: &Brep) -> Vec<scx_brep::Face<'_>> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(t) if t.minor() == mm(5.0)))
        .filter(|f| f.uses().any(|u| u.edge().start().point().z > 1.0))
        .collect()
}

/// The wall where the junction's contact, the circle `rho` about the axis, meets the rim's
/// contact in the middle of each cube face and nowhere else: four faces, alike, each two next
/// to each other with one vertex in common there and no edge.
fn assert_met(b: &Brep, rho: f64, what: &str) {
    let z = (25.0 - (rho - 12.0) * (rho - 12.0)).sqrt();
    let wall = upper_wall(b);
    assert_eq!(wall.len(), 4, "{what}");
    let whole: f64 = wall.iter().map(|f| face_area(*f)).sum();
    for f in &wall {
        let a = face_area(*f);
        assert!(
            a > 0.1 && (4.0 * a - whole).abs() < 1e-3,
            "{what}: {a} of {whole}"
        );
    }
    let of = |f: &scx_brep::Face<'_>| -> (Vec<EdgeId>, Vec<scx_brep::VertexId>) {
        let edges: Vec<_> = f.uses().map(scx_brep::Use::edge).collect();
        let ends = edges.iter().flat_map(|e| [e.start().id(), e.end().id()]);
        (edges.iter().map(|e| e.id()).collect(), ends.collect())
    };
    for (x, y) in [(rho, 0.0), (0.0, rho), (-rho, 0.0), (0.0, -rho)] {
        let at = Point3::new(x, y, z);
        let near: Vec<_> = b
            .vertices()
            .filter(|v| (v.point() - at).length() < 1e-3)
            .collect();
        let [v] = near.as_slice() else {
            panic!("{what}: {} vertices at {at:?}", near.len());
        };
        assert!((v.point() - at).length() < 1e-5, "{what}: {:?}", v.point());
        let on: Vec<_> = wall
            .iter()
            .map(of)
            .filter(|f| f.1.contains(&v.id()))
            .collect();
        let [p, q] = on.as_slice() else {
            panic!("{what}: {} wall faces at {at:?}", on.len());
        };
        assert!(
            !p.0.iter().any(|e| q.0.contains(e)),
            "{what}: an edge at {at:?}"
        );
    }
}

/// First contact: with the rim rounded 1 the two contacts on the wall meet at `r = 1/2` in the
/// middle of each cube face, `rho = 9.5` (the ball's centre is at 9.75, and the rim round's at
/// `9.5 - 2.5 / 5 = 10 - 1`). There the wall is left in four faces that share the four points;
/// just under it is one face round the axis, just past it four faces apart. In every order of
/// the asks, in two operations as in one. What the junction adds, in closed form: `pi` times
/// the integral of `rho^2 dz` round its section (three arcs); past the contact the rim's ball
/// gives way by less than 1e-6.
#[test]
fn the_two_rounds_meet_in_four_points() {
    first_contact(0.5, 2.120_157_384, 4);
}

#[test]
fn the_two_rounds_just_short_of_meeting() {
    first_contact(0.499, 2.111_267_262, 1);
}

#[test]
fn the_two_rounds_just_past_meeting() {
    first_contact(0.501, 2.129_068_077, 4);
}

/// Sizes a hair off the contact, the wall between the two contacts under 2e-5 wide (four times
/// the plan's tolerance, within which a round's rail ends are one point) or as much gone: the
/// same faces as at it, in one operation and in two. Farther off, one face short of it, and
/// strips rolled past it. The trace's own bound, under one tolerance here, does not widen that
/// (row PF9100): a wall 2.3e-5 wide stays, and at 0.500022 one operation gives what two do.
#[test]
fn a_hair_off_the_contact_is_the_contact() {
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    let keep = EdgeOverflow::KeepEdges;
    let count = |b: &Brep| (upper_wall(b).len(), b.faces().count());
    let whole = count(&together(&b, 1.0, 0.5, keep, Proofs::Sample).unwrap());
    for (r, met) in [
        (0.499_96, false),
        (0.499_977, false),
        (0.499_98, true),
        (0.500_001, true),
        (0.500_02, true),
        (0.500_022, false),
        (0.500_04, false),
    ] {
        for (what, got) in [
            ("one", together(&b, 1.0, r, keep, Proofs::Sample)),
            ("two", round(&rim, upper(&rim, true), r, Proofs::Sample)),
        ] {
            let got = got.unwrap_or_else(|e| panic!("{r} {what}: {e:?}"));
            full_clean(&got);
            assert_eq!(count(&got) == whole, met, "{r} {what}: {:?}", count(&got));
        }
    }
}

fn first_contact(r: f64, added: f64, faces: usize) {
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    let base = volume(&rim);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (first, then) = ((upper(&b, false), 1.0), (upper(&b, true), r));
        for (order, asks) in [
            ("rim, junction", [first.clone(), then.clone()]),
            ("junction, rim", [then, first]),
        ] {
            let what = format!("{r} {order} {proofs:?}");
            let got = asked(&b, &asks, EdgeOverflow::KeepEdges, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_contact(&got, base + added, faces, &what);
            if r == 0.5 {
                assert_met(&got, 9.5, &what);
            }
        }
    }
    for how in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let what = format!("{r} after, {how:?}");
        let got = round_with(&rim, upper(&rim, true), r, how, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_contact(&got, base + added, faces, &what);
        if r == 0.5 {
            assert_met(&got, 9.5, &what);
        }
    }
}

fn assert_contact(got: &Brep, whole: f64, faces: usize, what: &str) {
    full_clean(got);
    let v = volume(got);
    assert!((v - whole).abs() < 1e-5, "{what}: {v}, not {whole}");
    for f in got.faces() {
        let a = face_area(f);
        assert!(a > 1e-2, "{what}: a face of area {a}");
    }
    assert_eq!(upper_wall(got).len(), faces, "{what}");
}

/// The sharp rim met in the same way, at `r = 35/34`: the ball rolls on it nowhere, and the
/// wall is left in four faces, under either option.
#[test]
fn a_junction_round_meets_the_sharp_rim_in_four_points() {
    let b = body();
    for how in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let got = round_with(&b, upper(&b, true), 35.0 / 34.0, how, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        full_clean(&got);
        assert_met(&got, 10.0, &format!("{how:?}"));
    }
}

/// A part turned and moved after its rim was rounded: the round's supports are still the
/// groove's own faces, and the junction's ball rolls on it as before.
#[test]
fn a_moved_parts_rounded_rim_is_still_its_own() {
    let doc = Document::default();
    let b = body();
    let rim = round(&b, upper(&b, false), 1.0, Proofs::Sample).unwrap();
    let edges = upper(&rim, true);
    let axis = Vec3::new(0.3, -0.5, 0.8);
    let turn = Affine::rotation(Point3::new(3.0, 1.0, -7.0), axis, 1.234).unwrap();
    let mut d = rim.edit();
    d.transform(&turn, &doc).unwrap();
    d.transform(&Affine::translation(Vec3::new(410.0, -270.0, 95.0)), &doc)
        .unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let got = round(&moved, edges, 1.0, Proofs::Sample).unwrap();
    full_clean(&got);
    let v = volume(&got);
    assert!((v - 6_548.500_836).abs() < 5e-5, "{v}");
}

/// The order of the picks and of the asks, and one ask or two, make no difference; the lower
/// side asked too adds the same again.
#[test]
fn one_blends_picks_come_in_any_order() {
    let b = body();
    let (rim, junction) = (upper(&b, false), upper(&b, true));
    let mut all = rim.clone();
    all.extend(&junction);
    let mut back = all.clone();
    back.reverse();
    let keep = EdgeOverflow::KeepEdges;
    for asks in [
        vec![(all, 1.0)],
        vec![(back, 1.0)],
        vec![(junction.clone(), 1.0), (rim.clone(), 1.0)],
    ] {
        let got = asked(&b, &asks, keep, Proofs::Sample).unwrap_or_else(|e| panic!("{e:?}"));
        full_clean(&got);
        let v = volume(&got);
        assert!((v - 6_549.563_931).abs() < 5e-5, "{v}");
    }
    let every: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let torus = |f: scx_brep::FaceId| {
                b.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Torus(_)))
            };
            let on: Vec<bool> = e.fins().map(|f| torus(f.face)).collect();
            on.contains(&true) && on.contains(&false)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let got = asked(&b, &[(every, 1.0)], keep, Proofs::Sample).unwrap();
    full_clean(&got);
    let (v, base) = (volume(&got), volume(&b));
    assert!(
        (v - base - 2.0 * (6_549.563_931 - base)).abs() < 1e-4,
        "{v}"
    );
}

/// In one blend the junction's round may reach the rim's own edge, 35/34, and no farther: past
/// it that size is named, and it builds. Under a rim round of 2 the corner of that round comes
/// first: its contact on the wall is `q = (69, 5 sqrt 40) / 7` in `(rho, z)`, `|q|^2 = 5761 /
/// 49`, `q.n = 1 / 7`, so `r = 41 / 46`.
#[test]
fn one_blend_past_the_rim_itself_names_35_34() {
    let b = body();
    let keep = EdgeOverflow::KeepEdges;
    for (l, r, limit) in [(1.0, 1.1, 35.0 / 34.0), (2.0, 1.0, 41.0 / 46.0)] {
        let e = together(&b, l, r, keep, Proofs::Sample).unwrap_err();
        let InsertError::TooLarge { fits, .. } = e else {
            panic!("{l} {r}: {e:?}");
        };
        assert!(fits < limit && limit - fits < 0.0101, "{l} {r}: {fits}");
        full_clean(&together(&b, l, fits, keep, Proofs::Sample).unwrap());
    }
}

/// The lower rim's round is no bound of the upper junction's: the round of the sharp upper rim.
#[test]
fn a_round_across_the_groove_bounds_nothing() {
    let b = body();
    let lower: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            on(|s| matches!(s, Surface::Torus(_)))
                && on(|s| !matches!(s, Surface::Sphere(_) | Surface::Torus(_)))
                && e.start().point().z < 0.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    let rim = round(&b, lower, 1.0, Proofs::Sample).unwrap();
    let got = round(&rim, upper(&rim, true), 1.5, Proofs::Sample).unwrap();
    full_clean(&got);
    let v = volume(&got) - volume(&rim);
    assert!((v - 22.969_412_883).abs() < 5e-5, "adds {v}");
}

/// Rolled past the rim, the round keeps its torus and the cube's faces cut it. What it adds,
/// by quadrature of the exact region (the torus's section turned, each quarter less what lies
/// past the cube's face), to 1e-5; the body without the round is 6545.677824.
#[test]
fn rolled_past_the_rim_the_cube_cuts_the_round() {
    let b = body();
    let base = volume(&b);
    assert!((base - 6_545.677_824).abs() < 1e-4, "{base}");
    for (r, added) in [(1.1, 11.742_317_757), (1.5, 24.179_879_456)] {
        let got = round_with(
            &b,
            upper(&b, true),
            r,
            EdgeOverflow::RollPast,
            Proofs::Sample,
        )
        .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 5e-5, "{r}: adds {v}, not {added}");
    }
}

/// The ball's seam turned: the junction is several edges on one circle, and the rim's policy is
/// the same under each option (the bodies, so the volumes, are the unturned ones).
#[test]
fn a_split_circle_keeps_the_rims_policy() {
    let b = body_seamed(37.0);
    assert!(upper(&b, true).len() > 1);
    for (keep, added) in [
        (EdgeOverflow::KeepEdges, 11.730_144_982),
        (EdgeOverflow::RollPast, 11.742_317_757),
    ] {
        let got = round_with(&b, upper(&b, true), 1.1, keep, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{keep:?}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - volume(&b);
        assert!((v - added).abs() < 5e-5, "{keep:?}: adds {v}");
    }
}

/// What a round `r` of the cube's top edge at x = 10 takes off: its section, `h` deep `u` from the side,
/// over the width of the flat there, which the waist's cylinder of 11 ends at either side.
fn top_edge_takes(r: f64) -> f64 {
    let n = 200_000;
    let at = |i: i32| {
        // rows closer together at the side, where the section is steep
        let s = (f64::from(i) + 0.5) / f64::from(n);
        let (u, du) = (r * s * s, 2.0 * r * s / f64::from(n));
        let h = r - (r * r - (r - u) * (r - u)).max(0.0).sqrt();
        h * 2.0 * (121.0 - (10.0 - u) * (10.0 - u)).sqrt() * du
    };
    (0..n).map(at).sum()
}

/// An edge picked away from the groove (the cube's top edge) does not let the junction's round
/// cross the kept rim, nor keep it where it is to be rolled past: the two are blended one after the
/// other (issue 3981), and add what each does alone.
#[test]
fn a_remote_pick_keeps_the_rims_policy() {
    for (seam, how, r, added) in [
        (0.0, EdgeOverflow::KeepEdges, 1.1, 11.730_144_982),
        (37.0, EdgeOverflow::KeepEdges, 1.1, 11.730_144_982),
        (0.0, EdgeOverflow::KeepEdges, 1.5, 22.969_412_883),
        (0.0, EdgeOverflow::RollPast, 1.1, 11.742_317_757),
        (0.0, EdgeOverflow::RollPast, 1.5, 24.179_879_456),
    ] {
        let b = body_seamed(seam);
        let far = b
            .edges()
            .find(|e| {
                let [p, q] = [e.start().point(), e.end().point()];
                [p.x, p.z, q.x, q.z].iter().all(|c| (c - 10.0).abs() < 1e-9)
            })
            .unwrap()
            .id();
        let mut picks = upper(&b, true);
        picks.push(far);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("seam {seam}, {how:?} {r} {proofs:?}");
            let got = round_with(&b, picks.clone(), r, how, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            full_clean(&got);
            if how == EdgeOverflow::KeepEdges {
                assert_rim_stands(&b, &got);
            }
            let (v, want) = (volume(&got) - volume(&b), added - top_edge_takes(r));
            assert!((v - want).abs() < 1e-6, "{case}: adds {v}, not {want}");
        }
    }
}

/// What the round past the rim's corners adds, `(r, kept, rolled past)`: quadrature of the exact
/// region (the kept one by the flux through its faces, the other over the radius and the turn),
/// both methods giving the values of the tests above at 1.1 and 1.5. Where the turn runs
/// backwards past the line it turns about its flux counts against the rest.
const PAST_CORNERS: [(f64, f64, f64); 5] = [
    (25.0 / 14.0, 32.977_429, 36.739_233),
    (1.8, 33.516_285, 37.457_053),
    (1.85, 35.349_703, 40.039_123),
    (2.0, 40.421_649, 48.412_129),
    (3.0, 64.677_472, 127.366_860),
];

fn past_corners(b: &Brep, how: EdgeOverflow, proofs: Proofs) {
    let base = volume(b);
    for (r, kept, rolled) in PAST_CORNERS {
        let got = round_with(b, upper(b, true), r, how, proofs)
            .unwrap_or_else(|e| panic!("{r} {how:?}: {e:?}"));
        full_clean(&got);
        let (v, added) = (
            volume(&got) - base,
            if how == EdgeOverflow::KeepEdges {
                kept
            } else {
                rolled
            },
        );
        // the quadrature's own error and the nets' distance from the round are under a millionth
        assert!(
            (v - added).abs() < 5e-6,
            "{r} {how:?}: adds {v}, not {added}"
        );
        if how == EdgeOverflow::KeepEdges {
            assert_rim_stands(b, &got);
        }
    }
}

/// Row PF7062. The contact reaches the rim's corners, `q = (11, sqrt 24)` in `(rho, z)`,
/// `|q|^2 = 145`, `n = (1, -sqrt 24) / 5`, `q.n = -13/5`: `r = 45 / 25.2 = 25 / 14`. From there
/// on no wall is left and the ball rolls on the rim all the way round, turning about its corners.
#[test]
fn past_the_rims_corners_the_ball_rolls_on_the_whole_rim() {
    past_corners(&body(), EdgeOverflow::KeepEdges, Proofs::Sample);
    past_corners(&body(), EdgeOverflow::KeepEdges, Proofs::Prove);
}

/// At a corner `V` the balls on both sides of it pass through `V` and through the point `L`
/// nearer the sphere's centre on the line to it, `L = 0.415227` at 2 (from the ball's centre in
/// closed form). The two faces run into each other between the two and end in a crease there, one
/// at each of the eight corners; at 3 the ball meets that line first at `V`, and there is none.
#[test]
fn the_faces_beside_a_corner_end_in_a_crease() {
    let b = body();
    for (r, count) in [(2.0, 8), (3.0, 0)] {
        let got = round(&b, upper(&b, true), r, Proofs::Sample).unwrap();
        let on_corner =
            |p: Point3| (scx_num::fmath::hypot(p.x, p.y) - 11.0).abs() < 1e-6 && p.z > 0.0;
        let creases = got
            .edges()
            .filter(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                (on_corner(p) != on_corner(q)) && ((p - q).length() - 0.415_227).abs() < 2e-6
            })
            .count();
        assert_eq!(creases, count, "at {r}");
    }
}

/// The junction below, and both in one blend: each adds what the one above does.
#[test]
fn past_the_rims_corners_below_and_on_both_sides() {
    let b = body();
    let base = volume(&b);
    let turned = |down: bool| -> Vec<EdgeId> {
        let on = |f: scx_brep::FaceId, ball: bool| {
            b.face(f).is_some_and(|f| match f.surface() {
                Surface::Sphere(_) => ball,
                Surface::Torus(_) => !ball,
                _ => false,
            })
        };
        b.edges()
            .filter(|e| e.fins().any(|f| on(f.face, true)) && e.fins().any(|f| on(f.face, false)))
            .filter(|e| !down || e.start().point().z < 0.0)
            .map(scx_brep::Edge::id)
            .collect()
    };
    for (how, added) in [
        (EdgeOverflow::KeepEdges, 35.349_703),
        (EdgeOverflow::RollPast, 40.039_123),
    ] {
        for (edges, times) in [(turned(true), 1.0), (turned(false), 2.0)] {
            let got = round_with(&b, edges, 1.85, how, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{how:?} x{times}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - base;
            assert!(
                (v - times * added).abs() < times * 5e-5,
                "{how:?} x{times}: adds {v}"
            );
        }
    }
}

/// The same sizes rolled past: the cube's sides and the cylinder cut the round.
#[test]
fn rolled_past_the_rims_corners_the_sides_cut_the_round() {
    past_corners(&body(), EdgeOverflow::RollPast, Proofs::Sample);
    past_corners(&body(), EdgeOverflow::RollPast, Proofs::Prove);
}

/// The ball's seam turned, the junction in two edges; and the part 2 m off.
#[test]
fn past_the_rims_corners_with_the_seam_turned_and_moved() {
    for b in [
        body_seamed(80.0),
        body_at(Point3::new(2000.0, 0.0, 0.0), 0.0),
    ] {
        for (how, added) in [
            (EdgeOverflow::KeepEdges, 35.349_703),
            (EdgeOverflow::RollPast, 40.039_123),
        ] {
            let got = round_with(&b, upper(&b, true), 1.85, how, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - volume(&b);
            assert!((v - added).abs() < 2e-4, "{how:?}: adds {v}, not {added}");
        }
    }
}

/// Just short of `25/14` a strip of wall is left at the corners, just past it the ball turns
/// about them by a hair: both build, the volumes on one line through the limit's.
#[test]
fn either_side_of_the_rims_corners_is_one_law() {
    let b = body();
    let base = volume(&b);
    let limit = 25.0 / 14.0;
    for (how, at, slope) in [
        (EdgeOverflow::KeepEdges, 32.977_429, 37.7),
        (EdgeOverflow::RollPast, 36.739_233, 50.0),
    ] {
        for d in [-5e-3, -1e-4, -1e-6, 1e-6, 1e-4, 5e-3] {
            let got = round_with(&b, upper(&b, true), limit + d, how, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{how:?} at 25/14 + {d}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - base;
            let want = at + slope * d;
            assert!(
                (v - want).abs() < 5e-5 + 2.0 * d.abs(),
                "{how:?} at {d}: {v}, not {want}"
            );
        }
    }
}

/// Kept on the rim the ball needs no room between the sphere and the wall: past `7/2`, where none
/// is left, it still rolls on the rim. What it adds, by the flux through its faces.
#[test]
fn a_kept_rim_takes_a_ball_wider_than_the_groove() {
    let b = body();
    let base = volume(&b);
    for (r, added) in [
        (2.2, 46.388_325),
        (2.3, 49.101_286),
        (3.45, 72.563_708),
        (3.6, 74.934_356),
        (4.9, 91.744_521),
        (6.0, 102.447_723),
    ] {
        let got =
            round(&b, upper(&b, true), r, Proofs::Sample).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        full_clean(&got);
        assert_rim_stands(&b, &got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 5e-5, "{r}: adds {v}, not {added}");
    }
}

/// Rolled past, the ball between the sphere and the tube is widest at `(12 + 5 - 10) / 2 = 7/2`:
/// refused past it, naming a size that builds.
#[test]
fn rolled_past_the_widest_round_names_its_size() {
    let b = body();
    let how = EdgeOverflow::RollPast;
    let e = round_with(&b, upper(&b, true), 3.6, how, Proofs::Sample).unwrap_err();
    let InsertError::TooLarge { fits, .. } = e else {
        panic!("{e:?}");
    };
    assert!(fits < 3.5 && 3.5 - fits < 0.0101, "{fits}, not 7/2");
    let got = round_with(&b, upper(&b, true), fits, how, Proofs::Sample).unwrap();
    full_clean(&got);
}

/// What an equal chamfer of the upper junction adds: the ring between the cone through its two
/// feet, the sphere and the tube, cut by the cube's sides and the cylinder. Two quadratures of
/// that ring over the radius and the turn agree to 1e-7. The band of wall runs out at the middle
/// of the cube's faces at `5 (acos -0.575 - acos -0.4) = 1.0054365` and at the corners at
/// `5 (acos -0.575 - acos -0.2) = 2.0562311`.
const CHAMFERS: [(f64, f64); 9] = [
    (1.0, 30.109_640),
    (1.01, 30.734_271),
    (1.1, 36.613_155),
    (1.5, 66.833_667),
    (1.85, 97.129_321),
    (2.0, 110.908_675),
    (2.1, 120.253_851),
    (3.0, 188.753_298),
    (4.0, 242.945_761),
];

/// Row PF7062. A chamfer keeps its size past the groove's rim and the cube's real sides cut it,
/// whatever the overflow option, which is a round's.
#[test]
fn a_chamfer_past_the_rim_is_cut_by_the_sides() {
    let b = body();
    let base = volume(&b);
    let ways = [
        (EdgeOverflow::KeepEdges, Proofs::Sample),
        (EdgeOverflow::RollPast, Proofs::Sample),
        (EdgeOverflow::KeepEdges, Proofs::Prove),
    ];
    for (d, added) in CHAMFERS {
        for (how, proofs) in ways {
            let what = format!("{d} {how:?} {proofs:?}");
            let got = chamfer(&b, upper(&b, true), d, how, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - base;
            assert!((v - added).abs() < 5e-6, "{what}: adds {v}, not {added}");
            let cones: Vec<_> = got
                .faces()
                .filter_map(|f| match f.surface() {
                    Surface::Cone(c) => Some(c.half_angle().abs()),
                    _ => None,
                })
                .collect();
            assert_eq!(cones.len(), 1, "{what}: one cone");
        }
    }
}

/// The same with geometry promotion disabled, in both proof modes; and on the part with every
/// face a NURBS one, up to the size that leaves no wall at the corners: past it the sides must be
/// read as flat along the axis, so the chamfer is refused.
#[test]
fn a_chamfer_past_the_rim_without_promotion() {
    let b = body();
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let edges = upper(&b, true);
    let ask = |b: &Brep, d: f64, proofs| {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let how = EdgeOverflow::default();
        sized_as_stored(b, &edges, (size, Section::Chord), how, proofs, true)
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (d, added) in CHAMFERS {
            let got = ask(&b, d, proofs).unwrap_or_else(|e| panic!("{d} {proofs:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - volume(&b);
            assert!((v - added).abs() < 5e-6, "{d} {proofs:?}: adds {v}");
        }
        for (d, added) in [(1.1, 36.613_155), (1.85, 97.129_321)] {
            let got = ask(&twin, d, proofs).unwrap_or_else(|e| panic!("{d} {proofs:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - volume(&twin);
            assert!((v - added).abs() < 1e-4, "twin {d} {proofs:?}: adds {v}");
        }
        assert!(ask(&twin, 2.1, proofs).is_err());
    }
}

/// Either side of the two sizes at which the band runs out, at the middles and at the corners:
/// the volumes on one line through the limit's.
#[test]
fn a_chamfer_either_side_of_the_rim_is_one_law() {
    let b = body();
    let base = volume(&b);
    let edge = scx_num::fmath::acos(-0.575);
    for (cos, at, slope) in [(-0.4, 30.448_394, 62.6), (-0.2, 116.176_201, 94.1)] {
        let limit = 5.0 * (edge - scx_num::fmath::acos(cos));
        for d in [-5e-3, -1e-4, -1e-6, 0.0, 1e-6, 1e-4, 5e-3] {
            let got = chamfer(
                &b,
                upper(&b, true),
                limit + d,
                EdgeOverflow::default(),
                Proofs::Sample,
            )
            .unwrap_or_else(|e| panic!("{limit} + {d}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - base;
            let want = at + slope * d;
            assert!(
                (v - want).abs() < 1e-4 + 2.0 * d.abs(),
                "{limit} + {d}: {v}, not {want}"
            );
        }
    }
}

/// The foot on the ball reaches the planes of the cube's sides, `x = 10`, level with its centre,
/// `10 acos(0.9125) = 4.2144` round from the edge: refused a point's width short of it, naming a
/// size that builds. Past it the ball on the feet's normals is wider than the tube: refused the
/// same way (row PF9405).
#[test]
fn a_chamfer_to_the_balls_middle_names_its_size() {
    let b = body();
    let ask = |d| {
        chamfer(
            &b,
            upper(&b, true),
            d,
            EdgeOverflow::default(),
            Proofs::Sample,
        )
    };
    let most = 10.0 * scx_num::fmath::acos(0.9125);
    for d in [4.205, 4.3] {
        let e = ask(d).unwrap_err();
        let InsertError::TooLarge { fits, .. } = e else {
            panic!("{d}: {e:?}");
        };
        // the foot is `10 (1 - cos t)` short of the plane at `t` from the middle: a point's width
        assert!(fits < most && most - fits < 0.05, "{d}: {fits}, not {most}");
        full_clean(&ask(fits).unwrap());
    }
}

/// The lower junction and both in one blend; the ball's seam turned; the part 2 m off.
#[test]
fn a_chamfer_past_the_rim_below_on_both_sides_turned_and_moved() {
    let b = body();
    let up = upper(&b, true);
    let both: Vec<EdgeId> = junctions(&b);
    let below: Vec<EdgeId> = both.iter().copied().filter(|e| !up.contains(e)).collect();
    let turned = body_seamed(80.0);
    let moved = body_at(Point3::new(2000.0, 0.0, 0.0), 0.0);
    for (b, edges, times) in [
        (&b, below, 1.0),
        (&b, both, 2.0),
        (&turned, upper(&turned, true), 1.0),
        (&moved, upper(&moved, true), 1.0),
    ] {
        for (d, added) in [(1.1, 36.613_155), (1.85, 97.129_321), (2.1, 120.253_851)] {
            let got = chamfer(b, edges.clone(), d, EdgeOverflow::default(), Proofs::Sample)
                .unwrap_or_else(|e| panic!("{d} x{times}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - volume(b);
            assert!((v - times * added).abs() < 2e-4, "{d} x{times}: adds {v}");
        }
    }
}

/// Every edge between the ball and the groove's wall.
fn junctions(b: &Brep) -> Vec<EdgeId> {
    let is = |f: scx_brep::FaceId, ball: bool| {
        b.face(f).is_some_and(|f| match f.surface() {
            Surface::Sphere(_) => ball,
            Surface::Torus(_) => !ball,
            _ => false,
        })
    };
    b.edges()
        .filter(|e| e.fins().any(|f| is(f.face, true)) && e.fins().any(|f| is(f.face, false)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// A round's size with the chord for its section is the cone through the ball's two feet, never
/// the ball's torus.
#[test]
fn the_chord_of_a_ball_past_the_rim_is_a_cone() {
    let b = body();
    let base = volume(&b);
    for (r, added) in BALL_CHORDS {
        let ask = (Size::Radius(mm(r)), Section::Chord);
        let how = EdgeOverflow::default();
        let got = sized(&b, upper(&b, true), ask, how, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 5e-6, "{r}: adds {v}, not {added}");
    }
}

/// What [`the_chord_of_a_ball_past_the_rim_is_a_cone`] adds, by the quadrature of [`CHAMFERS`].
const BALL_CHORDS: [(f64, f64); 4] = [
    (1.0, 24.377_156),
    (1.1, 30.379_311),
    (1.5, 61.191_401),
    (2.0, 112.552_362),
];

/// A groove's round asked with the round of a plate's edge, wider than the plate is thick, whose
/// far edge the option decides when it is asked alone. Asked with another edge the plate is
/// rolled past, as any such request is: the groove's rim is no reason to keep the plate's edge,
/// nor is the plate one to cross the rim. The plate is 3 thick, its edge 10 long, `r` 4; with
/// `Q(u) = int_0^u sqrt(16 - w^2) dw`, the section taken is `4 xc - Q(xc)`, `xc = sqrt 15`,
/// where the bottom edge is kept, and `12 - (Q(4) - Q(1))` rolled past.
#[test]
fn a_groove_pick_leaves_another_chains_edge_to_its_own_rule() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&at, [10.0, 20.0, 3.0].map(mm), &doc)
        .unwrap()
        .body;
    let b = op(&body(), &plate, BooleanOp::Union);
    let edge: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.x > 50.0 && p.y.abs() < 1e-9 && (p.z - 3.0).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edge.len(), 1);
    let base = volume(&b);
    let r = 4.0_f64;
    let q = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r));
    let xc = 15.0_f64.sqrt();
    let (keeps, past) = (10.0 * (r * xc - q(xc)), 10.0 * (12.0 - (q(r) - q(1.0))));
    let alone = |how| base - volume(&round_with(&b, edge.clone(), r, how, Proofs::Sample).unwrap());
    let (kept, rolled) = (
        alone(EdgeOverflow::KeepEdges),
        alone(EdgeOverflow::RollPast),
    );
    assert!((kept - keeps).abs() < 1e-5, "{kept}, not {keeps}");
    assert!((rolled - past).abs() < 1e-5, "{rolled}, not {past}");
    assert!((keeps - past).abs() > 0.1);
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let both = |groove: f64| {
        let asks = [ask(upper(&b, true), groove), ask(edge.clone(), r)];
        with_cx(Proofs::Sample, |cx| {
            blend_with(&b, &asks, &BlendOptions::default(), cx).map(|x| x.done.body)
        })
    };
    let got = both(1.0).unwrap();
    full_clean(&got);
    let v = volume(&got) - base;
    assert!((v - 9.465_827 + keeps).abs() < 2e-5, "adds {v}");
    // past the groove's rim too each keeps its own edge, as made alone (PF7336, Brett D123; before,
    // the groove's round was refused beside another kind of chain)
    let r = 1.1;
    let got = both(r).unwrap();
    full_clean(&got);
    let groove = round_with(
        &b,
        upper(&b, true),
        r,
        EdgeOverflow::KeepEdges,
        Proofs::Sample,
    );
    let want = volume(&groove.unwrap()) - base - keeps;
    let v = volume(&got) - base;
    assert!((v - want).abs() < 2e-5, "adds {v}, not {want}");
}

/// The body with only one of the cube's four upper flat sides a NURBS face, on its plane; the
/// ball, the groove and the rest as made.
fn one_nurbs_flat() -> Brep {
    let b = body();
    let side: Vec<_> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = u.edge();
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().x - 10.0).abs() < 1e-6 && v.point().z > 0.0)
                })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(side.len(), 1);
    let twin = scx_bodyq::nurbs_twin_of(&b, &side).unwrap();
    assert_eq!(twin.rewritten.len(), 1);
    twin.body
}

/// The rim kept on NURBS sides: read as planes where the operation promotes geometry, and with
/// promotion disabled the ball turns about the rim edges' stored curves (row PF6827), no side
/// read as a plane. Both are the body of the plane sides, whose volumes are two quadratures'
/// outside the kernel. One flat side a NURBS face, and every face one.
#[test]
fn a_rim_on_nurbs_sides_is_kept_with_and_without_promotion() {
    let b = body();
    let edges = upper(&b, true);
    let whole = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let one = one_nurbs_flat();
    let of_one = upper(&one, true);
    for (r, added) in [(1.1, 11.730_144_982), (1.5, 22.969_412_883)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (part, asked, stored) in [
                (&one, &of_one, false),
                (&one, &of_one, true),
                (&whole, &edges, true),
            ] {
                let at = format!("{r} {proofs:?} stored {stored}");
                let how = EdgeOverflow::KeepEdges;
                let got = as_stored(part, asked, r, how, proofs, stored);
                let got = got.unwrap_or_else(|e| panic!("{at}: {e:?}"));
                full_clean(&got);
                assert_rim_stands(&b, &got);
                let v = volume(&got) - volume(part);
                assert!((v - added).abs() < 5e-5, "{at}: adds {v}");
            }
        }
    }
    // just past the size that stays on the wall: a short run, crossed at a shallow angle
    let how = EdgeOverflow::KeepEdges;
    let got = as_stored(&whole, &edges, 1.03, how, Proofs::Sample, true).unwrap();
    full_clean(&got);
    let v = volume(&got) - volume(&whole);
    assert!((v - 10.116_493_273).abs() < 5e-5, "adds {v}");
}

/// Every face a NURBS one and promotion disabled: rolled past, the round cuts the sides as
/// they are stored, no side read as a plane (row PF6827). The volumes of the body as made.
#[test]
fn a_part_all_of_nurbs_faces_is_rolled_past_without_promotion() {
    let b = body();
    let edges = upper(&b, true);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let base = volume(&twin);
    for (r, added) in [(1.1, 11.742_317_757), (1.5, 24.179_879_456)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = as_stored(&twin, &edges, r, EdgeOverflow::RollPast, proofs, true)
                .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
            full_clean(&got);
            let v = volume(&got) - base;
            assert!((v - added).abs() < 1e-4, "{r} {proofs:?}: adds {v}");
        }
    }
}

/// A budget spent anywhere in the round past the rim, the fits of its definition included, is
/// answered as spent: never as a shape that does not build, nor as a size too large.
#[test]
fn a_spent_budget_past_the_rim_is_said_so() {
    let b = body();
    let ask = [BlendAsk {
        edges: upper(&b, true),
        size: Size::Radius(mm(1.1)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let run = |limit: Option<u64>| {
        let settings = match limit {
            Some(l) => Settings::new().with_budget(l),
            None => Settings::new(),
        };
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&b, &ask, &BlendOptions::default(), &mut cx).map(|x| x.done.report.work)
    };
    let whole = run(None).unwrap();
    let mut spent = 0;
    for k in 0..48 {
        match run(Some(whole * k / 48)) {
            Ok(_) => {}
            // in the plan, a trace or the round itself, each under its own name
            Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted => spent += 1,
            Err(e) => panic!("{k}/48 of {whole}: {e:?}"),
        }
    }
    // enough of them to test the answer: 24 since a link is tried at more stations at once and
    // the round takes less work (row PF7374: 3,943 units, 4,243 before, when 25 ran out)
    assert!(spent > 20, "{spent} of 48 ran out");
}

/// The whole part made far from the origin: the same round.
#[test]
fn a_part_far_from_the_origin_is_rounded_the_same() {
    let c = Point3::new(1_000.0, -2_000.0, 300.0);
    let b = body_at(c, 0.0);
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let on = |pick: fn(&Surface) -> bool| {
                e.fins()
                    .any(|f| b.face(f.face).is_some_and(|f| pick(f.surface())))
            };
            on(|s| matches!(s, Surface::Sphere(_)))
                && on(|s| matches!(s, Surface::Torus(_)))
                && e.start().point().z > c.z
        })
        .map(scx_brep::Edge::id)
        .collect();
    let got = round(&b, edges, 1.5, Proofs::Sample).unwrap();
    full_clean(&got);
    let v = volume(&got) - volume(&b);
    assert!((v - 22.969_412_883).abs() < 5e-5, "adds {v}");
}

/// Every face a NURBS one, on its own shape, the operation promoting geometry: the volumes of
/// the body as made, under both options. (The case lab's twins run with promotion disabled,
/// where the flat sides are not read as planes and the round is refused.)
#[test]
fn a_part_all_of_nurbs_faces_is_rounded_the_same() {
    let b = body();
    let edges = upper(&b, true);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let base = volume(&twin);
    for (how, r, added) in [
        (EdgeOverflow::KeepEdges, 1.1, 11.730_144_982),
        (EdgeOverflow::KeepEdges, 1.5, 22.969_412_883),
        (EdgeOverflow::RollPast, 1.1, 11.742_317_757),
        (EdgeOverflow::RollPast, 1.5, 24.179_879_456),
    ] {
        let got = round_with(&twin, edges.clone(), r, how, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{how:?} {r}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!((v - added).abs() < 1e-4, "{how:?} {r}: adds {v}");
    }
}

/// The junction rounded `r` past a rim whose chamfer is the chord of a ball `chamfer` in the
/// material. Rolled past, the round is cut over the middle of each cube face by the chamfer's
/// ruled face run on into the groove; kept, the ball rolls on the chamfer's edge on the wall.
/// What the round adds, by quadrature outside the kernel: of its half-plane sections (which
/// gives the sharp rim's 11.742318 at 1.1 and 24.179879 at 1.5 with the cube's face in the
/// chamfer's place), and of the flux through the exact ball's strips. The chamfer keeps its
/// edges away from the groove. The sides as made, and every face a NURBS one with promotion
/// disabled.
///
/// The groove's own seam changes no shape: turned to 45 degrees it is off the chamfers the
/// round reaches; at 0 it is at a cube face's middle, where it cuts the chamfer in two and the
/// round goes over the cut (row PF7079).
#[test]
fn a_round_goes_past_or_rolls_on_a_chamfered_rim() {
    past_or_on_a_chamfered_rim(45.0);
}

/// [`a_round_goes_past_or_rolls_on_a_chamfered_rim`] with the chamfers cut at the seam.
#[test]
fn a_round_goes_past_or_rolls_on_a_chamfered_rim_cut_at_the_seam() {
    past_or_on_a_chamfered_rim(0.0);
}

fn past_or_on_a_chamfered_rim(seam: f64) {
    let b = body_turned(Point3::ORIGIN, 0.0, seam);
    let (keep, past) = (EdgeOverflow::KeepEdges, EdgeOverflow::RollPast);
    let cases = [
        (0.3, 0.9, keep, 7.484_496_642),
        (0.2, 1.2, keep, 13.985_282_080),
        (0.2, 1.2, past, 14.295_369_042),
    ];
    for (chamfer, r, how, added) in cases {
        let rim = chamfered(&b, chamfer);
        let edges = upper(&rim, true);
        let far = away_from_the_groove(&rim);
        let twin = scx_bodyq::nurbs_twin(&rim, &[]).unwrap().body;
        for (part, nurbs) in [(&rim, false), (&twin, true)] {
            let base = volume(part);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let at = format!("{chamfer} {r} {how:?} {proofs:?} nurbs {nurbs}");
                let got = as_stored(part, &edges, r, how, proofs, nurbs);
                let got = got.unwrap_or_else(|e| panic!("{at}: {e:?}"));
                full_clean(&got);
                assert_stand(&rim, &far, &got);
                let v = volume(&got) - base;
                assert!((v - added).abs() < 5e-5, "{at}: adds {v}");
            }
        }
    }
}

/// A chamfer in two pieces, its cut at the groove's seam: the round over it does not turn on how
/// they are written (row PF7079, t2 1230J): `u` and `v` exchanged on the net of either piece or of
/// both, and the fins of the edge between them the other way round. The volume added is
/// [`a_round_goes_past_or_rolls_on_a_chamfered_rim`]'s. The chamfer itself is one face there (row
/// PF7705), so the pieces are cut here, as an import may hold them.
#[test]
fn a_chamfer_cut_at_the_seam_is_one_face_however_its_pieces_are_written() {
    let rim = chamfered(&body(), 0.2);
    assert_eq!(joints(&rim).len(), 0);
    let whole = scx_bodyq::nurbs_twin(&rim, &[]).unwrap().body;
    let (twin, joint, edges) = cut_at_the_seam(&whole, &rim, &upper(&rim, true));
    let base = volume(&twin);
    let faces: Vec<_> = twin.edge(joint).unwrap().fins().map(|f| f.face).collect();
    let [a, b] = faces[..] else {
        panic!("{faces:?}")
    };
    let ways: [(&[_], bool); 5] = [
        (&[a], false),
        (&[b], false),
        (&[a, b], false),
        (&[], true),
        (&[a], true),
    ];
    for (turned, fins) in ways {
        let part = rewritten(&twin, turned, fins.then_some(joint));
        full_clean(&part);
        let got = as_stored(
            &part,
            &edges,
            1.2,
            EdgeOverflow::RollPast,
            Proofs::Sample,
            true,
        );
        let got = got.unwrap_or_else(|e| panic!("{turned:?} {fins}: {e:?}"));
        full_clean(&got);
        let v = volume(&got) - base;
        assert!(
            (v - 14.295_369_042).abs() < 5e-5,
            "{turned:?} {fins}: adds {v}"
        );
    }
}

/// `twin` (of `rim`, the same ids) with its upper chamfer cut in two along the straight section
/// where the groove's seam ends, the edge of the cut, and what `edges` are there.
fn cut_at_the_seam(twin: &Brep, rim: &Brep, edges: &[EdgeId]) -> (Brep, EdgeId, Vec<EdgeId>) {
    let kind = |e: &scx_brep::Edge<'_>, on: fn(&Surface) -> bool| {
        e.fins()
            .filter_map(|f| rim.face(f.face))
            .filter(|f| on(f.surface()))
            .count()
    };
    let seam = |e: &scx_brep::Edge<'_>| kind(e, |s| matches!(s, Surface::Torus(_))) == 2;
    let chamfer = |s: &Surface| matches!(s, Surface::Procedural(_));
    let mut at = rim
        .vertices()
        .filter(|v| v.point().z > 0.0 && v.edges().any(|e| seam(&e)));
    let beside = |v: scx_brep::Vertex<'_>| {
        let mut on = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>());
        on.find(|&f| chamfer(rim.face(f).unwrap().surface()))
            .map(|f| (v.point(), f))
    };
    let (foot, face) = at.find_map(beside).unwrap();
    let Surface::Nurbs(n) = twin.face(face).unwrap().surface() else {
        panic!("no net")
    };
    // the section from the seam's end across the net, whichever way it runs
    let d = n.domain();
    let on = |u: f64, w: f64| {
        let [x, y, z] = n.point([u, w], [scx_nurbs::Approach::Above; 2]).unwrap();
        Point3::new(x, y, z)
    };
    let (u, w) = (d.x_interval(), d.y_interval());
    let mut ends = Vec::new();
    for [a, b] in [[w.min(), w.max()], [w.max(), w.min()]] {
        // `foot` on the side `a`, by bisection of the angle about the axis
        let turn = |t: f64| {
            let p = on(t, a);
            p.x * foot.y - p.y * foot.x
        };
        let steps = 4096;
        let t = |i: i32| u.min() + u.length() * f64::from(i) / f64::from(steps);
        for i in 0..steps {
            let (mut lo, mut hi) = (t(i), t(i + 1));
            if turn(lo) * turn(hi) > 0.0 {
                continue;
            }
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if turn(lo) * turn(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            if on(lo, a).distance(foot) < 1e-5 {
                ends.push(on(lo, b));
            }
        }
    }
    let far = ends[0];
    let line = scx_curve::Line::through(foot, far).unwrap();
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let cut = scx_boolean::Cut::over(line.into(), over);
    let made = with_cx(Proofs::Sample, |cx| {
        scx_boolean::imprint_curves(twin, face, &[cut], cx)
    });
    let made = made.unwrap().done;
    let two: std::collections::BTreeSet<_> = made.changes.faces.kept(face).into_iter().collect();
    let between = |e: &scx_brep::Edge<'_>| e.fins().all(|f| two.contains(&f.face));
    let joint: Vec<_> = made
        .body
        .edges()
        .filter(between)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!((two.len(), joint.len()), (2, 1));
    let edges = edges.iter().flat_map(|&e| made.changes.edges.kept(e));
    let edges = edges.collect();
    (made.body, joint[0], edges)
}

/// The upper edges between two pieces of the rim's chamfer where the groove's seam ends.
fn joints(b: &Brep) -> Vec<EdgeId> {
    let on_wall = |e: &scx_brep::Edge<'_>| {
        let mut on = e.fins().filter_map(|f| b.face(f.face));
        on.all(|f| matches!(f.surface(), Surface::Torus(_)))
    };
    let cut = |v: scx_brep::Vertex<'_>| v.point().z > 0.0 && v.edges().any(|e| on_wall(&e));
    let chamfer = |e: &scx_brep::Edge<'_>| {
        let mut on = e.fins().filter_map(|f| b.face(f.face));
        on.all(|f| matches!(f.surface(), Surface::Procedural(_)))
    };
    let found = b
        .edges()
        .filter(|e| chamfer(e) && (cut(e.start()) || cut(e.end())));
    found.map(scx_brep::Edge::id).collect()
}

/// `b` with `u` and `v` exchanged on the nets of `turned`, the new `u` negated so that
/// the normals and the loops stand, and the order of the fins of `fins` reversed.
fn rewritten(b: &Brep, turned: &[scx_brep::FaceId], fins: Option<EdgeId>) -> Brep {
    let mut draft = b.edit();
    for f in turned {
        let edited = draft.edit_face(*f, |r| {
            let Surface::Nurbs(n) = &r.surface else {
                panic!("no net")
            };
            let at = |x: f64, y: f64| [-y, x];
            let turn = |c: &Curve2| match c {
                Curve2::Line(l) => {
                    let (p, d) = (l.point(0.0), l.direction());
                    let p = at(p.x, p.y);
                    Curve2::Line(Line2::new(Point2::new(p[0], p[1]), Vec2::new(-d.y, d.x)).unwrap())
                }
                Curve2::Nurbs(n) => {
                    let points = n.points().iter().map(|[x, y]| at(*x, *y)).collect();
                    let weights = n.weights().map(<[f64]>::to_vec);
                    let turned = NurbsCurve::new(n.knot_vector().clone(), points, weights);
                    Curve2::Nurbs(Arc::new(turned.unwrap()))
                }
                other => panic!("{other:?}"),
            };
            for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if let UseGeom::Pcurve { curve, .. } = &mut u.geom {
                    *curve = turn(curve);
                }
            }
            r.surface = Surface::Nurbs(Arc::new(n.swapped().reversed(ParamAxis::U)));
        });
        edited.unwrap();
    }
    if let Some(e) = fins {
        draft.adjacency_mut(e).unwrap().fins.reverse();
    }
    draft.finish(&Document::default()).unwrap().0
}

/// Sections with the chamfer run on that are not one arc between the run's two ends: at 0.3 it
/// meets the round again by the sphere, at 0.5 it would cut it through. At 0.2 the chamfer at a
/// cube face's middle reaches rounds up to 1.318554 only (the ball's circle there touches the
/// chamfer's line at that size), so 1.4 passes it by and nothing ends the round.
#[test]
fn a_round_past_a_chamfered_rim_ends_on_the_chamfer_or_is_refused() {
    let past = EdgeOverflow::RollPast;
    let none = [
        (0.3, 0.9, 45.0),
        (0.5, 1.2, 45.0),
        (0.2, 1.4, 45.0),
        (0.2, 1.4, 0.0),
    ];
    for (chamfer, r, seam) in none {
        let rim = chamfered(&body_turned(Point3::ORIGIN, 0.0, seam), chamfer);
        let edges = upper(&rim, true);
        let twin = scx_bodyq::nurbs_twin(&rim, &[]).unwrap().body;
        for (part, nurbs) in [(&rim, false), (&twin, true)] {
            let got = as_stored(part, &edges, r, past, Proofs::Sample, nurbs);
            not_exact(&got.unwrap_err());
        }
    }
}

/// Refused as a round past the rim whose section is not made exactly.
fn not_exact(e: &InsertError) {
    let named = matches!(
        e,
        InsertError::Unrolled {
            why: RollWhy::NotExact,
            ..
        }
    );
    assert!(named, "{e:?}");
}

/// A third pick in the blend of the rim's round and the junction's: the junction adds what it
/// adds without it (9.862565, the two rounds' quadrature), also where the top edges' own rounds
/// cross past those edges' ends (from `10 - 11 / sqrt 2` = 2.2 on). Where the third pick meets
/// the rim's round (the rim's contact on the cube's face rises to 5.2 at its middle and higher
/// beside it, the tops' comes down to `10 - r`) the blend is refused for that, and the junction
/// changes nothing in the answer: its meeting with the rim's round, 0.6687, is a size neither is
/// bound by (row PF7080).
#[test]
fn a_third_round_beside_the_rims_and_the_junctions() {
    let b = body();
    let how = EdgeOverflow::KeepEdges;
    let (rim, junction) = (upper(&b, false), upper(&b, true));
    let edges = |pick: &dyn Fn(Point3, Point3) -> bool| -> Vec<EdgeId> {
        let ends = |e: &scx_brep::Edge<'_>| pick(e.start().point(), e.end().point());
        b.edges().filter(ends).map(scx_brep::Edge::id).collect()
    };
    let rho = |p: Point3| scx_num::fmath::hypot(p.x, p.y);
    // the upright edges over the groove, and the cube's straight top edges
    let uprights = edges(&|p, q| {
        (p.x - q.x).abs() + (p.y - q.y).abs() < 1e-6
            && (rho(p) - 11.0).abs() < 1e-6
            && p.z.min(q.z) > 1.0
    });
    let along = |a: f64, b: f64| (a - b).abs() < 1e-6 && (a.abs() - 10.0).abs() < 1e-6;
    let tops = edges(&|p, q| {
        (p.z - 10.0).abs() < 1e-6
            && (q.z - 10.0).abs() < 1e-6
            && (along(p.x, q.x) || along(p.y, q.y))
    });
    assert_eq!((uprights.len(), tops.len()), (8, 4));
    for (name, third, r) in [
        ("uprights", &uprights, 1.0),
        ("tops", &tops, 2.0),
        ("tops", &tops, 3.0),
        ("tops", &tops, 4.0),
    ] {
        let two = [(rim.clone(), 1.0), (third.clone(), r)];
        let all = [two[0].clone(), two[1].clone(), (junction.clone(), 1.0)];
        let without = asked(&b, &two, how, Proofs::Sample).unwrap();
        let got = asked(&b, &all, how, Proofs::Sample).unwrap();
        full_clean(&got);
        let v = volume(&got) - volume(&without);
        let added = 9.465_827_44 + 0.396_737_61;
        assert!((v - added).abs() < 5e-5, "{name} {r}: adds {v}");
    }
    for r in [4.7, 5.0] {
        let two = [(rim.clone(), 1.0), (tops.clone(), r)];
        let all = [two[0].clone(), two[1].clone(), (junction.clone(), 1.0)];
        let without = asked(&b, &two, how, Proofs::Sample).unwrap_err();
        let got = asked(&b, &all, how, Proofs::Sample).unwrap_err();
        // the tops at 5 also cross each other past their ends, which alone would be built in
        // turns; the rim's round across a top's is what refuses them
        let InsertError::BandsCross {
            edges, past_ends, ..
        } = &got
        else {
            panic!("{r}: {got:?}");
        };
        let with_rim = edges.iter().any(|e| rim.contains(e));
        assert!(with_rim && past_ends.is_empty(), "{r}: {got:?}");
        assert_eq!(format!("{got:?}"), format!("{without:?}"), "{r}");
    }
}

/// The edges above z = 0 on neither the groove nor the ball.
fn away_from_the_groove(b: &Brep) -> Vec<EdgeId> {
    let round = |s: &Surface| matches!(s, Surface::Torus(_) | Surface::Sphere(_));
    let clear = |e: &scx_brep::Edge<'_>| {
        let mut on = e.fins().filter_map(|f| b.face(f.face));
        e.start().point().z > 0.0 && !on.any(|f| round(f.surface()))
    };
    b.edges().filter(clear).map(scx_brep::Edge::id).collect()
}

/// [`body`], its upper rim chamfered by the chord between the feet of a ball `r`.
fn chamfered(b: &Brep, r: f64) -> Brep {
    let ask = BlendAsk {
        edges: upper(b, false),
        size: Size::Radius(mm(r)),
        section: Section::Chord,
    };
    let opts = BlendOptions::default();
    with_cx(Proofs::Sample, |cx| blend_with(b, &[ask], &opts, cx))
        .unwrap()
        .done
        .body
}

/// `edges` rounded `r`, geometry promoted or (`stored`) not.
fn as_stored(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
    stored: bool,
) -> Result<Brep, InsertError> {
    let ask = (Size::Radius(mm(r)), Section::Circle);
    sized_as_stored(b, edges, ask, edge_overflow, proofs, stored)
}

/// `edges` blended, geometry promoted or (`stored`) not.
fn sized_as_stored(
    b: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
    stored: bool,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(stored);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blend_with(b, &[ask], &opts, &mut cx).map(|x| x.done.body)
}
