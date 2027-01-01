// Written for solidcorex. Apache-2.0.
//! The round rim of an open tube or cone capped with the wall's curvature carried on (row
//! PF3321): a wall that stands square to the rim has no height field over the rim's plane, so
//! the loop takes the isoparametric fill, as the pin sends it to its general fill, and so does
//! one whose wall leans. A wall's
//! ruling is straight, so the cap's curvature along it is zero on the rim.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{PatchError, PatchRefusal, PatchUnsupported, Span};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, Fill, PatchCause, Patched, RepairCause, RepairError, patch_loop};
use scx_stitch::open_edges;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    let to = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `b` without its flat face at height `h`.
fn open_at(b: &Brep, h: f64) -> Brep {
    let top: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => (p.frame().origin().z - h).abs() < 1e-9,
            _ => false,
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(top.len(), 1);
    b.without_faces(&top, &Document::default()).unwrap()
}

/// A wall about z, `r[0]` at the foot and `r[1]` at its open rim, `h` high, closed below.
fn wall(r: [f64; 2], h: f64) -> Brep {
    let solid = under(Proofs::Prove, |cx| {
        if r[0] == r[1] {
            scx_make::cylinder(&Frame::WORLD, mm(r[0]), mm(h), cx).map(|m| m.body)
        } else {
            scx_make::cone(&Frame::WORLD, r.map(mm), mm(h), cx).map(|m| m.body)
        }
    });
    open_at(&solid.unwrap(), h)
}

/// The circle of radius `r` about the origin in the arcs that start at `from` (radians).
fn circle(r: f64, from: &[f64]) -> Vec<Segment> {
    let at = |a: f64| Point2::new(r * a.cos(), r * a.sin());
    let o = Point2::new(0.0, 0.0);
    (0..from.len())
        .map(|i| {
            Segment::arc(
                o,
                at(from[i]),
                at(from[(i + 1) % from.len()]),
                Sense::Forward,
            )
        })
        .collect()
}

/// The upright tube of radius `r` whose rim is in the arcs that start at `from` (radians).
fn in_arcs(r: f64, h: f64, from: &[f64]) -> Brep {
    let region = Region::new(circle(r, from), vec![], Document::default().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(h));
    let solid = under(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
    });
    open_at(&solid.unwrap().body, h)
}

fn capped(open: &Brep, g: Continuity, proofs: Proofs) -> Result<Patched, RepairError> {
    let rim = open_edges(open);
    under(proofs, |cx| patch_loop(open, &rim, g, &[], 0.0, cx))
}

/// The most the cap's faces miss the wall of radii `r` and height `h` by along the rim: the angle
/// between the normals (radians) and the curvature along the wall's straight ruling (1/mm).
fn misses(p: &Patched, r: [f64; 2], h: f64) -> (f64, f64) {
    let (b, faces) = (&p.done.body, &p.holes[0].faces);
    let (out, up) = ((r[1] - r[0]), h);
    let long = out.hypot(up);
    let (mut angle, mut bend) = (0.0_f64, 0.0_f64);
    let mut read = 0;
    for face in faces.iter().map(|f| b.face(*f).unwrap()) {
        for u in face.uses() {
            let e = b.edge(u.record().edge).unwrap();
            if e.fins().all(|x| faces.contains(&x.face)) {
                continue;
            }
            let (EdgeShape::Curve { interval, .. }, UseGeom::Pcurve { curve, .. }) =
                (e.shape(), u.geom())
            else {
                panic!("a rim edge");
            };
            let over = face.uv_box().unwrap().max();
            for i in 0..=100 {
                let uv = curve.point(interval.min() + interval.length() * f64::from(i) / 100.0);
                let side = |x: f64, hi: f64| {
                    if x >= hi - 1e-9 {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let j = face
                    .surface()
                    .jet::<2>(uv, [side(uv.x, over.x), side(uv.y, over.y)]);
                let at = |a: usize, k: usize| j.get(a, k).unwrap();
                let (q, su, sv) = (at(0, 0), at(1, 0), at(0, 1));
                let n = Vec3::from(su.cross(sv).normalized().unwrap());
                let away = Vec3::new(q.x, q.y, 0.0) * (1.0 / q.x.hypot(q.y));
                let ruling = away * (out / long) + Vec3::new(0.0, 0.0, up / long);
                let square = away * (up / long) - Vec3::new(0.0, 0.0, out / long);
                angle = angle.max(n.cross(square).length());
                let w = Vec3::from((ruling - n * ruling.dot(n)).normalized().unwrap());
                let (a, m, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let det = a * c - m * m;
                let du = (c * w.dot(su) - m * w.dot(sv)) / det;
                let dv = (a * w.dot(sv) - m * w.dot(su)) / det;
                let along =
                    at(2, 0) * (du * du) + at(1, 1) * (2.0 * du * dv) + at(0, 2) * (dv * dv);
                bend = bend.max(n.dot(along).abs());
                read += 1;
            }
        }
    }
    assert!(read >= 101);
    (angle, bend)
}

/// The angle a fill may stand off its walls by its own spec, in radians: 0.05 degrees.
const ANGLE: f64 = 0.05 * PI / 180.0;
/// The curvature a cap may miss its wall by, as a share of the rim's own `1 / r`: what the
/// matched fill is held to at a corner (`CURVATURE_SHARE`).
const BEND: f64 = 5e-3;

/// The volume inside a wall of radii `r` and height `h`.
fn inside(r: [f64; 2], h: f64) -> f64 {
    PI * h * (r[0] * r[0] + r[0] * r[1] + r[1] * r[1]) / 3.0
}

/// `open`'s rim capped G1 and G2 by the ring's five faces: a clean solid that leaves the wall
/// within [`ANGLE`], and at G2 within [`BEND`] of its curvature. The volumes over the rim.
fn caps(name: &str, open: &Brep, r: [f64; 2], h: f64, proofs: Proofs) -> [f64; 2] {
    [Continuity::G1, Continuity::G2].map(|g| {
        let p = capped(open, g, proofs).unwrap();
        let hole = &p.holes[0];
        assert_eq!(
            (hole.fill, hole.faces.len()),
            (Fill::Iso, 5),
            "{name} {g:?}"
        );
        let full = under(Proofs::Prove, |cx| {
            scx_check::check(&p.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(full.is_clean(), "{name} {g:?}: {full:?}");
        assert_eq!(full.class, Class::Solid);
        let (angle, bend) = misses(&p, r, h);
        assert!(angle <= ANGLE, "{name} {g:?}: {angle} off the wall");
        if g == Continuity::G2 {
            assert!(bend * r[1] <= BEND, "{name}: {bend} bent at the rim");
        } else {
            // tangent alone leaves the wall's straight line at once
            assert!(bend * r[1] > 0.5, "{name}: {bend}");
        }
        volume(&p.done.body) - inside(r, h)
    })
}

/// Upright tubes of three sizes: the caps are one shape at each size, so their volumes go as the
/// cube of the radius. The pin's on a tube of radius 10, 20 high: 7,316.6696219 and
/// 7,448.8655186 mm3, that is 1.0334843 and 1.1656802 cubes of the radius.
#[test]
fn an_upright_tube_is_capped_with_its_curvature_carried_on() {
    for (r, h) in [(10.0, 30.0), (1.0, 2.0), (50.0, 10.0)] {
        let open = wall([r, r], h);
        let got = caps(&format!("{r}"), &open, [r, r], h, Proofs::Sample);
        for (v, pin) in got.into_iter().zip([1.033_484_3, 1.165_680_2]) {
            let share = v / (r * r * r);
            assert!((share - pin).abs() <= 1e-5, "{r}: {share} for {pin}");
        }
    }
}

/// Rims whose walls lean in or out, steep and shallow, are capped alike: the body's volumes are
/// the pin's. A height field over the rim's plane stood in for the ring where the wall leaned by
/// more than 1 in 20, and rose far too high or came out inside out on the steep ones.
#[test]
fn a_leaning_rim_is_capped_as_an_upright_one() {
    for (r, h, pin) in [
        ([10.4, 10.0], 20.0, [7_563.492_35, 7_720.106_58]),
        ([14.0, 10.0], 10.0, [5_406.846_57, 5_723.598_67]),
        ([5.0, 10.0], 5.0, [1_905.798_60, 1_059.967_46]),
    ] {
        let got = caps(&format!("{r:?}"), &wall(r, h), r, h, Proofs::Sample);
        for (v, pin) in got.into_iter().zip(pin) {
            let whole = v + inside(r, h);
            assert!(
                (whole - pin).abs() <= 1e-5 * pin,
                "{r:?}: {whole} for {pin}"
            );
        }
    }
}

/// The walls as nets, and the caps under Prove, are the same bodies.
#[test]
fn a_net_s_rim_is_capped_as_the_exact_wall_s() {
    for (r, h) in [([10.0, 10.0], 20.0), ([12.0, 10.0], 20.0)] {
        let open = wall(r, h);
        let twin = scx_bodyq::nurbs_twin(&open, &[]).unwrap().body;
        let want = caps("exact", &open, r, h, Proofs::Sample);
        for (name, body, proofs) in [
            ("net", &twin, Proofs::Sample),
            ("exact, Prove", &open, Proofs::Prove),
        ] {
            let got = caps(name, body, r, h, proofs);
            for (a, b) in got.into_iter().zip(want) {
                assert!((a - b).abs() <= 1e-5 * b, "{name} {r:?}: {a} for {b}");
            }
        }
    }
}

/// A rim in several arcs is capped along all of them. Two halves are the whole circle's cap;
/// uneven arcs put the ring's joints elsewhere, and the dome with them.
#[test]
fn a_rim_in_several_arcs_is_capped() {
    let r = [10.0, 10.0];
    let whole = caps("whole", &wall(r, 20.0), r, 20.0, Proofs::Sample);
    for from in [
        &[0.0, PI][..],
        &[0.0, TAU / 3.0, 2.0 * TAU / 3.0],
        &[0.0, 1.5, 3.0, 4.5],
        &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
    ] {
        let open = in_arcs(10.0, 20.0, from);
        assert_eq!(open_edges(&open).len(), from.len());
        let got = caps(&format!("{from:?}"), &open, r, 20.0, Proofs::Sample);
        for (a, b) in got.into_iter().zip(whole) {
            let within = if from.len() == 2 { 1e-5 } else { 0.25 };
            assert!((a - b).abs() <= within * b, "{from:?}: {a} for {b}");
        }
    }
}

/// The error a refused fill gives.
fn cause(e: &RepairError) -> &PatchError {
    let RepairError::Cause(RepairCause::Patch(PatchCause::Patch { cause, .. })) = e else {
        panic!("{e:?}");
    };
    cause
}

/// One short arc and one long are refused by name at G2, on an upright tube (every space folds,
/// or a solve is singular first: rounding decides which) and on a cone (a solve is singular).
/// Whole, the same rims are capped above.
#[test]
fn a_rim_in_a_short_and_a_long_arc_is_refused_by_name() {
    let from = [0.2, 1.0];
    let e = capped(&in_arcs(10.0, 20.0, &from), Continuity::G2, Proofs::Sample).unwrap_err();
    assert!(
        matches!(
            cause(&e),
            PatchError::Unsupported(
                PatchUnsupported::IsoShort { folded: true, .. } | PatchUnsupported::IsoSingular
            )
        ),
        "{e:?}"
    );
    let up = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(Frame::WORLD, circle(14.0, &from)).with_joins(vec![false; 2]),
        Section::new(up, circle(10.0, &from)).with_joins(vec![false; 2]),
    ];
    let cone = |rules| {
        let solid = under(Proofs::Prove, |cx| loft(&sections, &Loft::new(rules), cx)).unwrap();
        open_at(&solid.body, 10.0)
    };
    let e = capped(&cone(LoftRules::as_saved()), Continuity::G2, Proofs::Sample).unwrap_err();
    assert!(
        matches!(
            cause(&e),
            PatchError::Unsupported(PatchUnsupported::IsoSingular)
        ),
        "{e:?}"
    );
    // The cone lofted through the whole circles (issue 1497) has the same rim, but its wall runs
    // along it evenly: it is capped, clean and as near the wall as any, its dome the whole one's as
    // nearly as that of any uneven arcs.
    let open = cone(LoftRules::as_saved().with_whole_curves(true));
    assert_eq!(open_edges(&open).len(), 2);
    let r = [14.0, 10.0];
    let whole = caps("whole", &wall(r, 10.0), r, 10.0, Proofs::Sample);
    let got = caps("cone", &open, r, 10.0, Proofs::Sample);
    for (a, b) in got.into_iter().zip(whole) {
        assert!((a - b).abs() <= 0.25 * b, "{a} for {b}");
    }
}

/// A tube cut by a wide cylinder has a round rim in four arcs that lies in no plane. Crowned
/// with no continuity asked it takes the height field over its plane, one face, as before: the
/// ring is for a cap held to the walls.
#[test]
fn a_wavy_rim_crowned_at_g0_keeps_its_height_field() {
    let d = Document::default();
    let post = under(Proofs::Prove, |cx| {
        let arcs = circle(10.0, &[0.3, 1.9, 3.4, 5.0]);
        let region = Region::new(arcs, vec![], d.resolution()).unwrap();
        scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), cx)
    })
    .unwrap()
    .body;
    let along = Frame::new(Point3::new(-50.0, 0.0, -80.0), Vec3::X, Vec3::Y).unwrap();
    let wide = under(Proofs::Prove, |cx| {
        scx_make::cylinder(&along, mm(100.0), mm(100.0), cx)
    })
    .unwrap()
    .body;
    let cut = under(Proofs::Prove, |cx| {
        boolean(&post, &wide, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let top: Vec<FaceId> = cut
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let e = cut.edge(u.record().edge).unwrap();
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                curve.point(0.5 * (interval.min() + interval.max())).z > 19.0
            })
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(top.len(), 1);
    let open = cut.without_faces(&top, &d).unwrap();
    let rim = open_edges(&open);
    assert_eq!(rim.len(), 4);
    let p = under(Proofs::Sample, |cx| {
        patch_loop(&open, &rim, Continuity::G0, &[], 0.25, cx)
    })
    .unwrap();
    let hole = &p.holes[0];
    assert_eq!((hole.fill, hole.faces.len()), (Fill::Matched, 1));
    let m = hole.matched.unwrap();
    assert_eq!((m.spans, m.stations), ([4, 4], 128));
    // what main gave at ca3a8dc3ce, before the ring took round rims
    let over = volume(&p.done.body) - volume(&cut);
    assert!((over - 672.414_362_986_6).abs() <= 1e-6, "{over}");
}

/// A rim in many arcs is paid for as it is read: any grant short of the whole ends as such, a
/// stop as a stop, and more arcs than a fill's sides are refused before they are read.
#[test]
fn a_finely_divided_rim_is_paid_for() {
    let arcs = |n: u32| -> Vec<f64> { (0..n).map(|i| TAU * f64::from(i) / f64::from(n)).collect() };
    let open = in_arcs(10.0, 20.0, &arcs(32));
    let rim = open_edges(&open);
    let d = Document::default();
    for g in [Continuity::G1, Continuity::G2] {
        let at = |limit: u64, stopped: bool| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            patch_loop(&open, &rim, g, &[], 0.0, &mut cx)
        };
        // the flatness (eight, of the first arc) and the ring's 64 chords an edge
        for limit in [1, 8, 40, 32 * 64] {
            let e = at(limit, false).unwrap_err();
            assert!(matches!(e, RepairError::Exhausted { .. }), "{limit}: {e:?}");
        }
        let e = at(u64::MAX, true).unwrap_err();
        assert!(matches!(e, RepairError::Cancelled), "{e:?}");
        let many = in_arcs(10.0, 20.0, &arcs(257));
        let e = capped(&many, g, Proofs::Sample).unwrap_err();
        assert!(
            matches!(
                cause(&e),
                PatchError::Refused(PatchRefusal::Count { given: 257 })
            ),
            "{e:?}"
        );
    }
}
