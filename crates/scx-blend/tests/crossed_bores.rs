// Written for solidcorex. Apache-2.0.
//! Two bores crossing in a cube, the edges where they meet rounded (row `PF5982`, the case
//! lab's `crossed_bores`, a user case reduced to plain values). A 20 mm cube about the origin,
//! a bore of radius 6 along z and one of radius `rb` along y, both through the centre. At
//! `rb = 6` the bore walls are tangent at `(±6, 0, 0)`: the meeting curves are two ellipses
//! (in the planes `y = ±z`) crossing there, and the four rounds vanish where they meet.
//!
//! Both bores are made with their seams through `(6, 0, 0)` (frame x along x, as the lab
//! makes them), so the round of each half ellipse runs from one crossing to the other and its
//! rails wrap half round each bore. Main refused it (`blend_via_setback`, rails not proved
//! apart): the vanishing corner read each whole rail's hull from the crossing, and the far
//! half of a rail, seen from there, lies along the plane's normal. The same bores with their
//! seams elsewhere built (the round of each quarter arc). The rails are now read span by
//! span, from both crossings and boxed apart between them.
//!
//! The equal bores' volume is checked against an independent reference: the ideal rolling
//! ball's, by the flux of `(x, 0, 0)` through the circular sections between the contacts
//! ([`rolling_ball_volume`]). The near-equal bores' only against a first-order estimate, a
//! scale check without a remainder proof: the cube less both bores plus their common part (a
//! quadrature), less the integral along the meeting curves of the plane round's section
//! `r² (tan(β/2) - β/2)` (`β` the angle between the walls' normals), held to the integral of
//! that section times `r tan(β/2) (κ + 2/6)` (`κ` the edge's curvature, `2/6` the walls'), the
//! first-order size of curvature's effect. The two seam placements must also agree with each
//! other to the bodies' own accuracy.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, TraceError, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The z bore's radius and the cube's half side.
const RA: f64 = 6.0;
const HALF: f64 = 10.0;

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// The cube less the two bores, their seams through the crossing at `(6, 0, 0)` (`through`)
/// or a quarter turn away from it.
fn bored(rb: f64, through: bool) -> Brep {
    let mm = Length::from_mm;
    let (xa, xb) = if through {
        ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    } else {
        ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0])
    };
    in_mode(Proofs::Sample, |cx| {
        let cube = scx_make::block(
            &frame([-HALF; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(2.0 * HALF); 3],
            cx,
        )
        .unwrap()
        .body;
        let za = scx_make::cylinder(
            &frame([0.0, 0.0, -11.0], [0.0, 0.0, 1.0], xa),
            mm(RA),
            mm(22.0),
            cx,
        )
        .unwrap()
        .body;
        let yb = scx_make::cylinder(
            &frame([0.0, -20.0, 0.0], [0.0, 1.0, 0.0], xb),
            mm(rb),
            mm(40.0),
            cx,
        )
        .unwrap()
        .body;
        let a = boolean(&cube, &za, BooleanOp::Subtract, cx).unwrap().body;
        boolean(&a, &yb, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// The edges between the two bores' walls: two cylinder faces, not a seam.
fn between(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            faces.len() == 2
                && faces[0] != faces[1]
                && faces.iter().all(|&f| {
                    b.face(f)
                        .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    vol_to(b, 1e-10)
}

fn vol_to(b: &Brep, rel: f64) -> f64 {
    let rel = RelAccuracy::new(rel).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far `b`'s volume may move with its faces anywhere within the part's zone.
fn reach(b: &Brep) -> f64 {
    b.resolution().zone().mm() * boundary(b)
}

/// The area of `b`'s faces.
fn boundary(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    area(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The cube less both bores plus their common part: `16 r³ / 3` for equal bores, else
/// `∫ 4 sqrt(36 - x²) sqrt(rb² - x²) dx` over `|x| < rb` (at `x = rb sin t`, a smooth
/// integrand, by the midpoint rule).
fn bored_volume(rb: f64) -> f64 {
    let n = 20_000;
    let h = PI / f64::from(n);
    let common: f64 = (0..n)
        .map(|i| {
            let t = -PI / 2.0 + (f64::from(i) + 0.5) * h;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            4.0 * (RA * RA - rb * rb * s * s).sqrt() * (rb * c) * (rb * c) * h
        })
        .sum();
    let side = 2.0 * HALF;
    side * side * side - PI * (RA * RA + rb * rb) * side + common
}

/// The equal bores rounded by an ideal rolling ball of radius `r`, independent of any
/// surface fit. In the quadrant `y, z >= 0` the ball's centre is `C (cos φ, sin φ, sin φ)`,
/// `C = 6 + r`, `0 <= φ <= π`; with `s = sin φ / √2`, `D = √(1 - s²)` and `u = (y + z) / √2`,
/// the section between the contacts is `x = cos φ (C - r cos θ / D)`,
/// `u = √2 C sin φ - r s cos θ / D`, `|θ| <= asin s`. The quadrant's loss is the flux of
/// `(x, 0, 0)` through it, `∫∫ x ∂u/∂φ r cos θ`, less `4 r 6² / 3` for the two cylinder strips
/// it replaces; the θ integral is closed (`∫ cos^k θ` for `k` 1 to 3), φ by Simpson's rule on
/// 4,096 panels (8,192 agree to 2e-12). Four quadrants come off `9152 - 1440 π`.
fn rolling_ball_volume(r: f64) -> f64 {
    let c = RA + r;
    let rt2 = 2.0_f64.sqrt();
    let f = |p: f64| {
        let s = fmath::sin(p) / rt2;
        let d = (1.0 - s * s).sqrt();
        let a = fmath::asin(s);
        let (c1, c2, c3) = (2.0 * s, a + s * d, 2.0 * (s - s * s * s / 3.0));
        let k = fmath::cos(p);
        r * k
            * k
            * (rt2 * c * c * c1 - c * r * (1.0 / (rt2 * d * d * d) + rt2 / d) * c2
                + r * r / (rt2 * d * d * d * d) * c3)
    };
    let n = 4096;
    let h = PI / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    let flux = (f(0.0) + f(PI) + inner) * h / 3.0;
    9152.0 - 1440.0 * PI - 4.0 * (flux - 4.0 * r * RA * RA / 3.0)
}

/// The rolling ball's volume matches t2's independent quadrature (review of row PF5982):
/// 4626.491997435 at `r = 0.5`, 4621.679709647 at `r = 1`.
#[test]
fn the_rolling_ball_reference_holds() {
    assert!((rolling_ball_volume(0.5) - 4_626.491_997_435).abs() < 1e-8);
    assert!((rolling_ball_volume(1.0) - 4_621.679_709_647).abs() < 1e-8);
}

/// The first-order loss of rounding the meeting curves by `r`, and its scale check's room
/// (module doc), by the midpoint rule along each curve at `(6 cos φ, 6 sin φ, ±z(φ))`,
/// `z² = rb² - 36 cos² φ`.
fn round_loss(rb: f64, r: f64) -> (f64, f64) {
    let n = 200_000;
    let h = TAU / f64::from(n);
    let (mut loss, mut bound) = (0.0, 0.0);
    for sz in [1.0, -1.0] {
        for i in 0..n {
            let p = (f64::from(i) + 0.5) * h;
            let (s, c) = (fmath::sin(p), fmath::cos(p));
            let q = rb * rb - RA * RA * c * c;
            if q <= 0.0 {
                continue;
            }
            let rq = q.sqrt();
            let at = Vec3::new(RA * c, RA * s, sz * rq);
            let (dq, ddq) = (2.0 * RA * RA * c * s, 2.0 * RA * RA * (c * c - s * s));
            let d1 = Vec3::new(-RA * s, RA * c, sz * dq / (2.0 * rq));
            let d2 = Vec3::new(
                -RA * c,
                -RA * s,
                sz * (ddq / (2.0 * rq) - dq * dq / (4.0 * q * rq)),
            );
            let speed = d1.length();
            let kappa = d1.cross(d2).length() / (speed * speed * speed);
            // the walls' normals, toward their axes
            let na = Vec3::new(at.x / RA, at.y / RA, 0.0);
            let nb = Vec3::new(at.x / rb, 0.0, at.z / rb);
            let beta = fmath::acos(na.dot(nb).clamp(-1.0, 1.0));
            let back = fmath::tan(beta / 2.0);
            let section = r * r * (back - beta / 2.0);
            loss += section * speed * h;
            bound += section * r * back * (kappa + 2.0 / RA.min(rb)) * speed * h;
        }
    }
    (loss, bound)
}

/// The round of `r` on the bores' meeting edges, seams `through` the crossing or not, under
/// `proofs`: Full-clean, a solid.
fn rounded(rb: f64, r: f64, through: bool, proofs: Proofs) -> Brep {
    let body = bored(rb, through);
    let ask = BlendAsk {
        edges: between(&body),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let b = in_mode(proofs, |cx| {
        blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("rb {rb} r {r} through {through} {proofs:?}: {e}"))
    .done
    .body;
    let report = in_mode(proofs, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty(),
        "rb {rb} r {r} {proofs:?}: {report:?}"
    );
    assert!(
        report.undecided.is_empty(),
        "rb {rb} r {r} {proofs:?}: {report:?}"
    );
    assert_eq!(report.class, scx_check::Class::Solid, "rb {rb} r {r}");
    b
}

/// The round under Sample (SolidCraft's default), seams through the crossing, against the
/// first-order estimate and against the round of the same bores seamed elsewhere. (Under
/// Prove it builds too, to the same volume, but Full leaves the wall pairs at the crossings
/// undecided, as it does for the 5.9 bores on main: a check gap, not this row's.)
fn rounds_to_estimate(rb: f64, r: f64, exact: Option<f64>) {
    let base = bored_volume(rb);
    let (loss, bound) = round_loss(rb, r);
    let want = base - loss;
    let proofs = Proofs::Sample;
    let b = rounded(rb, r, true, proofs);
    let got = vol(&b);
    assert!(
        got < base,
        "rb {rb} r {r} {proofs:?}: {got} not under {base}"
    );
    assert!(
        (got - want).abs() <= bound,
        "rb {rb} r {r} {proofs:?}: {got}, not {want} within {bound}"
    );
    if let Some(want) = exact {
        let room = reach(&b);
        assert!(
            (got - want).abs() <= room,
            "rb {rb} r {r} {proofs:?}: {got}, not the rolling ball's {want} within {room}"
        );
    }
    let other = rounded(rb, r, false, proofs);
    let room = reach(&b) + reach(&other);
    assert!(
        (got - vol(&other)).abs() <= room,
        "rb {rb} r {r} {proofs:?}: seams through {got}, elsewhere {}, room {room}",
        vol(&other)
    );
}

/// The unrounded body's volume matches its closed form (equal bores: `9152 - 1440 π`).
#[test]
fn the_crossed_bores_volume_holds() {
    let got = vol(&bored(RA, true));
    let want = 8000.0 - 1440.0 * PI + 16.0 * RA * RA * RA / 3.0;
    assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
    assert!((bored_volume(RA) - want).abs() < 1e-9 * want);
}

/// The user's case: equal bores, round 0.5, the four rounds vanishing at each crossing.
#[test]
fn equal_bores_rounded_half_builds() {
    rounds_to_estimate(6.0, 0.5, Some(rolling_ball_volume(0.5)));
}

/// The neighbour: the y bore 5.9, its meeting curves two closed loops apart.
#[test]
fn near_equal_bores_rounded_half_builds() {
    rounds_to_estimate(5.9, 0.5, None);
}

/// Each face's display mesh (the viewer's and SolidCraft's, [`scx_tess::display_mesh`]) covers
/// its trimmed area (row `PF6108`, the case lab's report: holes where the rounds should be). At
/// the equal bores each round vanishes at both crossings, where its two rails meet: the rail's
/// chord from the crossing sagged more than the round is wide beside it, every point refining
/// put there folded against that chord, and all four rounds were left out of the mesh.
///
/// The bound: every triangle is within the chord `δ` of its surface with its corners on it, so
/// a facet across a bend of radius `ρ` (at least the round's `r`, the body's tightest) loses
/// under `δ / (3ρ)` of its area (a chord of half angle `φ`, sag `ρ (1 - cos φ)`, is
/// `sin φ / φ` of its arc), held here to `δ / r`; the boundary polyline lies within `δ` of the
/// face's edges, so the band between them is at most `δ` times the face's perimeter.
#[test]
fn equal_bores_rounded_one_display_mesh_covers_every_face() {
    use scx_tess::{MeshTolerance, display_mesh, extent, face_id};
    let r = 1.0;
    let b = rounded(RA, r, true, Proofs::Sample);
    let size = extent(&b);
    let tol = MeshTolerance::display_of(size);
    let spec = tol.spec(size, b.resolution()).unwrap();
    let (mesh, stats) = display_mesh(&b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let pos = mesh.positions();
    let mut covered = std::collections::BTreeMap::new();
    for (t, f) in mesh.triangles().iter().zip(mesh.face_of()) {
        let [p, q, s] = t.map(|i| pos[i as usize]);
        *covered.entry(face_id(*f)).or_insert(0.0) += 0.5 * (q - p).cross(s - p).length();
    }
    let rel = RelAccuracy::new(1e-8).unwrap();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut rounds = 0;
    for face in b.faces() {
        let want = scx_mass::face_area(face, rel, &mut Scratch::new(), &mut budget, &stop)
            .unwrap()
            .value;
        let perimeter: f64 = face
            .uses()
            .map(|u| {
                let e = b.edge(u.record().edge).unwrap();
                scx_mass::edge_length(e, rel, &mut budget, &stop)
                    .unwrap()
                    .value
            })
            .sum();
        let got = covered.get(&face.id()).copied().unwrap_or(0.0);
        let room = tol.chord * (perimeter + want / r);
        assert!(
            (got - want).abs() <= room,
            "face {:?}: mesh {got}, trimmed {want}, room {room}",
            face.id()
        );
        rounds += usize::from(matches!(face.surface(), Surface::Procedural(_)));
    }
    assert_eq!(rounds, 4);
}

/// The chamfer of `d` on both meeting curves, seams `through` the waist or not.
fn chamfered(rb: f64, d: f64, through: bool, proofs: Proofs) -> (Brep, Result<Brep, InsertError>) {
    let body = bored(rb, through);
    let ask = BlendAsk {
        edges: between(&body),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    let got = in_mode(proofs, |cx| {
        blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .map(|b| b.done.body);
    (body, got)
}

/// Row `PF7093`: bores a little apart in size, the curves where they meet chamfered `d`, and the
/// body's volume. Beside `(±6, 0, 0)` the z bore's wall is a waist between the two curves (0.69
/// wide at `rb` 5.99, 2.18 at 5.9) where the walls are all but tangent. The chamfer stands `d`
/// along each wall's section square to the edge at every station (rulings D59, D70). Volumes by
/// two derivations without a kernel, which agree within 1e-7: the flux through the ruled strip
/// between the feet and through the walls it replaces, 2,880 stations; and the area and first
/// moment of each section square to the edge, summed along it (docs/12
/// `equal-chamfer-distance-held-at-one-station`, which has the pin's volumes under its law).
const HELD: [(f64, f64, f64); 4] = [
    (5.99, 0.2, 4_631.478_748_0),
    (5.99, 0.23, 4_631.068_813_8),
    (5.9, 0.7, 4_658.260_906_3),
    (5.9, 0.73, 4_656.923_758_4),
];

/// Up to where the chamfer's line comes out through the z bore's wall at the waist it builds:
/// no finding, no pair undecided, the volume within the part's zone over the chamfers' faces.
fn held_to_volume(proofs: Proofs) {
    let mut missed = Vec::new();
    for (rb, d, want) in HELD {
        for through in [true, false] {
            let named = format!("rb {rb} d {d} through {through} {proofs:?}");
            let b = match chamfered(rb, d, through, proofs).1 {
                Ok(b) => b,
                Err(e) => {
                    missed.push(format!("{named}: {e}"));
                    continue;
                }
            };
            let report = in_mode(proofs, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            // the one place Full leaves a pair undecided has its own test below
            let settled = proofs == Proofs::Sample || (rb, d, through) != LEFT_OPEN;
            if !report.list.is_empty() || (settled && !report.undecided.is_empty()) {
                missed.push(format!("{named}: {report:?}"));
            }
            assert_eq!(report.class, scx_check::Class::Solid, "{named}");
            let rel = RelAccuracy::new(1e-6).unwrap();
            let cut: f64 = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
                .map(|f| {
                    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
                    scx_mass::face_area(f, rel, &mut scratch, &mut budget, &Stop::new())
                        .unwrap()
                        .value
                })
                .sum();
            let (got, room) = (vol(&b), b.resolution().zone().mm() * cut);
            if (got - want).abs() > room || cut <= 0.0 {
                missed.push(format!("{named}: {got}, not {want} within {room}"));
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// Where Full leaves a pair undecided under Prove: `rb`, `d`, seams `through` the waist.
const LEFT_OPEN: (f64, f64, bool) = (5.9, 0.73, false);

/// The pair is the z bore's wall and the chamfer in one face, crossing along the rail they share.
/// The crossing's trace on the general route comes back in a chain that starts inside both faces,
/// not on a rim or a node (`Open::Loose`), and is refused there (`SsiRefused`, `Unresolved` of
/// size 0 at (-1.471, -5.817, 6.464)). Sizes on either side, 0.725 and 0.731, are decided.
#[test]
#[ignore = "PF7281: the crossing of a chamfer and its wall along their rail is left a loose end"]
fn every_pair_of_the_held_chamfer_is_decided() {
    let (rb, d, through) = LEFT_OPEN;
    let b = chamfered(rb, d, through, Proofs::Prove).1.unwrap();
    let report = in_mode(Proofs::Prove, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
}

#[test]
fn chamfers_held_at_the_waist_have_the_sections_volume() {
    held_to_volume(Proofs::Sample);
}

#[test]
fn chamfers_held_at_the_waist_have_the_sections_volume_proved() {
    held_to_volume(Proofs::Prove);
}

/// Past `limit` the chamfer's line at the waist comes out through the z bore's wall beside its
/// foot: in the waist's section, that bore's circle and the line `x = rb`, the line from the foot
/// then runs under the circle's tangent there (0.2309769 at `rb` 5.99, 0.7314660 at 5.9, that
/// closed form solved). Refused there, on that wall, naming what fits. From the edge's radius of
/// curvature at the waist, `√(36 - rb²)` (0.346266, 1.090871), the planes square to the edge fold
/// short of the foot on the y bore's wall, and the size is refused as too large. Neither as a round off
/// its face, though from there on the asked distance reaches past the waist's middle, nearer the
/// other curve.
#[test]
fn a_chamfer_through_the_waists_wall_is_refused_there() {
    let mut missed = Vec::new();
    for (rb, limit, d) in [
        (5.99, 0.230_976_9, 0.24),
        (5.99, 0.230_976_9, 0.3),
        (5.99, 0.230_976_9, 0.35),
        (5.99, 0.230_976_9, 0.36),
        (5.99, 0.230_976_9, 0.5),
        (5.9, 0.731_466_0, 0.75),
        (5.9, 0.731_466_0, 1.0),
        (5.9, 0.731_466_0, 1.15),
        (5.9, 0.731_466_0, 1.17),
    ] {
        let folds = d > (RA * RA - rb * rb).sqrt();
        for (through, proofs) in [
            (true, Proofs::Sample),
            (true, Proofs::Prove),
            (false, Proofs::Sample),
            (false, Proofs::Prove),
        ] {
            let named = format!("rb {rb} d {d} through {through} {proofs:?}");
            let (body, got) = chamfered(rb, d, through, proofs);
            let (edge, t, told) = match &got {
                Err(InsertError::Plan(PlanError::Trace {
                    cause:
                        TraceError::ChordCrosses {
                            edge,
                            face: Some(face),
                            t,
                            fits: Some(fits),
                        },
                    ..
                })) if !folds => {
                    let wall = body.face(*face).unwrap().surface();
                    let on_z =
                        matches!(wall, Surface::Cylinder(c) if (c.radius().mm() - RA).abs() < 1e-9);
                    (*edge, *t, on_z && *fits > 0.99 * limit && *fits <= limit)
                }
                // the size alone, no fit named and no place
                Err(InsertError::TooLarge {
                    edge,
                    fits: 0.0,
                    site: None,
                }) if folds => {
                    assert!(body.edge(*edge).is_some(), "{named}");
                    continue;
                }
                got => {
                    let got = got.as_ref().map(vol).map_err(|e| format!("{e:?}"));
                    missed.push(format!("{named}: {got:?}"));
                    continue;
                }
            };
            let scx_brep::EdgeShape::Curve { curve, .. } = body.edge(edge).unwrap().shape() else {
                panic!("{named}: no curve");
            };
            let at = curve.point(t);
            if !told || at.z.abs() > 2.0 {
                missed.push(format!("{named}: at {at:?}, {got:?}"));
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// One chamfer face on each meeting curve: the cube's six, the three walls and two chamfers.
fn eleven_faces(through: bool) {
    let b = chamfered(5.99, 0.2, through, Proofs::Sample).1.unwrap();
    assert_eq!(b.faces().count(), 11, "through {through}");
}

#[test]
fn a_chamfer_round_each_meeting_curve_is_one_face() {
    eleven_faces(true);
}

/// With the seams a quarter turn from the waist the z bore's seam crosses one curve at
/// `(0, 6, ±5.99)`, and that curve's chamfer comes back in two faces meeting along the seam's
/// two sections (12 faces). A support's seam does not split a blend: 11 is right.
#[test]
#[ignore = "PF7119: a blend is split where a support's seam crosses it"]
fn a_chamfer_across_a_bores_seam_is_one_face() {
    eleven_faces(false);
}

/// Two crossing cylinders of radius 25 and `rb` joined, the second's seam turned by `q` degrees,
/// their meeting edges rounded 2 (#702).
fn joined(rb: f64, q: f64) -> Brep {
    let mm = Length::from_mm;
    let (s, c) = fmath::sin_cos(q.to_radians());
    in_mode(Proofs::Prove, |cx| {
        let up = frame([0.0, 0.0, -50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let along = frame([-50.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, c, s]);
        let a = scx_make::cylinder(&up, mm(25.0), mm(100.0), cx)
            .unwrap()
            .body;
        let b = scx_make::cylinder(&along, mm(rb), mm(100.0), cx)
            .unwrap()
            .body;
        let joint = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let ask = BlendAsk {
            edges: between(&joint),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        assert!(!ask.edges.is_empty());
        scx_blend::blend(&joint, &[ask], cx).unwrap().done.body
    })
}

/// #702: just to either side of equal radii each round passes a waist a hundredth of its width,
/// near the middle of the round, and folded there past the rounds a face has. Meshed now at
/// both radii, the seam at two places: closed, facing out, within its bounds, enclosing the body's
/// volume to its bound times its area, and with no more triangles on one side than the other
/// needs twice over (its frame scaled at the waist, 24.999 took four times 25.001's).
///
/// PF11279: the frame stretched at the waist turned triangles over where a side crosses one of
/// its lines, and the face was refused. At 24.99 the corner has passed one triangle, at 25.001
/// the triangles are flat in `uv` and fold on the surface, and at 24.9995 one lies between the
/// rail and its chord, which is cut for it.
#[test]
fn rounded_junction_of_nearly_equal_cylinders_meshes() {
    use scx_tess::{TessSpec, tessellate};
    use scx_testkit::mesh as oracle;

    let (chord, angle) = (0.1, 0.3);
    let mut counts = Vec::new();
    let bodies = [(24.999, 0.0), (25.001, 37.0)];
    let turned = [(24.99, 0.0), (25.001, 0.0), (24.9995, 1.0)];
    for (rb, q) in bodies.into_iter().chain(turned) {
        let at = format!("radius {rb}, turned {q}");
        let body = joined(rb, q);
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution())
            .unwrap()
            .with_angle(angle)
            .unwrap();
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{at}: {e}"));
        let covered = mesh.faces_with_triangles(body.face_slots());
        assert!(body.faces().all(|f| covered[f.id().index()]), "{at}");
        assert_eq!(mesh.chord_bound.len(), body.faces().count());
        let bound = mesh
            .chord_bound
            .iter()
            .map(|b| b.1.mm())
            .fold(0.0, f64::max);
        assert!(bound <= chord, "{at}: {bound}");
        let limit = fmath::cos(angle) - 1e-12;
        for (t, &[a, b, c]) in mesh.triangles.iter().zip(&mesh.normals) {
            assert!(a.dot(b).min(b.dot(c)).min(c.dot(a)) >= limit, "{at}: {t:?}");
        }
        let closed = oracle::Mesh {
            vertices: mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let found = oracle::violations(&closed, oracle::Limits::default());
        assert!(found.is_empty(), "{at}: {:?}", found.first());
        let gap = vol_to(&body, 1e-6) - closed.signed_volume();
        assert!(gap.abs() <= bound * boundary(&body), "{at}: {gap}");
        counts.push(mesh.triangles.len());
    }
    let (least, most) = (counts.iter().min().unwrap(), counts.iter().max().unwrap());
    assert!(*most <= 2 * least, "{counts:?}");
}
