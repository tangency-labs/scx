// Written for solidcorex. Apache-2.0.
//! Row `PF6006` (Brett's case-lab case `groove_tip_in_sphere`, `blend=round rims=both
//! nurbs=on`): a V-groove cut across the top of a sphere, both its rims rounded with 0.3, on
//! the solid's NURBS twin.
//!
//! The sphere has radius 10 about the origin. The groove is two half-spaces' meeting, planes at
//! 45 degrees either side of the vertical through the line `x = 0, z = 8`: its two rims on the
//! sphere meet in a tip at each end of that line, `(0, +-6, 8)`. At each tip the two rims'
//! rounds turn: both touch the sphere, their shared support, and meet tangentially where
//! their rails on it cross. The mitre is the ball touching the sphere and both planes from the
//! material's side, the pin's rail-rail intersection on its offset surfaces. Before, scx
//! solved it with unsigned distances and found the mirrored ball inside the groove, and the
//! round was refused (`blend_mitre`, the contact not traced).
//!
//! Truth: the pin builds the twin's round at 4163.664083836528 (6 faces), within what two
//! builds may differ by: the resolution (1e-5) each side over the rounds' faces, under the two
//! rims' length (circles of radius sqrt(100 - 32) < 8.3, so at most 2 x 2 pi x 8.3 < 105) times
//! a quarter turn of the round (pi/2 x 0.3 < 0.48): 2 x 1e-5 x 50 = 1e-3.
//!
//! Issue 1087: a narrower groove (walls 5 degrees off upright, `zA = 6.15`), both rims chamfered. Past
//! 1.408929 the two bevels no longer stop at each other: each runs on round the ball and closes on
//! itself. On the twin the chamfer was refused there (`blend_mitre`), and so was the chamfer of any
//! rim on a ball whose rail passes a pole of the ball, on the sphere as on its twin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, RegionId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere less the groove, as the case builds it (`zA = 8`, `half = 45`).
fn grooved(proofs: Proofs) -> Brep {
    grooved_at(proofs, &Frame::WORLD, 8.0, 45.0)
}

/// The sphere on `ball` (its poles along z, its seam through x) less the groove whose lowest line is
/// `x = 0, z = za`, its walls `half` degrees off upright.
fn grooved_at(proofs: Proofs, ball: &Frame, za: f64, half: f64) -> Brep {
    grooved_by(1.0, proofs, ball, za, half)
}

/// [`grooved_at`] with every length `k` times as long.
fn grooved_by(k: f64, proofs: Proofs, ball: &Frame, za: f64, half: f64) -> Brep {
    let ball = with_cx(proofs, |cx| sphere(ball, mm(k * 10.0), cx).unwrap().body);
    cut_by(k, proofs, &ball, za, half)
}

/// `ball` less the groove of [`grooved_by`].
fn cut_by(k: f64, proofs: Proofs, ball: &Brep, za: f64, half: f64) -> Brep {
    let za = k * za;
    with_cx(proofs, |cx| {
        let (sn, c) = fmath::sin_cos(half.to_radians());
        let mut slab = |at: Point3, z: Vec3, x: Vec3| {
            let f = Frame::new(at, z, x).unwrap();
            block(&f, [mm(k * 40.0), mm(k * 30.0), mm(k * 40.0)], cx)
                .unwrap()
                .body
        };
        let wa = slab(
            Point3::new(-40.0 * k * c, -15.0 * k, za + 40.0 * k * sn),
            Vec3::new(sn, 0.0, c),
            Vec3::new(c, 0.0, -sn),
        );
        let wb = slab(
            Point3::new(0.0, -15.0 * k, za),
            Vec3::new(-sn, 0.0, c),
            Vec3::new(c, 0.0, sn),
        );
        let groove = boolean(&wa, &wb, BooleanOp::Intersect, cx).unwrap().body;
        boolean(ball, &groove, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The rims: the edges between the sphere and a plane.
fn rims(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let kinds: Vec<bool> = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                .collect();
            kinds.contains(&true) && kinds.contains(&false)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The volume to a relative 1e-10, far under the tolerances asked of it (2.4e-7 relative).
fn vol(b: &Brep, at: &str) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{at} volume: {e:?}"))
    .value
}

fn class_at(b: &Brep, p: Point3) -> PointClass {
    scx_bodyq::classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// `p` strictly in the solid (not on its boundary).
fn solid_at(b: &Brep, p: Point3) -> bool {
    matches!(class_at(b, p), PointClass::In(r) if r != RegionId::OUTSIDE)
}

/// `p` strictly outside the solid (not on its boundary).
fn empty_at(b: &Brep, p: Point3) -> bool {
    matches!(class_at(b, p), PointClass::In(r) if r == RegionId::OUTSIDE)
}

/// The NURBS twin of `body`, its sphere face converted: no face left a sphere, and one a
/// NURBS patch where the sphere was.
fn twin_of(body: &Brep) -> Brep {
    let sphere = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    assert!(matches!(
        twin.face(sphere).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    assert!(
        twin.faces()
            .all(|f| !matches!(f.surface(), Surface::Sphere(_)))
    );
    twin
}

/// `asks` on `body` under `proofs`: built and Full-clean.
fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs, at: &str) -> Brep {
    let out = with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{at}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{at}: {found:?}"
    );
    out
}

#[test]
fn a_groove_tip_s_rounds_meet_on_the_sphere_s_nurbs_twin() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = grooved(proofs);
        let edges = rims(&body);
        // the two rims, the one on +x split by the sphere's seam (the meridian through +x)
        assert_eq!(edges.len(), 3, "{proofs:?}");
        let twin = twin_of(&body);
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        }];
        let out = blended(&twin, &asks, proofs, &format!("{proofs:?}"));
        let v = vol(&out, &format!("{proofs:?}"));
        assert!((v - 4_163.664_083_836_528).abs() <= 1e-3, "{proofs:?}: {v}");
        // the contact: at each tip the rounds' rails meet on the sphere, in the groove's
        // plane of symmetry, outside the groove's own tip (|y| > 6), not on the mirrored
        // ball's foot inside the groove (|y| about 4.96)
        for sign in [1.0, -1.0] {
            let x = out
                .vertices()
                .map(scx_brep::Vertex::point)
                .find(|p| {
                    p.x.abs() < 1e-6
                        && (p.to_vec().length() - 10.0).abs() < 1e-6
                        && sign * p.y > 6.0
                })
                .unwrap_or_else(|| panic!("{proofs:?}: no mitre vertex on the sphere at {sign}"));
            // the material left: just under the mitre's contact the solid stands; just over
            // the groove's tip, between the rounds, it is cut away
            assert!(
                solid_at(&out, Point3::ORIGIN + x.to_vec() * 0.999),
                "{proofs:?}: {x:?}"
            );
            assert!(
                empty_at(&out, Point3::new(0.0, sign * 5.9, 8.05)),
                "{proofs:?}: {x:?}"
            );
        }
    }
}

/// Control (t2 1221zzMM): the two rims rounded with unequal radii, 0.3 on the rim of the wall
/// leaning to -x and 0.4 on the other. Two such rounds hold no one ball (the pin's X is solved
/// for one radius only), so the mitre ends where the rails cross. The twin is the same solid as
/// the sphere's, so its round agrees with the sphere's within what two builds may differ by:
/// as above, 2 x 1e-5 x the rounds' area (now under 2 x 2 pi x 8.3 x pi/2 x 0.4 < 66): 1.4e-3.
#[test]
fn unequal_groove_rim_rounds_on_the_twin_agree_with_the_sphere_s() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = grooved(proofs);
        let edges = rims(&body);
        // the rim on the wall rising over -x: its plane, through the line x = 0, z = 8, has
        // normal +-(sin, 0, cos) 45 degrees, n.x n.z > 0 (the other wall's < 0)
        let (west, east): (Vec<EdgeId>, Vec<EdgeId>) = edges.into_iter().partition(|&e| {
            body.edge(e)
                .unwrap()
                .fins()
                .any(|f| match body.face(f.face).unwrap().surface() {
                    Surface::Plane(p) => {
                        let n = p.frame().z().as_vec();
                        n.x * n.z > 0.0
                    }
                    _ => false,
                })
        });
        assert!(!west.is_empty() && !east.is_empty(), "{proofs:?}");
        let asks = [(west, 0.3), (east, 0.4)].map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        let at = format!("{proofs:?}");
        let (a_sphere, a_twin) = (format!("sphere {at}"), format!("twin {at}"));
        let on_sphere = vol(&blended(&body, &asks, proofs, &a_sphere), &a_sphere);
        let on_twin = vol(&blended(&twin_of(&body), &asks, proofs, &a_twin), &a_twin);
        assert!(
            (on_twin - on_sphere).abs() <= 1.4e-3,
            "{at}: {on_twin} vs {on_sphere}"
        );
    }
}

/// `edges` of `body` chamfered by `s` under `proofs`, geometry promotion off: a net stays the net it
/// is. Built and Full-clean, with the points the bevels are said to close at.
fn chamfered(
    body: &Brep,
    edges: &[EdgeId],
    s: f64,
    proofs: Proofs,
) -> Result<(Brep, Vec<Point3>), InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    }];
    let done = blend_with(body, &asks, &BlendOptions::default(), &mut cx)?.done;
    let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{s} {proofs:?}: {found:?}"
    );
    let closes = |w: &Warning| match w.kind {
        WarningKind::ChamferRanRound { at } => {
            let [x, y, z] = at.map(scx_brep::op::Mm::mm);
            Some(Point3::new(x, y, z))
        }
        _ => None,
    };
    let closed = done.report.warnings.iter().filter_map(closes).collect();
    Ok((done.body, closed))
}

/// Every face of `body` is on a net or a chamfer's own surface, none on a plane, a sphere or a cone,
/// and the ball's net is the twin's.
fn kept_nets(twin: &Brep, body: &Brep, at: &str) {
    let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    assert!(twin.faces().all(net), "{at}");
    for f in body.faces() {
        assert!(
            net(f) || matches!(f.surface(), Surface::Procedural(_)),
            "{at}: {:?}",
            f.id()
        );
    }
    let same = |f: scx_brep::Face<'_>| body.faces().any(|g| g.surface() == f.surface());
    assert!(twin.faces().any(same), "{at}");
}

/// The balls the issue's shapes are cut from: as asked, its poles up and down, the lower one in the
/// strip both bevels take off, its seam behind one wall; and turned, the seam in the groove's length;
/// the poles across the groove, each on what one wall leaves; and askew.
fn turned() -> [(&'static str, Frame); 4] {
    let frame = |z: [f64; 3], x: [f64; 3]| {
        let [z, x] = [z, x].map(|[x, y, z]| Vec3::new(x, y, z));
        Frame::new(Point3::ORIGIN, z, x).unwrap()
    };
    [
        ("up", Frame::WORLD),
        ("seam along", frame([0.0, 0.0, 1.0], [0.0, 1.0, 0.0])),
        ("across", frame([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])),
        ("askew", frame([0.3, 0.5, 0.8], [1.0, 0.2, 0.0])),
    ]
}

/// The narrow groove in the ball on `ball`, its twin's rims chamfered 1.5 under `proofs`, against the
/// truth.
///
/// Truth: the ball less the wedge, 4177.177488613, less the two bevels' strips where they are not
/// each other's, 67.386706597, by quadrature of the section (`chamfer_wrap/wrap_truth.py`, `sphere
/// 6.15 5 1.5`, which reads nothing of scx): 4109.790782. Each rail closes 1.5 along the ball past its
/// wall's rim at the bottom, 0.091069 off the middle.
fn runs_round(ball: &Frame, proofs: Proofs, at: &str) {
    let body = grooved_at(proofs, ball, 6.15, 5.0);
    let edges = rims(&body);
    let twin = twin_of(&body);
    let (out, mut closed) =
        chamfered(&twin, &edges, 1.5, proofs).unwrap_or_else(|e| panic!("{at}: {e}"));
    let v = vol(&out, at);
    assert!((v - 4_109.790_782).abs() <= 1e-4, "{at}: {v}");
    closed.sort_by(|a, b| a.x.total_cmp(&b.x));
    let [left, right] = closed.as_slice() else {
        panic!("{at}: closes at {closed:?}");
    };
    for (p, x) in [(left, -0.091_069), (right, 0.091_069)] {
        let truth = Point3::new(x, 0.0, -9.999_585);
        assert!(p.distance(truth) <= 1e-4, "{at}: {p:?}");
    }
    kept_nets(&twin, &out, at);
    // the slot between the bevels goes all the way round, at the bottom too
    assert!(empty_at(&out, Point3::new(0.0, 0.0, -9.95)), "{at}");
    for x in [-0.3, 0.3] {
        assert!(solid_at(&out, Point3::new(x, 0.0, -9.95)), "{at}: {x}");
    }
}

/// Issue 1087: past the size at which the bevels stop at each other the chamfer is built on the twin
/// as on the sphere, and says where each bevel closes.
#[test]
fn a_groove_s_chamfers_run_round_the_sphere_s_nurbs_twin() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        runs_round(&Frame::WORLD, proofs, &format!("{proofs:?}"));
    }
}

/// Issue 1087: the same wherever the ball's poles and its seam are.
#[test]
fn a_groove_s_chamfers_run_round_the_twin_wherever_its_poles_are() {
    for (name, ball) in turned().iter().skip(1) {
        runs_round(ball, Proofs::Sample, name);
    }
}

/// Control (issue 1087): the sizes either side of the limit, 1.408929, on the sphere and on its twin:
/// one body, below it by the blend's mitre or the union, above it by the union alone, and said to run
/// round above it only.
#[test]
fn a_groove_s_chamfers_agree_with_the_sphere_s_about_the_size_they_run_round_at() {
    let proofs = Proofs::Sample;
    let body = grooved_at(proofs, &Frame::WORLD, 6.15, 5.0);
    let (edges, twin) = (rims(&body), twin_of(&body));
    for (s, round) in [(1.35, false), (1.4, false), (1.42, true), (3.0, true)] {
        let [(plain, on_sphere), (out, on_twin)] = [&body, &twin]
            .map(|b| chamfered(b, &edges, s, proofs).unwrap_or_else(|e| panic!("{s}: {e}")));
        let (want, v) = (vol(&plain, "sphere"), vol(&out, "twin"));
        assert!((v - want).abs() <= 1e-4, "{s}: {v} vs {want}");
        let closed = if round { 2 } else { 0 };
        assert_eq!([on_sphere.len(), on_twin.len()], [closed; 2], "{s}");
    }
}

/// Issue 1087: a rail that passes the ball's pole 7e-5 mm off turns too sharply in the net's parameters
/// for the full check. It is refused, never given out.
#[test]
fn a_bevel_that_only_just_passes_a_pole_is_refused() {
    let proofs = Proofs::Sample;
    let body = grooved_at(proofs, &Frame::WORLD, 6.15, 5.0);
    let edges = rims(&body);
    let got = chamfered(&twin_of(&body), &edges, 1.409, proofs);
    assert!(
        matches!(
            &got,
            Err(InsertError::GrooveTip {
                cause: scx_blend::GrooveTipError::NearPole { at },
                ..
            }) if at.distance(Point3::new(0.0, 0.0, -10.0)) < 1e-3
        ),
        "{:?}",
        got.map(|(_, closed)| closed)
    );
}

/// Control (issue 1087): the wide groove's small chamfer keeps the blend's mitre, on the sphere and on
/// its twin: five faces and no bevel run round.
///
/// Truth: 4162.750419 on the sphere's cones, in closed form; the twin's bevels are fitted, each foot
/// within the approximation tolerance, 5e-6, over their area, under 2 x 2 pi x 8.3 x 0.42 < 44: 2.2e-4.
#[test]
fn the_wide_groove_s_small_chamfer_keeps_the_mitre() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = grooved(proofs);
        let (edges, twin) = (rims(&body), twin_of(&body));
        for (name, b, within) in [("sphere", &body, 1e-6), ("twin", &twin, 2.2e-4)] {
            let at = format!("{name} {proofs:?}");
            let (out, closed) =
                chamfered(b, &edges, 0.3, proofs).unwrap_or_else(|e| panic!("{at}: {e}"));
            let v = vol(&out, &at);
            assert!((v - 4_162.750_419).abs() <= within, "{at}: {v}");
            assert_eq!((out.faces().count(), closed.len()), (5, 0), "{at}");
        }
    }
}

/// Issue 1087, the cause alone: a ball cut by one plane, its whole rim chamfered by more than the pole
/// is off the rim. The pole and the seam to it go with the strip, whichever way the seam runs, on the
/// sphere and on its twin.
///
/// Truth: the plane is `d = 6.15 sin 5` off the centre, its rim's radius `a = sqrt(100 - d^2)`
/// at the angle `t = asin(d / 10)` from the plane through the centre. The chamfer's foot on the ball
/// is 1.5 on along the ball (ruling D59), `u = 1.5 / 10` further round, its other foot 1.5 in on the
/// plane. What is left is the ball's cap past the foot's circle and the cone's frustum between the
/// two feet.
#[test]
fn a_rim_s_chamfer_past_the_ball_s_pole_takes_the_pole() {
    let (big, s) = (10.0f64, 1.5f64);
    let (sn, c) = fmath::sin_cos(5f64.to_radians());
    let d = 6.15 * sn;
    // heights along the plane's normal into the material, from the ball's centre
    let t = -fmath::asin(d / big);
    let u = s / big;
    let (h0, r0) = (-d, big * fmath::cos(t) - s);
    let (h1, r1) = (big * fmath::sin(t + u), big * fmath::cos(t + u));
    let pi = core::f64::consts::PI;
    let cap = pi * (big - h1) * (big - h1) * (2.0 * big + h1) / 3.0;
    let frustum = pi * (h1 - h0) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
    let truth = cap + frustum;
    for (name, ball) in turned() {
        let proofs = Proofs::Prove;
        let body = with_cx(proofs, |cx| {
            let ball = sphere(&ball, mm(big), cx).unwrap().body;
            // the material is `x cos 5 - z sin 5 > -d`
            let into = Vec3::new(c, 0.0, -sn);
            let up = Vec3::new(sn, 0.0, c);
            let at = Point3::ORIGIN - into * (40.0 + d) - up * 20.0 - Vec3::Y * 20.0;
            let f = Frame::new(at, up, into).unwrap();
            let slab = block(&f, [mm(40.0); 3], cx).unwrap().body;
            boolean(&ball, &slab, BooleanOp::Subtract, cx).unwrap().body
        });
        let edges = rims(&body);
        for (kind, b, within) in [("sphere", &body, 1e-6), ("twin", &twin_of(&body), 2e-4)] {
            let at = format!("{name} {kind}");
            let (out, _) = chamfered(b, &edges, s, proofs).unwrap_or_else(|e| panic!("{at}: {e}"));
            let v = vol(&out, &at);
            assert!((v - truth).abs() <= within, "{at}: {v} vs {truth}");
            assert_eq!(out.faces().count(), 3, "{at}");
        }
    }
}

/// Just under the size they run round at, 1.408929, the bevels still stop at each other: the blend's
/// mitre keeps the chamfer there, here with the seam in the groove's length. (The union refuses these,
/// a rail passing the pole 1e-3 off and nearer; a choice by a hundredth of the size lost them.)
#[test]
fn just_under_the_limit_the_mitre_keeps_the_chamfer() {
    let proofs = Proofs::Sample;
    let [_, (_, ball), ..] = turned();
    let body = grooved_at(proofs, &ball, 6.15, 5.0);
    let (edges, twin) = (rims(&body), twin_of(&body));
    for s in [1.403_929, 1.407_929, 1.408_879] {
        let [(plain, _), (out, closed)] = [&body, &twin]
            .map(|b| chamfered(b, &edges, s, proofs).unwrap_or_else(|e| panic!("{s}: {e}")));
        let (want, v) = (vol(&plain, "sphere"), vol(&out, "twin"));
        assert!((v - want).abs() <= 2.2e-4, "{s}: {v} vs {want}");
        assert_eq!((out.faces().count(), closed.len()), (5, 0), "{s}");
    }
}

/// The groove a hundredth of the size: with sampled proofs a bevel's fit there turns at a joint of its
/// pieces, which the full check finds. It is refused by name, never given out; with exact proofs it is
/// built, within the resolution of the truth: a hundredth cubed of 4109.790782, and the resolution over the
/// bevels' area, under 2 x 2 pi x 0.1 x 0.0165 < 0.021, each side of each: 4.2e-7.
#[test]
fn a_tiny_groove_s_creased_bevel_is_not_given_out() {
    let small = |proofs| {
        let body = grooved_by(0.01, proofs, &Frame::WORLD, 6.15, 5.0);
        chamfered(&twin_of(&body), &rims(&body), 0.015, proofs)
    };
    let (out, closed) = small(Proofs::Prove).unwrap();
    let v = vol(&out, "proved");
    assert!((v - 4_109.790_782e-6).abs() <= 4.2e-7, "{v}");
    assert_eq!(closed.len(), 2);
    match small(Proofs::Sample) {
        Ok((out, _)) => assert!((vol(&out, "sampled") - v).abs() <= 8.4e-7),
        Err(InsertError::GrooveTip { cause, .. }) => assert!(
            matches!(cause, scx_blend::GrooveTipError::Creased { .. }),
            "{cause}"
        ),
        Err(e) => panic!("{e}"),
    }
}

/// A net with two poles that is no ball: the ball's, squashed to half its width across the groove.
/// There the bevels run round from 1.449105 (`hypot(5 cos t, 10 sin t)` integrated to the root of
/// `5 sin t = (10 cos t + 6.15) tan 5`), which the look at the rims reads as about 1.4577. Whichever
/// construction it picks, the body is right or there is none: between the two, at 1.453, the chamfer is
/// built to the truth or refused as a mitre.
///
/// Truth: the strips by quadrature, sections square to each wall's whole rim, the foot `s` along the
/// section, each kept on its own side of the bisector (on the ball it gives [`runs_round`]'s).
#[test]
fn a_squashed_ball_s_groove_is_chamfered_right_or_not_at_all() {
    let proofs = Proofs::Sample;
    let doc = Document::default();
    let ball = with_cx(proofs, |cx| {
        sphere(&Frame::WORLD, mm(10.0), cx).unwrap().body
    });
    let mut draft = twin_of(&ball).edit();
    let half = Vec3::new(0.5, 0.0, 0.0);
    let squash = Affine::from_axes(half, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    draft.transform(&squash, &doc).unwrap();
    let body = cut_by(1.0, proofs, &draft.finish(&doc).unwrap().0, 6.15, 5.0);
    let host = |f: &scx_brep::FaceId| matches!(body.face(*f).unwrap().surface(), Surface::Nurbs(_));
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let on: Vec<bool> = e.fins().map(|f| host(&f.face)).collect();
            on.contains(&true) && on.contains(&false)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let whole = vol(&body, "squashed");
    for (s, strips, round) in [
        (1.44, 62.207_489, 0),
        (1.453, 63.565_192, 2),
        (1.459, 64.199_137, 2),
    ] {
        match chamfered(&body, &edges, s, proofs) {
            Ok((out, closed)) => {
                let taken = whole - vol(&out, "chamfered");
                assert!((taken - strips).abs() <= 2.2e-4, "{s}: {taken}");
                assert_eq!(closed.len(), round, "{s}");
            }
            Err(e) => assert!(
                s == 1.453 && matches!(e, InsertError::Mitre { .. }),
                "{s}: {e:?}"
            ),
        }
    }
}
