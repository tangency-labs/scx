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

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, RegionId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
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
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(10.0), cx).unwrap().body;
        let (sn, c) = fmath::sin_cos(45f64.to_radians());
        let mut slab = |at: Point3, z: Vec3, x: Vec3| {
            let f = Frame::new(at, z, x).unwrap();
            block(&f, [mm(40.0), mm(30.0), mm(40.0)], cx).unwrap().body
        };
        let wa = slab(
            Point3::new(-40.0 * c, -15.0, 8.0 + 40.0 * sn),
            Vec3::new(sn, 0.0, c),
            Vec3::new(c, 0.0, -sn),
        );
        let wb = slab(
            Point3::new(0.0, -15.0, 8.0),
            Vec3::new(-sn, 0.0, c),
            Vec3::new(c, 0.0, sn),
        );
        let groove = boolean(&wa, &wb, BooleanOp::Intersect, cx).unwrap().body;
        boolean(&ball, &groove, BooleanOp::Subtract, cx)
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
