// Written for solidcorex. Apache-2.0.
//! A bevel round the top of a cylinder, moved sideways until its inner rim touches the
//! cylinder's wall: the bevel narrows to nothing at one vertex, where its two rims meet
//! tangent to each other. Its meshes against the area and volume by integration.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin, sin_cos};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_tess::{DisplayCache, Mesh, TessSpec, display_mesh, display_mesh_cached, display_plan};
use scx_testkit::bodies::made::{cone, cylinder};
use scx_testkit::mesh as oracle;

/// The cylinder's radius and height.
const RADIUS: f64 = 10.0;
const HEIGHT: f64 = 17.0;
/// The bevel's width, and its fall over it.
const WIDTH: f64 = 0.75;
/// Coarse to fine, and back to the first through the cache.
const CHORDS: [f64; 3] = [0.1, 0.035, 0.1];

/// The cylinder inside the bevel's cone moved along the turn `to` until the bevel's inner rim
/// touches the wall on the other side.
fn bevelled(to: f64) -> Brep {
    let (mm, doc) = (Length::from_mm, Document::default());
    let (s, c) = sin_cos(to * TAU);
    let rod = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let rod = cylinder(&rod, mm(RADIUS), mm(HEIGHT), &doc).unwrap().body;
    // The cone's radius is the inner rim's at the top, and falls as it rises.
    let (below, above, rim) = (1.0, 0.5, RADIUS - WIDTH);
    let foot = Point3::new(0.0, 0.0, -below) + Vec3::new(c, s, 0.0) * WIDTH;
    let radii = [mm(rim + HEIGHT + below), mm(rim - above)];
    let at = Frame::new(foot, Vec3::Z, Vec3::X).unwrap();
    let hood = cone(&at, radii, mm(HEIGHT + below + above), &doc)
        .unwrap()
        .body;
    boolean(
        &rod,
        &hood,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The body's area and volume, by the midpoint rule round the bevel's axis (and round the
/// cylinder's for its wall): the integrands are smooth and periodic.
fn truth() -> (f64, f64) {
    let (n, r) = (4096, RADIUS - WIDTH);
    let step = TAU / f64::from(n);
    let (mut area, mut volume) = (PI * RADIUS * RADIUS + PI * r * r, PI * r * r * HEIGHT);
    for i in 0..n {
        let t = (f64::from(i) + 0.5) * step;
        // The wall's distance from the bevel's axis.
        let l = sqrt(RADIUS * RADIUS - WIDTH * WIDTH * sin(t) * sin(t)) - WIDTH * cos(t);
        area += sqrt(2.0) * (l * l - r * r) / 2.0 * step;
        volume += ((HEIGHT + r) * (l * l - r * r) / 2.0 - (l * l * l - r * r * r) / 3.0) * step;
        // The wall's height where it is `rho` from the bevel's axis.
        let rho = sqrt(RADIUS * RADIUS + WIDTH * WIDTH - 2.0 * RADIUS * WIDTH * cos(t));
        area += RADIUS * (HEIGHT - (rho - r)) * step;
    }
    (area, volume)
}

/// `body` with its curved faces as their exact NURBS forms in the same `uv`.
fn as_nets(body: &Brep) -> Brep {
    let mut d = body.edit();
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Plane(_)) {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
    }
    d.finish(&Document::default()).unwrap().0
}

/// `m` is closed and turned outwards, with no fold, and holds the area and volume within its
/// chord.
fn sound(m: &Mesh, chord: f64, (area, volume): (f64, f64), at: &str) {
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    let o = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::body_violations(&o, &on, oracle::Limits::default());
    assert!(bad.is_empty(), "{at}: {bad:?}");
    let gap = oracle::volume_gap(&o, volume, oracle::chord_bound(chord, area));
    assert!(gap.holds(), "{at}: {gap:?}");
    assert!((o.area() / area - 1.0).abs() < 0.02, "{at}: {}", o.area());
}

/// Every display mesh of `body`: through a cache kept over the chords and without one, which
/// are the same, and by a plan proved and sampled.
fn check(body: &Brep, name: &str) {
    let stop = Stop::new();
    let (mut cache, truth) = (DisplayCache::default(), truth());
    for chord in CHORDS {
        let at = format!("{name} at {chord}");
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let budget = &mut Budget::unlimited();
        let (shown, stats) = display_mesh_cached(body, &spec, &mut cache, budget, &stop).unwrap();
        assert!(stats.unmeshed.is_empty(), "{at}: {:?}", stats.unmeshed);
        assert!(stats.lenient.is_empty(), "{at}: {:?}", stats.lenient);
        assert_eq!(
            display_mesh(body, &spec, budget, &stop).unwrap().0,
            shown,
            "{at}"
        );
        let shown = Mesh {
            positions: shown.positions().to_vec(),
            triangles: shown.triangles().to_vec(),
            normals: shown.normals().to_vec(),
            face_of: shown.face_of().to_vec(),
            ..Mesh::default()
        };
        sound(&shown, chord, truth, &at);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (plan, stats) = display_plan(body, &spec, proofs, budget, &stop).unwrap();
            assert!(stats.unmeshed.is_empty(), "{at} {proofs:?}");
            assert!(stats.lenient.is_empty(), "{at} {proofs:?}");
            sound(plan.mesh(), chord, truth, &at);
        }
    }
}

/// Moved four ways: the contact is on the cylinder's seam moved half a turn, off it otherwise.
#[test]
fn a_bevel_touching_the_wall_at_one_point_meshes_whole() {
    for to in [0.0, 0.25, 0.5, 0.75] {
        check(&bevelled(to), &format!("moved {to}"));
    }
}

/// The same body as NURBS surfaces, mirrored (its rims then run the other way round), and
/// turned a long way from the origin.
#[test]
fn a_touching_bevel_meshes_whole_as_nets_mirrored_and_far_away() {
    let doc = Document::default();
    let own = bevelled(0.5);
    check(&as_nets(&own), "nets");
    let o = Point3::new(0.0, 0.0, 0.0);
    let mirror = Affine::reflection(o, Vec3::new(0.6, 0.8, 0.0)).unwrap();
    let away = Affine::rotation(Point3::new(1e3, -2e3, 5e2), Vec3::new(3.0, -1.0, 1.0), 1.1);
    for (name, map) in [("mirrored", mirror), ("far away", away.unwrap())] {
        let mut d = own.edit();
        d.transform(&map, &doc).unwrap();
        check(&d.finish(&doc).unwrap().0, name);
    }
}
