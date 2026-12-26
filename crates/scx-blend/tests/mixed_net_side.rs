// Written for solidcorex. Apache-2.0.
//! The corner of two convex rounds of different radii and a concave one that is a net (row
//! `PF9287`, PR #548), on whole bodies: a notch with one flat wall and one bulging wall.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendOptions, InsertError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sc::b3::round_ask;
use crate::sc::b4::faces_of;
use crate::sc::{block, cut, cylinder, edge_at, extrude_xy, polygon, vol, with_cx};

/// The bulging wall's radius and the height of its axis.
const R: f64 = 20.0;
const ZC: f64 = 2.0;

/// The bulging wall's `y` at height `z`: 0 at the top, `z = 5`.
fn wall(z: f64) -> f64 {
    (R * R - (z - ZC) * (z - ZC)).sqrt() - (R * R - (5.0 - ZC) * (5.0 - ZC)).sqrt()
}

/// A block with a notch from the top, 5 deep: one wall flat, `x = lean y`, the other bulging.
fn notched(lean: f64) -> Brep {
    let tool = extrude_xy(
        polygon(&[[-lean, -1.0], [9.0, -1.0], [9.0, 9.0], [9.0 * lean, 9.0]]),
        Vec::new(),
        0.0,
        6.0,
    );
    let yc = -(R * R - (5.0 - ZC) * (5.0 - ZC)).sqrt();
    let bulge = cylinder([-20.0, yc, ZC], [1.0, 0.0, 0.0], R, 40.0);
    cut(
        &block([-6.0, -6.0, -5.0], [12.0, 12.0, 10.0]),
        &cut(&tool, &bulge),
    )
}

fn rounded(
    b: &Brep,
    at: &Affine,
    lean: f64,
    [ra, rb, rk]: [f64; 3],
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let y = wall(2.5);
    let asks: Vec<_> = [
        ([3.0 * lean, 3.0, 5.0], ra),
        ([3.0, 0.0, 5.0], rb),
        ([y * lean, y, 2.5], rk),
    ]
    .into_iter()
    .map(|(p, r)| {
        let q = at.apply(Point3::new(p[0], p[1], p[2]));
        round_ask(vec![edge_at(b, [q.x, q.y, q.z])], r)
    })
    .collect();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    Ok(blend_with(b, &asks, &BlendOptions::default(), &mut cx)?
        .done
        .body)
}

fn moved(b: &Brep, at: &Affine) -> Brep {
    let doc = Document::default();
    let mut e = b.edit();
    e.transform(at, &doc).unwrap();
    e.finish(&doc).unwrap().0
}

/// `[A, B, K]` and the volume of the body they give on a wall leaning by `lean`: an integral of
/// this file's own shapes made outside scx, the divergence theorem over the planes, the walls,
/// `A`'s and `B`'s cylinders and `K`'s rolled ball between its contacts, and over the corner a
/// bicubic patch on the same four sides whose cross tangents turn from one end's to the other's
/// by `0.5 + 0.5 cos(pi t)` in the neighbours' tangent planes, as the pin's fill's do. The patch
/// is not scx's (no fit of the field, its own parameters on `K`), so the two agree to [`NEAR`].
const BODIES: [(f64, [f64; 3], f64); 2] = [
    (0.3, [0.3, 1.0, 1.0], 1_292.996_833_0),
    (-0.3, [0.5, 1.0, 0.3], 1_236.786_067_7),
];

/// How near the integral's own corner patch comes to scx's in volume, mm^3: the most of
/// these is `3.3e-3`.
const NEAR: f64 = 3.4e-3;

/// Row `PF9287` (PR #548): two convex rounds of different radii beside a concave one along an
/// ellipse, a net whose `v` runs 0 to 1 but falls along the corner's side in one of the body and
/// its mirror image. The corner's side ran past both its ends there, so the two were not each
/// other's image (here by `1.4e-3` and `6.2e-3` mm^3), with no message. Upright, turned and mirrored,
/// under both proof modes (Prove on the first body, upright and mirrored), each is one volume, with nothing found, and near the integral; and the side on the
/// net keeps between its two ends.
#[test]
fn a_corner_beside_a_net_round_is_its_mirror_images_image() {
    let o = Point3::ORIGIN;
    let turn = Affine::rotation(o, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirror = Affine::reflection(o, Vec3::X).unwrap();
    let places = [
        ("up", Affine::IDENTITY),
        ("turned", turn),
        ("mirror", mirror),
    ];
    for (lean, radii, want) in BODIES {
        let b = notched(lean);
        let mut first = None;
        for (name, at) in &places {
            let m = moved(&b, at);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                // the proofs take most of the time
                if proofs == Proofs::Prove && (lean < 0.0 || *name == "turned") {
                    continue;
                }
                let what = format!("{lean} {radii:?} {name} {proofs:?}");
                let done = rounded(&m, at, lean, radii, proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                // nothing found: under Prove a pair beside `K` may be left undecided, as on main
                let f = with_cx(|cx| scx_check::check(&done, cx, Scope::Full).unwrap());
                assert!(
                    f.class == Class::Solid && f.list.is_empty(),
                    "{what}: {f:?}"
                );
                assert_eq!(done.faces().count(), 13, "{what}");
                let v = vol(&done);
                assert!((v - want).abs() < NEAR, "{what}: {v}, not {want}");
                // the nets are made to 1e-5 or better: the images differ by their fits alone
                let one = *first.get_or_insert(v);
                assert!((v - one).abs() < 5e-5, "{what}: {v} against {one}");
                side_keeps_between_its_ends(&what, &done);
            }
        }
    }
}

/// The edge the corner's face (the body's one NURBS face) shares with `K`'s round (its one
/// procedural face) goes forward all the way along the line between its ends: none of it lies
/// past them.
fn side_keeps_between_its_ends(what: &str, b: &Brep) {
    let on = |e: scx_brep::Edge<'_>, is: fn(&Surface) -> bool| {
        faces_of(b, e.id())
            .into_iter()
            .any(|f| is(b.face(f).unwrap().surface()))
    };
    let sides: Vec<_> = b
        .edges()
        .filter(|e| on(*e, |s| matches!(s, Surface::Nurbs(_))))
        .filter(|e| on(*e, |s| matches!(s, Surface::Procedural(_))))
        .collect();
    let [side] = sides.as_slice() else {
        panic!("{what}: {} sides on the net", sides.len());
    };
    let EdgeShape::Curve { curve, interval } = side.shape() else {
        panic!("{what}: no curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at = |t: f64| curve.point(lo + (hi - lo) * t);
    let (p, q) = (at(0.0), at(1.0));
    let along = (q - p) * (1.0 / (q - p).length());
    let mut last = 0.0;
    for i in 1..=64 {
        let s = (at(f64::from(i) / 64.0) - p).dot(along);
        assert!(
            s > last,
            "{what}: the side turns back at {i}: {s} after {last}"
        );
        last = s;
    }
}
