// Written for solidcorex. Apache-2.0.
//! A whole ball written as two faces that share one loop: the reader puts a pole inside the
//! loop for the one and cuts the other along a meridian, and both come in.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Finding, Scope, check};
use scx_curve::ShapeTest;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_step::{BuildError, Import, ReadOptions, SolidOrSheet, Unbuilt, Waits, import};

#[path = "sc_b18/mod.rs"]
mod sc_b18;
use sc_b18::Entities;

/// The ball's radius.
const R: f64 = 10.0;

fn list(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The point of the ball in the direction (10, `y`, `z`).
fn on(y: f64, z: f64) -> Vec3 {
    let p = Vec3::new(R, y, z);
    p * (R / p.dot(p).sqrt())
}

/// The control point and weight of the circle's arc on the ball from `p` through `m` to `q`, as a
/// rational quadratic.
fn arc(p: Vec3, m: Vec3, q: Vec3) -> (Vec3, f64) {
    let n = (m - p).cross(q - p);
    let n = n * (1.0 / n.dot(n).sqrt());
    let centre = n * n.dot(p);
    let (u, v) = (p - centre, q - centre);
    let mid = u + v;
    let half = 0.5 * fmath::acos(u.dot(v) / u.dot(u));
    let w = fmath::cos(half);
    (
        centre + mid * (u.dot(u).sqrt() / (w * mid.dot(mid).sqrt())),
        w,
    )
}

/// The ball about the origin, its sphere written with axis `up` and seam towards `seam`, in two
/// faces, the one inside the loop first or `last`. They share one loop of eight edges, the outline
/// of a U seen along x: seven arcs of great circles, and across the bottom of the U one spline of three
/// arcs, the short one in the middle a round nose. The U's arms are as high as puts the mean of
/// the loop's points inside the nose.
fn ball([up, seam]: [[f64; 3]; 2], last: bool) -> String {
    let (lean, arm) = (-0.056_2, 1.387_1);
    let corners = [
        on(-3.0, -2.0),
        on(3.0, -2.0),
        on(3.0 + lean, arm),
        on(1.0, arm),
        on(1.0, 0.0),
        on(-1.0, 0.0),
        on(-1.0, arm),
        on(-3.0, arm),
    ];
    let mut w = Entities::default();
    let vertices = corners.map(|p| w.vertex(list(p)));
    let edges: Vec<usize> = (0..8)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % 8]);
            let curve = if i == 4 {
                let ends = [p, on(0.6, 0.0), on(-0.6, 0.0), q];
                let through = [on(0.8, -0.001), on(0.0, 0.45), on(-0.8, -0.001)];
                let mut points = vec![p];
                let mut weights = vec![1.0];
                for (k, m) in through.into_iter().enumerate() {
                    let (c, weight) = arc(ends[k], m, ends[k + 1]);
                    // Off the ball by less than the file's own accuracy.
                    let off = if k < 2 { 1.0 + 1e-5 } else { 1.0 };
                    points.extend([c * off, ends[k + 1]]);
                    weights.extend([weight, 1.0]);
                }
                let points: Vec<String> = points
                    .into_iter()
                    .map(|c| {
                        let c = w.add(format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", c.x, c.y, c.z));
                        format!("#{c}")
                    })
                    .collect();
                let weights: Vec<String> = weights.iter().map(|x| format!("{x:?}")).collect();
                w.add(format!(
                    "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,2,2,3),(0.,0.505,0.557,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
                    points.join(","),
                    weights.join(",")
                ))
            } else {
                let n = p.cross(q);
                let unit = |v: Vec3| list(v * (1.0 / v.dot(v).sqrt()));
                let axis = w.axis([0.0; 3], unit(n), unit(p));
                w.add(format!("CIRCLE('',#{axis},{R:?})"))
            };
            w.add(format!(
                "EDGE_CURVE('',#{},#{},#{curve},.T.)",
                vertices[i],
                vertices[(i + 1) % 8]
            ))
        })
        .collect();
    let axis = w.axis([0.0; 3], up, seam);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{axis},{R:?})"));
    let inside: Vec<_> = edges.iter().map(|e| (*e, true)).collect();
    let outside: Vec<_> = edges.iter().rev().map(|e| (*e, false)).collect();
    let mut faces = [w.face(&inside, sphere), w.face(&outside, sphere)];
    if last {
        faces.reverse();
    }
    w.solid(&faces)
}

/// Both faces come in, and the body is the whole ball, volume `4/3 pi r^3` and area `4 pi r^2`:
/// wherever the file puts the sphere's seam, its axis clear of the loop, and whichever face it lists
/// first. The full check finds the kink the file's spline has and nothing else. With the axis inside
/// the loop, close by its nose or in it, the body is refused at one of its faces.
#[test]
fn a_ball_in_two_faces_round_a_loop_with_a_nose_comes_in_whole() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let back = |a: [f64; 3]| a.map(|c| -c);
    let nose = {
        let n = on(0.0, 0.2) * (1.0 / R);
        list(n)
    };
    // The seam 0.6131 rad from x is where SolidCraft's cylinders have it.
    let turned = [fmath::cos(0.6131), fmath::sin(0.6131), 0.0];
    for frame in [
        [z, x],
        [z, y],
        [z, back(x)],
        [z, turned],
        [back(z), x],
        [y, x],
        [back(y), z],
    ] {
        for (last, proofs) in [
            (false, Proofs::Prove),
            (true, Proofs::Prove),
            (false, Proofs::Sample),
            (true, Proofs::Sample),
        ] {
            whole(
                &ball(frame, last),
                proofs,
                &format!("{frame:?}, {last}, {proofs:?}"),
            );
        }
    }
    for frame in [[x, y], [back(x), y], [nose, y], [back(nose), y]] {
        for last in [false, true] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let read = read(&ball(frame, last), proofs, |read, _| {
                    assert!(read.built.is_empty());
                    read.unbuilt.clone()
                });
                assert!(
                    matches!(
                        read[..],
                        [Unbuilt {
                            why: BuildError::Pending {
                                waits: Waits::Seamless,
                                ..
                            },
                            ..
                        }]
                    ),
                    "{frame:?}, {last}, {proofs:?}: {read:?}"
                );
            }
        }
    }
}

/// What `then` makes of `text` read as STEP.
fn read<T>(text: &str, proofs: Proofs, then: impl FnOnce(Import, &mut Cx<'_>) -> T) -> T {
    let exchange = scx_p21::parse(text).unwrap().exchange;
    let settings = Settings::new().with_proofs(proofs);
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
    then(report, &mut cx)
}

/// `text` is read as the whole ball, with both faces.
fn whole(text: &str, proofs: Proofs, what: &str) {
    read(text, proofs, |read, cx| is_whole(&read, cx, what));
}

fn is_whole(read: &Import, cx: &mut Cx<'_>, what: &str) {
    assert!(read.unbuilt.is_empty(), "{what}: {:?}", read.unbuilt);
    let [built] = &read.built[..] else {
        panic!("{what}: {} bodies", read.built.len());
    };
    assert_eq!(built.kind, SolidOrSheet::Solid, "{what}");
    assert_eq!(built.body.faces().len(), 2, "{what}");
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let mut budget = cx.budget();
    let v = volume(&built.body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
    let a = area(&built.body, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
    for (got, whole) in [
        (v.value, 4.0 / 3.0 * PI * R * R * R),
        (a.value, 4.0 * PI * R * R),
    ] {
        assert!((got / whole - 1.0).abs() < 1e-9, "{what}: {got} of {whole}");
    }
    let found = check(&built.body, cx, Scope::Full).unwrap();
    assert!(
        matches!(
            &found.list[..],
            [Finding::CurveShape {
                test: ShapeTest::Kink,
                ..
            }]
        ),
        "{what}: {found:?}"
    );
}
