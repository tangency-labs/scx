// Written for solidcorex. Apache-2.0.
//! A round whose rail runs past its end face, that face the wall of an opening cut through the
//! part (row PF6211, Brett's case-lab report on `disc_rim_overflow`): the round on the part
//! before the opening was cut, the opening then cut through it. The pin refuses it
//! (`TooLarge`, docs/12 `round-over-opening-refused`).
//!
//! The part: a disc of radius 80 and thickness 40 (z 0 to 40) with a through bite, a vertical
//! cylinder of radius 20 about the rim point at -30 degrees. The top rim is rounded 26: its rail
//! on the top lies at radius 54, inside the bite's reach (radius 60), so it runs past the
//! bite's wall all round, while its rail on the side (z 14) is cut by the wall: the round
//! passes over the end face. The bite is vertical, so the round and the bite commute: the
//! expected body is the rounded disc less the bite.
//!
//! Expected volume, by hand: the rounded disc (Pappus: pi R^2 h less 2 pi (R - d) A, the
//! corner's section A = r^2 (1 - pi/4) at d = r (5/6 - pi/4) / (1 - pi/4) in from the rim) less
//! the bite's share of it, the integral over the radius rho from R - b to R of
//! 2 acos((rho^2 + R^2 - b^2) / (2 rho R)) height(rho) rho, height(rho) = h - r +
//! sqrt(r^2 - (rho - R + r)^2) on the round (rho > R - r), by tanh-sinh quadrature to 1e-13:
//! 736620.798234555 - 18657.943844005 = 717962.854390550. The same formula gives the pin's
//! 152528.810671117 for the lab's `small_round` point (R 50, h 20, b 10 at -8.34, r 5).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendOptions, EdgeOverflow, MadeBlend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_planar::{Segment, Sense};
use scx_surface::Surface;

use scx_blend::BlendAsk;
use scx_brep::EdgeId;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{SEAM_ANGLE, block, common, cut, cylinder, edge_at, extrude_xy, sound, union, vol};

/// `f` under a fresh operation context running `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The disc of radius `big` and thickness `h` as the lab case makes it (a tall cylinder cut
/// by a box, so the top rim is the one edge between them).
fn disc(big: f64, h: f64) -> Brep {
    let cyl = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, 2.0 * h);
    let top = block(
        [-2.0 * big, -2.0 * big, -1.0],
        [4.0 * big, 4.0 * big, h + 1.0],
    );
    common(&cyl, &top)
}

/// The through bite of radius `b` about the rim point at `at` degrees.
fn bite(big: f64, h: f64, b: f64, at: f64) -> Brep {
    let a = at.to_radians();
    cylinder(
        [big * fmath::cos(a), big * fmath::sin(a), -1.0],
        [0.0, 0.0, 1.0],
        b,
        h + 2.0,
    )
}

/// The top rim of `body` (radius `big` at height `h`) rounded `r` under `proofs`, read at the
/// rim's point opposite the bite.
fn round_rim(body: &Brep, big: f64, h: f64, at: f64, r: f64, proofs: Proofs) -> Brep {
    blend_rim(body, big, h, at, round_ask, r, proofs)
}

/// The top rim of `body` blended by `ask` of size `r` under `proofs`, as [`round_rim`].
fn blend_rim(
    body: &Brep,
    big: f64,
    h: f64,
    at: f64,
    ask: fn(Vec<EdgeId>, f64) -> BlendAsk,
    r: f64,
    proofs: Proofs,
) -> Brep {
    let a = (at + 180.0).to_radians();
    let e = edge_at(body, [big * fmath::cos(a), big * fmath::sin(a), h]);
    with_proofs(proofs, |cx| {
        scx_blend::blend_with(body, &[ask(vec![e], r)], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
    .done
    .body
}

/// Brett's case-lab point (report afaaeefa): R 80, h 40, bite 20 at -30, round 26. Both modes
/// build the rounded disc less the bite: sound, the volume of the hand derivation and of scx's
/// own commuted construction, and five faces (top, bottom, side, the round, the bite's wall).
/// Nine edges: the round's rail on the top a whole circle, its rail on the side parted at the
/// round's seam (the disc's), that seam, the round's arch over the bite, the wall's two
/// verticals, the bottom's two arcs; six vertices: the two rails' at the seam and the wall's
/// four corners.
#[test]
fn a_round_passing_over_a_bite_is_the_rounded_disc_less_the_bite() {
    let (big, h, b, at, r) = (80.0, 40.0, 20.0, -30.0, 26.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let rounded = round_rim(&disc(big, h), big, h, at, r, Proofs::Prove);
    let commuted = vol(&cut(&rounded, &bite(big, h, b, at)));
    assert!((commuted - 717_962.854_390_550).abs() < 1e-5, "{commuted}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = round_rim(&body, big, h, at, r, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 717_962.854_390_550).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(done.faces().len(), 5, "{proofs:?}");
        assert_eq!(done.edges().count(), 9, "{proofs:?}");
        assert_eq!(done.vertices().count(), 6, "{proofs:?}");
    }
}

/// The same family across the lab's ranges: the round between the bite's reach and the wall's
/// height, on smaller and larger bites and elsewhere on the rim. Each is the rounded disc less
/// the bite (scx's commuted construction), sound.
#[test]
fn rounds_passing_over_bites_across_the_family() {
    for (big, h, b, at, r) in [
        (80.0, 40.0, 20.0, 90.0, 22.0),
        (80.0, 40.0, 12.0, -30.0, 30.0),
        (50.0, 20.0, 10.0, -8.34, 15.0),
    ] {
        // the rail on the top lies within the bite's reach: it runs past the wall
        assert!(big - r < big - b);
        let body = cut(&disc(big, h), &bite(big, h, b, at));
        let done = round_rim(&body, big, h, at, r, Proofs::Sample);
        sound(&format!("{big} {h} {b} {at} {r}"), &done);
        let rounded = round_rim(&disc(big, h), big, h, at, r, Proofs::Prove);
        let expected = vol(&cut(&rounded, &bite(big, h, b, at)));
        let v = vol(&done);
        assert!(
            (v - expected).abs() < 1e-6 * expected,
            "{big} {h} {b} {at} {r}: {v} vs {expected}"
        );
    }
}

/// An equal chamfer of the same size passes over the bite the same way (the pin refuses it
/// `TooLarge` too): the chamfered disc less the bite, in both modes.
#[test]
fn a_chamfer_passing_over_a_bite_is_the_chamfered_disc_less_the_bite() {
    let (big, h, b, at, d) = (80.0, 40.0, 20.0, -30.0, 26.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let chamfered = blend_rim(&disc(big, h), big, h, at, chamfer_ask, d, Proofs::Prove);
    let expected = vol(&cut(&chamfered, &bite(big, h, b, at)));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blend_rim(&body, big, h, at, chamfer_ask, d, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!(
            (v - expected).abs() < 1e-6 * expected,
            "{proofs:?}: {v} vs {expected}"
        );
        assert_eq!(done.faces().len(), 5, "{proofs:?}");
    }
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().count(), b.vertices().count()]
}

/// A round of the bite's own radius (row PF8629, the lab's `disc_rim_overflow` at r = b = 2): its
/// rail on the top, the circle of radius `R - r`, touches the bite's circle from outside in one
/// point, so the top is the whole disc inside that rail and the bite's wall comes up to it there
/// alone. Five faces; the rail closed at that point, the round's rail on the side, the bite's two
/// cuts into the round, its two verticals and the bottom's two arcs; the point and the bite's four
/// corners. The volumes are the module's integral: the pin's are the same.
#[test]
fn a_round_of_the_bites_own_radius_touches_it() {
    for (h, b, at, expected) in [
        (5.0, 2.0, 90.0, 38_974.752_566_831),
        (10.0, 2.0, -8.34, 78_213.511_487_502),
        (20.0, 0.5, 30.0, 157_055.029_332_514),
        (20.0, 16.0, 17.0, 135_184.391_209_008),
    ] {
        let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("h {h} b {b} at {at} {proofs:?}");
            let done = round_rim(&body, 50.0, h, at, b, proofs);
            sound(&case, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-5, "{case}: {v}");
            assert_eq!(counts(&done), [5, 8, 5], "{case}");
        }
    }
}

/// Two such bites a quarter turn apart, both arcs of the rim rounded: the rail is parted at the
/// two touches, so the round is two faces, each from one bite to the other, which meet the top
/// and each other at those points. Volume: the rounded disc less twice the bite's share.
#[test]
fn a_round_touches_two_bites_of_its_own_radius() {
    let (big, h, b, at) = (50.0, 10.0, 2.0, 17.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    let body = cut(&body, &bite(big, h, b, at + 90.0));
    let rim = [45.0_f64, 225.0].map(|x| (at + x).to_radians());
    let rim = rim.map(|a| edge_at(&body, [big * fmath::cos(a), big * fmath::sin(a), h]));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(rim.to_vec(), b)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        .done
        .body;
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 78_154.473_772_143).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(counts(&done), [8, 16, 10], "{proofs:?}");
    }
}

/// The same touch under a chamfer as deep as the bite (its foot on the top the same circle).
#[test]
fn a_chamfer_as_deep_as_the_bite_touches_it() {
    let (h, b, at) = (10.0, 2.0, -8.34);
    let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blend_rim(&body, 50.0, h, at, chamfer_ask, b, proofs);
        sound(&format!("{proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 77_864.766_306_816).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(counts(&done), [5, 8, 5], "{proofs:?}");
    }
}

/// A round a hair smaller than the bite (row PF8629): its rail crosses the bite's edge twice,
/// 3.9e-3 apart, and ends at the crossing it comes to first from either side, not at the touch
/// between. A hair larger it passes the bite. Each is the rounded disc less the bite.
#[test]
fn a_round_a_hair_off_the_bites_radius_keeps_its_first_crossings() {
    let (big, h, b, at) = (50.0, 10.0, 2.0, 0.0);
    let body = cut(&disc(big, h), &bite(big, h, b, at));
    for r in [1.999_98, 1.999_999, 2.000_001, 2.000_02] {
        let whole = with_proofs(Proofs::Sample, |cx| {
            let body = disc(big, h);
            let e = edge_at(&body, [-big, 0.0, h]);
            let asks = [round_ask(vec![e], r)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        let expected = vol(&cut(&whole, &bite(big, h, b, at)));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("r {r} {proofs:?}");
            let done = round_rim(&body, big, h, at, r, proofs);
            sound(&case, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-6, "{case}: {v} {expected}");
            if r < b {
                assert_eq!(counts(&done), [5, 9, 6], "{case}");
                // the crossings of the circles of 50 - r and 2, their centres 50 apart, either
                // side of the touch: each end on both circles (they cross at 1e-3 of a radian
                // or less a side, so that places it along them a thousand times less sharply)
                let rho = big - r;
                let x = (rho * rho - b * b + big * big) / (2.0 * big);
                let y = (rho * rho - x * x).sqrt();
                let ends: Vec<_> = done
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| (p.z - h).abs() < 1e-9)
                    .collect();
                assert_eq!(ends.len(), 2, "{case}: {ends:?}");
                assert!(ends[0].y * ends[1].y < 0.0, "{case}: {ends:?}");
                for p in &ends {
                    assert!((fmath::hypot(p.x, p.y) - rho).abs() < 1e-7, "{case}: {p:?}");
                    assert!(
                        (fmath::hypot(p.x - big, p.y) - b).abs() < 1e-7,
                        "{case}: {p:?}"
                    );
                    assert!((p.y.abs() - y).abs() < 0.05 * y, "{case}: {p:?} {y}");
                }
            }
        }
    }
}

/// A round a hair larger than the wall is high (row PF8630, r 20.007812 on 20): the ball rolled
/// past the wall passes the bottom's rim by 1.5e-6, less than the resolution, and each law still
/// makes its own round. Kept, the arc is tangent to the top and through the rim, its centre
/// `sqrt(r^2 - (r - h)^2)` in from it; rolled past, `r` in from it, tangent to the wall
/// continued. Volumes by the module's integral with either centre, 7.6e-3 and 8.7e-3 apart.
#[test]
fn a_round_a_hair_past_the_wall_follows_the_law_asked() {
    let (h, at, r) = (20.0, 90.0, 20.007_812);
    for (b, kept, rolled) in [
        (20.0, 124_163.006_677_712, 124_162.999_032_859),
        (2.0, 132_469.768_875_883, 132_469.760_163_086),
    ] {
        let body = cut(&disc(50.0, h), &bite(50.0, h, b, at));
        for (overflow, expected) in [
            (EdgeOverflow::KeepEdges, kept),
            (EdgeOverflow::RollPast, rolled),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("b {b} {overflow:?} {proofs:?}");
                let e = edge_at(&body, [0.0, -50.0, h]);
                let opts = BlendOptions {
                    edge_overflow: overflow,
                    ..BlendOptions::default()
                };
                let out = with_proofs(proofs, |cx| {
                    scx_blend::blend_with(&body, &[round_ask(vec![e], r)], &opts, cx)
                })
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!(!out.made.is_empty(), "{case}");
                for m in &out.made {
                    let past = matches!(m.blend(), MadeBlend::Rolled(_));
                    assert_eq!(past, overflow == EdgeOverflow::RollPast, "{case}");
                }
                let past = |w: &Warning| matches!(w.kind, WarningKind::PickNotHonoured { .. });
                assert!(!out.done.report.warnings.iter().any(past), "{case}");
                let done = out.done.body;
                sound(&case, &done);
                let v = vol(&done);
                assert!((v - expected).abs() < 1e-5, "{case}: {v}");
                assert_eq!(counts(&done), [4, 6, 4], "{case}");
            }
        }
    }
}

/// The top-rim edges of `body`: those between a level face at `h` and the disc's wall.
fn rim_edges(body: &Brep, big: f64, h: f64) -> Vec<EdgeId> {
    let on = |f: scx_brep::FaceId| body.face(f).unwrap().surface().clone();
    body.edges()
        .filter(|e| {
            let faces: Vec<Surface> = e.fins().map(|f| on(f.face)).collect();
            faces
                .iter()
                .any(|s| matches!(s, Surface::Plane(p) if (p.frame().origin().z - h).abs() < 1e-6))
                && faces.iter().any(
                    |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - big).abs() < 1e-6),
                )
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Two bites of radius 10 in the lab's disc (R 50, h 20), `turn` degrees apart, every edge of
/// the top rim blended wider than the bites are deep: the blended disc less both bites, whether
/// the bites overlap out past the rim (row PF8692: each one's wall was read as a lid over the
/// other, and the round of 12 at 22.9 degrees took 25.49 too little), cross inside it with a
/// sliver of the disc left between them, a body of its own (23 degrees, row PF8693), or stand
/// apart. The pin refuses all three (`TooLarge`).
///
/// Expected volumes by hand: the blended disc (its section turned) less twice the half of the
/// bites' union on one side of the plane between them, the height under the blend integrated
/// in polar coordinates about that bite's centre, split where the outline or the blend's rail
/// turns, by tanh-sinh quadrature.
#[test]
fn a_blend_over_two_bites_is_the_blended_disc_less_both() {
    let (big, h, b) = (50.0, 20.0, 10.0);
    // the faces: top, bottom, wall, the two bites and the blend; the sliver's bottom, wall,
    // bites and blend; with the bites apart, the wall in two
    let cases = [
        (10.0, "round", 12.0, 144_164.517_026, 6),
        (20.0, "round", 14.0, 140_286.216_119, 6),
        (22.9, "round", 10.5, 144_861.105_865, 6),
        (22.9, "round", 12.0, 142_999.855_109, 6),
        (22.9, "chamfer", 12.0, 132_612.031_288, 6),
        (23.0, "round", 12.0, 142_997.729_258, 11),
        (23.0, "round", 14.0, 140_146.318_950, 11),
        (23.0, "chamfer", 12.0, 132_610.506_334, 11),
        (40.0, "round", 12.0, 142_996.877_789, 7),
    ];
    for (turn, kind, size, expected, faces) in cases {
        let body = cut(
            &cut(&disc(big, h), &bite(big, h, b, -85.0)),
            &bite(big, h, b, -85.0 + turn),
        );
        let ask = if kind == "round" {
            round_ask
        } else {
            chamfer_ask
        };
        let rims = rim_edges(&body, big, h);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{turn} {kind} {size} {proofs:?}");
            let done = with_proofs(proofs, |cx| {
                scx_blend::blend_with(
                    &body,
                    &[ask(rims.clone(), size)],
                    &BlendOptions::default(),
                    cx,
                )
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
            sound(&what, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-5, "{what}: {v} vs {expected}");
            assert_eq!(done.faces().len(), faces, "{what}");
        }
    }
}

/// The ridge between two overlapping bites (22.9 degrees) on both sides of the bites' radius
/// (Brett, D158): sharp up to it, the radius itself included, as the pin builds it; blended
/// above it. The volume steps there by the ridge's share, 9.88 for the round and 57.30 for the
/// chamfer. With the sliver (23 degrees) the radius itself takes the sliver's top whole (row
/// PF8550) and leaves the neck behind it, 48.202 from the axis and in, sharp likewise.
///
/// Expected volumes by the quadrature of [`a_blend_over_two_bites_is_the_blended_disc_less_both`],
/// up to the radius with the ridge's share left on.
#[test]
fn the_ridge_between_two_bites_stays_sharp_up_to_their_radius() {
    type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;
    let (body, apart) = (two_bites(0.0, 22.9), two_bites(0.0, 23.0));
    let cases: [(Ask, f64, f64); 6] = [
        (round_ask, 9.99, 145_449.285_306_69),
        (round_ask, 10.0, 145_438.261_591_62),
        (round_ask, 10.0001, 145_428.270_152_91),
        (chamfer_ask, 9.99, 138_242.284_421_55),
        (chamfer_ask, 10.0, 138_217.324_458_90),
        (chamfer_ask, 10.0001, 138_159.769_290_56),
    ];
    for (i, (ask, size, expected)) in cases.into_iter().enumerate() {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let run = |b: &Brep| {
                with_proofs(proofs, |cx| {
                    let asks = [ask(rim_edges(b, 50.0, 20.0), size)];
                    scx_blend::blend_with(b, &asks, &BlendOptions::default(), cx)
                })
            };
            let what = format!("case {i}, {size} {proofs:?}");
            let done = run(&body).unwrap().done.body;
            sound(&what, &done);
            let v = vol(&done);
            assert!((v - expected).abs() < 1e-5, "{what}: {v} vs {expected}");
            if size == 10.0 {
                let done = run(&apart).unwrap().done.body;
                sound(&what, &done);
                let truth = if i == 1 {
                    145_436.638_334
                } else {
                    138_217.980_712
                };
                let v = vol(&done);
                assert!((v - truth).abs() < 1e-5, "{what}: {v} vs {truth}");
            }
        }
    }
}

/// The disc of the lab (R 50, h 20) less two bites of radius 10, `turn` degrees apart, moved
/// `x` along x.
fn two_bites(x: f64, turn: f64) -> Brep {
    let (big, h, b) = (50.0, 20.0, 10.0);
    let up = |x: f64, y: f64, r: f64, z: f64, h: f64| cylinder([x, y, z], [0.0, 0.0, 1.0], r, h);
    let tall = up(x, 0.0, big, 0.0, 2.0 * h);
    let disc = common(
        &tall,
        &block([x - 100.0, -100.0, -1.0], [200.0, 200.0, 21.0]),
    );
    [-85.0_f64, -85.0 + turn].iter().fold(disc, |d, at| {
        let a = at.to_radians();
        let (px, py) = (x + big * fmath::cos(a), big * fmath::sin(a));
        cut(&d, &up(px, py, b, -1.0, h + 2.0))
    })
}

/// How long edge `e` of `body` is across, end to end.
fn span(body: &Brep, e: EdgeId) -> f64 {
    let [a, b] = body
        .edge(e)
        .unwrap()
        .ends()
        .map(|v| body.vertex(v).unwrap().point());
    a.distance(b)
}

/// A sliver whose blend is off its top, 200 away from the rim that passes over two bites and
/// cut by bites of its own (row PF8693, t2's review 1279C): nothing ties it to that rim, so it
/// is blended for itself, its top gone (row PF8550), in one ask and in two, either order, sizes
/// alike or not. The rim alone is the blended disc less its bites, the sliver beside it
/// untouched (0.0932880).
#[test]
fn a_sliver_elsewhere_is_blended_for_itself() {
    let main = two_bites(0.0, 22.9);
    let a = (-73.5_f64).to_radians();
    let round_it = [200.0 + 50.0 * fmath::cos(a), 50.0 * fmath::sin(a), -1.0];
    let around = cylinder(round_it, [0.0, 0.0, 1.0], 1.9, 22.0);
    let far = common(&two_bites(200.0, 23.0), &around);
    // what a round of 12 and of 11 takes of the sliver (0.0760493 before): the height under it
    // over what the bites leave of each radius, by quadrature. The rest of `far` is the tip of the
    // neck behind the sliver, no part of the rim: it stays
    let blended = [0.041_144_782, 0.037_533_969].map(|took| vol(&far) - took);
    let body = union(&main, &far);
    let (away, near): (Vec<EdgeId>, Vec<EdgeId>) = rim_edges(&body, 50.0, 20.0)
        .into_iter()
        .partition(|&e| span(&body, e) < 2.0);
    assert_eq!((away.len(), near.len()), (1, 1));
    let both: Vec<EdgeId> = near.iter().chain(&away).copied().collect();
    let ask = |e: &Vec<EdgeId>, r: f64| round_ask(e.clone(), r);
    let mut wrong = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let run = |asks: &[BlendAsk]| {
            with_proofs(proofs, |cx| {
                scx_blend::blend_with(&body, asks, &BlendOptions::default(), cx)
            })
        };
        let alone = run(&[ask(&near, 12.0)]).unwrap().done.body;
        let expected = 142_999.855_109 + vol(&far);
        assert!((vol(&alone) - expected).abs() < 1e-5, "{}", vol(&alone));
        for (what, asks, sliver) in [
            ("one ask", vec![ask(&both, 12.0)], blended[0]),
            (
                "rim first",
                vec![ask(&near, 12.0), ask(&away, 12.0)],
                blended[0],
            ),
            (
                "sliver first",
                vec![ask(&away, 12.0), ask(&near, 12.0)],
                blended[0],
            ),
            (
                "rim 12, sliver 11",
                vec![ask(&near, 12.0), ask(&away, 11.0)],
                blended[1],
            ),
            (
                "sliver 11, rim 12",
                vec![ask(&away, 11.0), ask(&near, 12.0)],
                blended[1],
            ),
        ] {
            let expected = 142_999.855_109 + sliver;
            match run(&asks) {
                Ok(b) => {
                    let v = vol(&b.done.body);
                    if (v - expected).abs() > 1e-5 {
                        wrong.push(format!("{what} {proofs:?}: {v} vs {expected}"));
                    }
                    sound(what, &b.done.body);
                }
                Err(e) => wrong.push(format!("{what} {proofs:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The sliver between two bites (23 degrees), not picked with the rest of the rim: the blend
/// passing over both bites would take it as well, so it is refused naming both (row PF8589). Asked beside the
/// rest at another size it is refused too, in either order.
#[test]
fn a_sliver_not_picked_is_not_blended() {
    let body = two_bites(0.0, 23.0);
    let (sliver, rest): (Vec<EdgeId>, Vec<EdgeId>) = rim_edges(&body, 50.0, 20.0)
        .into_iter()
        .partition(|&e| span(&body, e) < 2.0);
    assert_eq!((sliver.len(), rest.len()), (1, 1));
    let ask = |e: &Vec<EdgeId>, r: f64| round_ask(e.clone(), r);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let refused = |asks: &[BlendAsk]| {
            with_proofs(proofs, |cx| {
                scx_blend::blend_with(&body, asks, &BlendOptions::default(), cx)
            })
            .err()
            .unwrap()
        };
        let e = refused(&[ask(&rest, 12.0)]);
        assert!(
            matches!(
                e,
                scx_blend::InsertError::RunsIntoUnpicked { edge, unpicked, .. }
                    if (edge, unpicked) == (rest[0], sliver[0])
            ),
            "{proofs:?}: {e:?}"
        );
        for asks in [
            [ask(&rest, 12.0), ask(&sliver, 11.0)],
            [ask(&sliver, 11.0), ask(&rest, 12.0)],
        ] {
            let e = refused(&asks);
            assert!(
                matches!(e, scx_blend::InsertError::Unrolled { .. }),
                "{proofs:?}: {e:?}"
            );
        }
    }
}

/// `body` with a vertex on its top rim (radius 50 at height 20) at `at` degrees: that edge in
/// two, between the same two faces, and nothing else changed.
fn rim_parted(body: &Brep, at: f64) -> Brep {
    let a = at.to_radians();
    let p = Point3::new(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), 20.0);
    let e = edge_at(body, [p.x, p.y, p.z]);
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        panic!("the rim is a curve");
    };
    // the parameter there: the circle's points run evenly
    let t = (0..=100_000)
        .map(|i| interval.evaluate(f64::from(i) / 100_000.0))
        .min_by(|s, t| {
            let d = |t: f64| curve.point(t).distance(p);
            d(*s).total_cmp(&d(*t))
        })
        .unwrap();
    let halves = with_proofs(Proofs::Prove, |cx| scx_local::split_edge(body, e, t, cx)).unwrap();
    let parted = halves.done.body;
    assert_eq!(parted.faces().len(), body.faces().len());
    assert_eq!(parted.edges().count(), body.edges().count() + 1);
    parted
}

/// The sliver between two bites with its rim in two edges, at a vertex that parts nothing else,
/// away from the seam of the disc's wall and on it (t2's review 1283X): neither edge reaches from
/// bite to bite. And with the seam through it, its rim whole. Picked whole with the rest it is blended as one edge is, 142997.729258 as in
/// [`a_blend_over_two_bites_is_the_blended_disc_less_both`]. With neither picked the blend of the
/// rest would take them, and is refused naming one of them (row PF8589); with one of them picked, that
/// one's own refusal stands: its blend is off the sliver's top.
#[test]
fn a_sliver_in_two_edges_is_blended_only_where_both_are_picked() {
    // the wall's seam through the sliver: a Boolean leaves no vertex where it meets the rim
    let seam = SEAM_ANGLE.to_degrees();
    let on_seam = [seam - 11.5, seam + 11.5]
        .iter()
        .fold(disc(50.0, 20.0), |d, &at| {
            cut(&d, &bite(50.0, 20.0, 10.0, at))
        });
    for (what, body, pieces) in [
        ("vertex", rim_parted(&two_bites(0.0, 23.0), -73.5), 2),
        ("vertex at the seam", rim_parted(&on_seam, seam), 2),
        ("seam", on_seam.clone(), 1),
    ] {
        let (sliver, rest): (Vec<EdgeId>, Vec<EdgeId>) = rim_edges(&body, 50.0, 20.0)
            .into_iter()
            .partition(|&e| span(&body, e) < 2.0);
        assert_eq!((sliver.len(), rest.len()), (pieces, 1), "{what}");
        let with = |more: &[EdgeId]| -> Vec<EdgeId> { rest.iter().chain(more).copied().collect() };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let run = |edges: Vec<EdgeId>| {
                with_proofs(proofs, |cx| {
                    let ask = round_ask(edges, 12.0);
                    scx_blend::blend_with(&body, &[ask], &BlendOptions::default(), cx)
                })
            };
            let whole = run(with(&sliver))
                .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"))
                .done
                .body;
            sound(what, &whole);
            let v = vol(&whole);
            assert!((v - 142_997.729_258).abs() < 1e-5, "{what} {proofs:?}: {v}");
            let e = run(with(&[])).map(|b| vol(&b.done.body));
            assert!(
                matches!(
                    e,
                    Err(scx_blend::InsertError::RunsIntoUnpicked { edge, unpicked, .. })
                        if edge == rest[0] && sliver.contains(&unpicked)
                ),
                "{what} {proofs:?}: {e:?}"
            );
            for half in sliver.iter().filter(|_| pieces > 1) {
                let e = run(with(&[*half])).map(|b| vol(&b.done.body));
                assert!(
                    matches!(e, Err(scx_blend::InsertError::Unrolled { .. })),
                    "{what} {half:?} {proofs:?}: {e:?}"
                );
            }
        }
    }
}

/// One bite, the rest of the rim in two edges at a vertex across from it: with both picked the
/// rounded disc less the bite, 145444.300370; with one, that half alone, ending square at the
/// vertex and at the bite's middle, so half of what both take (the part's volume before is
/// 154071.507123).
#[test]
fn a_rim_in_two_edges_past_a_bite_is_blended_as_far_as_it_is_picked() {
    let (big, h) = (50.0, 20.0);
    let body = rim_parted(&cut(&disc(big, h), &bite(big, h, 10.0, -85.0)), 95.0);
    let rims = rim_edges(&body, big, h);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let run = |edges: &[EdgeId]| {
            with_proofs(proofs, |cx| {
                let ask = round_ask(edges.to_vec(), 12.0);
                scx_blend::blend_with(&body, &[ask], &BlendOptions::default(), cx)
            })
            .map(|b| vol(&b.done.body))
        };
        let whole = run(&rims).unwrap();
        assert!(
            (whole - 145_444.300_370).abs() < 1e-5,
            "{proofs:?}: {whole}"
        );
        let half = f64::midpoint(vol(&body), 145_444.300_370);
        for &e in &rims {
            let one = run(&[e]).unwrap();
            assert!((one - half).abs() < 1e-5, "{proofs:?} {e:?}: {one}");
        }
    }
}

/// Two cutters of one bite that are not one cylinder at the body's resolution (1e-5), though
/// nearer than a search tells apart: axes 5e-5 and 1e-4 apart along the rim, and radii 4e-5
/// apart. Each wall is cut again where it was, so the volume is the blended disc less both (the
/// difference from one bite is 7.5e-3 and more). One cylinder cut in two halves is one opening.
#[test]
fn walls_a_hair_apart_are_cut_where_they_stand() {
    let (big, h, b, r) = (50.0, 20.0, 10.0, 12.0);
    let a = (-85.0_f64).to_radians();
    let at = |off: f64, b: f64| {
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let foot = [big * c - off * s, big * s + off * c, -1.0];
        cylinder(foot, [0.0, 0.0, 1.0], b, h + 2.0)
    };
    let whole = at(0.0, b);
    let half = |y: f64| block([0.0, y, -2.0], [200.0, 100.0, 30.0]);
    let east = cylinder([big, 0.0, -1.0], [0.0, 0.0, 1.0], b, h + 2.0);
    let one = 145_444.300_370;
    for (what, tools, moved) in [
        ("axes 5e-5", [whole.clone(), at(5e-5, b)], true),
        ("axes 1e-4", [whole.clone(), at(1e-4, b)], true),
        ("radii", [whole.clone(), at(5e-5, b + 4e-5)], true),
        (
            "halves",
            [common(&east, &half(0.0)), common(&east, &half(-100.0))],
            false,
        ),
    ] {
        let less = |d: &Brep| tools.iter().fold(d.clone(), |d, t| cut(&d, t));
        let body = less(&disc(big, h));
        let expected = vol(&less(&round_rim(
            &disc(big, h),
            big,
            h,
            0.0,
            r,
            Proofs::Prove,
        )));
        assert_eq!((expected - one).abs() > 1e-3, moved, "{what}: {expected}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let done = with_proofs(proofs, |cx| {
                let ask = round_ask(rim_edges(&body, big, h), r);
                scx_blend::blend_with(&body, &[ask], &BlendOptions::default(), cx)
            })
            .unwrap()
            .done
            .body;
            sound(&format!("{what} {proofs:?}"), &done);
            let v = vol(&done);
            assert!(
                (v - expected).abs() < 1e-5,
                "{what} {proofs:?}: {v} vs {expected}"
            );
        }
    }
}

/// A block 40 x 30 x 4, its corners rounded by 10 but for the one at (0, 0), and a bore of 0.4 up
/// through its side at x 0 that cuts the bottom edge of that side and the top one in two. Both
/// pieces of the bottom edge are blended, which fills the bore for the blend, and with them the top
/// edge at y 0 (row `PF7443`). That edge meets the bored top edge square at (0, 0), and leads to it
/// round the rest of the top too, by a tangent way outside the bore: the bored edge was taken along
/// on the filled part, and the call refused for its pieces, which nobody picked. The blends do not
/// meet, so together they take what each takes alone, and the bored top edge stays as it was.
#[test]
fn an_edge_that_meets_the_pick_square_at_a_filled_bore_is_not_taken_along() {
    let p = scx_num::vector2d::Point2::new;
    let line = |a, b| Segment::line(a, b);
    let arc = |c, a, b| Segment::arc(c, a, b, Sense::Forward);
    let outline = vec![
        line(p(0.0, 0.0), p(30.0, 0.0)),
        arc(p(30.0, 10.0), p(30.0, 0.0), p(40.0, 10.0)),
        line(p(40.0, 10.0), p(40.0, 20.0)),
        arc(p(30.0, 20.0), p(40.0, 20.0), p(30.0, 30.0)),
        line(p(30.0, 30.0), p(10.0, 30.0)),
        arc(p(10.0, 20.0), p(10.0, 30.0), p(0.0, 20.0)),
        line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let block = extrude_xy(outline, Vec::new(), 0.0, 4.0);
    let bore = cylinder([0.0, 10.0, -1.0], [0.0, 0.0, 1.0], 0.4, 6.0);
    let body = cut(&block, &bore);
    let [near, far, top] =
        [[0.0, 4.0, 0.0], [0.0, 18.0, 0.0], [15.0, 0.0, 4.0]].map(|q| edge_at(&body, q));
    let beside = [[0.0, 5.0, 4.0], [0.0, 15.0, 4.0]];
    for ask in [round_ask, chamfer_ask] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let taken = |edges: Vec<EdgeId>| {
                let what = format!("{edges:?} {proofs:?}");
                let done = with_proofs(proofs, |cx| {
                    let asks = [ask(edges, 1.0)];
                    scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
                })
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
                sound(&what, &done);
                for q in beside {
                    edge_at(&done, q);
                }
                vol(&body) - vol(&done)
            };
            let apart = taken(vec![near, far]) + taken(vec![top]);
            for edges in [vec![near, far, top], vec![top, far, near]] {
                let together = taken(edges);
                assert!((together - apart).abs() < 1e-6, "{together} for {apart}");
            }
        }
    }
}

/// A solid far off does not change the round over a bite: how near two places are one is read off
/// the bite, not off the whole body. Read off that, a bite of 0.6 beside a solid 1 km off was
/// refused: its two rims were taken for one.
#[test]
fn a_solid_far_off_does_not_change_the_round_over_a_bite() {
    for (big, h, b, at, r) in [
        (80.0, 40.0, 20.0, -30.0, 26.0),
        (80.0, 5.0, 0.6, -30.0, 0.9),
    ] {
        let bitten = cut(&disc(big, h), &bite(big, h, b, at));
        let whole = round_rim(&disc(big, h), big, h, at, r, Proofs::Prove);
        let truth = vol(&cut(&whole, &bite(big, h, b, at)));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for far in [200.0, 1_500_000.0, 6_000_000.0] {
                let body = union(&bitten, &block([far, 0.0, 0.0], [1.0; 3]));
                let done = round_rim(&body, big, h, at, r, proofs);
                sound(&format!("{far} {proofs:?}"), &done);
                let v = vol(&done) - 1.0;
                assert!((v - truth).abs() < 1e-3, "{far} {proofs:?}: {v} vs {truth}");
            }
        }
    }
}
