// Written for solidcorex. Apache-2.0.
//! Pin #24782, row `PF897`: a single open round beside a cylinder whose seam its End
//! reaches, built with the seam turned out of the way first.
//!
//! A 60 x 60 x 10 plate, top `z = 0`, carries a boss of radius 6 on the axis through the
//! origin along `a = (sin 40, 0, cos 40)`, from `p.a = -2` to `p.a = 23`; its bottom cap
//! overhangs the plate on the `-x` side. The boss's root edge is rounded 1.5. The round
//! ends flush with the cap's plane, its wall rail at 128.96 degrees either side of the
//! frame's `x` (`(cos 40, 0, -sin 40)`), past the root's ends at 113.4 degrees. With the
//! wall's seam at 125 degrees (between the two), the seam's vertex splits the cap's rim
//! where the rail ends, and the cut used to refuse (`PastFace`). The pin turns such a seam
//! into the widest gap the round's edge leaves before the round and puts it back after;
//! scx turns it the same way and keeps it turned where the End took a piece of its rim.
//!
//! The volume is the corpus case `cov-junction-boss-tilt-40-root-round`'s closed form
//! (worked out with no kernel output, its method in the case file): 38598.7184688199.
//! The pin builds the case to it, with 10 faces, 21 edges and 14 vertices.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;
use scx_testkit::relations::{self as rel, Outcome};

/// The closed form (module docs).
const WANT: f64 = 38_598.718_468_819_9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The boss's axis direction.
fn axis() -> Vec3 {
    let (s, c) = fmath::sincosd(40.0);
    Vec3::new(s, 0.0, c)
}

/// The boss's frame `x` at angle 0, and `y`.
fn across() -> (Vec3, Vec3) {
    let (s, c) = fmath::sincosd(40.0);
    (Vec3::new(c, 0.0, -s), Vec3::new(0.0, 1.0, 0.0))
}

/// The plate with the boss, its wall's seam at `seam` degrees about the axis.
fn part(seam: f64) -> Brep {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let a = axis();
    let (x0, y0) = across();
    let (s, c) = fmath::sincosd(seam);
    let frame = Frame::new(Point3::ORIGIN + a * -2.0, a, x0 * c + y0 * s).unwrap();
    let boss = made::cylinder(&frame, mm(6.0), mm(25.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The root edge: the one on the boss's wall with every point on the plate's top.
fn root(b: &Brep) -> EdgeId {
    let a = axis();
    let on: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let v = p - Point3::ORIGIN;
                let off = v - a * v.dot(a);
                p.z.abs() < 1e-9 && (off.length() - 6.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [edge] = on[..] else {
        panic!("one root edge, not {on:?}")
    };
    edge
}

fn rounded(b: &Brep, edge: EdgeId, r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The wall's seam's vertex on the cap's plane: its angle about the axis, degrees.
fn seam_foot(b: &Brep) -> f64 {
    let a = axis();
    let (x0, y0) = across();
    let mut feet = Vec::new();
    for e in b.edges() {
        let mut fins = e.fins();
        let (Some(f), Some(g)) = (fins.next(), fins.next()) else {
            continue;
        };
        if f.face != g.face {
            continue;
        }
        for v in e.ends() {
            let p = b.vertex(v).unwrap().point();
            let v = p - Point3::ORIGIN;
            if (v.dot(a) + 2.0).abs() < 1e-9 {
                let off = v - a * v.dot(a);
                feet.push(fmath::atan2(off.dot(y0), off.dot(x0)).to_degrees());
            }
        }
    }
    let [foot] = feet[..] else {
        panic!("one seam foot, not {feet:?}")
    };
    foot
}

#[test]
fn a_root_round_ends_flush_with_a_cap_whose_rim_the_seam_splits() {
    // the seam between the root's end and the rail's end (refused `PastFace` before), on
    // either side, and beside the root's end: turned an eighth of a turn into the gap the
    // root leaves, and kept there, as the End took a piece of its rim; in the gap's middle:
    // not turned. Each with where the seam's foot ends up, degrees.
    for (seam, foot) in [
        (125.0, 170.0),
        (-125.0, -170.0),
        (115.0, 160.0),
        (180.0, 180.0),
    ] {
        let body = part(seam);
        let b = rounded(&body, root(&body), 1.5).unwrap_or_else(|e| panic!("{seam}: {e}"));
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{seam}: {report:?}");
        let got = vol(&b);
        assert!((got - WANT).abs() <= 1e-9 * WANT, "{seam}: {got} vs {WANT}");
        assert_eq!(
            [b.faces().count(), b.edges().count(), b.vertices().count()],
            [10, 21, 14],
            "{seam}"
        );
        // where the seam's foot ends up: on the rim, where the turn put it
        let at = seam_foot(&b);
        let off = (at - foot).rem_euclid(360.0);
        assert!(
            off.min(360.0 - off) < 1e-9,
            "{seam}: the seam's foot at {at} degrees, not {foot}"
        );
    }
}

#[test]
fn the_round_is_the_same_on_the_part_placed_every_way() {
    let body = part(125.0);
    let edge = root(&body);
    for map in rel::maps() {
        let out = rel::equivariant(&body, &map, |b, m| rounded(b, edge, 1.5 * m.scale));
        assert!(matches!(out, Outcome::Holds), "{}: {out:?}", map.name);
    }
}

/// The number after `fits: ` (or `fits: Some(`) in a refusal's text.
fn fits_of(refusal: &str) -> Option<f64> {
    let at = refusal.find("fits: ")? + "fits: ".len();
    let rest = refusal[at..].trim_start_matches("Some(");
    let end = rest.find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))?;
    rest[..end].parse().ok()
}

/// Pin #24782, row `PF897`: a round the part refuses stays refused with the seam turned. The
/// pin runs the round on the body as it is, and only where that is refused places the seam
/// and rounds once in that chart, giving that refusal; scx turns first, so its refusal must be
/// the same. Radii past what the boss and plate leave (the boss's radius is 6): the pin, run
/// on the same part with the root rounded at each (its recorder, on the part with the seam at
/// 125 degrees), refuses all three as too large, naming the largest radius that fits as
/// 6.507705955322056 at r 8, 8.367404633726965 at r 12 and 19.63589651123333 at r 30. scx
/// refuses all three, typed, with the same part's seam put anywhere (turned at 125 and -125
/// degrees, left where it is at 180, in the gap's middle), and at r 8 names the pin's fit to
/// 1e-9; at r 12 it refuses at the corner where the round's End runs out where the pin names
/// a fit (row `PF2602`: the round, off the boss at the edge's middle, is traced from a quarter
/// in and leaves onto the cap's plane; before it refused `Unrolled`, off its face all across);
/// at r 30 it names a fit 0.01 above the pin's.
#[test]
fn a_round_too_large_for_the_boss_is_refused_with_the_seam_turned_or_not() {
    let pin = [(8.0, 6.507_705_955_322_056), (30.0, 19.635_896_511_233_33)];
    for seam in [125.0, -125.0, 115.0, 180.0] {
        let body = part(seam);
        let edge = root(&body);
        let mut refusals = Vec::new();
        for r in [8.0, 12.0, 30.0] {
            let got = rounded(&body, edge, r).expect_err(&format!("{seam}: r {r} built"));
            assert!(!got.contains("Defect"), "{seam}: r {r}: {got}");
            refusals.push((r, got));
        }
        let [(_, r8), (_, r12), (_, r30)] = &refusals[..] else {
            unreachable!()
        };
        assert!(r8.contains("OverflowsSideEdge"), "{seam}: {r8}");
        assert!(r12.contains("End(RunsOut)"), "{seam}: {r12}");
        assert!(r30.contains("BallFolds"), "{seam}: {r30}");
        let fit8 = fits_of(r8).unwrap();
        assert!(
            (fit8 - pin[0].1).abs() <= 1e-9,
            "{seam}: {fit8} vs {}",
            pin[0].1
        );
        let fit30 = fits_of(r30).unwrap();
        assert!(
            (fit30 - pin[1].1).abs() <= 0.011,
            "{seam}: {fit30} vs the pin's {}",
            pin[1].1
        );
    }
}

/// Two cylinders of radius 3 and length 10 along -x (ending at x = 0) and +z (from z = 0),
/// seams at `sa` and `sb` degrees about their axes from +y and +x, their union.
fn elbow(sa: f64, sb: f64) -> Brep {
    let doc = Document::default();
    let (s1, c1) = fmath::sincosd(sa);
    let (s2, c2) = fmath::sincosd(sb);
    let fa = Frame::new(
        Point3::new(-10.0, 0.0, 0.0),
        Vec3::X,
        Vec3::new(0.0, c1, s1),
    )
    .unwrap();
    let fb = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c2, s2, 0.0)).unwrap();
    let a = made::cylinder(&fa, mm(3.0), mm(10.0), &doc).unwrap().body;
    let b = made::cylinder(&fb, mm(3.0), mm(10.0), &doc).unwrap().body;
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edges whose two sides are different cylinder faces.
fn cylinder_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let [f, g] = faces.as_slice() else {
                return false;
            };
            f != g
                && [f, g].iter().all(|&&f| {
                    matches!(
                        b.face(f).unwrap().surface(),
                        scx_surface::Surface::Cylinder(_)
                    )
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Each seam's foot: the angle of an end of an edge with one face on both sides, about its
/// own cylinder's axis (`x` for the first, `z` for the second), degrees in `[0, 360)`.
fn seam_feet(b: &Brep) -> Vec<(char, f64)> {
    let mut out = Vec::new();
    for e in b.edges() {
        let mut fins = e.fins();
        let (Some(f), Some(g)) = (fins.next(), fins.next()) else {
            continue;
        };
        if f.face != g.face {
            continue;
        }
        let p = b.vertex(e.ends()[0]).unwrap().point();
        let (axis, angle) = if p.x < -1e-9 || (p.x.abs() < 1e-9 && p.z.abs() < 1e-9) {
            ('x', fmath::atan2(p.z, p.y).to_degrees())
        } else {
            ('z', fmath::atan2(p.y, p.x).to_degrees())
        };
        out.push((axis, angle.rem_euclid(360.0)));
    }
    out
}

/// Pin #24782, row `PF897`, the other half: two cylinders of one edge turned together. The
/// elbow is two cylinders of radius 3, one along -x ending at x = 0 and one along +z from
/// z = 0, their union. Their wall's one edge is the mitre's arc, from (0, -3, 0) over (-3, 0,
/// 3) to (0, 3, 0), concave. With both seams clear of the arc and its ends the round of 0.5
/// on it turns both seams into the gap the arc leaves on each wall, builds, and puts them
/// back where it can. The part's volume is two cylinders less the Steinmetz quarter,
/// `180 pi - 36` (the cylinders' common part is `16 r^3 / 3` = 144, a quarter of it lies in
/// both half-spaces); the round's volume does not depend on where the seams were, which is
/// the check of the turn: the same part with its seams elsewhere builds the same body to
/// 1e-9 of its volume. Every placement here keeps one arc (a seam meeting it splits it and
/// is another case). In the first and fourth both seams end up turned.
#[test]
fn two_cylinders_of_one_edge_are_turned_together_and_build_the_same_round() {
    let before = 180.0 * core::f64::consts::PI - 36.0;
    let mut volumes = Vec::new();
    for (sa, sb, turned) in [
        (200.0, 45.0, true),
        (250.0, 30.0, false),
        (270.0, 0.0, false),
        (300.0, 80.0, true),
        (230.0, 330.0, true),
    ] {
        let u = elbow(sa, sb);
        let v0 = vol(&u);
        assert!((v0 - before).abs() <= 1e-9 * before, "{sa},{sb}: {v0}");
        let [arc] = cylinder_edges(&u)[..] else {
            panic!("{sa},{sb}: one arc");
        };
        let b = rounded(&u, arc, 0.5).unwrap_or_else(|e| panic!("{sa},{sb}: {e}"));
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{sa},{sb}: {report:?}");
        assert_eq!(b.faces().count(), 7, "{sa},{sb}");
        volumes.push((sa, sb, vol(&b)));
        let feet = seam_feet(&b);
        let moved = |axis: char, was: f64| {
            feet.iter().any(|&(a, f)| {
                a == axis
                    && ((f - was).rem_euclid(360.0)).min(360.0 - (f - was).rem_euclid(360.0)) < 1e-6
            })
        };
        assert_eq!(
            !moved('x', sa) && !moved('z', sb),
            turned,
            "{sa},{sb}: seams at {feet:?}"
        );
    }
    let (_, _, first) = volumes[0];
    for (sa, sb, v) in volumes {
        assert!(
            (v - first).abs() <= 1e-9 * first,
            "{sa},{sb}: {v} vs {first}"
        );
    }
}

/// The pin's #20532 part (`blend_seam_band.rs`
/// `a_bore_rim_round_that_builds_beside_the_seam_keeps_the_bore`): a block 40 x 40 x 30 with a
/// bore of radius 10 along z about (20, 20), a keyway 3 wide and 3 deep running out from the
/// bore in the top face to a half circle of radius 1.5 at (20, 33), and a hole of radius 1.19
/// through the block at (20, 33.3), 0.01 from the keyway's end. The bore's seam at `seam`
/// degrees about its axis from +x.
fn keyway(seam: f64) -> Brep {
    let doc = Document::default();
    let block = |o: [f64; 3], s: [f64; 3]| {
        let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        made::block(&at, s.map(mm), &doc).unwrap().body
    };
    let rod = |o: [f64; 3], r: f64, h: f64, seam: f64| {
        let (s, c) = fmath::sincosd(seam);
        let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        made::cylinder(&at, mm(r), mm(h), &doc).unwrap().body
    };
    let sub = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let mut part = block([0.0; 3], [40.0, 40.0, 30.0]);
    part = sub(&part, &rod([20.0, 20.0, 0.0], 10.0, 30.0, seam));
    part = sub(&part, &block([18.5, 18.0, 27.0], [3.0, 15.0, 3.0]));
    part = sub(&part, &rod([20.0, 33.0, 27.0], 1.5, 3.0, 0.0));
    sub(&part, &rod([20.0, 33.3, 0.0], 1.19, 30.0, 0.0))
}

/// The edge with every point within 1e-9 of the bore's wall and the keyway's floor `z = 27`.
fn keyway_floor_edge(b: &Brep) -> EdgeId {
    let on: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                (p.z - 27.0).abs() < 1e-9
                    && (fmath::hypot(p.x - 20.0, p.y - 20.0) - 10.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [edge] = on[..] else {
        panic!("one keyway floor edge, not {on:?}")
    };
    edge
}

/// The angles about the bore's axis, degrees in `[0, 360)`, of the middles of the edges with
/// one face on both sides that lie on the bore's wall.
fn bore_seams(b: &Brep) -> Vec<f64> {
    let mut out = Vec::new();
    for e in b.edges() {
        let mut fins = e.fins();
        let (Some(f), Some(g)) = (fins.next(), fins.next()) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let p = curve.point(interval.min() + 0.5 * interval.length());
        if f.face == g.face && (fmath::hypot(p.x - 20.0, p.y - 20.0) - 10.0).abs() < 1e-9 {
            out.push(
                fmath::atan2(p.y - 20.0, p.x - 20.0)
                    .to_degrees()
                    .rem_euclid(360.0),
            );
        }
    }
    out
}

/// Pin #20532 (the reason the pin turns an open round's seam only after the round is refused
/// without the turn, `chain_seams::seam_turns_for_open_round` in solidcore-ops `pass`): the
/// keyway floor's edge on the bore ([`keyway`]), rounded 0.3, builds where the bore's seam
/// is, and the pin keeps that result: 0.05816 comes off the part (the pin's volumes before
/// and after, 38417.162663 and 38417.104504, to 1e-5, from its test) and the bore stays a
/// bore. scx decides the turn up front (`seam_pieces::off_open_round`), so the turned chart
/// must give the same body: the pin's volume to 1e-5, a sound solid, and the bore's seam
/// back where it was. The seam is placed at +x and at three other places round the bore clear
/// of the keyway: at 0, 45 and 180 degrees the round takes the turn (one face turned into the
/// gap's middle third, about 270 degrees, then put back); at 300 the seam already lies in the
/// gap's middle third and is not turned (`SeamRoom::Clear`), the body as it is.
#[test]
fn a_bore_rim_round_beside_the_seam_builds_the_pin_s_body() {
    for seam in [0.0, 45.0, 180.0, 300.0] {
        let part = keyway(seam);
        let before = vol(&part);
        assert!((before - 38_417.162_663).abs() < 1e-5, "{seam}: {before}");
        let b =
            rounded(&part, keyway_floor_edge(&part), 0.3).unwrap_or_else(|e| panic!("{seam}: {e}"));
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{seam}: {report:?}");
        let after = vol(&b);
        assert!((after - 38_417.104_504).abs() < 1e-5, "{seam}: {after}");
        let seams = bore_seams(&b);
        assert!(
            !seams.is_empty()
                && seams.iter().all(|&a| {
                    let off = (a - seam).rem_euclid(360.0);
                    off.min(360.0 - off) < 1e-9
                }),
            "{seam}: the bore's seams at {seams:?}"
        );
    }
}
