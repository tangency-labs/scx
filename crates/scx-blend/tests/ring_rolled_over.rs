// Written for solidcorex. Apache-2.0.
//! A second round of a full rim that outgrows the ring of an earlier round (row `PF11236`, issue
//! #2151): the ball leaves the ring's face at every place at once and rests on the plane beyond
//! it, so the ring is used up and the body is the one a direct blend gives.
//!
//! - The boss: a plate (radius 20, `z` -5 to 0), a boss of radius 4 on it, its foot rounded 4, and
//!   a wider boss of radius 5 joined, which meets the round's ring in a circle at
//!   `z = 4 - sqrt 7`. The ring ends at radius 8, so a round of 3 or more leaves it.
//! - The drum: radius 10, 20 high, its top rim rounded 4, turned down to radius 9: the same
//!   section on the outside.
//! - The ridge: two rounds of 4, one ending on the plate and one on the wall, meeting in a circle:
//!   a round of more than 3 leaves a ring on each side, and so does a chamfer of more than 2.43
//!   (row `PF11352`).
//!
//! The volumes are closed form, by Pappus: the section between the walls and the blend, times the
//! circle its centroid runs. A chamfer's distance is measured along the faces (research 88), so
//! on the plane it reaches what is left of it past the ring's arc.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, PI, TAU};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{cone, cylinder};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A cylinder about the axis from `z` up, its seam `turn` degrees round.
fn cyl(z: f64, turn: f64, r: f64, h: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    cylinder(&frame, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

/// The edge that passes `p`.
fn edge_through(b: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=720 {
            let t = interval.min() + interval.length() * f64::from(i) / 720.0;
            let d = (curve.point(t) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 5e-2, "{best:?}");
    best.1.unwrap()
}

fn blended(b: &Brep, e: EdgeId, size: Size, proofs: Proofs) -> Result<Brep, String> {
    blended_all(b, vec![e], size, proofs)
}

fn blended_all(b: &Brep, edges: Vec<EdgeId>, size: Size, proofs: Proofs) -> Result<Brep, String> {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .map(|x| x.done.body)
        .map_err(|e| format!("{e}: {e:?}"))
}

fn round(r: f64) -> Size {
    Size::Radius(mm(r))
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// A point `r` from the axis at height `z`, off every seam of these bodies.
fn aside(r: f64, z: f64) -> Point3 {
    let (s, c) = fmath::sin_cos(250.0_f64.to_radians());
    Point3::new(r * c, r * s, z)
}

/// The boss and its rim, the wider boss's seam `turn` degrees round from the ring's.
fn boss(turn: f64) -> (Brep, EdgeId) {
    let up = |r| cyl(0.0, 0.0, r, 20.0);
    let b = join(&cyl(-5.0, 0.0, 20.0, 5.0), &up(4.0), BooleanOp::Union);
    let e = edge_through(&b, Point3::new(-4.0, 0.0, 0.0));
    let b = blended(&b, e, round(4.0), Proofs::Prove).unwrap();
    let b = join(&b, &cyl(0.0, turn, 5.0, 20.0), BooleanOp::Union);
    let e = edge_through(&b, aside(5.0, 4.0 - 7.0_f64.sqrt()));
    (b, e)
}

/// The drum turned down and its rim.
fn drum(turn: f64) -> (Brep, EdgeId) {
    let b = cyl(0.0, 0.0, 10.0, 20.0);
    let e = edge_through(&b, Point3::new(-10.0, 0.0, 20.0));
    let b = blended(&b, e, round(4.0), Proofs::Prove).unwrap();
    let b = join(&b, &cyl(0.0, turn, 9.0, 20.0), BooleanOp::Intersect);
    let e = edge_through(&b, aside(9.0, 16.0 + 7.0_f64.sqrt()));
    (b, e)
}

/// The section a round of `r` fills in a right angle, and how far its centroid is from each wall.
fn round_section(r: f64) -> (f64, f64) {
    let area = (1.0 - FRAC_PI_4) * r * r;
    let first = 0.5 * r * r * r - FRAC_PI_4 * r * r * (r - 4.0 * r / (3.0 * PI));
    (area, first / area)
}

/// The section a chamfer of `d` along the faces fills, and its centroid's distance from the wall:
/// `d` up the wall from the rim, and past the ring's arc the rest of `d` on the plane.
fn chamfer_section(d: f64) -> (f64, f64) {
    let up = 4.0 - 7.0_f64.sqrt() + d;
    let out = 3.0 + d - 4.0 * fmath::asin(0.75);
    (0.5 * up * out, out / 3.0)
}

/// The boss's volume with `section` added, and the drum's with it taken off.
fn boss_volume((area, off): (f64, f64)) -> f64 {
    PI * (400.0 * 5.0 + 25.0 * 20.0) + TAU * area * (5.0 + off)
}

fn drum_volume((area, off): (f64, f64)) -> f64 {
    PI * 81.0 * 20.0 - TAU * area * (9.0 - off)
}

/// What `got` says wrong against `want`, one sound solid of `faces` faces.
fn wrong(what: &str, got: Result<Brep, String>, want: f64, faces: usize) -> Option<String> {
    let b = match got {
        Ok(b) => b,
        Err(e) => return Some(format!("{what}: refused: {e}")),
    };
    let class = with_cx(Proofs::Prove, |cx| {
        scx_check::check(&b, cx, Scope::Full).unwrap().class
    });
    if class != Class::Solid {
        return Some(format!("{what}: {class:?}"));
    }
    let v = volume(
        &b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    ((v - want).abs() > 1e-7 * want || b.faces().count() != faces)
        .then(|| format!("{what}: {v}, not {want}; {} faces", b.faces().count()))
}

fn none_wrong(wrong: &[String]) {
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_boss_round_wider_than_the_ring_lands_on_the_plate() {
    let mut bad = Vec::new();
    for turn in [0.0, 35.0, 90.0, 180.0] {
        let (b, e) = boss(turn);
        for r in [3.01, 3.2, 3.5, 6.0] {
            for proofs in MODES {
                let got = blended(&b, e, round(r), proofs);
                let what = format!("seam {turn} r {r} {proofs:?}");
                bad.extend(wrong(&what, got, boss_volume(round_section(r)), 6));
            }
        }
    }
    none_wrong(&bad);
}

#[test]
fn a_drums_round_wider_than_the_ring_lands_on_the_lid() {
    let mut bad = Vec::new();
    for turn in [0.0, 35.0, 180.0] {
        let (b, e) = drum(turn);
        for r in [3.01, 3.2, 3.5, 6.0] {
            for proofs in MODES {
                let got = blended(&b, e, round(r), proofs);
                let what = format!("seam {turn} r {r} {proofs:?}");
                // past 4.5 the round is a spindle's band, a face for each arc of its rim
                let faces = if r > 4.5 && turn != 0.0 { 5 } else { 4 };
                bad.extend(wrong(&what, got, drum_volume(round_section(r)), faces));
            }
        }
    }
    none_wrong(&bad);
}

#[test]
fn a_chamfer_past_the_ring_lands_on_the_plane() {
    let mut bad = Vec::new();
    for turn in [0.0, 90.0] {
        for proofs in MODES {
            let (b, e) = boss(turn);
            let got = blended(&b, e, chamfer(3.5), proofs);
            let want = boss_volume(chamfer_section(3.5));
            bad.extend(wrong(&format!("boss {turn} {proofs:?}"), got, want, 6));
            let (b, e) = drum(turn);
            let got = blended(&b, e, chamfer(3.5), proofs);
            let want = drum_volume(chamfer_section(3.5));
            bad.extend(wrong(&format!("drum {turn} {proofs:?}"), got, want, 4));
        }
    }
    none_wrong(&bad);
}

/// A drum (radius 10, `z` 2 to 22) with a conical pocket from below whose flat ceiling at `z = 15`
/// has its rim rounded 4, and a post of 1.5 from `z = 10`: the ring is a band of a spindle torus,
/// and beyond it is the cone, reached at 1.1115.
fn pocket() -> (Brep, EdgeId) {
    let doc = Document::default();
    let b = cyl(2.0, 0.0, 10.0, 20.0);
    let c = cone(&Frame::WORLD, [mm(10.0), mm(2.5)], mm(15.0), &doc);
    let b = join(&b, &c.unwrap().body, BooleanOp::Subtract);
    let e = edge_through(&b, aside(2.5, 15.0));
    let b = blended(&b, e, round(4.0), Proofs::Prove).unwrap();
    let b = join(&b, &cyl(10.0, 0.0, 1.5, 10.0), BooleanOp::Union);
    let e = edge_through(&b, aside(1.5, 14.719_249_350_339_055));
    (b, e)
}

/// The volumes are the reporter's integrals, each to 2e-6: the pocket with a plain pointed cone.
#[test]
fn a_posts_round_wider_than_the_ring_lands_on_the_cone() {
    let mut bad = Vec::new();
    let (b, e) = pocket();
    for (r, want, faces) in [
        (1.11, 4_859.964_129, 8),
        (1.112, 4_860.157_549, 7),
        (1.3, 4_880.593_600, 7),
        (1.6, 4_922.957_386, 7),
    ] {
        for proofs in MODES {
            let got = blended(&b, e, round(r), proofs);
            bad.extend(wrong(&format!("r {r} {proofs:?}"), got, want, faces));
        }
    }
    none_wrong(&bad);
}

/// Where the two rings of [`ridge`] meet: as far out from the wall as up from the plate.
fn ridge_at() -> f64 {
    0.25 * (14.0 - 124.0_f64.sqrt())
}

/// The boss of 4 with its foot rounded 4, and a boss of 5 on a plate 1 lower with its foot rounded
/// 4 as well, its seam `turn` degrees round. The first round ends on the plate at radius 8, the
/// second on the wall at `z = 3`, and they meet in a circle, the rim: a ball of more than 3 leaves
/// both, for the wall and the plate. With the rim's two arcs, one alone where the seams are one.
fn ridge(turn: f64) -> (Brep, [EdgeId; 2]) {
    // a boss on a plate from `z = -5`, its foot rounded
    let foot = |[bottom, top]: [f64; 2], r: f64, plate: f64, seam: f64| {
        let plate = cyl(-5.0, seam, plate, 5.0 + bottom);
        let b = join(
            &plate,
            &cyl(bottom, seam, r, top - bottom),
            BooleanOp::Union,
        );
        let e = edge_through(&b, aside(r, bottom));
        blended(&b, e, round(4.0), Proofs::Prove).unwrap()
    };
    let wide = foot([-1.0, 20.0], 5.0, 15.0, turn);
    let b = join(&foot([0.0, 15.0], 4.0, 20.0, 0.0), &wide, BooleanOp::Union);
    // 10 degrees is on the arc between the seams, 250 on the other
    let (t, (s, c)) = (ridge_at(), fmath::sin_cos(10.0_f64.to_radians()));
    let between = Point3::new((5.0 + t) * c, (5.0 + t) * s, t);
    let arcs = [
        edge_through(&b, aside(5.0 + t, t)),
        edge_through(&b, between),
    ];
    (b, arcs)
}

/// Each arc has a piece of the plate ring's far rim and one of the wall ring's.
#[test]
fn a_round_that_leaves_a_ring_on_each_side_lands_on_both_walls() {
    let mut bad = Vec::new();
    for turn in [0.0, 35.0, 90.0, 180.0] {
        let (b, [one, other]) = ridge(turn);
        assert_eq!(one == other, turn == 0.0);
        for r in [3.01, 3.5, 6.0] {
            for proofs in MODES {
                for picks in [vec![one], vec![other], vec![one, other], vec![other, one]] {
                    let mut picks = picks;
                    picks.dedup();
                    let what = format!("seam {turn} r {r} {picks:?} {proofs:?}");
                    let got = blended_all(&b, picks, round(r), proofs);
                    bad.extend(wrong(&what, got, boss_volume(round_section(r)), 6));
                }
            }
        }
    }
    none_wrong(&bad);
}

fn bytes(b: &Brep) -> Vec<u8> {
    scx_record::encode(b).unwrap()
}

/// `b` written and read back.
fn saved(b: &Brep) -> Brep {
    scx_record::decode(
        &bytes(b),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// Row PF11352: a chamfer of the ridge, its distance measured down each ring's arc and on along the
/// wall or the plate, as far on both. The rim's own vertex is beside each ring's: the section there
/// passes through the ends of both far edges.
#[test]
fn a_chamfer_that_leaves_a_ring_on_each_side_lands_on_both_walls() {
    let mut bad = Vec::new();
    for turn in [0.0, 35.0, 180.0] {
        let (b, [one, other]) = ridge(turn);
        // both arcs end at 2.43
        for d in [2.45, 5.0] {
            let far = 3.0 + d - 4.0 * fmath::asin(0.25 * (3.0 - ridge_at()));
            let want = boss_volume((0.5 * far * far, far / 3.0));
            for proofs in MODES {
                for picks in [vec![one], vec![other, one]] {
                    let mut picks = picks;
                    picks.dedup();
                    let what = format!("seam {turn} d {d} {picks:?} {proofs:?}");
                    let got = blended_all(&b, picks, chamfer(d), proofs);
                    if let Ok(body) = &got {
                        let back = saved(body);
                        assert!(bytes(&back) == bytes(body), "{what}");
                        bad.extend(wrong(&format!("{what} saved"), Ok(back), want, 6));
                    }
                    bad.extend(wrong(&what, got, want, 6));
                }
            }
        }
    }
    none_wrong(&bad);
}

/// Row PF11352: a chamfer of 20 on the ridge reaches 20.57 from the corner, past the wall's top (20 up)
/// and the plate's edge (15 out): refused as too large, in both modes, and nothing is built.
#[test]
fn a_chamfer_past_both_walls_ends_is_too_large() {
    let (b, [one, _]) = ridge(0.0);
    for proofs in MODES {
        let refused = blended(&b, one, chamfer(20.0), proofs).unwrap_err();
        assert!(refused.contains("TooLarge"), "{proofs:?}: {refused}");
    }
}
