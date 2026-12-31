// Written for solidcorex. Apache-2.0.
//! Row `PF7421`, the pin's #34329 (solidcraft#33590): a chamfer or a round that ends on an arc
//! that turns back. The plate's left side is an arc of 225 degrees, so at the end of the plate's
//! bottom edge it bulges out below the edge's line. The blend ends on the arc's cylinder carried
//! on past the corner the other way, inside the plate: what it takes is the integral
//! [`taken_beside_the_arc`], held to by hand, by Simpson's rule. Past size 2.25 the rail is traced
//! to the arc's far side (the trace runs three sizes past the corner), and scx ended the blend
//! there, taking the bulge with it.
//!
//! **Which end.** The arc stops at the plate's side as a log stops at a block's wall on it (row
//! `PF6136`, Brett D120), so the caller's [`SurfaceExtension`] says what closes a round behind the
//! side: `Follow`, solidcore's end and a saved round's, the arc's cylinder; `Tangent`, the default,
//! the cylinder's tangent plane at the corner. No reading of the shape chooses between them. A
//! chamfer ends on the cylinder under either.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, GeomError, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, common, cut, cylinder, edge_at, extrude_xy, line, mm, sound, union, vol,
};

/// The circle through (0, 10), (-7.5, 5) and (0, 0) (solidcraft#33590): its centre is
/// `(ARC_X, 5)`, its radius `ARC_R`. The arc left of its chord covers 225.24 degrees.
const ARC_X: f64 = -25.0 / 12.0;
const ARC_R: f64 = 65.0 / 12.0;

/// The plate from y = 0 to 10 and up to x = `to`, 25 high on z = 0, its left side that arc.
fn plate(to: f64) -> Brep {
    bulged(to, ARC_X, ARC_R)
}

/// The same plate, its left side the arc of radius `r` about `(x, 5)` through (0, 0) and (0, 10).
fn bulged(to: f64, x: f64, r: f64) -> Brep {
    let end = fmath::atan2(5.0, -x);
    extrude_xy(
        vec![
            line([0.0, 0.0], [to, 0.0]),
            line([to, 0.0], [to, 10.0]),
            line([to, 10.0], [0.0, 10.0]),
            arc([x, 5.0], r, end, 2.0 * (PI - end)),
        ],
        Vec::new(),
        0.0,
        25.0,
    )
}

/// What a chamfer or a round `d` takes off that plate along its bottom side at z = 0, ending on
/// the arc's cylinder carried on past the corner, `x = right(y)`:
/// `int_0^d z(y) (35 - right(y)) dy`, `z = d - y` or `d - sqrt(2 d y - y^2)`, over
/// `y = d (1 - cos t)` by Simpson's rule on 20000 steps.
fn taken_beside_the_arc(ch: bool, d: f64) -> f64 {
    taken_beside(ch, d, ARC_X, ARC_R)
}

/// [`taken_beside_the_arc`] on the plate of the arc of radius `r0` about `(x0, 5)`.
fn taken_beside(ch: bool, d: f64, x0: f64, r0: f64) -> f64 {
    let f = |t: f64| {
        let y = d * (1.0 - fmath::cos(t));
        let z = if ch { d - y } else { d * (1.0 - fmath::sin(t)) };
        let right = x0 + (r0 * r0 - (y - 5.0) * (y - 5.0)).sqrt();
        z * (35.0 - right) * d * fmath::sin(t)
    };
    let n = 20_000;
    let h = FRAC_PI_2 / f64::from(n);
    let weight = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let sum: f64 = (0..=n).map(|i| weight(i) * f(h * f64::from(i))).sum();
    sum * h / 3.0
}

/// The blend `d` of the edges at `at`: a chamfer or a round, under `proofs`, ending on the arc's
/// cylinder carried on.
fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    ch: bool,
    d: f64,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    ended(b, at, ch, d, proofs, SurfaceExtension::Follow)
}

/// The blend `d` of the edges at `at`, ending behind the side as `law` says.
fn ended(
    b: &Brep,
    at: &[[f64; 3]],
    ch: bool,
    d: f64,
    proofs: Proofs,
    law: SurfaceExtension,
) -> Result<Brep, InsertError> {
    let edges: Vec<EdgeId> = at.iter().map(|&p| edge_at(b, p)).collect();
    let ask = BlendAsk {
        edges,
        size: if ch {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        } else {
            Size::Radius(mm(d))
        },
        section: if ch { Section::Chord } else { Section::Circle },
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        surface_extension: law,
        ..BlendOptions::default()
    };
    blend_with(b, &[ask], &opts, &mut cx).map(|d| d.done.body)
}

const NEAR: [f64; 3] = [17.5, 0.0, 0.0];
const FAR: [f64; 3] = [17.5, 10.0, 0.0];

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn twin(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// `r` is a sound body of `faces` faces that took `want` off `b`.
#[track_caller]
fn took(what: &str, b: &Brep, r: Result<Brep, InsertError>, want: f64, faces: usize) {
    let o = r.unwrap_or_else(|e| panic!("{what}: {e}"));
    let got = vol(b) - vol(&o);
    assert!((got - want).abs() < 1e-8, "{what}: took {got}, not {want}");
    assert_eq!(o.faces().len(), faces, "{what}");
    sound(what, &o);
}

/// `r` is refused as too large, the largest size said to build being `fits` (0: none named).
#[track_caller]
fn too_large(what: &str, r: Result<Brep, InsertError>, fits: f64) {
    match r {
        Err(InsertError::TooLarge { fits: f, .. }) => {
            assert!((f - fits).abs() < 1e-9, "{what}: fits {f}, not {fits}");
        }
        Err(e) => panic!("{what}: {e}"),
        Ok(o) => panic!("{what}: built {}", vol(&o)),
    }
}

/// The pin's `a_blend_ends_on_an_arc_that_turns_back_as_far_round_as_its_rail_meets_it`, with the
/// sizes either side of 2.25, where the trace's three sizes just reach the arc's far side, and from
/// which scx's chamfer took the bulge too (105.842 at 2.26, 2049.1 for 1597.1 at 9.9) and its round
/// was refused.
#[test]
fn a_blend_ends_on_an_arc_that_turns_back_as_far_round_as_its_rail_meets_it() {
    let b = plate(35.0);
    for ch in [true, false] {
        for proofs in BOTH {
            for d in [1.0, 2.0, 2.24, 2.25, 2.26, 3.0, 5.0, 7.0, 9.9, 9.99] {
                let what = format!("chamfer {ch} {d} {proofs:?}");
                let r = blended(&b, &[NEAR], ch, d, proofs);
                took(&what, &b, r, taken_beside_the_arc(ch, d), 7);
            }
        }
    }
}

/// The same on the plate's NURBS twin: past 35/12 the end's edge runs past the net's own last
/// quarter arc. From 7 the cut of the round by the net has no closed form and is refused; built,
/// it must be right.
#[test]
fn a_blend_of_the_twin_ends_on_its_arc_as_far_round() {
    let b = twin(&plate(35.0));
    for ch in [true, false] {
        for proofs in BOTH {
            for d in [1.0, 2.24, 2.25, 2.26, 3.0, 5.0] {
                let what = format!("twin, chamfer {ch} {d} {proofs:?}");
                let r = blended(&b, &[NEAR], ch, d, proofs);
                took(&what, &b, r, taken_beside_the_arc(ch, d), 7);
            }
            for d in [7.0, 9.9] {
                let what = format!("twin, chamfer {ch} {d} {proofs:?}");
                match blended(&b, &[NEAR], ch, d, proofs) {
                    Err(e) => assert_ne!(e.name(), "blend_finish", "{what}: {e}"),
                    r => took(&what, &b, r, taken_beside_the_arc(ch, d), 7),
                }
            }
        }
    }
}

/// Every use of `b` is as far from its edge as it records, and exact to rounding where it records
/// nothing.
#[track_caller]
fn uses_hold(what: &str, b: &Brep) {
    for (f, u) in b.faces().flat_map(|f| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .map(move |u| (f, u))
    }) {
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: on, .. }) =
            (u.edge().shape(), u.geom())
        else {
            continue;
        };
        let recorded = u.bound().map_or(0.0, |r| r.acc.length().mm());
        for i in 0..=64 {
            let t = interval.min() + interval.length() * f64::from(i) / 64.0;
            let gap = (f.surface().point(on.point(t)) - curve.point(t)).length();
            assert!(
                gap <= recorded + 1e-11,
                "{what}: {gap}, recorded {recorded}"
            );
        }
    }
}

/// The twin's cylinder is three quarter arcs, the last ending where y = 35/12. An edge run past it
/// by the angle `past` is on the last arc's polynomial carried on, not on a fourth arc: at 1e-4 the
/// two are 2.2e-8 mm apart, far inside the tolerance, and that distance must not go unrecorded.
#[test]
fn an_edge_run_a_hair_past_the_twin_s_last_arc_is_on_the_net_as_far_as_it_records() {
    let b = twin(&plate(35.0));
    let last = -fmath::atan2(5.0, 12.0);
    for ch in [true, false] {
        for proofs in BOTH {
            for past in [-1e-3, -1e-6, 1e-6, 1e-4, 5e-4, 1e-3, 2e-3, 5e-3] {
                let d = 5.0 + ARC_R * fmath::sin(last + past);
                let what = format!("twin, chamfer {ch} {d} ({past} past) {proofs:?}");
                let r = blended(&b, &[NEAR], ch, d, proofs);
                if let Ok(o) = &r {
                    uses_hold(&what, o);
                }
                took(&what, &b, r, taken_beside_the_arc(ch, d), 7);
            }
        }
    }
}

/// Both sides of the twin at once: the arc's edge is re-ended at both its ends, each past the
/// net's last arc from 35/12 up. In Prove the rail of a round on the net between the two ends may
/// have no certified bound, and is refused so (as below 2.25, where the rule has no part).
#[test]
fn both_ends_of_the_twin_s_arc_are_re_ended_on_its_net() {
    let b = twin(&plate(35.0));
    for ch in [true, false] {
        for proofs in BOTH {
            for d in [2.5, 3.0, 4.8] {
                let what = format!("twin, both, chamfer {ch} {d} {proofs:?}");
                let r = blended(&b, &[NEAR, FAR], ch, d, proofs);
                match &r {
                    Ok(o) => uses_hold(&what, o),
                    Err(e) if !ch && proofs == Proofs::Prove && e.name() == "blend_unbounded" => {
                        continue;
                    }
                    Err(_) => {}
                }
                took(&what, &b, r, 2.0 * taken_beside_the_arc(ch, d), 8);
            }
        }
    }
}

/// The plate's lobe leaning 5 degrees over the plate: its bottom edge is an ellipse's arc, and the
/// cylinder carried on past the corner leans in over the blend. `x = x0 + z tan a + q / cos a`,
/// `q^2 = r^2 - (y - 5)^2`, so a blend takes
/// `int_0^d z (35 - x0 - q / cos a) - z^2 tan a / 2 dy`.
#[test]
fn a_blend_ends_on_a_leaning_cylinder_s_near_side() {
    let (sin, cos) = (fmath::sin(PI / 36.0), fmath::cos(PI / 36.0));
    let x0 = ARC_X / cos;
    let lobe = cylinder(
        [x0 - 30.0 * sin, 5.0, -30.0 * cos],
        [sin, 0.0, cos],
        ARC_R,
        90.0,
    );
    let whole = union(&block([-1.0, 0.0, 0.0], [36.0, 10.0, 25.0]), &lobe);
    let b = common(&whole, &block([-40.0, -40.0, 0.0], [120.0, 90.0, 25.0]));
    for ch in [true, false] {
        for proofs in BOTH {
            for d in [1.0, 2.2, 2.4, 3.0, 5.0, 8.0] {
                let n = 200_000;
                let h = FRAC_PI_2 / f64::from(n);
                let want: f64 = (0..n)
                    .map(|i| {
                        let t = h * (f64::from(i) + 0.5);
                        let y = d * (1.0 - fmath::cos(t));
                        let z = if ch { d - y } else { d * (1.0 - fmath::sin(t)) };
                        let q = (ARC_R * ARC_R - (y - 5.0) * (y - 5.0)).sqrt();
                        let long = z * (35.0 - x0 - q / cos) - 0.5 * z * z * sin / cos;
                        long * d * fmath::sin(t) * h
                    })
                    .sum();
                let what = format!("leaning, chamfer {ch} {d} {proofs:?}");
                let o =
                    blended(&b, &[NEAR], ch, d, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                let got = vol(&b) - vol(&o);
                assert!((got - want).abs() < 1e-6, "{what}: took {got}, not {want}");
                sound(&what, &o);
            }
        }
    }
}

/// A lobe leaning both ways, on which a chamfer of 1 meets the cylinder as far before the corner as
/// behind it: 3 mm, three sizes, just what its trace runs past the corner. In the bottom plane
/// the cylinder along (-3, -1, 1) through (12/11, 19/11) of radius^2 230/121 is
/// `x = 12/11 + 1.5 w +- (5.5 (r^2 - w^2 / 2))^1/2`, `w = y - 19/11`: at the corner 0 and -3, at
/// `y = 1` 3 and -3. A height `z` up it is that section moved by `(-3 z, -z)`, so the chamfer takes
/// `int_0^d s (35 - 12/11 - 1.5 w - q) + 1.5 s^2 ds`, `w = s - 19/11`, `q` the root. The same plate
/// mirrored in `x`, whose edge runs the other way.
#[test]
fn a_chamfer_whose_two_crossings_are_as_far_from_the_corner_ends_on_the_near_one() {
    let (x0, y0) = (12.0 / 11.0, 19.0 / 11.0);
    let r2 = 2.0 / 11.0 * 2.25 + 0.5 * y0 * y0;
    let long = 11.0_f64.sqrt();
    for m in [1.0, -1.0] {
        let lobe = cylinder(
            [m * (x0 + 30.0), y0 + 10.0, -10.0],
            [-3.0 * m / long, -1.0 / long, 1.0 / long],
            r2.sqrt(),
            20.0 * long,
        );
        let slab = if m > 0.0 {
            [-1.3, 0.0, 0.0]
        } else {
            [-35.0, 0.0, 0.0]
        };
        let whole = union(&block(slab, [36.3, 1.8, 1.4]), &lobe);
        let b = common(&whole, &block([-60.0, -60.0, 0.0], [120.0, 120.0, 1.4]));
        for proofs in BOTH {
            for d in [
                0.5,
                0.9,
                1.0 - 1e-6,
                1.0 - 1e-9,
                1.0,
                1.0 + 1e-9,
                1.0 + 1e-6,
                1.1,
            ] {
                let n = 20_000;
                let h = d / f64::from(n);
                let want: f64 = (0..n)
                    .map(|i| {
                        let s = h * (f64::from(i) + 0.5);
                        let w = s - y0;
                        let q = (5.5 * (r2 - 0.5 * w * w)).sqrt();
                        (s * (35.0 - x0 - 1.5 * w - q) + 1.5 * s * s) * h
                    })
                    .sum();
                let what = format!("both ways {m}, chamfer {d} {proofs:?}");
                let r = blended(&b, &[[m * 17.5, 0.0, 0.0]], true, d, proofs);
                let o = r.unwrap_or_else(|e| panic!("{what}: {e}"));
                let got = vol(&b) - vol(&o);
                assert!((got - want).abs() < 1e-6, "{what}: took {got}, not {want}");
                sound(&what, &o);
            }
        }
    }
}

/// The nose tilted 5 degrees (the case lab's `cylinder_out_of_nowhere`, analytic): a block `x` 0
/// to 30, `y` 0 to 40 and `z` 0 to 100 whose left side below `y = 20` is an arc about `(s, 10)`,
/// `s = 10 tan 5`, bulging out past it. The upright edge above the nose is chamfered `d` where the
/// end cap meets it, and ends on the nose's cylinder carried on, `y = 10 + (r^2 - (x - s)^2)^1/2`:
/// `int_0^d (d - x)(40 - y) dx`. Here the rail never meets the arc again, so a trace that runs past
/// the cylinder leaves over the block's bottom: 9 took 3430.192 for 828.114 (row `PF7728`).
#[test]
fn a_chamfer_above_a_tilted_nose_ends_on_its_near_side() {
    let s = 10.0 * fmath::tan(PI / 36.0);
    let r = (100.0 + s * s).sqrt();
    let start = fmath::atan2(10.0, -s);
    let b = extrude_xy(
        vec![
            line([0.0, 0.0], [30.0, 0.0]),
            line([30.0, 0.0], [30.0, 40.0]),
            line([30.0, 40.0], [0.0, 40.0]),
            line([0.0, 40.0], [0.0, 20.0]),
            arc([s, 10.0], r, start, 2.0 * (PI - start)),
        ],
        Vec::new(),
        0.0,
        100.0,
    );
    for proofs in BOTH {
        for d in [3.0, 5.0, 6.0, 7.0, 9.0, 9.9] {
            let n = 200_000;
            let h = d / f64::from(n);
            let want: f64 = (0..n)
                .map(|i| {
                    let x = h * (f64::from(i) + 0.5);
                    (d - x) * (30.0 - (r * r - (x - s) * (x - s)).sqrt()) * h
                })
                .sum();
            let what = format!("nose, chamfer {d} {proofs:?}");
            let o = blended(&b, &[[0.0, 30.0, 100.0]], true, d, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let got = vol(&b) - vol(&o);
            assert!((got - want).abs() < 1e-6, "{what}: took {got}, not {want}");
            sound(&what, &o);
        }
        // past `s + r` = 10.91 behind the side the nose's cylinder is not there: nothing carried on
        // from the vertex ends the chamfer. 11 took 4511.67 and 12 took 5112.41, through to the
        // block's bottom
        for d in [10.95, 11.0, 12.0] {
            let e = blended(&b, &[[0.0, 30.0, 100.0]], true, d, proofs)
                .map(|o| vol(&b) - vol(&o))
                .expect_err("an end past the nose");
            assert_eq!(e.kind(), ErrorKind::Refused, "nose, chamfer {d}: {e}");
        }
    }
}

/// The end follows the arc whatever its turn: a hair over a half turn, and nearly a whole one.
#[test]
fn a_blend_ends_on_arcs_of_other_turns() {
    for r in [5.1, 7.0, 12.0] {
        let x = -(r * r - 25.0_f64).sqrt();
        let b = bulged(35.0, x, r);
        for ch in [true, false] {
            for d in [0.5, 2.0, 4.0, 9.0] {
                let got = blended(&b, &[NEAR], ch, d, Proofs::Prove);
                let want = taken_beside(ch, d, x, r);
                took(&format!("r {r}, chamfer {ch} {d}"), &b, got, want, 7);
            }
        }
    }
}

/// The pin's `two_blends_that_end_on_the_two_sides_of_one_arc_share_its_open_turn`; and past 5,
/// where the two cross on the bottom: what both would take is taken once,
/// `2 int_5^d z(y) (35 - right(y)) dy`, the bottom left being the bulge's (8 faces still). At 5
/// itself the two rounds touch along a line, which ends where the bulge's bottom begins, and the
/// arc's loop comes out open: refused, the rounds by the arc's face. 5 is no largest size, for 5.2 builds
/// (nor does every loop left open come of such a contact). The pin refuses 5 ("no room") and 5.2 ("too large").
#[test]
fn two_blends_that_end_on_the_two_sides_of_one_arc_share_its_open_turn() {
    let b = plate(35.0);
    for ch in [true, false] {
        for d in [1.5, 2.5, 4.8] {
            let r = blended(&b, &[NEAR, FAR], ch, d, Proofs::Prove);
            let want = 2.0 * taken_beside_the_arc(ch, d);
            took(&format!("chamfer {ch} {d}"), &b, r, want, 8);
        }
        let r = blended(&b, &[NEAR, FAR], ch, 5.0, Proofs::Prove);
        match r {
            Err(_) if ch => {}
            Err(InsertError::EndTurnsRound { face }) => {
                let s = b.face(face).unwrap().surface();
                assert!(matches!(s, Surface::Cylinder(_)), "round 5 names {s:?}");
            }
            r => panic!("chamfer {ch} 5: {:?}", r.map(|o| vol(&o))),
        }
        let d = 5.2;
        let twice: f64 = (0..20_000)
            .map(|i| {
                let y = 5.0 + 0.2 * (f64::from(i) + 0.5) / 20_000.0;
                let z = if ch {
                    d - y
                } else {
                    d - (2.0 * d * y - y * y).sqrt()
                };
                let right = ARC_X + (ARC_R * ARC_R - (y - 5.0) * (y - 5.0)).sqrt();
                2.0 * z * (35.0 - right) * 0.2 / 20_000.0
            })
            .sum();
        let o = blended(&b, &[NEAR, FAR], ch, d, Proofs::Prove).unwrap();
        let (got, want) = (vol(&b) - vol(&o), 2.0 * taken_beside_the_arc(ch, d) - twice);
        assert!((got - want).abs() < 1e-7, "chamfer {ch} {d}: {got}, {want}");
        sound(&format!("chamfer {ch} {d}"), &o);
    }
}

/// The pin's `a_blend_past_the_arc_it_ends_on_is_refused_as_too_large`: at 11 the rail passes over
/// the whole circle. At 10 the rail is the plate's far side, level with the edge across the arc's axis:
/// a body, the integral at 10, for the round, which is tangent there, and for the chamfer, which the
/// pin refuses (row PF12130).
#[test]
fn a_blend_past_the_arc_it_ends_on_is_refused_as_too_large() {
    let b = plate(35.0);
    for ch in [true, false] {
        let r = blended(&b, &[NEAR], ch, 11.0, Proofs::Prove);
        too_large(&format!("chamfer {ch} 11"), r, 9.99);
        for proofs in BOTH {
            let r = blended(&b, &[NEAR], ch, 10.0, proofs);
            let what = format!("chamfer {ch} 10 {proofs:?}");
            took(&what, &b, r, taken_beside_the_arc(ch, 10.0), 7);
        }
    }
}

/// The same chamfer of 10 on plates so short that the arc reaches past their far side, `x = 10/3`: what it
/// would take is in two pieces there, one away from the picked edge, and at 10/3 they only meet along a
/// line. It is refused (at 2.5 it took 20.863438521, only 19.546302594 of it at the edge). At 3.34 the
/// arc stops short of the far side, and it takes `50 a - 5 (125/12 + R^2 asin(5 / R))`, `a = 3.34 + 25/12`.
#[test]
fn a_chamfer_the_arc_cuts_in_two_is_refused() {
    for proofs in BOTH {
        for to in [2.5, 3.3, 10.0 / 3.0] {
            let r = blended(&plate(to), &[[0.5 * to, 0.0, 0.0]], true, 10.0, proofs);
            let what = format!("to {to}, {proofs:?}");
            let Err(InsertError::TooLarge { fits, .. }) = r else {
                panic!("{what}: {r:?}");
            };
            // 9.99 was named at 3.3, and built in two pieces that crossed themselves
            if fits > 0.0 {
                let at = blended(&plate(to), &[[0.5 * to, 0.0, 0.0]], true, fits, proofs);
                sound(&format!("{what}, at {fits}"), &at.unwrap());
            }
        }
        for d in [7.0, 9.9] {
            let r = blended(&plate(3.3), &[[1.65, 0.0, 0.0]], true, d, proofs);
            assert!(
                matches!(
                    r,
                    Err(InsertError::Geom {
                        cause: GeomError::PassesOverEndFace { fits, .. },
                        ..
                    }) if fits > 4.3 && fits < 4.5
                ),
                "{d}, {proofs:?}: {r:?}"
            );
        }
        let b = plate(3.34);
        let r = blended(&b, &[[1.67, 0.0, 0.0]], true, 10.0, proofs);
        let half = 25.0 / 12.0 * 5.0 + ARC_R * ARC_R * fmath::asin(5.0 / ARC_R);
        let want = 50.0 * (3.34 - ARC_X) - 5.0 * half;
        assert!((want - 46.561_736_112).abs() < 1e-8, "{want}");
        took(&format!("to 3.34, {proofs:?}"), &b, r, want, 7);
    }
}

/// The plate a metre long, and short ones whose far side `x = to` cuts the arc's cylinder (its far
/// side at x = 3.33): where the blend still meets the cylinder inside the plate it is as before
/// (the pin's volumes, 5 to 3.5 and 2 to 2.5), where it does not it is refused naming a size
/// that builds (3 to 2.5 and to 1, where scx built 40.07 and 33.32).
#[test]
fn the_plate_s_length_changes_nothing_until_the_arc_s_cylinder_runs_out_of_it() {
    for (to, d, chamfer, round) in [
        (1000.0, 3.0, 4_493.626_052_622, 1_929.395_895_201),
        (3.5, 5.0, 19.830_246_914, 10.914_650_997),
        (2.5, 2.0, 2.855_706_353, 1.480_363_506),
    ] {
        let b = plate(to);
        for (ch, want) in [(true, chamfer), (false, round)] {
            let r = blended(&b, &[[0.5 * to, 0.0, 0.0]], ch, d, Proofs::Prove);
            took(&format!("to {to}, chamfer {ch} {d}"), &b, r, want, 7);
        }
    }
    for to in [2.5, 1.0] {
        let b = plate(to);
        for ch in [true, false] {
            let what = format!("to {to}, chamfer {ch} 3");
            let e = blended(&b, &[[0.5 * to, 0.0, 0.0]], ch, 3.0, Proofs::Prove)
                .map(|o| vol(&b) - vol(&o))
                .expect_err(&what);
            let text = e.to_string();
            let fits: f64 = (text.split_whitespace().rev())
                .find_map(|w| w.parse().ok())
                .unwrap_or_else(|| panic!("{what}: {e}"));
            let at = blended(&b, &[[0.5 * to, 0.0, 0.0]], ch, fits, Proofs::Prove);
            assert!(fits < 3.0 && at.is_ok(), "{what}: at {fits}: {at:?}");
        }
    }
}

/// What a round `d` takes ending on the tangent plane of the arc about `(x0, 5)` at the corner,
/// `x = -5 y / x0`: `int_0^d z(y) (35 + 5 y / x0) dy`, the section's area `(1 - pi/4) d^2` and its
/// first moment in `y` `(5/6 - pi/4) d^3`.
fn taken_to_the_plane(d: f64, x0: f64) -> f64 {
    let (area, moment) = (1.0 - 0.25 * PI, 5.0 / 6.0 - 0.25 * PI);
    35.0 * area * d * d + 5.0 / x0 * moment * d * d * d
}

/// The same edge as a new design has it (row PF6136, Brett D120): a round ends on the arc's tangent
/// plane at the corner, whatever its size, the arc's turn or the way it is written; a chamfer on the
/// arc's cylinder, as under `Follow`.
#[test]
fn by_default_a_round_ends_on_the_arc_s_tangent_plane_and_a_chamfer_on_the_arc() {
    let mut off = Vec::new();
    for r0 in [5.1, ARC_R, 7.0, 12.0] {
        let x0 = -(r0 * r0 - 25.0_f64).sqrt();
        let b = bulged(35.0, x0, r0);
        for (net, b) in [(false, b.clone()), (true, twin(&b))] {
            for ch in [true, false] {
                for (d, proofs) in [1.0, 2.24, 2.26, 3.0, 5.0]
                    .into_iter()
                    .flat_map(|d| BOTH.map(|p| (d, p)))
                    .filter(|&(d, _)| ch || -5.0 * d / x0 < 34.0)
                {
                    let what = format!("r {r0}, net {net}, chamfer {ch} {d} {proofs:?}");
                    let want = if ch {
                        taken_beside(true, d, x0, r0)
                    } else {
                        taken_to_the_plane(d, x0)
                    };
                    match ended(&b, &[NEAR], ch, d, proofs, SurfaceExtension::default()) {
                        // the chamfer's end on these nets is refused as no body, as with `Follow`
                        Err(e) if ch && net && r0 > ARC_R && e.kind() == ErrorKind::Defect => {}
                        Err(e) => off.push(format!("{what}: {e}")),
                        Ok(o) => {
                            let got = vol(&b) - vol(&o);
                            if (got - want).abs() > 1e-6 {
                                off.push(format!("{what}: took {got}, not {want}"));
                            }
                            sound(&what, &o);
                        }
                    }
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The part of solidcraft#35737: the quarter cylinder (radius 30, z from -27.5 to 0, x and y
/// positive) hollowed 2 with its end on the plane y = 0 opened.
fn hollow_quarter_cylinder() -> Brep {
    let quarter = extrude_xy(
        vec![
            line([0.0, 0.0], [30.0, 0.0]),
            arc([0.0, 0.0], 30.0, 0.0, FRAC_PI_2),
            line([0.0, 30.0], [0.0, 0.0]),
        ],
        Vec::new(),
        -27.5,
        0.0,
    );
    let top = (28.0_f64 * 28.0 - 4.0).sqrt();
    let hollow = extrude_xy(
        vec![
            line([2.0, -1.0], [28.0, -1.0]),
            line([28.0, -1.0], [28.0, 0.0]),
            arc([0.0, 0.0], 28.0, 0.0, fmath::atan2(top, 2.0)),
            line([2.0, top], [2.0, -1.0]),
        ],
        Vec::new(),
        -25.5,
        -2.0,
    );
    cut(&quarter, &hollow)
}

/// The pin's `a_hollow_quarter_cylinder_s_arc_and_upright_are_chamfered_alone` (#35872). The
/// chamfer 0.5 of the arc of wall and ceiling adds the integral of `(r - 27.5) r acos(2 / r)` over r
/// from 27.5 to 28. The upright's takes 23.5 times its section, the triangle (28, 0), (28.5, 0) and
/// the foot 0.5 round the wall (ruling D59), `28 (cos a, sin a)` with `a = 0.5 / 28`, less the
/// circle's segment on its chord. The pin's foot is 0.5 straight across: 2.928640141197 (docs/12
/// `chamfer-section-chord-setback`).
#[test]
fn a_hollow_quarter_cylinder_s_arc_and_upright_are_chamfered_alone() {
    let b = hollow_quarter_cylinder();
    let a = 0.5 / 28.0;
    let section = 0.5 * 0.5 * 28.0 * fmath::sin(a) - 0.5 * 28.0 * 28.0 * (a - fmath::sin(a));
    let (arc, upright) = (
        [19.798_989_873_223_33, 19.798_989_873_223_33, -2.0],
        [28.0, 0.0, -13.75],
    );
    for proofs in BOTH {
        for (at, takes) in [(arc, -5.214_846_568_607_018), (upright, 23.5 * section)] {
            let r = blended(&b, &[at], true, 0.5, proofs);
            took(&format!("{at:?} {proofs:?}"), &b, r, takes, 10);
        }
    }
}
