// Written for solidcorex. Apache-2.0.
//! Row `PF11898`: the round at a rib's foot, wider than the floor between the rib and a slot
//! beside it. The ball rests on the slot's edge instead of the floor, though the floor runs on past the
//! slot and past the rib, so it is no strip along the foot.
//!
//! **The body.** The slab `x` -30..30, `y` -16..0, `z` 0..20; on its face `y` = 0 the rib `x`
//! -4..4, 9 high, `z` 0..8; in that face a slot from `x` = 4 + `G`, 9 wide and 6 deep, open at `z` = 0 and
//! up to `z` = 11, past the rib's top. The foot `x` = 4, `y` = 0 is rounded by `r`.
//!
//! **Truth**, by hand. In the section square to the foot, `u` out from the rib and `y` up, the ball
//! touches the rib, so its centre is at `u` = `r`, and the slot's edge `(G, 0)`, so its height is
//! `h = sqrt(r² - (r - G)²)`. The fill is the trapezoid of the foot, the edge, the centre and the
//! ball's foot `(0, h)`, less the ball's sector between the two contacts, of angle
//! `acos((r - G) / r)`: `h (G + r) / 2 - r² acos((r - G) / r) / 2`, times the rib's 8. A ball no wider
//! than `G` rests on the floor: `(1 - π/4) r²`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::b3;
use crate::sc::{cut, cylinder, edge_at, extrude_in, frame, mm, rect, sound, union, vol, with_cx};

/// The floor between the rib and the slot.
const G: f64 = 1.5;

/// Where the part stands: its origin, a turn (radians) of its tilted axes, and a scale.
#[derive(Clone, Copy, Debug)]
struct Place {
    at: [f64; 3],
    turn: f64,
    scale: f64,
}

const HOME: Place = Place {
    at: [0.0; 3],
    turn: 0.0,
    scale: 1.0,
};

impl Place {
    fn axes(&self) -> [Vec3; 3] {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        let x = Vec3::new(c, 0.6 * s, 0.8 * s);
        let y = Vec3::new(-s, 0.6 * c, 0.8 * c);
        // unturned, the part's axes are the world's
        if self.turn == 0.0 {
            [Vec3::X, Vec3::Y, Vec3::Z]
        } else {
            [x, y, x.cross(y)]
        }
    }

    /// The scale of volumes.
    fn volume(&self) -> f64 {
        self.scale * self.scale * self.scale
    }

    fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = self.axes();
        let q = Point3::new(self.at[0], self.at[1], self.at[2])
            + (x * p[0] + y * p[1] + z * p[2]) * self.scale;
        [q.x, q.y, q.z]
    }

    /// The box from `lo` to `hi`.
    fn block(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let [x, _, z] = self.axes().map(|v| [v.x, v.y, v.z]);
        let k = self.scale;
        extrude_in(
            &frame(self.point(lo), z, x),
            rect([0.0, 0.0], [(hi[0] - lo[0]) * k, (hi[1] - lo[1]) * k]),
            vec![],
            0.0,
            (hi[2] - lo[2]) * k,
        )
    }
}

/// The slot: its width, its depth, and where it runs along the foot.
#[derive(Clone, Copy, Debug)]
struct Slot {
    wide: f64,
    deep: f64,
    z: [f64; 2],
}

const SLOT: Slot = Slot {
    wide: 9.0,
    deep: 6.0,
    z: [-1.0, 11.0],
};

/// The slab with a slot on each side in `sides` (1 right, -1 left) and the rib up to `top`, with
/// its volume.
fn part(at: &Place, slot: Slot, sides: &[f64], top: f64) -> (Brep, f64) {
    let mut b = at.block([-30.0, -16.0, 0.0], [30.0, 0.0, 20.0]);
    let mut v = 60.0 * 16.0 * 20.0;
    for side in sides {
        let (p, q) = (4.0 + G, 4.0 + G + slot.wide);
        let (p, q) = if *side > 0.0 { (p, q) } else { (-q, -p) };
        b = cut(
            &b,
            &at.block([p, -slot.deep, slot.z[0]], [q, 1.0, slot.z[1]]),
        );
        v -= slot.wide * slot.deep * (slot.z[1].min(20.0) - slot.z[0].max(0.0));
    }
    b = union(&b, &at.block([-4.0, -1.0, 0.0], [4.0, 9.0, top]));
    (b, (v + 8.0 * 9.0 * top) * at.volume())
}

/// The fill's section.
fn fill(r: f64) -> f64 {
    if r <= G {
        return (1.0 - PI / 4.0) * r * r;
    }
    let h = (r * r - (r - G) * (r - G)).sqrt();
    0.5 * h * (G + r) - 0.5 * r * r * fmath::acos((r - G) / r)
}

fn feet(b: &Brep, at: &Place, sides: &[f64]) -> Vec<EdgeId> {
    sides
        .iter()
        .map(|s| edge_at(b, at.point([4.0 * s, 0.0, 4.0])))
        .collect()
}

fn asked(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// `b`'s feet on `sides` rounded by `r`, in both proof modes: a clean solid, `len` of fill a side.
fn rounds(what: &str, b: &Brep, before: f64, at: &Place, sides: &[f64], r: f64, len: f64) {
    let want = before + sides.len() as f64 * len * fill(r) * at.volume();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = asked(b, feet(b, at, sides), r * at.scale, proofs)
            .unwrap_or_else(|e| panic!("{what}, r {r}, {proofs:?}: {e}"));
        let off = (vol(&done) - want).abs();
        // a coordinate's rounding over the part's faces, at the part's distance out
        let far = 1.0 + at.at.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let bound = 1e-10 * want + 1e4 * at.scale * at.scale * far * f64::EPSILON * 8.0;
        assert!(
            off <= bound,
            "{what}, r {r}, {proofs:?}: off by {off:e} of {want}"
        );
        sound(&format!("{what}, r {r}, {proofs:?}"), &done);
    }
}

#[test]
fn a_rib_s_foot_round_rests_on_the_slot_s_edge() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    for r in [1.0, G, 1.501, 2.0, 3.25, 5.0, 5.9] {
        rounds("one slot", &b, v, &HOME, &[1.0], r, 8.0);
    }
}

#[test]
fn both_feet_rest_each_on_its_slot() {
    let (b, v) = part(&HOME, SLOT, &[1.0, -1.0], 8.0);
    rounds("both feet", &b, v, &HOME, &[1.0, -1.0], 3.25, 8.0);
    rounds("one foot of two", &b, v, &HOME, &[-1.0], 3.25, 8.0);
}

#[test]
fn a_slot_level_with_the_rib_s_top_or_through_the_slab_is_the_same() {
    for z in [[-1.0, 8.0], [-1.0, 21.0]] {
        let (b, v) = part(&HOME, Slot { z, ..SLOT }, &[1.0], 8.0);
        rounds(&format!("slot {z:?}"), &b, v, &HOME, &[1.0], 3.25, 8.0);
    }
}

#[test]
fn the_round_is_the_same_wherever_the_part_stands_and_at_any_scale() {
    for at in [
        Place {
            turn: 0.6131,
            ..HOME
        },
        Place {
            turn: PI / 2.0,
            ..HOME
        },
        Place { turn: PI, ..HOME },
        Place {
            at: [1e5, -1e5, 1e5],
            ..HOME
        },
        Place {
            scale: 1000.0,
            ..HOME
        },
        Place {
            scale: 0.01,
            turn: 0.6131,
            ..HOME
        },
    ] {
        let (b, v) = part(&at, SLOT, &[1.0], 8.0);
        for r in [2.0, 5.0] {
            rounds(&format!("{at:?}"), &b, v, &at, &[1.0], r, 8.0);
        }
    }
}

#[test]
fn a_part_of_nets_rounds_as_its_planes_do() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for r in [2.0, 5.0] {
        rounds("nets", &nets, v, &HOME, &[1.0], r, 8.0);
    }
    // the slot's floor holds the ball on nets as on planes
    let shallow = Slot { deep: 0.3, ..SLOT };
    let nets = scx_bodyq::nurbs_twin(&part(&HOME, shallow, &[1.0], 8.0).0, &[]);
    let nets = nets.unwrap().body;
    let e = asked(&nets, feet(&nets, &HOME, &[1.0]), 3.25, Proofs::Prove);
    assert!(matches!(e, Err(InsertError::TooLarge { .. })), "{e:?}");
}

/// A hole or a pin of radius 0.3 in the fill's band goes on through the fill: the fill over its disc,
/// read by strips along the foot, is neither filled twice nor sealed.
#[test]
fn a_hole_or_a_pin_in_the_band_goes_through_the_fill() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    let (r, a) = (3.25_f64, 0.3_f64);
    let h = (r * r - (r - G) * (r - G)).sqrt();
    // the fill over the disc of radius `a` about `m` on a face `far` from the ball's centre, `m` out
    // from the other
    let over = |m: f64, side: f64, far: f64| {
        let n = 20_000;
        (0..n)
            .map(|i| {
                let t = -1.0 + (f64::from(i) + 0.5) * 2.0 / f64::from(n);
                let d = side - (m + a * t);
                2.0 * a * (1.0 - t * t).sqrt() * (far - (r * r - d * d).sqrt()) * 2.0 * a
                    / f64::from(n)
            })
            .sum::<f64>()
    };
    let (floor, wall) = (over(0.75, r, h), over(0.75, h, r));
    let disc = PI * a * a;
    let bore = |at: [f64; 3], axis: [f64; 3], len| cylinder(at, axis, a, len);
    let out = [0.0, 1.0, 0.0];
    for (what, body, before) in [
        (
            "a hole in the floor",
            cut(&b, &bore([4.75, -7.0, 4.0], out, 9.0)),
            v - 7.0 * disc - floor,
        ),
        (
            "a pin on the floor",
            union(&b, &bore([4.75, -1.0, 4.0], out, 6.0)),
            v + 5.0 * disc - floor,
        ),
        (
            "a hole through the rib",
            cut(&b, &bore([-9.0, 0.75, 4.0], [1.0, 0.0, 0.0], 18.0)),
            v - 8.0 * disc - wall,
        ),
    ] {
        let foot = edge_at(&body, [4.0, 0.0, 7.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = asked(&body, vec![foot], r, proofs)
                .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
            let off = (vol(&done) - before - 8.0 * fill(r)).abs();
            assert!(off < 1e-6, "{what}, {proofs:?}: off by {off:e}");
            sound(what, &done);
        }
    }
}

/// Held higher by the slot's far side or by its floor, the ball does not rest on the near edge:
/// refused as too large, the size it names built, for a slot beside the rib and for one along the whole slab, which leaves a strip.
#[test]
fn a_slot_too_narrow_or_too_shallow_for_the_ball_is_refused() {
    for (wide, deep) in [(1.2, 6.0), (9.0, 0.3)] {
        for (z, top) in [([-1.0, 11.0], 8.0), ([-1.0, 21.0], 20.0)] {
            let (b, v) = part(&HOME, Slot { wide, deep, z }, &[1.0], top);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{wide} wide, {deep} deep, {z:?}, {proofs:?}");
                let ask = |r| asked(&b, feet(&b, &HOME, &[1.0]), r, proofs);
                let Err(InsertError::TooLarge { fits, .. }) = ask(3.25) else {
                    panic!("{what}: not refused as too large");
                };
                assert!(fits > 1.4 && fits < 3.25, "{what}: {fits}");
                let done = ask(fits).unwrap_or_else(|e| panic!("{what}, {fits}: {e}"));
                assert!((vol(&done) - v - top * fill(fits)).abs() < 1e-6, "{what}");
                sound(&what, &done);
            }
        }
    }
}

/// A slot that ends inside the round's length leaves the ball half on the floor, half on the edge.
#[test]
fn a_slot_that_ends_inside_the_round_s_length_is_refused() {
    let (b, _) = part(
        &HOME,
        Slot {
            z: [-1.0, 5.0],
            ..SLOT
        },
        &[1.0],
        8.0,
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(asked(&b, feet(&b, &HOME, &[1.0]), 3.25, proofs).is_err());
    }
}

/// Row `PF12133`: ends of the edge that are no planes. The rib and the slot run the slab's whole length;
/// the slab ends on a cylinder along `y`. What stands past the end, a tower on a foot under the slab
/// carried on, is not in the ball's way.
///
/// The fill over the foot at `u` is `h - sqrt(r² - (r - u)²)` high and runs to the end's surface there.
#[test]
fn a_patch_of_the_slot_s_floor_near_a_curved_end_holds_the_ball() {
    let slot = Slot {
        z: [-1.0, 21.0],
        ..SLOT
    };
    let y = [0.0, 1.0, 0.0];
    let whole = part(&HOME, slot, &[1.0], 20.0).0;
    let r = 3.25_f64;
    let h = (r * r - (r - G) * (r - G)).sqrt();
    // the end's axis `(x, z)` and radius
    for (x, z, a) in [(4.0, -24.0, 40.0), (-12.0, -26.0, 45.0)] {
        let tool = cylinder([x, -17.0, z], y, a, 40.0);
        let end = |b: &Brep| b3::op(b, &tool, scx_boolean::BooleanOp::Intersect);
        let long = |u: f64| z + (a * a - (4.0 + u - x) * (4.0 + u - x)).sqrt();
        let n = 20_000;
        let fill = (0..n)
            .map(|i| {
                let u = (f64::from(i) + 0.5) * G / f64::from(n);
                (h - (r * r - (r - u) * (r - u)).sqrt()) * long(u) * G / f64::from(n)
            })
            .sum::<f64>();
        let clear = end(&whole);
        // a patch of the slot's floor under the ball's lowest place, 0.511 deep
        let top = long(G).min(long(0.0));
        let near = |lo: f64, deep: f64| {
            let patch = HOME.block([4.0 + r - 0.4, -7.0, lo], [4.0 + r + 0.4, -deep, lo + 0.5]);
            end(&union(&whole, &patch))
        };
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (what, clear, held) in [
            ("a patch it clears", near(top - 0.6, 0.8), vec![]),
            (
                "a tower past the end",
                union(
                    &union(&clear, &HOME.block([-4.0, -16.0, 1.0], [20.0, -12.0, 22.0])),
                    &HOME.block([5.0, -13.0, 19.0], [12.0, 3.0, 21.0]),
                ),
                vec![],
            ),
            (
                "as drawn",
                clear.clone(),
                [0.6, 3.0, 9.0].map(|d| near(top - d, 0.3)).to_vec(),
            ),
            ("nets", twin(&clear), vec![twin(&near(top - 0.6, 0.3))]),
        ] {
            let what = format!("{what}, end {x} {z} {a}");
            let foot = |b: &Brep| vec![edge_at(b, [4.0, 0.0, 1.0])];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match asked(&clear, foot(&clear), r, proofs) {
                    Ok(done) => {
                        let off = (vol(&done) - vol(&clear) - fill).abs();
                        eprintln!("{what}, {proofs:?}: off {off:e}");
                        assert!(off < 1e-5, "{what}, {proofs:?}: off by {off:e}");
                        sound(&what, &done);
                    }
                    Err(e) => panic!("{what}, {proofs:?}: {e}"),
                }
                for (i, b) in held.iter().enumerate() {
                    let e = asked(b, foot(b), r, proofs).map(|d| vol(&d) - vol(b));
                    assert!(e.is_err(), "{what}, patch {i}, {proofs:?}: {e:?}");
                }
            }
        }
    }
}

/// The other end square, and a run so short that no stretch of it is out of both ends' reach; and an end
/// plane that runs out by as much as the ball is wide, where the ball beyond the edge stands farther out
/// than the fill does.
#[test]
fn a_patch_by_a_square_end_on_a_short_run_or_past_a_leaning_plane_holds_the_ball() {
    let slot = Slot {
        z: [-1.0, 21.0],
        ..SLOT
    };
    let r = 3.25_f64;
    let whole = part(&HOME, slot, &[1.0], 20.0).0;
    let patch = |b: &Brep, z: [f64; 2], deep: f64| {
        union(
            b,
            &HOME.block([4.0 + r - 0.4, -7.0, z[0]], [4.0 + r + 0.4, -deep, z[1]]),
        )
    };
    let lens = |b: &Brep| {
        let tool = cylinder([-12.0, -17.0, -26.0], [0.0, 1.0, 0.0], 45.0, 40.0);
        b3::op(b, &tool, scx_boolean::BooleanOp::Intersect)
    };
    let short = |b: &Brep| cut(b, &HOME.block([-31.0, -17.0, -1.0], [31.0, 10.0, 13.0]));
    // all beyond the plane `z` = 12 + `x` - 4 off
    let leaning = |b: &Brep| {
        let half = (0.5_f64).sqrt();
        let plane = frame([4.0, 0.0, 12.0], [-half, 0.0, half], [0.0, 1.0, 0.0]);
        let tool = extrude_in(
            &plane,
            rect([-60.0, -60.0], [60.0, 60.0]),
            vec![],
            0.0,
            80.0,
        );
        cut(b, &tool)
    };
    let foot = |b: &Brep, z: f64| vec![edge_at(b, [4.0, 0.0, z])];
    for (what, z, clear, held) in [
        (
            "a square end",
            1.0,
            lens(&patch(&whole, [0.2, 0.7], 0.8)),
            lens(&patch(&whole, [0.2, 0.7], 0.3)),
        ),
        (
            "a short run",
            14.0,
            short(&lens(&patch(&whole, [13.6, 14.1], 0.8))),
            short(&lens(&patch(&whole, [13.6, 14.1], 0.3))),
        ),
        (
            "a leaning plane",
            1.0,
            leaning(&patch(&whole, [14.0, 14.6], 0.8)),
            leaning(&patch(&whole, [14.0, 14.6], 0.3)),
        ),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = asked(&clear, foot(&clear, z), r, proofs)
                .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
            assert!(vol(&done) > vol(&clear) + 1.0, "{what}, {proofs:?}");
            sound(what, &done);
            let e = asked(&held, foot(&held, z), r, proofs).map(|d| vol(&d) - vol(&held));
            assert!(
                matches!(
                    e,
                    Err(InsertError::TooLarge { .. } | InsertError::Unrolled { .. })
                ),
                "{what}, {proofs:?}: {e:?}"
            );
        }
    }
}

/// The fill over the floor beside the foot, by quadrature, between the ends' surfaces `z(u, y)`.
fn between(r: f64, lo: impl Fn(f64, f64) -> f64, hi: impl Fn(f64, f64) -> f64) -> f64 {
    let h = (r * r - (r - G) * (r - G)).sqrt();
    let (n, m) = (2000, 40);
    let mut v = 0.0;
    for i in 0..n {
        // `u` as a square, the ball's height over the foot being as steep as a root there
        let s = (f64::from(i) + 0.5) / f64::from(n);
        let u = G * s * s;
        let top = h - (r * r - (r - u) * (r - u)).sqrt();
        for j in 0..m {
            let y = (f64::from(j) + 0.5) / f64::from(m) * top;
            v += (hi(u, y) - lo(u, y)) * 2.0 * G * s / f64::from(n) * top / f64::from(m);
        }
    }
    v
}

/// Under Prove and Sample `clear` takes the round of 3.25 and gains `fill`, and `held` is refused.
fn told(what: &str, foot: [f64; 3], clear: &Brep, fill: f64, held: &Brep) {
    for done in answered(what, foot, clear, fill, held) {
        sound(what, &done);
    }
}

/// [`told`] by volume and refusal alone: the rounds of `clear`, not checked further.
fn answered(what: &str, foot: [f64; 3], clear: &Brep, fill: f64, held: &Brep) -> [Brep; 2] {
    let r = 3.25;
    [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let done = asked(clear, vec![edge_at(clear, foot)], r, proofs)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
        let off = (vol(&done) - vol(clear) - fill).abs();
        assert!(off < 2e-5, "{what}, {proofs:?}: off by {off:e} of {fill}");
        let e = asked(held, vec![edge_at(held, foot)], r, proofs).map(|d| vol(&d) - vol(held));
        assert!(
            matches!(
                e,
                Err(InsertError::TooLarge { .. } | InsertError::Unrolled { .. })
            ),
            "{what}, {proofs:?}: {e:?}"
        );
        done
    })
}

/// The slab, its slot and its rib all of one length, a patch of the slot's floor `deep` under the lip over
/// `z` beneath the ball's lowest place.
fn patched(z: [f64; 2], deep: f64) -> Brep {
    let slot = Slot {
        z: [-1.0, 21.0],
        ..SLOT
    };
    union(
        &part(&HOME, slot, &[1.0], 20.0).0,
        &HOME.block([6.85, -7.0, z[0]], [7.65, -deep, z[1]]),
    )
}

/// A curved end says nothing of what stands by the other end, a plane that leans out one for one: the
/// patch there is inside the body, past the last section the fill reaches (`z` 13.5) and before the plane
/// (14.85), and holds the ball where it is 0.3 deep. Either way round.
#[test]
fn a_patch_by_a_plane_end_holds_the_ball_whatever_the_other_end_is() {
    let half = 0.5_f64.sqrt();
    for back in [false, true] {
        let at = |z: f64| if back { 20.0 - z } else { z };
        let sign = if back { -1.0 } else { 1.0 };
        let plane = frame(
            [4.0, 0.0, at(12.0)],
            [-half, 0.0, sign * half],
            [0.0, 1.0, 0.0],
        );
        let beyond = extrude_in(
            &plane,
            rect([-60.0, -60.0], [60.0, 60.0]),
            vec![],
            0.0,
            80.0,
        );
        // the other end's axis along `y`
        for z in [40.0, 41.0, 42.0] {
            let rod = cylinder([4.0, -17.0, at(z)], [0.0, 1.0, 0.0], 39.0, 40.0);
            let body = |deep: f64| {
                let (a, b) = (at(14.0), at(14.6));
                let whole = patched([a.min(b), a.max(b)], deep);
                b3::op(
                    &cut(&whole, &beyond),
                    &rod,
                    scx_boolean::BooleanOp::Intersect,
                )
            };
            let fill = between(
                3.25,
                |u, _| z - (39.0_f64 * 39.0 - u * u).sqrt(),
                |u, _| 12.0 + u,
            );
            told(
                &format!("rod at {z}, back {back}"),
                [4.0, 0.0, at(6.0)],
                &body(0.8),
                fill,
                &body(0.3),
            );
        }
    }
}

/// Ends on a sphere, a cone, a cylinder that leans as the plane above does, and a hollow one: a patch
/// before the end's own surface holds the ball though it be past the fill's last section, and a tower past
/// that surface does not.
#[test]
fn a_patch_before_any_curved_end_holds_the_ball_and_a_tower_past_it_does_not() {
    use scx_boolean::BooleanOp::{Intersect, Subtract};
    type Long = fn(f64, f64) -> f64;
    let half = 0.5_f64.sqrt();
    let y = [0.0, 1.0, 0.0];
    let rod = 36.0 * half;
    let ends: [(&str, Brep, scx_boolean::BooleanOp, Long); 4] = [
        (
            "sphere",
            with_cx(|cx| {
                // its pole at the end
                let at = frame([4.0, 0.0, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                scx_make::sphere(&at, mm(36.0), cx).unwrap().body
            }),
            Intersect,
            |u, y| -20.0 + (36.0_f64 * 36.0 - u * u - y * y).sqrt(),
        ),
        (
            "cone",
            with_cx(|cx| {
                let at = frame([4.0, -17.0, -20.0], y, [1.0, 0.0, 0.0]);
                let radii = [mm(41.1), mm(29.1)];
                scx_make::cone(&at, radii, mm(40.0), cx).unwrap().body
            }),
            Intersect,
            |u, y| -20.0 + ((36.0 - 0.3 * y) * (36.0 - 0.3 * y) - u * u).sqrt(),
        ),
        (
            "leaning cylinder",
            cylinder(
                [4.0 + rod - 100.0 * half, 0.0, 12.0 - rod - 100.0 * half],
                [half, 0.0, half],
                36.0,
                200.0,
            ),
            Intersect,
            // as far along the lean as across, less what the rod falls away from its top line
            |u, y| 12.0 + u - (36.0 - (36.0_f64 * 36.0 - y * y).sqrt()) * 2.0_f64.sqrt(),
        ),
        (
            "hollow",
            cylinder([4.0, -17.0, 26.0], y, 10.0, 40.0),
            Subtract,
            |u, _| 26.0 - (100.0 - u * u).sqrt(),
        ),
    ];
    for (what, tool, op, long) in ends {
        let body = |deep: f64| b3::op(&patched([14.0, 14.6], deep), &tool, op);
        let tower = |b: &Brep| {
            union(
                &union(b, &HOME.block([-4.0, -16.0, 1.0], [20.0, -12.0, 22.0])),
                &HOME.block([5.0, -13.0, 19.0], [8.0, 3.0, 21.0]),
            )
        };
        let fill = between(3.25, |_, _| 0.0, long);
        let foot = [4.0, 0.0, 6.0];
        told(what, foot, &body(0.8), fill, &body(0.3));
        let what = format!("{what}, a tower past it");
        told(&what, foot, &tower(&body(0.8)), fill, &tower(&body(0.3)));
    }
}

/// An end hollowed out by a cylinder of radius 11 whose frame stands `far` along its axis. The patch is past the
/// end's nearest place (`z` 16) and before the end over its own width (16.375 at least): 0.3 deep it holds the ball
/// however far away the frame is.
#[test]
fn a_patch_before_a_hollow_end_holds_the_ball_wherever_the_end_s_frame_stands() {
    let end = |u: f64, _: f64| 27.0 - (121.0 - u * u).sqrt();
    for far in [19.0, 2_147_483_648.0] {
        let tool = cylinder([4.0, -far, 27.0], [0.0, 1.0, 0.0], 11.0, far + 40.0);
        let body = |deep: f64| cut(&patched([16.15, 16.3], deep), &tool);
        let fill = between(3.25, |_, _| 0.0, end);
        let what = format!("a frame {far} away");
        // the check of a body with a frame this far away did not end in ten minutes, so there by volume alone
        let ask = if far < 100.0 {
            told
        } else {
            |w: &str, p, a: &Brep, v, b: &Brep| drop(answered(w, p, a, v, b))
        };
        ask(&what, [4.0, 0.0, 6.0], &body(0.8), fill, &body(0.3));
    }
}

/// Short of the work the round takes, the answer is that the budget is spent: never that the ball does
/// not rest, though the check's own extrusion or Boolean ran out.
#[test]
fn a_round_short_of_its_budget_says_so() {
    let (b, _) = part(
        &Place {
            turn: 0.6131,
            ..HOME
        },
        SLOT,
        &[1.0],
        8.0,
    );
    let at = Place {
        turn: 0.6131,
        ..HOME
    };
    let on = |grant: u64| {
        let settings = Settings::new().with_budget(grant);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: feet(&b, &at, &[1.0]),
            size: Size::Radius(mm(3.25)),
            section: Section::Circle,
        };
        blend(&b, &[ask], &mut cx).map(|d| d.done.report.work)
    };
    // the grant that is enough: a step's own share of it is told at once, so more than what is reported
    let mut enough = on(u64::MAX).unwrap();
    while on(enough).is_err() {
        enough *= 2;
    }
    for i in 1..60 {
        let grant = enough * i / 60;
        if let Err(e) = on(grant) {
            assert_eq!(
                e.kind(),
                scx_num::error::ErrorKind::Exhausted,
                "{grant} of {enough}: {e}"
            );
        }
    }
}
