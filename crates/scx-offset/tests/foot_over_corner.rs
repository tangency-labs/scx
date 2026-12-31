// Written for solidcorex. Apache-2.0.
//! A plate's side moved beside a boss whose foot blend runs out over the plate's rounded corner
//! (solidcore's #39443 and #41009). The corner goes along with its side and cuts the foot where it
//! now stands: the part made in that place.
//!
//! **Truth.** The plate, the boss, and the foot summed over the circles about the boss's axis: the
//! round is `f (1 - cos a)` high at `b + f (1 - sin a)` from it, the chamfer `f (1 - u)` at `b + f u`,
//! over the part of each circle on the plate. The circle of radius `r`, its middle `s` from the
//! corner's, leaves the corner's circle, radius `c`, where the cosine of the angle from the line
//! through both is `(c^2 - s^2 - r^2) / (2 s r)`. The corner is a quarter of that circle: a boss
//! whose axis lies past an end of it loses nothing there. Every foot here is clear of the plate's
//! straight sides. No kernel result is in it.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath::{acos, cos, sin};
use scx_offset::{Join, offset_faces};

use crate::sc_b12::{
    block, chamfer, cut, cylinder, face_at, fillet, mm, rel, sound, union, vol, with_cx,
};

/// A boss of radius `b`, `h` high at (`x`, `y`), its foot blended `f`.
#[derive(Clone, Copy, Debug)]
struct Boss {
    b: f64,
    h: f64,
    f: f64,
    x: f64,
    y: f64,
    chamfered: bool,
}

/// A plate `l` by `w` about the origin, `t` thick, its corners rounded `c`, and its bosses, each near
/// a corner of its +x side.
#[derive(Debug)]
struct Plate<'b> {
    l: f64,
    w: f64,
    t: f64,
    c: f64,
    bosses: &'b [Boss],
}

impl Plate<'_> {
    fn made(&self) -> Brep {
        let (x, y) = (self.l / 2.0, self.w / 2.0);
        let mut b = block([-x, -y, 0.0], [self.l, self.w, self.t]);
        for [x, y] in [[x, y], [x, -y], [-x, y], [-x, -y]] {
            b = fillet(&b, &[[x, y, self.t / 2.0]], self.c);
        }
        for o in self.bosses {
            let up = [0.0, 0.0, 1.0];
            b = union(&b, &cylinder([o.x, o.y, self.t - 1.0], up, o.b, o.h + 1.0));
            let blend = if o.chamfered { chamfer } else { fillet };
            b = blend(&b, &[[o.x - o.b, o.y, self.t]], o.f);
        }
        b
    }

    /// The volume with the +x side moved out by `d`.
    fn volume(&self, d: f64) -> f64 {
        const N: u32 = 20_000;
        let mut v = ((self.l + d) * self.w - (4.0 - PI) * self.c * self.c) * self.t;
        for o in self.bosses {
            v += PI * o.b * o.b * o.h;
            let (dx, dy) = (
                o.x - (self.l / 2.0 + d - self.c),
                o.y.abs() - (self.w / 2.0 - self.c),
            );
            let s = (dx * dx + dy * dy).sqrt();
            let beside_corner = dx > 0.0 && dy > 0.0;
            for i in 0..N {
                let u = (f64::from(i) + 0.5) / f64::from(N);
                let a = u * PI / 2.0;
                let (r, high, wide) = if o.chamfered {
                    (o.b + o.f * u, o.f * (1.0 - u), o.f)
                } else {
                    let wide = o.f * cos(a) * PI / 2.0;
                    (o.b + o.f * (1.0 - sin(a)), o.f * (1.0 - cos(a)), wide)
                };
                let past = (self.c * self.c - s * s - r * r) / (2.0 * s * r);
                let off = if beside_corner && past < 1.0 {
                    acos(past.max(-1.0))
                } else {
                    0.0
                };
                v += high * r * 2.0 * (PI - off) * wide / f64::from(N);
            }
        }
        v
    }

    /// The +x side moved by each of `by`: the right volume, a clean body, and as many faces as
    /// the part made there.
    fn moves(&self, by: &[f64]) {
        let part = self.made();
        assert!(rel(vol(&part), self.volume(0.0)) < 1e-9, "{self:?}");
        for &d in by {
            let side = face_at(&part, [self.l / 2.0, 0.0, self.t / 2.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{self:?} by {d}, {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = offset_faces(&part, &[(side, mm(d))], Join::Extend, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                sound("moved", &made);
                let (got, want) = (vol(&made), self.volume(d));
                assert!(rel(got, want) < 1e-9, "{what}: {got}, not {want}");
                assert_eq!(made.faces().len(), part.faces().len(), "{what}");
            }
        }
    }
}

const fn boss(b: f64, h: f64, f: f64, [x, y]: [f64; 2]) -> Boss {
    Boss {
        b,
        h,
        f,
        x,
        y,
        chamfered: false,
    }
}

#[test]
fn a_side_moves_beside_a_foot_round_over_its_corner() {
    let plate = |l, w, t, c, o: Boss, by: &[f64]| {
        let bosses = &[o];
        Plate { l, w, t, c, bosses }.moves(by);
    };
    let o = boss(5.77, 11.63, 1.208, [20.453, 19.777]);
    plate(55.4, 53.7, 6.74, 8.01, o, &[0.263, 1.5, -0.1]);
    // the corner cuts the foot only just
    let o = boss(4.53, 8.0, 0.508, [9.099, 12.545]);
    plate(35.0, 36.44, 4.54, 11.28, o, &[-0.578, 0.4]);
}

#[test]
fn a_side_moves_between_two_foot_rounds_over_its_corners() {
    let o = boss(3.443, 8.0, 1.374, [19.862, 18.193]);
    let bosses = &[o, Boss { y: -o.y, ..o }];
    let (l, w, t, c) = (52.47, 48.49, 7.67, 9.92);
    Plate { l, w, t, c, bosses }.moves(&[-1.248, 0.8]);
}

#[test]
fn a_side_moves_beside_a_foot_chamfer_over_its_corner() {
    for (l, w, t, c, o, d) in [
        (
            46.52,
            38.41,
            6.88,
            10.63,
            boss(6.754, 8.0, 0.957, [14.915, 11.247]),
            -0.412,
        ),
        (
            38.83,
            52.52,
            4.95,
            10.52,
            boss(3.797, 8.0, 0.407, [14.559, 18.839]),
            -0.218,
        ),
        (
            38.07,
            33.13,
            4.73,
            9.86,
            boss(4.982, 8.0, 1.255, [11.873, 10.018]),
            0.245,
        ),
    ] {
        let bosses = &[Boss {
            chamfered: true,
            ..o
        }];
        Plate { l, w, t, c, bosses }.moves(&[d]);
    }
}

/// The shape of <https://github.com/tangency-labs/scx/issues/2681>: the foot runs over the corner by
/// about 0.5 and stays clear of the straight sides. The volumes, before the move, 0.4 in and 0.4
/// out, are the truth above, written out.
#[test]
fn a_side_moves_in_and_out_beside_a_foot_of_1_over_a_corner_of_11() {
    for (chamfered, before, inward, outward) in [
        (true, 16730.6957, 16601.2429, 16859.3393),
        (false, 16718.0581, 16589.6005, 16846.1712),
    ] {
        let bosses = &[Boss {
            chamfered,
            ..boss(7.0, 10.0, 1.0, [16.5, 11.5])
        }];
        let (l, w, t, c) = (50.0, 40.0, 8.0, 11.0);
        let plate = Plate { l, w, t, c, bosses };
        for (d, want) in [(0.0, before), (-0.4, inward), (0.4, outward)] {
            let by_hand = plate.volume(d);
            assert!((by_hand - want).abs() < 1e-4, "{d}: {by_hand}, not {want}");
        }
        plate.moves(&[-0.4, 0.4]);
    }
}

/// A hole or a slot cuts the foot on its far side, which a new blend would not put back: the foot
/// stays on. The side moves out so far that the corner stands clear of the foot, and the cut is as
/// it was.
///
/// By hand: the foot runs 0.1 over the plate's side at y = 25 too, 8.1 from the boss's axis, so a
/// circle of radius `r` in it loses `2 acos(8.1 / r)`. Its height at `r = 8.2 - 1.2 sin a` is
/// `1.2 (1 - cos a)`.
#[test]
fn a_foot_with_a_hole_or_a_slot_in_it_stays_on_as_the_side_moves_clear_of_it() {
    const N: u32 = 20_000;
    let bosses = &[boss(7.0, 6.0, 1.2, [11.5, 16.9])];
    let (l, w, t, c) = (40.0, 50.0, 8.0, 9.0);
    let whole = Plate { l, w, t, c, bosses }.made();
    let mut clear = (42.0 * 50.0 - (4.0 - PI) * 81.0) * 8.0 + PI * 49.0 * 6.0;
    for i in 0..N {
        let a = (f64::from(i) + 0.5) / f64::from(N) * PI / 2.0;
        let r = 8.2 - 1.2 * sin(a);
        let lost = if r > 8.1 { acos(8.1 / r) } else { 0.0 };
        let area = 1.2 * (1.0 - cos(a)) * 1.2 * cos(a) * PI / 2.0 / f64::from(N);
        clear += area * r * 2.0 * (PI - lost);
    }
    for tool in [
        cylinder([4.5, 16.9, -1.0], [0.0, 0.0, 1.0], 1.0, 30.0),
        block([-0.5, 16.4, 7.5], [8.0, 1.0, 10.0]),
    ] {
        let part = cut(&whole, &tool);
        let taken = vol(&whole) - vol(&part);
        assert!(taken > 10.0, "{taken}");
        let side = face_at(&part, [20.0, 0.0, 4.0]);
        let made = with_cx(|cx| offset_faces(&part, &[(side, mm(2.0))], Join::Extend, cx))
            .unwrap()
            .body;
        sound("moved", &made);
        let (got, want) = (vol(&made), clear - taken);
        assert!(rel(got, want) < 1e-7, "{got}, not {want}");
    }
}

/// The side comes in under the boss: what is left of the boss's edge on the plate is several arcs. The
/// foot went back on one of them alone and left the others sharp (4 to 42 mm3 short, clean). It is asked
/// on every arc, and where the blend can't be made on all of them the move is refused.
#[test]
fn a_foot_is_not_put_back_on_one_arc_of_its_edge_alone() {
    let foot = |b, h, f, [x, y]: [f64; 2], chamfered| Boss {
        b,
        h,
        f,
        x,
        y,
        chamfered,
    };
    let round = [foot(7.9, 6.5, 0.6, [21.5, 18.8], false)];
    let bevel = [foot(5.6, 11.0, 1.8, [12.3, 22.8], true)];
    let plate = |l, w, c, bosses| Plate {
        l,
        w,
        t: 5.0,
        c,
        bosses,
    };
    for (plate, d) in [
        (plate(60.0, 54.0, 9.0, &round), -1.5),
        (plate(40.0, 58.0, 7.0, &bevel), -2.6),
    ] {
        let part = plate.made();
        let side = face_at(&part, [plate.l / 2.0, 0.0, 2.5]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match offset_faces(&part, &[(side, mm(d))], Join::Extend, cx) {
                Err(scx_offset::OffsetError::Reblend(_)) => {}
                other => panic!("{proofs:?} {plate:?}: {:?}", other.map(|m| vol(&m.body))),
            }
        }
    }
}
