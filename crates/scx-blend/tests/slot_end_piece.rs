// Written for solidcorex. Apache-2.0.
//! One piece of an edge parted by a slot whose flat side goes on in its round end, or its round end
//! in a flat side, within the blend's reach (row `PF10564`). The blend ends on both, and takes the
//! same whether the piece past the slot is asked too.
//!
//! The slot is every point within its half width of a line, so at a depth `t` it covers one stretch
//! of `x`, and the pieces end where that stretch does. The blend takes `h(t)` in from the front
//! there: `r - t` for a chamfer, `r - sqrt(r^2 - (r - t)^2)` for a round. What it takes off a piece
//! is `h` times the length left, by Simpson's rule over `s`, `t = s^2`: nothing of the kernel's.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Blended, InsertError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::sc::b5::{chamfer_ask, moved, round_ask};
use crate::sc::{arc, block, cut, edge_at, frame, line, mm, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A slot through a block 60 by 30 by 10 from front to back: its line from `low`, x and depth under
/// the top, `long` on at `turn` over the level, `half` to either side.
#[derive(Debug, Clone, Copy)]
struct Slot {
    low: [f64; 2],
    turn: f64,
    long: f64,
    half: f64,
}

impl Slot {
    /// How far x at the depth `t` is from the slot's line, less its half width.
    fn off(&self, x: f64, t: f64) -> f64 {
        let (c, s) = (fmath::cos(self.turn), fmath::sin(self.turn));
        let (dx, up) = (x - self.low[0], self.low[1] - t);
        let along = (dx * c + up * s).clamp(0.0, self.long);
        fmath::hypot(dx - along * c, up - along * s) - self.half
    }

    /// The stretch of x it covers at the depth `t`; `None` under its bottom.
    fn covers(&self, t: f64) -> Option<[f64; 2]> {
        let (c, s) = (fmath::cos(self.turn), fmath::sin(self.turn));
        // the line's own point nearest that depth
        let up = ((self.low[1] - t) / s).clamp(0.0, self.long);
        let mid = self.low[0] + up * c;
        if self.off(mid, t) >= 0.0 {
            return None;
        }
        Some([-20.0, 20.0].map(|far| {
            let (mut inside, mut out) = (mid, mid + far);
            for _ in 0..60 {
                let x = 0.5 * (inside + out);
                if self.off(x, t) < 0.0 {
                    inside = x;
                } else {
                    out = x;
                }
            }
            0.5 * (inside + out)
        }))
    }

    /// What the blend of size `r` takes off the left piece and off the right one.
    fn takes(&self, round: bool, r: f64) -> [f64; 2] {
        taken(|t| self.covers(t).unwrap(), round, r)
    }

    fn body(&self) -> Brep {
        let (c, s) = (fmath::cos(self.turn), fmath::sin(self.turn));
        let (a, z) = (self.low[0], 10.0 - self.low[1]);
        let (b, y) = (a + self.long * c, z + self.long * s);
        let [u, v] = [s * self.half, c * self.half];
        let outline = vec![
            line([a + u, z - v], [b + u, y - v]),
            arc([b, y], self.half, self.turn - FRAC_PI_2, PI),
            line([b - u, y + v], [a - u, z + v]),
            arc([a, z], self.half, self.turn + FRAC_PI_2, PI),
        ];
        through(outline)
    }
}

/// The block 60 by 30 by 10 with `outline`, in x and z, cut through from front to back.
fn through(outline: Vec<Segment>) -> Brep {
    let tool = with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(-40.0), mm(10.0)), cx)
            .unwrap()
            .body
    });
    cut(&block([0.0; 3], [60.0, 30.0, 10.0]), &tool)
}

/// What the blend of size `r` takes off the pieces left and right of an opening that covers
/// `covers(t)` at the depth `t`.
fn taken(covers: impl Fn(f64) -> [f64; 2], round: bool, r: f64) -> [f64; 2] {
    let n = 4000_u32;
    let mut sum = [0.0; 2];
    for i in 0..=n {
        let s = r.sqrt() * f64::from(i) / f64::from(n);
        let t = s * s;
        let h = if round {
            r - (r * r - (r - t) * (r - t)).max(0.0).sqrt()
        } else {
            r - t
        };
        let w = match i {
            0 => 1.0,
            i if i == n => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let [a, b] = covers(t);
        sum[0] += w * h * a * 2.0 * s;
        sum[1] += w * h * (60.0 - b) * 2.0 * s;
    }
    sum.map(|v| v * r.sqrt() / f64::from(n) / 3.0)
}

fn blended(
    b: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    promotes: bool,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, asks, &BlendOptions::default(), &mut cx)
}

/// What the blend takes off either piece alone, and off both in one ask and in two, against `truth`:
/// the differences told, or the refusal.
fn told(
    body: &Brep,
    at: &Affine,
    promotes: bool,
    round: bool,
    r: f64,
    truth: [f64; 2],
) -> Vec<String> {
    let pick = |x: f64| {
        let p = at.apply(Point3::new(x, 0.0, 10.0));
        edge_at(body, [p.x, p.y, p.z])
    };
    let (left, right) = (pick(2.0), pick(58.0));
    let ask = |edges| {
        if round {
            round_ask(edges, r)
        } else {
            chamfer_ask(edges, r)
        }
    };
    let mut out = Vec::new();
    for (name, asks, want) in [
        ("left", vec![ask(vec![left])], truth[0]),
        ("right", vec![ask(vec![right])], truth[1]),
        ("both", vec![ask(vec![left, right])], truth[0] + truth[1]),
        (
            "two asks",
            vec![ask(vec![right]), ask(vec![left])],
            truth[0] + truth[1],
        ),
    ] {
        for proofs in MODES {
            match blended(body, &asks, proofs, promotes) {
                Ok(done) => {
                    let took = vol(body) - vol(&done.done.body);
                    let clean = with_cx(|cx| {
                        scx_check::check(&done.done.body, cx, scx_check::Scope::Full).unwrap()
                    })
                    .is_clean();
                    if (took - want).abs() > 3e-6 || !clean {
                        out.push(format!(
                            "{name} {proofs:?}: {took:.6} for {want:.6}, clean {clean}"
                        ));
                    }
                }
                Err(e) => out.push(format!(
                    "{name} {proofs:?}: refused {}",
                    format!("{e:?}").chars().take(160).collect::<String>()
                )),
            }
        }
    }
    out
}

const fn slot(degrees: f64, depth: f64, long: f64, half: f64) -> Slot {
    Slot {
        low: [30.0, depth],
        turn: degrees * PI / 180.0,
        long,
        half,
    }
}

/// The slot of the report: the round of 1 leaves its flat side 0.707 under the top.
const REPORTED: Slot = Slot {
    low: [28.586, 2.414],
    turn: FRAC_PI_4,
    long: 2.828 * SQRT_2,
    half: 3.0,
};

/// Both blends of size `r` on `body`, the slot's own or a copy of it moved by `at`.
fn both_kinds(slot: &Slot, body: &Brep, at: &Affine, promotes: bool, r: f64) {
    for round in [true, false] {
        let wrong = told(body, at, promotes, round, r, slot.takes(round, r));
        assert!(
            wrong.is_empty(),
            "{slot:?} round {round} {r}, promotes {promotes}: {wrong:#?}"
        );
    }
}

#[test]
fn a_piece_at_a_slot_ends_on_its_flat_side_and_its_round_end() {
    let [left, right] = REPORTED.takes(true, 1.0);
    assert!((left - 5.695_502).abs() < 1e-6 && (right - 5.506_874).abs() < 1e-6);
    for (slot, r) in [
        (REPORTED, 1.0),
        (REPORTED, 3.0),
        (slot(30.0, 1.2, 6.0, 1.5), 2.0),
        (slot(60.0, 4.0, 3.0, 2.0), 3.0),
        (slot(120.0, 0.6, 6.0, 0.8), 1.0),
    ] {
        both_kinds(&slot, &slot.body(), &Affine::IDENTITY, true, r);
    }
}

#[test]
fn a_turned_piece_at_a_slot_ends_as_the_drawn_one() {
    let at = Affine::rotation(Point3::new(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    both_kinds(&REPORTED, &moved(&REPORTED.body(), &at), &at, true, 1.0);
}

/// With every face a net, read as its form or not.
#[test]
fn a_piece_at_a_slot_of_nets_ends_as_the_drawn_one() {
    let drawn = REPORTED.body();
    let all: Vec<_> = drawn.faces().map(scx_brep::Face::id).collect();
    let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
    for promotes in [true, false] {
        both_kinds(&REPORTED, &nets, &Affine::IDENTITY, promotes, 3.0);
    }
}

/// A notch of flats, each side in two: 45 degrees and 10 off the upright, turning 0.6 under the
/// top; the left one leans the more above that, the right one below.
#[test]
fn a_piece_at_a_notch_ends_on_both_flats_of_its_side() {
    let (turn, tan) = (0.6, fmath::tan(10.0_f64.to_radians()));
    let covers = |t: f64| {
        let (above, below) = (t.min(turn), (t - turn).max(0.0));
        [27.0 + above + below * tan, 33.0 + above * tan + below]
    };
    let [low, mid] = [5.0, turn].map(covers);
    let outline = [
        [25.0, 12.0],
        [mid[0], 10.0 - turn],
        [low[0], 5.0],
        [low[1], 5.0],
        [mid[1], 10.0 - turn],
        [33.0 - 2.0 * tan, 12.0],
    ];
    let body = through(crate::sc::polygon(&outline));
    for (round, r) in [(true, 0.61), (true, 1.0), (false, 1.0), (true, 3.0)] {
        let wrong = told(
            &body,
            &Affine::IDENTITY,
            true,
            round,
            r,
            taken(covers, round, r),
        );
        assert!(wrong.is_empty(), "round {round} {r}: {wrong:#?}");
    }
}

/// A cut three wide at every depth, its sides at 45 degrees to the depth 0.25 and then on to
/// `d + 27` at the depth 1.
fn kinked(d: f64) -> (Brep, impl Fn(f64) -> [f64; 2] + Copy) {
    let covers = move |t: f64| {
        let x = 27.0 + t.min(0.25) + (t - 0.25).max(0.0) * (d - 0.25) / 0.75;
        [x, x + 3.0]
    };
    let a = 27.25 + (d - 0.25) / 0.75;
    let outline = [
        [25.0, 12.0],
        [27.25, 9.75],
        [a, 8.75],
        [a + 3.0, 8.75],
        [30.25, 9.75],
        [28.0, 12.0],
    ];
    (through(crate::sc::polygon(&outline)), covers)
}

/// One piece at the fold of an opening's side, sharper the larger `d`: right where the blend ends on
/// both flats, else refused as [`BesideWhy::Folds`]; in both modes, drawn and as nets, read as planes or
/// not. On this test's own stack: a flat end past such a fold was cut again on the part it was cut on,
/// without end (the right piece at 1.1 and 2.95).
#[test]
fn a_piece_at_a_folded_side_is_right_or_refused() {
    for (d, right) in [
        (1.1, [true, true]),
        (2.95, [false, true]),
        (5.0, [false, false]),
        (8.99, [false, false]),
        (9.01, [false, false]),
    ] {
        let (drawn, covers) = kinked(d);
        let all: Vec<_> = drawn.faces().map(scx_brep::Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
        let bodies = [(&drawn, true), (&nets, true), (&nets, false)];
        for ((body, promotes), x, i) in bodies.into_iter().flat_map(|b| [(b, 2.0, 0), (b, 58.0, 1)])
        {
            let e = edge_at(body, [x, 0.0, 10.0]);
            for round in [false, true] {
                let want = taken(covers, round, 1.0)[i];
                let ask = if round {
                    round_ask(vec![e], 1.0)
                } else {
                    chamfer_ask(vec![e], 1.0)
                };
                for proofs in MODES {
                    let made = blended(body, core::slice::from_ref(&ask), proofs, promotes);
                    let what =
                        format!("{d} at {x}, promotes {promotes}, round {round}, {proofs:?}");
                    if right[i] {
                        let made = made.unwrap().done.body;
                        let took = vol(body) - vol(&made);
                        assert!((took - want).abs() < 3e-6, "{what}: {took} for {want}");
                        // its end's lowest corner is on the flat past the fold, where a closed body
                        // that ends on the first flat's plane, clean under Full, is 0.75 |m1 - m2| /
                        // sqrt(1 + m2^2) off it
                        let (m1, m2) = (1.0, (d - 0.25) / 0.75);
                        let x0 = [27.25, 30.25][i];
                        let off = made
                            .vertices()
                            .map(scx_brep::Vertex::point)
                            .filter(|v| v.y.abs() < 1e-9 && (v.z - 9.0).abs() < 1e-6)
                            .map(|v| (v.x - x0 - m2 * 0.75).abs() / fmath::hypot(1.0, m2))
                            .fold(f64::INFINITY, f64::min);
                        let first = 0.75 * (m1 - m2).abs() / fmath::hypot(1.0, m2);
                        assert!(first > 0.05 && off < 5e-6, "{what}: {off} of {first}");
                    } else {
                        let why = made.map(|m| m.done.body).unwrap_err();
                        let named = matches!(why, InsertError::BesideOpening { edge, why: BesideWhy::Folds, .. } if edge == e);
                        assert!(named, "{what}: {why:?}");
                    }
                }
            }
        }
    }
}

/// A slot whose level floor the blend's lower rail runs along, and one whose floor it passes under:
/// the first ends on the slot, the other on the plane of its side carried on under the floor, refused
/// where the faces are nets not read as planes.
#[test]
fn a_rail_along_a_slots_floor_or_under_it_ends_as_drawn() {
    let covers = |t: f64| [27.0 + 0.3 * t, 33.0 - 0.3 * t];
    for floor in [1.0, 0.4] {
        let [a, b] = covers(floor);
        let body = through(crate::sc::polygon(&[
            [26.4, 12.0],
            [a, 10.0 - floor],
            [b, 10.0 - floor],
            [33.6, 12.0],
        ]));
        let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body;
        for (body, promotes) in [(&body, true), (&nets, true), (&nets, false)] {
            for (x, i) in [(2.0, 0), (58.0, 1)] {
                let ask = [chamfer_ask(vec![edge_at(body, [x, 0.0, 10.0])], 1.0)];
                let want = taken(covers, false, 1.0)[i];
                for proofs in MODES {
                    let what = format!("floor {floor}, at {x}, promotes {promotes}, {proofs:?}");
                    let made = blended(body, &ask, proofs, promotes);
                    // under a floor with nets not read as planes there is no flat to end on
                    if !promotes && floor < 1.0 {
                        assert!(made.is_err(), "{what}");
                        continue;
                    }
                    let done = made.unwrap().done;
                    let took = vol(body) - vol(&done.body);
                    assert!((took - want).abs() < 3e-6, "{what}: {took} for {want}");
                }
            }
        }
    }
}

/// A slot whose round bottom the blend's lower rail only touches: the piece whose side leans over it
/// ends on the slot, the other is refused by the ordinary blend, never cut short. With the bottom
/// 1.8e-5 higher the rail passes under it by that and no more: whether it leaves the part there is not
/// told, and the other piece's blend, which ends on its flat side's plane then, says so.
#[test]
fn a_rail_that_touches_a_slots_round_bottom_is_right_or_says_so() {
    let unread = |b: &Blended| {
        let told = |w: &scx_brep::op::Warning| {
            matches!(w.kind, scx_brep::op::WarningKind::BlendEndUnread { .. })
        };
        b.done.report.warnings.iter().filter(|w| told(w)).count()
    };
    let touched = |up: f64| slot(60.0, 0.2 - up, 6.0, 0.8);
    let (drawn, higher) = (touched(0.0).body(), touched(1.8e-5).body());
    let covers = |t: f64| touched(0.0).covers(t.min(1.0 - 1e-9)).unwrap();
    for round in [false, true] {
        let ask = |body: &Brep, x: f64| {
            let e = vec![edge_at(body, [x, 0.0, 10.0])];
            [if round {
                round_ask(e, 1.0)
            } else {
                chamfer_ask(e, 1.0)
            }]
        };
        for proofs in MODES {
            let done = blended(&drawn, &ask(&drawn, 2.0), proofs, true).unwrap();
            let took = vol(&drawn) - vol(&done.done.body);
            let want = taken(covers, round, 1.0)[0];
            assert!((took - want).abs() < 3e-6, "{round}: {took} for {want}");
            assert_eq!(unread(&done), 0);
            let why = blended(&drawn, &ask(&drawn, 58.0), proofs, true).map(|b| b.done.body);
            assert!(matches!(why, Err(InsertError::Geom { .. })), "{why:?}");
            let told = blended(&higher, &ask(&higher, 58.0), proofs, true).unwrap();
            assert_eq!(unread(&told), 1);
        }
    }
}

/// A slot with a level floor 0.4 deep, and a bore under it on the far side, which the blend of 1 on the
/// near piece passes behind the floor: no end of that piece. With the bore under the near side
/// instead, past the plane that side is carried on in, there is nothing to cut the flat end in: refused,
/// where it was cut again without end. On this test's own stack.
#[test]
fn a_bore_under_a_slots_floor_is_no_end_of_the_piece_across_from_it() {
    let covers = |t: f64| [27.0 + 0.3 * t, 33.0 - 0.3 * t];
    let [a, b] = covers(0.4);
    let slotted = through(crate::sc::polygon(&[
        [26.4, 12.0],
        [a, 9.6],
        [b, 9.6],
        [33.6, 12.0],
    ]));
    // the far side's axis is where that side meets the depth 1, 0.3 nearer the middle
    let bore = crate::sc::cylinder([32.4, -5.0, 9.0], [0.0, 1.0, 0.0], 1.0, 40.0);
    let body = cut(&slotted, &bore);
    for proofs in MODES {
        let ask = |x: f64| [chamfer_ask(vec![edge_at(&body, [x, 0.0, 10.0])], 1.0)];
        let done = blended(&body, &ask(2.0), proofs, true).unwrap();
        let took = vol(&body) - vol(&done.done.body);
        let want = taken(covers, false, 1.0)[0];
        assert!((took - want).abs() < 3e-6, "{took} for {want}");
        let why = blended(&body, &ask(58.0), proofs, true).map(|b| b.done.body);
        assert!(
            matches!(
                why,
                Err(InsertError::BesideOpening {
                    why: BesideWhy::Folds,
                    ..
                })
            ),
            "{why:?}"
        );
    }
}
