// Written for solidcorex. Apache-2.0.
//! A slot's top edge and its upright edge rounded beside a groove (row `PF14120`, issue #4831).
//!
//! The round wider than the strip between the slot and the groove, along the groove's whole length, is
//! held on the groove's rim (Brett, D123). The other one leaves the strip only where the groove passes it, and
//! ends on the held round: its rail stops at the groove's far wall before it comes to that round's
//! surface, and it was refused, `RibNeedsGeneral`, in one call and in two.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, blend};
use scx_brep::op::{PlainCx, Proofs};
use scx_brep::{Brep, Document};
use scx_num::vector3d::Point3;

use crate::sc::b3::{block, cut, edges_at, full_clean, p3, round_ask, vol};

/// The slot's wall on the picked side, its floor, and the block's size.
const WALL: f64 = 23.0;
const FLOOR: f64 = 30.0;
const SIZE: [f64; 3] = [40.0, 40.0, 36.0];

/// A groove beside the slot: down the whole front, or along the whole top.
#[derive(Debug, Clone, Copy)]
struct Groove {
    front: bool,
    /// The strip between the slot and the groove, the groove's width and its depth.
    strip: f64,
    wide: f64,
    deep: f64,
}

/// The same part, or its mirror image in the slot's middle plane `x = 20`.
fn at(mirrored: bool, [x, y, z]: [f64; 3]) -> [f64; 3] {
    [if mirrored { 40.0 - x } else { x }, y, z]
}

fn cuboid(mirrored: bool, a: [f64; 3], b: [f64; 3]) -> Brep {
    let (a, b) = (at(mirrored, a), at(mirrored, b));
    let low = [a[0].min(b[0]), a[1], a[2]];
    block(low, [a[0].max(b[0]), b[1], b[2]])
}

impl Groove {
    fn part(self, mirrored: bool) -> Brep {
        let body = cuboid(mirrored, [0.0; 3], SIZE);
        let slot = cuboid(mirrored, [17.0, -5.0, FLOOR], [WALL, 50.0, 50.0]);
        let [near, far] = [WALL + self.strip, WALL + self.strip + self.wide];
        let groove = if self.front {
            cuboid(mirrored, [near, -5.0, -5.0], [far, self.deep, 50.0])
        } else {
            cuboid(
                mirrored,
                [near, -5.0, SIZE[2] - self.deep],
                [far, 50.0, 50.0],
            )
        };
        cut(&cut(&body, &slot), &groove)
    }

    /// The volume with the top edge rounded `top` and the upright one `up`, by hand. At the distance `x`
    /// from the slot's wall each round takes a strip along its edge as deep as its arc stands there. The
    /// one that is as long as the groove is held on the groove's rim where it is wider than the strip;
    /// the other takes nothing where the groove is. Where both pass, they share the product.
    fn volume(self, [top, up]: [f64; 2]) -> f64 {
        let (height, length) = (SIZE[2] - FLOOR, SIZE[1]);
        let (held, free) = if self.front {
            ((up, height), (top, length))
        } else {
            ((top, length), (up, height))
        };
        let n = self.strip;
        // the held ball's centre from its face: on the rim at `n`, or touching the face
        let centre = if held.0 > n {
            (held.0 * held.0 - (held.0 - n) * (held.0 - n)).sqrt()
        } else {
            held.0
        };
        let arc = |r: f64, x: f64| (r * r - (r - x) * (r - x)).max(0.0).sqrt();
        let took = |x: f64| {
            let a = if x < held.0.min(n) {
                (centre - arc(held.0, x)).max(0.0)
            } else {
                0.0
            };
            let b = if x < free.0 {
                free.0 - arc(free.0, x)
            } else {
                0.0
            };
            let gap = if x > n && x < n + self.wide {
                self.deep
            } else {
                0.0
            };
            a * held.1 + b * (free.1 - gap) - a * b
        };
        // `x = s^2` takes the arcs' roots at the wall out of the sum
        let mut ends = [0.0, n, n + self.wide, held.0.min(n), free.0];
        ends.sort_by(f64::total_cmp);
        let mut sum = 0.0;
        for (a, b) in ends.iter().zip(ends.iter().skip(1)) {
            // just inside either end, where a strip begins or stops
            let (a, b) = (a.sqrt() + 1e-12, b.sqrt() - 1e-12);
            if a >= b {
                continue;
            }
            let (steps, f) = (2000, |s: f64| 2.0 * s * took(s * s));
            let h = (b - a) / f64::from(steps);
            let inner: f64 = (1..steps)
                .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
                .sum();
            sum += h / 3.0 * (f(a) + inner + f(b));
        }
        let along = if self.front { SIZE[2] } else { SIZE[1] };
        let part = SIZE.iter().product::<f64>()
            - (WALL - 17.0) * height * length
            - self.wide * self.deep * along;
        part - sum
    }
}

/// The top edge and the upright one.
fn picks(mirrored: bool) -> [Point3; 2] {
    [[WALL, 20.0, 36.0], [WALL, 0.0, 33.0]].map(|p| {
        let [x, y, z] = at(mirrored, p);
        p3(x, y, z)
    })
}

/// `bare`: splines are taken as they are, none read as the plane it is.
fn blended(
    b: &Brep,
    asks: &[BlendAsk],
    (proofs, bare): (Proofs, bool),
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = scx_brep::op::Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(bare);
    let (mut scratch, stop) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    blend(b, asks, &mut cx).map(|d| d.done.body)
}

fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Blends `b` in every way asked and lists what is off `want`.
fn judge(
    what: &str,
    made: Result<Brep, InsertError>,
    want: f64,
    tol: f64,
    wrong: &mut Vec<String>,
) {
    match made {
        Err(e) => wrong.push(format!("{what}: {e:?}")),
        Ok(b) => {
            let off = vol(&b) - want;
            println!("{what}: {want:.6} {off:.2e}");
            if off.abs() > tol {
                wrong.push(format!("{what}: off by {off:.6} of {want:.6}"));
            }
            full_clean(&b, what);
        }
    }
}

/// The issue's part, sizes on both sides of the strip's width, either side of the slot, as closed
/// forms and as splines, those read as the planes they are or not.
#[test]
fn both_edges_of_a_slot_beside_a_groove_are_rounded_in_one_call() {
    let g = Groove {
        front: true,
        strip: 2.5,
        wide: 2.0,
        deep: 2.0,
    };
    assert!((g.volume([3.0; 2]) - 55_930.347_6).abs() < 1e-3);
    let mut wrong = Vec::new();
    for mirrored in [false, true] {
        let exact = g.part(mirrored);
        for (kind, b, tol, bare) in [
            ("exact", exact.clone(), 1e-6, false),
            ("nets", nets(&exact), 1e-3, false),
            ("bare nets", nets(&exact), 1e-3, true),
        ] {
            for r in [2.0, 2.5, 2.500_02, 2.6, 3.0, 4.0, 4.4] {
                // (a hair wider than the strip is still refused there, by how the part is placed)
                if bare && r == 2.500_02 {
                    continue;
                }
                let asks = [round_ask(edges_at(&b, &picks(mirrored)), r)];
                for proofs in BOTH {
                    let what = format!("{kind}, mirrored {mirrored}, r {r}, {proofs:?}");
                    judge(
                        &what,
                        blended(&b, &asks, (proofs, bare)),
                        g.volume([r; 2]),
                        tol,
                        &mut wrong,
                    );
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Grooves down the front and along the top, sizes alike and unlike, asked in one call and with
/// the held one first.
#[test]
fn a_round_ends_on_one_held_on_a_groove_s_rim() {
    let mut wrong = Vec::new();
    for front in [true, false] {
        for (strip, wide, deep) in [
            (1.0, 3.5, 1.0),
            (1.0, 7.0, 2.0),
            (2.5, 2.0, 2.0),
            (2.5, 7.0, 1.0),
        ] {
            let g = Groove {
                front,
                strip,
                wide,
                deep,
            };
            let b = g.part(false);
            for size @ [top, up] in [[1.5, 1.5], [2.7, 2.7], [2.6, 3.0], [3.0, 2.6], [2.6, 4.0]] {
                let [t, u] = picks(false);
                let ask = |b: &Brep, p, r| round_ask(edges_at(b, &[p]), r);
                let [first, last] = if front {
                    [(u, up), (t, top)]
                } else {
                    [(t, top), (u, up)]
                };
                let what = format!("{g:?}, {size:?}");
                let want = g.volume(size);
                let asks = [ask(&b, t, top), ask(&b, u, up)];
                judge(
                    &format!("{what}, one call"),
                    blended(&b, &asks, (Proofs::Prove, false)),
                    want,
                    1e-6,
                    &mut wrong,
                );
                let asks = [ask(&b, u, up), ask(&b, t, top)];
                judge(
                    &format!("{what}, turned"),
                    blended(&b, &asks, (Proofs::Sample, false)),
                    want,
                    1e-6,
                    &mut wrong,
                );
                let half =
                    blended(&b, &[ask(&b, first.0, first.1)], (Proofs::Prove, false)).unwrap();
                let made = blended(&half, &[ask(&half, last.0, last.1)], (Proofs::Prove, false));
                judge(&format!("{what}, two calls"), made, want, 1e-6, &mut wrong);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A grant too short for the whole is told as one, wherever it runs out, down to one unit short; a stop
/// is told as a stop.
#[test]
fn a_short_grant_is_told_as_one_there_too() {
    let g = Groove {
        front: true,
        strip: 2.5,
        wide: 2.0,
        deep: 2.0,
    };
    let (b, doc) = (g.part(false), Document::default());
    for r in [2.0, 3.0] {
        let asks = [round_ask(edges_at(&b, &picks(false)), r)];
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = blend(&b, &asks, &mut own.cx(&doc));
            (made.map(|_| ()), own.charged())
        };
        let (made, whole) = run(1 << 40);
        assert!(made.is_ok(), "{made:?}");
        // the least grant that builds it
        let (mut short, mut enough) = (0, 4 * whole);
        while enough - short > 1 {
            let grant = short + (enough - short) / 2;
            match run(grant).0 {
                Ok(()) => enough = grant,
                Err(e) => {
                    assert_eq!(
                        e.kind(),
                        scx_num::error::ErrorKind::Exhausted,
                        "r {r}, {grant} of {whole}: {e:?}"
                    );
                    short = grant;
                }
            }
        }
        println!("r {r}: charged {whole}, needs {enough}");
        for grant in (0..40).map(|i| enough * i / 40) {
            let (made, _) = run(grant);
            assert!(
                matches!(&made, Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted),
                "r {r}, {grant} of {enough}: {made:?}"
            );
        }
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        stop.set();
        let trace = scx_brep::op::NoTrace;
        let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
        let made = blend(&b, &asks, &mut cx).map(|_| ());
        assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
    }
}
