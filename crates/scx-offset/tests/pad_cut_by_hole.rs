// Written for solidcorex. Apache-2.0.
//! Closed shells of a block with a small pad on top and a hole or slot that cuts the pad's side
//! (row `PF8975`; solidcore refuses some of them). Moved out by the wall, the hole's wall takes the thin
//! horns of the pad beside it, and at a thick wall the pad's whole column of the cavity.
//!
//! The truth is by hand. The cavity is the block moved in by the wall, less the hole grown by it,
//! with the pad's column on top: the pad's section moved in, less the grown hole's, three high
//! whatever the wall.
//!
//! Still refused, as by solidcore (row `PF9004`): a slot with a round end in the square pad, at walls
//! where the pad's side, moved, passes the end's axis. The slot's material has a step there, and its
//! offset does not carry the step's edge across the tangent edge from the round onto the flat wall.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_offset::{Join, shell};

use crate::sc_b12::{
    block, circle, cut, cylinder, extrude_xy, mm, solid_shells, sound, union, vol,
};

/// The hole's radius, and the slot's half width.
const R: f64 = 1.5;
/// The block's top, the pad's height on it, and how deep the blind hole goes.
const TOP: f64 = 20.0;
const HIGH: f64 = 3.0;
const DEEP: f64 = 8.0;

#[derive(Clone, Copy, Debug)]
enum Pad {
    /// 5 across and 4 deep, its cut side at y 22.
    Square,
    /// Radius 2, its near point at y 22.
    Round,
}

#[derive(Clone, Copy, Debug)]
enum Hole {
    Blind,
    Through,
    /// A blind slot with round ends, 5 long between their middles, that runs away from the pad.
    Slot,
}

/// The block and pad with the hole's axis at (25, 22 - d).
fn body(pad: Pad, hole: Hole, d: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let pad = match pad {
        Pad::Square => block([22.5, 22.0, TOP], [5.0, 4.0, HIGH]),
        Pad::Round => cylinder([25.0, 24.0, TOP], up, 2.0, HIGH),
    };
    let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
    let (y, floor) = (22.0 - d, TOP - DEEP);
    let tool = match hole {
        Hole::Blind => cylinder([25.0, y, floor], up, R, 30.0),
        Hole::Through => cylinder([25.0, y, -1.0], up, R, 40.0),
        Hole::Slot => {
            let ends = union(
                &extrude_xy(circle([25.0, y], R), floor, 42.0),
                &extrude_xy(circle([25.0, y - 5.0], R), floor, 42.0),
            );
            union(
                &ends,
                &block([25.0 - R, y - 5.0, floor], [2.0 * R, 5.0, 42.0 - floor]),
            )
        }
    };
    cut(&b, &tool)
}

/// The integral of `sqrt(r^2 - s^2)` from 0 to `s`.
fn half(r: f64, s: f64) -> f64 {
    let s = s.clamp(-r, r);
    0.5 * (s * (r * r - s * s).max(0.0).sqrt() + r * r * fmath::asin(s / r))
}

/// The area common to a disc of radius `r` about the origin and the box `|x| <= a, p <= y <= q`.
fn disc_in_box(r: f64, a: f64, p: f64, q: f64) -> f64 {
    let (p, q) = (p.clamp(-r, r), q.clamp(-r, r));
    let flat = (r * r - a * a).max(0.0).sqrt();
    let (lo, hi) = (p.clamp(-flat, flat), q.clamp(-flat, flat));
    2.0 * (half(r, q) - half(r, p)) - 2.0 * (half(r, hi) - half(r, lo)) + 2.0 * a * (hi - lo)
}

/// The area common to discs of radii `r` and `s`, their middles `c` apart.
fn disc_in_disc(r: f64, s: f64, c: f64) -> f64 {
    if c >= r + s {
        return 0.0;
    }
    if c <= (r - s).abs() {
        let least = r.min(s);
        return PI * least * least;
    }
    // Where the common chord crosses the line of the middles, from the first middle.
    let x = (c * c + r * r - s * s) / (2.0 * c);
    let cap = |r: f64, x: f64| 2.0 * (half(r, r) - half(r, x));
    cap(r, x) + cap(s, c - x)
}

/// The cavity's volume by hand (module docs), for `d >= 0` or a slot whose straight part stays
/// clear of the pad: the pad's section meets the round end nearest it alone.
fn cavity(pad: Pad, hole: Hole, d: f64, t: f64) -> f64 {
    let grown = R + t;
    let section = match hole {
        Hole::Slot => PI * grown * grown + 2.0 * grown * 5.0,
        _ => PI * grown * grown,
    };
    let deep = match hole {
        Hole::Through => TOP - 2.0 * t,
        _ => DEEP,
    };
    let block = (50.0 - 2.0 * t) * (40.0 - 2.0 * t) * (TOP - 2.0 * t);
    let column = match pad {
        Pad::Square => {
            let (a, p, q) = (2.5 - t, d + t, d + 4.0 - t);
            if a <= 0.0 || q <= p {
                0.0
            } else {
                2.0 * a * (q - p) - disc_in_box(grown, a, p, q)
            }
        }
        Pad::Round => {
            let r = 2.0 - t;
            if r <= 0.0 {
                0.0
            } else {
                PI * r * r - disc_in_disc(grown, r, d + 2.0)
            }
        }
    };
    block - section * deep + column * HIGH
}

/// What stays refused (row `PF9004`, module docs), of the walls and distances asked below.
fn step_passes(pad: Pad, hole: Hole, d: f64, t: f64) -> bool {
    matches!((pad, hole), (Pad::Square, Hole::Slot)) && d < 1.0 && t > 1.0
}

fn shells(proofs: Proofs) {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    for pad in [Pad::Square, Pad::Round] {
        for hole in [Hole::Blind, Hole::Through, Hole::Slot] {
            for d in [0.0, 0.7, 1.4] {
                let b = body(pad, hole, d);
                for t in [0.1, 0.3, 0.5, 1.2, 1.5] {
                    if step_passes(pad, hole, d, t) {
                        continue;
                    }
                    let case = format!("{pad:?} {hole:?}, axis {d} off the pad, wall {t}");
                    let mut scratch = Scratch::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                        .body;
                    let (got, want) = (vol(&b) - vol(&made), cavity(pad, hole, d, t));
                    assert!((got - want).abs() < 1e-6, "{case}: {got}, by hand {want}");
                    sound(&case, &made);
                    assert_eq!(solid_shells(&made), 2, "{case}");
                }
            }
        }
    }
}

#[test]
fn a_pad_a_hole_cuts_is_shelled_as_by_hand() {
    shells(Proofs::Prove);
}

#[test]
fn a_pad_a_hole_cuts_is_shelled_as_by_hand_sampled() {
    shells(Proofs::Sample);
}

/// The area of the disc of radius `r` about `(c, c)` in the quadrant `x <= t, y <= t`.
fn corner_bite(r: f64, c: f64, t: f64) -> f64 {
    let n = 400_000;
    let (lo, hi) = (c - r, t.min(c + r));
    if hi <= lo {
        return 0.0;
    }
    let h = (hi - lo) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = lo + h * (f64::from(i) + 0.5) - c;
            let s = (r * r - x * x).max(0.0).sqrt();
            h * (t.min(c + s) - (c - s)).max(0.0)
        })
        .sum()
}

#[test]
fn look_boss() {
    let up = [0.0, 0.0, 1.0];
    let (doc, stop) = (Document::default(), Stop::new());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        for t in [1.0, 1.2, 1.5] {
            for part in [0.1, 0.2, 0.4, 0.5] {
                // The pocket's corner at (28, 22); the boss's near point `part` walls from it.
                let (rho, high) = (4.0, 5.0);
                let c = (part * t + rho) / 2f64.sqrt();
                let boss = cylinder([28.0 + c, 22.0 + c, TOP], up, rho, high);
                let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &boss);
                let b = cut(&b, &block([22.0, 14.0, TOP - DEEP], [6.0, 8.0, 30.0]));
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx);
                let r = rho - t;
                let want = (50.0 - 2.0 * t) * (40.0 - 2.0 * t) * (TOP - 2.0 * t)
                    - (6.0 + 2.0 * t) * (8.0 + 2.0 * t) * DEEP
                    + PI * r * r * high;
                let bite = corner_bite(r, c, t);
                match made {
                    Ok(m) => {
                        let got = vol(&b) - vol(&m.body);
                        eprintln!(
                            "ROW {proofs:?} wall {t} gap {part}: got {got:.6} column whole {want:.6} lost {:.6} corner area {bite:.6} height lost {:.4}",
                            want - got,
                            (want - got) / bite
                        );
                    }
                    Err(e) => eprintln!(
                        "ROW {proofs:?} wall {t} gap {part}: REFUSED {}",
                        format!("{e:?}").chars().take(150).collect::<String>()
                    ),
                }
            }
        }
    }
}

#[test]
fn look_boss_table() {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    for pad in [Pad::Square, Pad::Round] {
        for hole in [Hole::Slot, Hole::Blind, Hole::Through] {
            for d in [0.0, 0.35, 0.7, 1.0, 1.4] {
                let b = body(pad, hole, d);
                for t in [0.1, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5] {
                    let mut scratch = Scratch::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx);
                    let want = cavity(pad, hole, d, t);
                    match made {
                        Ok(m) => eprintln!(
                            "TAB {pad:?} {hole:?} {d} {t} built off {:.2e}",
                            vol(&b) - vol(&m.body) - want
                        ),
                        Err(e) => eprintln!(
                            "TAB {pad:?} {hole:?} {d} {t} REFUSED {}",
                            format!("{e:?}").chars().take(160).collect::<String>()
                        ),
                    }
                }
            }
        }
    }
}

/// A groove whose right wall leans out at 45 degrees under a ramp of 60 degrees that rises 0.1
/// beside its rim, 50 long; its cavity's section by hand, both walls in planes.
#[test]
fn look_undercut() {
    let prism = |pts: &[[f64; 2]], at: f64, long: f64| {
        let f = crate::sc_b12::frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        crate::sc_b12::extrude_in(&f, crate::sc_b12::polygon(pts), Vec::new(), 0.0, long)
    };
    let run = move |t: f64| {
        let foot = 26.1;
        let slope = 60f64.to_radians();
        let a = prism(
            &[
                [0.0, 0.0],
                [60.0, 0.0],
                [60.0, 30.0],
                [foot + 10.0 / slope.tan(), 30.0],
                [foot, 20.0],
                [0.0, 20.0],
            ],
            0.0,
            50.0,
        );
        let g = prism(
            &[
                [20.0, 12.0],
                [34.0, 12.0],
                [26.0, 20.0],
                [26.0, 40.0],
                [20.0, 40.0],
            ],
            -1.0,
            52.0,
        );
        // Its wall, moved out, breaks through the side's: the split is asked.
        let b = cut(
            &cut(&a, &g),
            &cylinder([25.0, 4.0, 12.0], [0.0, 0.0, 1.0], 3.0, 30.0),
        );
        let n = 2_700_000;
        let h = (30.0 - 2.0 * t) / f64::from(n);
        let area: f64 = (0..n)
            .map(|i| {
                let z = t + h * (f64::from(i) + 0.5);
                let wall = 46.0 + 2f64.sqrt() * t - z;
                let ramp = foot + (z - 20.0) / slope.tan() + t / slope.sin();
                h * if z < 12.0 - t {
                    60.0 - 2.0 * t
                } else if z < 20.0 - t {
                    20.0 - 2.0 * t + (60.0 - t - wall)
                } else {
                    60.0 - t - ramp.max(wall)
                }
            })
            .sum();
        let want = area * (50.0 - 2.0 * t) - 8.0 * disc_in_box(3.0 + t, 20.0, t - 4.0, 20.0);
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx);
        let who = std::thread::current().name().map(str::to_owned);
        match made {
            Ok(m) => eprintln!(
                "UND {who:?} wall {t}: off by {:.6} of {want:.6}",
                vol(&b) - vol(&m.body) - want
            ),
            Err(e) => eprintln!(
                "UND {who:?} wall {t}: REFUSED {}",
                format!("{e:?}").chars().take(160).collect::<String>()
            ),
        }
    };
    for name in ["all-stay", "judged"] {
        std::thread::Builder::new()
            .name(name.into())
            .spawn(move || {
                for t in [0.5, 1.0, 1.5, 2.0] {
                    run(t);
                }
            })
            .unwrap()
            .join()
            .unwrap();
    }
}

#[test]
fn look_left() {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let b = body(Pad::Square, Hole::Slot, 0.0);
    for t in [1.0, 1.1, 1.2] {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        eprintln!("LEFT wall {t}");
        let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx);
        eprintln!("LEFT wall {t} built {}", made.is_ok());
    }
}

/// A groove whose right wall leans out at 45 degrees under a cone of 60 degrees that stands on the
/// top, its foot 0.1 from the rim.
#[test]
fn look_cone() {
    let run = |t: f64| {
        let slope = 60f64.to_radians();
        let (foot, high) = (6.0, 6.0);
        let yc = 26.1 + foot;
        let base = block([0.0; 3], [50.0, 60.0, 20.0]);
        let cone = crate::sc_b12::with_cx(|cx| {
            scx_make::cone(
                &crate::sc_b12::at([25.0, yc, 20.0]),
                [mm(foot), mm(foot - high / slope.tan())],
                mm(high),
                cx,
            )
            .unwrap()
            .body
        });
        let f = crate::sc_b12::frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let g = crate::sc_b12::extrude_in(
            &f,
            crate::sc_b12::polygon(&[
                [20.0, 12.0],
                [34.0, 12.0],
                [26.0, 20.0],
                [26.0, 40.0],
                [20.0, 40.0],
            ]),
            Vec::new(),
            -1.0,
            51.0,
        );
        let b = cut(&union(&base, &cone), &g);
        let b = cut(&b, &cylinder([25.0, 4.0, 12.0], [0.0, 0.0, 1.0], 3.0, 30.0));
        // The block's part, in closed form, less the hole's; then the cone's column, by its height.
        let long = 50.0 - 2.0 * t;
        let q = 2f64.sqrt() * t;
        let (lo, hi) = (12.0 - t, 20.0 - t);
        let low = (60.0 - 2.0 * t) * (lo - t);
        let mid = (hi - lo) * (20.0 - 2.0 * t + 60.0 - t - 46.0 - q) + 0.5 * (hi * hi - lo * lo);
        let n = 400_000;
        let h = high / f64::from(n);
        let column = |stays: bool| -> f64 {
            (0..n)
                .map(|i| {
                    let z = 20.0 - t + h * (f64::from(i) + 0.5);
                    let r = foot - t / slope.sin() - (z - 20.0) / slope.tan();
                    let wall = if stays && z > 20.0 {
                        -100.0
                    } else {
                        46.0 + q - z
                    };
                    h * (0.5 * PI * r * r + half(r, (yc - wall).clamp(-r, r)) * 2.0 - 0.0)
                })
                .sum()
        };
        let base = (low + mid) * long - 8.0 * disc_in_box(3.0 + t, 20.0, t - 4.0, 20.0);
        let (want, thin) = (base + column(false), base + column(true));
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&b, &[], mm(-t), Join::Extend, &mut cx);
        let who = std::thread::current().name().map(str::to_owned);
        match made {
            Ok(m) => eprintln!(
                "CONE {who:?} wall {t}: off by {:.6} of {want:.6}; a cap that stays gives {:.6} more",
                vol(&b) - vol(&m.body) - want,
                thin - want
            ),
            Err(e) => eprintln!(
                "CONE {who:?} wall {t}: REFUSED {}",
                format!("{e:?}").chars().take(160).collect::<String>()
            ),
        }
    };
    for name in ["all-stay", "judged"] {
        std::thread::Builder::new()
            .name(name.into())
            .spawn(move || {
                for t in [1.0, 1.5, 2.0] {
                    run(t);
                }
            })
            .unwrap()
            .join()
            .unwrap();
    }
}
