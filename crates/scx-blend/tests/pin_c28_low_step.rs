// Written for solidcorex. Apache-2.0.
//! What stands on a low step within a blend wider than the step stays joined (row `PF7423`,
//! solidcore's #36355, solidcraft#36291), each case held to its closed form in both proof modes.
//!
//! A chamfer asked to keep edges ends at the step's foot, as solidcore's (row `PF7858`). One
//! answer differs from solidcore's on purpose: a peg on the side wall the round takes whole keeps the
//! material behind it, within its own sides carried on (the owner's D69 and D113), where
//! solidcore leaves it loose and nicks it (docs/12 `wide-round-nicks-a-peg-on-the-step-side`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_xy, mm, polygon, sound, union, vol};

/// Every case of a test that went wrong, said together.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn say(&mut self, what: String) {
        self.0.push(what);
    }

    /// `r` built, sound, `want` of volume more than `b`, to `by`.
    fn built(&mut self, what: &str, b: &Brep, r: Result<Brep, InsertError>, want: f64, by: f64) {
        match r {
            Err(e) => self.say(format!("{what}: refused: {e:.300}")),
            Ok(o) => {
                let got = vol(&o) - vol(b);
                if (got - want).abs() > by {
                    self.say(format!("{what}: gained {got}, not {want}"));
                }
                sound(what, &o);
            }
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// The edge `e` blended `d`, in the proof mode `proofs`.
fn blend_one(
    b: &Brep,
    (e, d): (EdgeId, f64),
    chamfer: bool,
    options: &BlendOptions,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    } else {
        (Size::Radius(mm(d)), Section::Circle)
    };
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], options, cx).map(|d| d.done.body)
}

/// The section a round `r` of the top edge of a step `h` high, lower than `r`, takes rolled past
/// the step's foot (the pin's `step_round_taken`).
fn step_round_taken(r: f64, h: f64) -> f64 {
    let s = (r * r - (r - h) * (r - h)).sqrt();
    let area = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    r * s - area(s) + (r - s) * h
}

/// One case of [`what_stands_on_a_low_step_within_a_wide_blend_stays_joined`]: a step `h` high,
/// blended `d`; what stands on it, in from the wall x = 0 and along the step; a pocket; a peg on
/// the step's side; what the blend takes.
struct Stands {
    what: &'static str,
    chamfer: bool,
    on: Option<[[f64; 2]; 2]>,
    pocket: bool,
    peg: bool,
    takes: f64,
}

/// The pin's `what_stands_on_a_low_step_within_a_wide_blend_stays_joined` (solidcraft#36291): what
/// stands within the band keeps the material under it. The round of 1 has dropped
/// `1 - sqrt(1 - u^2)` at `u` past where it leaves the top. A chamfer of 2 on the step of 0.5,
/// kept, ends at the foot: it drops `u / 4` at `u` from where it leaves the top, takes the triangle
/// `2 * 0.5 / 2` and keeps `(u1^2 - u0^2) / 8` for each unit of a block's length. Rolled past the
/// foot it takes the trapezium `0.5 (2 + 1.5) / 2` cut off at the foot's level, the whole height
/// under each block.
#[test]
fn what_stands_on_a_low_step_within_a_wide_blend_stays_joined() {
    let dropped = |u: f64| u - 0.5 * (u * (1.0 - u * u).sqrt() + fmath::asin(u));
    let bx = |x: [f64; 2], y: [f64; 2], z: [f64; 2]| {
        block([x[0], y[0], z[0]], [x[1] - x[0], y[1] - y[0], z[1] - z[0]])
    };
    let strip = step_round_taken(1.0, 0.2) * 20.0;
    let column = 0.4 * (dropped(0.5) - dropped(0.1));
    let u = 0.19_f64.sqrt();
    let under_pocket = 0.4 * ((dropped(0.5) - dropped(u)) - 0.1 * (0.5 - u));
    let middle = 0.4 * (dropped(0.6) - dropped(0.4) + 0.2 * 0.2);
    // behind the peg, y = 10.05 to 10.15 and 1 long: what the round of 1 about y = 9.2 takes
    // between the wall and its arc, `1 - sqrt(1 - u^2)` wide, `u` from 0.85 to 0.95
    let behind = dropped(0.95) - dropped(0.85);
    let case = |what, chamfer, on, pocket, peg, takes| Stands {
        what,
        chamfer,
        on,
        pocket,
        peg,
        takes,
    };
    let pin = Some([[9.1, 9.5], [5.0, 5.4]]);
    let end = Some([[9.1, 9.5], [0.0, 0.4]]);
    let mid = Some([[9.4, 9.8], [9.8, 10.2]]);
    let mut wrong = Wrong::default();
    for c in [
        case("bare, round", false, None, false, false, strip),
        case("pin", false, pin, false, false, strip - column),
        case("pin at the end", false, end, false, false, strip - column),
        case(
            "pin, pocket",
            false,
            pin,
            true,
            false,
            strip - 2.0 * column + under_pocket,
        ),
        case("pin, peg", false, pin, false, true, strip - column - behind),
        case(
            "pin at the middle",
            false,
            mid,
            false,
            false,
            strip - middle,
        ),
        case("bare, chamfer", true, None, false, false, 10.0),
        case(
            "block at the middle, chamfer",
            true,
            Some([[9.1, 9.6], [9.0, 11.0]]),
            false,
            false,
            10.0 - 2.0 * (1.6 * 1.6 - 1.1 * 1.1) / 8.0,
        ),
        case(
            "block, chamfer",
            true,
            Some([[8.75, 9.25], [5.0, 7.0]]),
            false,
            false,
            10.0 - 2.0 * (1.25 * 1.25 - 0.75 * 0.75) / 8.0,
        ),
        case("bare, chamfer past", true, None, false, false, 17.5),
        case(
            "block, chamfer past",
            true,
            Some([[8.75, 9.25], [5.0, 7.0]]),
            false,
            false,
            17.5 - 0.5,
        ),
    ] {
        let (h, d) = if c.chamfer { (0.5, 2.0) } else { (0.2, 1.0) };
        let overflow = if c.chamfer && !c.what.ends_with("past") {
            EdgeOverflow::KeepEdges
        } else {
            EdgeOverflow::RollPast
        };
        let top = 10.0 + h;
        let pts = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ];
        let mut b = extrude_xy(polygon(&pts), Vec::new(), 0.0, 20.0);
        if let Some([x, z]) = c.on {
            b = union(&b, &bx(x, [top - 0.05, top + 3.0], z));
        }
        if c.pocket {
            b = cut(&b, &bx([9.1, 9.5], [top - 0.1, top + 1.0], [12.0, 12.4]));
        }
        if c.peg {
            b = union(&b, &bx([9.9, 10.5], [10.05, 10.15], [14.0, 15.0]));
        }
        let e = edge_at(&b, [10.0, top, 10.0]);
        let options = BlendOptions {
            edge_overflow: overflow,
            ..BlendOptions::default()
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{}, {proofs:?}", c.what);
            let r = blend_one(&b, (e, d), c.chamfer, &options, proofs);
            if let Ok(o) = &r {
                let solids = o.regions().filter(|r| r.is_solid()).count();
                if solids != 1 {
                    wrong.say(format!("{what}: {solids} solids"));
                }
            }
            wrong.built(&what, &b, r, -c.takes, 1e-7);
        }
    }
    wrong.done();
}
