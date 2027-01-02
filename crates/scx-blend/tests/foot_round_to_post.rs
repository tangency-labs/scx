// Written for solidcorex. Apache-2.0.
//! Row `PF12187`: the round at a wall's foot, wider than the floor between the wall and a slot beside it,
//! that ends on a round post. The ball rests on the slot's edge, and the post stands in the slot too, where
//! the last balls reach into it: that is where the round ends, not something that holds the ball up.
//!
//! **The body.** The plate `x` -24..24, `y` -20..16, `z` -9..0; the wall from `x` = `from` to 1, `y`
//! -2..7, 13 high; a slot all along the plate from `y` = -2 - `G`, 5 wide; an upright post of radius `R`
//! about `(x, y)`, through the plate and `top` high. The foot `y` = -2, `z` = 0 is rounded by `r`.
//!
//! **Truth**, by hand. `u` out from the wall, the ball's centre is at `u` = `r` and, touching the slot's edge,
//! `h = sqrt(r² - (r - G)²)` high, so over `u` the fill is `h - sqrt(r² - (r - u)²)` high. Each strip of
//! it along the wall runs from the wall's start to the post's side, `x - sqrt(R² - (2 + u + y)²)`, or, where it
//! passes the post, to where the post is widest, `x`. A post that leans gains `lean` in radius each millimetre up. A
//! square post turned by `t` ends the round on the plane of the side the foot comes to, also past that side's corner:
//! `x = -(R + y sin t) / cos t`, or, where its near corner is over the wall, `y > -2`, the side that faces the slot,
//! `x = (R + y cos t) / sin t`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{cut, edge_at, extrude_in, frame, mm, rect, sound, union, vol, with_cx};

/// The floor between the wall and the slot.
const G: f64 = 1.25;

#[derive(Clone, Copy, Debug)]
struct Part {
    /// Where the wall starts: at the plate's side, or on it.
    from: f64,
    /// The post: its axis, its radius, its top and its seam's angle.
    at: [f64; 2],
    post: f64,
    top: f64,
    seam: f64,
    /// What the post's radius gains with the height.
    lean: f64,
    /// A square post, `post` from its middle to its sides, turned by `seam`.
    square: bool,
    /// The slot's depth.
    deep: f64,
}

const PART: Part = Part {
    from: -24.0,
    at: [0.0, 0.0],
    post: 7.5,
    top: 19.0,
    seam: 0.0,
    lean: 0.0,
    square: false,
    deep: 4.0,
};

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    extrude_in(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        rect([0.0, 0.0], [hi[0] - lo[0], hi[1] - lo[1]]),
        vec![],
        0.0,
        hi[2] - lo[2],
    )
}

impl Part {
    fn post(&self) -> Brep {
        let ([x, y], t) = (self.at, self.seam);
        let turned = [fmath::cos(t), fmath::sin(t), 0.0];
        let f = frame([x, y, -9.0], [0.0, 0.0, 1.0], turned);
        let (r, high) = (self.post, 9.0 + self.top);
        if self.square {
            return extrude_in(&f, rect([-r, -r], [r, r]), vec![], 0.0, high);
        }
        let radii = [-9.0, self.top].map(|z| mm(r + self.lean * z));
        with_cx(|cx| {
            if self.lean == 0.0 {
                scx_make::cylinder(&f, radii[0], mm(high), cx).unwrap().body
            } else {
                scx_make::cone(&f, radii, mm(high), cx).unwrap().body
            }
        })
    }

    /// Where the fill ends at `y` from the plate's middle and `z` up.
    fn end(&self, y: f64, z: f64) -> f64 {
        let t = self.seam;
        if self.square {
            let (r, s, c) = (self.post, fmath::sin(t), fmath::cos(t));
            // the corner between the two sides the wall faces
            return if -r * (s + c) > -2.0 {
                (r + y * c) / s
            } else {
                -(r + y * s) / c
            };
        }
        let (r, off) = (self.post + self.lean * z, y - self.at[1]);
        self.at[0] - (r * r - off * off).max(0.0).sqrt()
    }

    fn body(&self) -> Brep {
        let plate = block([-24.0, -20.0, -9.0], [24.0, 16.0, 0.0]);
        let slot = block([-25.0, -7.0 - G, -self.deep], [25.0, -2.0 - G, 1.0]);
        let wall = block([self.from, -2.0, 0.0], [1.0, 7.0, 13.0]);
        union(&union(&cut(&plate, &slot), &wall), &self.post())
    }

    /// The fill of the round of `r`, by quadrature.
    fn fill(&self, r: f64) -> f64 {
        let h = (r * r - (r - G) * (r - G)).sqrt();
        let (n, m) = if self.lean == 0.0 {
            (200_000, 1)
        } else {
            (20_000, 40)
        };
        let strip = |i: i32| {
            // `u` as a square, the fill being as steep as a root at the wall
            let s = (f64::from(i) + 0.5) / f64::from(n);
            let u = G * s * s;
            let high = h - (r * r - (r - u) * (r - u)).sqrt();
            let long =
                (0..m).map(|j| self.end(-2.0 - u, high * (f64::from(j) + 0.5) / f64::from(m)));
            high * (long.sum::<f64>() / f64::from(m) - self.from) * 2.0 * G * s / f64::from(n)
        };
        (0..n).map(strip).sum()
    }
}

fn round(b: &Brep, from: f64, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, [from + 0.5, -2.0, 0.0])],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The round of `r` on `part` and on its spline copy, under Prove and Sample: clean, and the fill by hand.
fn rounds(part: &Part, r: f64) {
    on_body(part, &part.body(), part.fill(r), r);
}

/// [`rounds`] on `b`, a body whose foot is where `part`'s is and whose round adds `fill`.
fn on_body(part: &Part, b: &Brep, fill: f64, r: f64) {
    let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let want = vol(b) + fill;
    for (body, what) in [(b, "exact"), (&nets, "nets")] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{part:?}, {what}, r {r}, {proofs:?}");
            let done = round(body, part.from, r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            let off = (vol(&done) - want).abs();
            assert!(off < 1e-5, "{what}: off by {off:e} of {want}");
            sound(&what, &done);
        }
    }
}

#[test]
fn a_foot_s_round_on_a_slot_s_edge_ends_on_a_round_post() {
    for r in [1.26, 1.5, 2.5, 3.5] {
        rounds(&PART, r);
    }
}

#[test]
fn the_post_s_seam_and_size_say_nothing() {
    for seam in [0.6131, 2.0, 3.55, 4.1] {
        rounds(&Part { seam, ..PART }, 2.5);
    }
    for post in [5.0, 12.0] {
        rounds(&Part { post, ..PART }, 2.5);
    }
    // its axis on the wall's far side, and out over the slot
    for y in [3.0, -4.0] {
        let at = [0.5, y];
        rounds(&Part { at, ..PART }, 2.5);
    }
}

/// A wall that starts on the plate: the floor beside it runs round it, and is no strip.
#[test]
fn a_wall_that_starts_on_the_plate_is_the_same() {
    for r in [1.5, 2.5, 3.5] {
        rounds(
            &Part {
                from: -17.0,
                ..PART
            },
            r,
        );
    }
}

/// A post at each end of the wall: the fill is cut at both, whichever way the foot runs.
#[test]
fn a_foot_between_two_posts_ends_on_both() {
    for left in [3.9, 2.6] {
        // the far post as seen from the other side, and the fill in two parts that meet at 12
        let part = Part {
            from: -12.0,
            ..PART
        };
        let other = Part {
            from: 12.0,
            at: [20.0, 0.0],
            post: left,
            ..PART
        };
        let here = Part {
            at: [-20.0, 0.0],
            ..other
        };
        let body = Part {
            from: -20.0,
            ..PART
        };
        let b = union(&body.body(), &here.post());
        on_body(&part, &b, part.fill(2.5) + other.fill(2.5), 2.5);
    }
}

/// Two slots of different depths end to end, so that the lip is two edges. They meet 7 before the post's axis, past the
/// foot's own end and before the lip's: the piece there is beside no point of the foot.
#[test]
fn a_lip_in_two_pieces_that_meet_past_the_foot_s_end_is_one() {
    let deeper = block([-7.0, -7.0 - G, -6.0], [25.0, -2.0 - G, 1.0]);
    for from in [-24.0, -17.0] {
        let part = Part { from, ..PART };
        let plate = block([-24.0, -20.0, -9.0], [24.0, 16.0, 0.0]);
        let slot = block([-25.0, -7.0 - G, -PART.deep], [25.0, -2.0 - G, 1.0]);
        let wall = block([from, -2.0, 0.0], [1.0, 7.0, 13.0]);
        let plate = cut(&cut(&plate, &slot), &deeper);
        let b = union(&union(&plate, &wall), &part.post());
        on_body(&part, &b, part.fill(2.5), 2.5);
    }
}

/// A post that does not reach the slot: the fill passes it, and ends where the post is widest, as a round that
/// rests on the floor does.
#[test]
fn past_a_post_narrower_than_the_floor_the_round_ends_where_it_is_widest() {
    for from in [-24.0, -17.0] {
        for (post, x) in [(2.6, 0.0), (3.1, 0.4)] {
            let at = [x, 0.0];
            rounds(
                &Part {
                    from,
                    at,
                    post,
                    ..PART
                },
                2.5,
            );
        }
    }
}

/// A post that leans, each way, wider than the floor and narrower.
#[test]
fn a_leaning_post_ends_the_round_on_its_own_side() {
    for lean in [0.1, -0.1] {
        for from in [-24.0, -17.0] {
            for post in [7.5, 2.7] {
                rounds(
                    &Part {
                        from,
                        post,
                        lean,
                        ..PART
                    },
                    2.5,
                );
            }
        }
    }
}

/// A square post turned each way: its side leans across the round. Turned back, the narrow one has its near corner over
/// the wall, and the foot comes to the side that faces the slot: the fill runs on beside it for 4 mm.
#[test]
fn a_turned_square_post_ends_the_round_on_its_side_carried_on() {
    for seam in [0.0, 0.3, -0.3] {
        for post in [7.5, 2.7] {
            rounds(
                &Part {
                    seam,
                    post,
                    square: true,
                    ..PART
                },
                2.5,
            );
        }
    }
}

/// A bar across the slot, its top under the lip: by the post's side it is inside the post and says nothing; before the
/// post it holds the ball, by how high it stands.
#[test]
fn what_stands_in_the_slot_before_the_post_still_holds_the_ball() {
    // the ball of 2.5 reaches 0.334936 under the lip
    let b = PART.body();
    for (x, top, holds) in [
        (-12.0, -0.3, true),
        (-12.0, -0.4, false),
        (-5.0, -0.3, false),
    ] {
        let bar = block([x, -7.0 - G, -4.5], [x + 1.0, -2.0 - G, top]);
        let with = union(&b, &bar);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = round(&with, PART.from, 2.5, proofs);
            if holds {
                assert!(
                    matches!(done, Err(InsertError::TooLarge { .. })),
                    "bar at {x}, {top}, {proofs:?}"
                );
                continue;
            }
            let done = done.unwrap_or_else(|e| panic!("bar at {x}, {top}, {proofs:?}: {e}"));
            let off = (vol(&done) - vol(&with) - PART.fill(2.5)).abs();
            assert!(off < 1e-5, "bar at {x}, {top}, {proofs:?}: off by {off:e}");
            sound("a bar in the slot", &done);
        }
    }
}

/// Short of the work the round takes the answer is that the budget is spent, down to one unit short of the least
/// that is enough, never another refusal. A stop set before the call or on the way is a stop.
#[test]
fn a_round_to_a_post_short_of_its_budget_says_so() {
    let part = Part {
        from: -17.0,
        ..PART
    };
    let b = part.body();
    let on = |grant: u64, stop: &Stop| {
        let settings = Settings::new().with_budget(grant);
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [part.from + 0.5, -2.0, 0.0])],
            size: Size::Radius(mm(2.5)),
            section: Section::Circle,
        };
        blend(&b, &[ask], &mut cx).map(|d| d.done.report.work)
    };
    let mut enough = on(u64::MAX, &Stop::new()).unwrap();
    while on(enough, &Stop::new()).is_err() {
        enough *= 2;
    }
    let short = |grant: u64| match on(grant, &Stop::new()) {
        Ok(_) => false,
        Err(e) => {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e}");
            true
        }
    };
    for i in 0..40 {
        short(enough * i / 40);
    }
    let (mut less, mut least) = (0, enough);
    while least - less > 1 {
        let mid = less + (least - less) / 2;
        if short(mid) {
            less = mid;
        } else {
            least = mid;
        }
    }
    assert!(short(less) && !short(least), "{less} {least}");
    let stop = Stop::new();
    stop.set();
    assert!(matches!(on(u64::MAX, &stop), Err(InsertError::Stopped)));
    // set by another thread, sooner or later: the round is made or the stop is told
    for i in 0..20 {
        let stop = Stop::new();
        let got = std::thread::scope(|all| {
            all.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(200 * i));
                stop.set();
            });
            on(u64::MAX, &stop)
        });
        if let Err(e) = got {
            assert_eq!(e.kind(), ErrorKind::Cancelled, "{i}: {e}");
        }
    }
}
