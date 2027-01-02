// Written for solidcorex. Apache-2.0.
//! An angle to suggest for a loft refused for crossing walls ([`LoftRefusal::WallsCross`],
//! row `PF8730`; the pin builds such lofts, off the angles asked).
//!
//! At a corner of an end section both walls leave along one vector, so each wall has a part `m`
//! along its own side there, about `d / tan(θ/2)` long, `θ` the corner's angle and `d` how fast
//! the section moves square to itself. Along the side it runs linearly to the next corner
//! ([`super::leave`]). In the slice at one height, take the loft without that part: the corner
//! there has an angle `θ` (the slices open on the way to a round section) and its two sides bow
//! in at radius `ρ` over a length `l`. To second order the point at `s` along a side then stands
//!
//! `(θ/2) (s + m(0) − m(s)) + s²/2ρ − m(s) s/ρ`
//!
//! off the plane halfway between the two sides: its tangent has turned from the corner's by
//! `s/ρ`, so its part along the side leads in over that plane. With `m(s) = m(0) (1 − 2 s/l)`
//! that is above 0 for small `s` where
//!
//! `m(0) (1/ρ − θ/l) < θ/2`.
//!
//! So at a corner of sides bowed in the part along them has a most, which closes with `θ`, while
//! `m` itself grows: the angle of the end has a most too. Straight sides (`1/ρ = 0`) have none.
//! It explains the limit and does not give it: read on a square bowed in by 4 and by 4.125
//! (corners 2.8 and 0.34 degrees) at the angle at which its walls first touch, the left side is
//! 0.94 and 0.98 of the right, and at 3.5 (12.8 degrees) 0.82. So the angle is searched for on
//! the skin itself, halving between 0 and the one asked, and what is suggested was read there.
//! That reading is the screen a loft passes before its body is made ([`super::crossing`], which
//! leaves open what it cannot decide), not a proof that the walls clear each other. Halving finds
//! a place where the screen's answer changes: with more than one, not the nearest to the asked.
//!
//! It is the limit of the walls the loft is ruled to have (`μ` linear along a side). Walls whose
//! `μ` dies out sooner beside the corner can hold a larger angle; they are another loft.

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;

use super::build::{Loft, Plan};
use super::error::{Apart, Crossed, End, LoftError, LoftRefusal};
use super::leave::leaves_of;
use super::section::Placed;

/// How often the stretch between an angle that passes the screen and one that does not is
/// halved at most, where the two do not come to the same two figures before: down to 1/65536 of
/// the angle asked.
const HALVED: u32 = 16;

/// `e`, with an angle to try where it says that walls of the loft `how` cross and one is found.
/// `free` plans the loft again, its ends not turned yet.
///
/// The end nearer the crossing is asked first, the other end's angle as given, and the other end
/// where the first has none.
// perf: one turned skin and one reading of it for each angle tried, at most 18 for an end, on a
// refused loft only: 5 to 8 times the refusal's cost without it (a bowed square to a circle, 61 M
// to 430 M instructions; its sides cut in two, 291 M to 2.3 G).
pub(super) fn named(
    e: LoftError,
    how: &Loft,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
    free: impl FnOnce(&mut Budget) -> Result<Plan, LoftError>,
) -> LoftError {
    // Not every body is made with a look at the stop.
    if let Err(stopped) = stop.check() {
        return LoftError::Stopped(stopped);
    }
    let LoftError::Refused(LoftRefusal::WallsCross {
        place,
        by,
        how: Crossed::Walls,
        ..
    }) = e
    else {
        return e;
    };
    let Ok(Some(_)) = leaves_of(how.ends) else {
        return e;
    };
    let plan = match free(budget) {
        Ok(plan) => plan,
        Err(other) => return ended(other).err().unwrap_or(e),
    };
    // How far the crossing is from the plane of a section.
    let off = |on: &Placed| (place - on.origin).dot(on.n).abs();
    let [first, last] = [plan.placed.first(), plan.placed.last()].map(|on| on.map(off));
    let mut tried = Tried {
        plan,
        how,
        zone,
        budget,
        stop,
    };
    let near = if first <= last {
        [End::Start, End::End]
    } else {
        [End::End, End::Start]
    };
    let mut apart = None;
    for end in near {
        match tried.suggested(end) {
            Ok(None) => {}
            Ok(Some(angle)) => {
                apart = Some(Apart { end, angle });
                break;
            }
            Err(ended) => return ended,
        }
    }
    if let Err(stopped) = stop.check() {
        return LoftError::Stopped(stopped);
    }
    LoftError::Refused(LoftRefusal::WallsCross {
        place,
        by,
        how: Crossed::Walls,
        apart,
    })
}

/// `Err` where `e` is the end of the work, by the budget or the stop, and not an answer about the
/// loft.
fn ended(e: LoftError) -> Result<(), LoftError> {
    if ends(e.kind()) { Err(e) } else { Ok(()) }
}

/// Whether an error of this kind is the end of the work, by the budget or the stop.
pub(super) const fn ends(kind: ErrorKind) -> bool {
    matches!(kind, ErrorKind::Exhausted | ErrorKind::Cancelled)
}

/// The loft with other angles.
struct Tried<'a> {
    /// The loft before its ends are turned.
    plan: Plan,
    how: &'a Loft,
    zone: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Tried<'_> {
    /// Whether the skin with `angle` at `end` is made, regular and passes the crossing screen.
    fn clear(&mut self, end: End, angle: f64) -> Result<bool, LoftError> {
        let Ok(Some(mut leaves)) = leaves_of(self.how.ends) else {
            return Ok(false);
        };
        let [start, last] = &mut leaves;
        match end {
            End::Start => start.angle = angle,
            End::End => last.angle = angle,
        }
        let free = self.plan.plain.clone();
        let turned = self.plan.turn(
            self.how.leaves(leaves),
            self.how.swell,
            self.zone,
            self.budget,
            self.stop,
        );
        let read = turned.and_then(|_| {
            self.plan
                .crossing(self.zone, self.budget, self.stop)
                .map(drop)
        });
        let clear = match read {
            Ok(()) => Ok(true),
            Err(e) => ended(e).map(|()| false),
        };
        self.plan.plain = free;
        clear
    }

    /// An angle at `end`, between 0 and the one asked, that passes the screen, rounded toward 0
    /// to two figures in degrees. `None` where the end asks for none, or its angle at 0 is no
    /// help. Nor is 0 suggested where both ends are then the default: that loft is free, planned
    /// with ends of its own ([`Plan::build`]) and not turned, so it is not the one read here.
    fn suggested(&mut self, end: End) -> Result<Option<f64>, LoftError> {
        let Ok(Some([start, last])) = leaves_of(self.how.ends) else {
            return Ok(None);
        };
        let asked = match end {
            End::Start => start.angle,
            End::End => last.angle,
        };
        if asked == 0.0 || !self.clear(end, 0.0)? {
            return Ok(None);
        }
        let named = |part: f64| rounded_in((asked * part).to_degrees());
        // Parts of the angle asked: clear at `lo`, not at `hi`.
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..HALVED {
            if named(lo) == named(hi) || self.stop.check().is_err() {
                break;
            }
            let mid = 0.5 * (lo + hi);
            if self.clear(end, asked * mid)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let angle = named(lo).to_radians();
        if angle == 0.0 {
            let [mut start, mut last] = [start, last];
            match end {
                End::Start => start.angle = 0.0,
                End::End => last.angle = 0.0,
            }
            return Ok((!(start.is_default() && last.is_default())).then_some(0.0));
        }
        Ok(self.clear(end, angle)?.then_some(angle))
    }
}

/// `x` rounded toward 0 to two figures.
pub(super) fn rounded_in(x: f64) -> f64 {
    let near = super::error::two_figures(x);
    if near.abs() <= x.abs() {
        return near;
    }
    // One step of the second figure less. The step is a tenth of the leading place, which the
    // figures of `near` still hold: `near` is above `x`.
    let place = format!("{x:e}")
        .split_once('e')
        .and_then(|(_, p)| p.parse::<i32>().ok())
        .unwrap_or(0);
    let step: f64 = format!("1e{}", place - 1).parse().unwrap_or(0.0);
    super::error::two_figures(x - 0.5 * step * x.signum())
}

#[cfg(test)]
mod tests {
    use super::super::rules::LoftRules;
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::Segment;

    use crate::error::MakeError;
    use crate::loft::build::LoftEnd;
    use crate::loft::section::Holds;
    use crate::loft::{Leave, Section};

    /// The 20 x 20 square in z = `z`, its sides arcs bowed in by `sag`.
    fn bowed(z: f64, sag: f64) -> Section {
        let turn = |k: usize, x: f64, y: f64| match k {
            0 => Point2::new(x, y),
            1 => Point2::new(-y, x),
            2 => Point2::new(-x, -y),
            _ => Point2::new(y, -x),
        };
        let radius = (100.0 + sag * sag) / (2.0 * sag);
        let sides = (0..4)
            .map(|k| {
                Segment::arc(
                    turn(k, 0.0, -10.0 + sag - radius),
                    turn(k, -10.0, -10.0),
                    turn(k, 10.0, -10.0),
                    Sense::Reversed,
                )
            })
            .collect();
        let on = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Section::new(on, sides)
    }

    /// Whether the loft through `sections` as `how` asks passes the screen with angle 0 at its
    /// start, and the angle suggested there.
    fn asked(sections: &[Section], how: &Loft) -> (bool, Option<f64>) {
        let (doc, stop) = (Document::default(), Stop::new());
        let to = Holds::by(LoftRules::as_saved());
        let plan =
            Plan::build(sections, how.ends, to, doc, &mut Budget::unlimited(), &stop).unwrap();
        let zone = doc.resolution().zone().mm();
        let mut tried = Tried {
            plan,
            how,
            zone,
            budget: &mut Budget::unlimited(),
            stop: &stop,
        };
        (
            tried.clear(End::Start, 0.0).unwrap(),
            tried.suggested(End::Start).unwrap().map(f64::to_degrees),
        )
    }

    /// Three squares, the middle one bowed in by 4.1 at height `h`: the walls bow past it, and
    /// the higher it is the smaller the angle at the start that passes the screen. `h` is
    /// halved to where angle 0 only just does, so no angle above 0 is found. With strength 1 at
    /// both ends an angle of 0 would make the loft free, which is another skin than the one read:
    /// nothing is suggested. With another strength at the last end it still turns the skin read.
    #[test]
    fn zero_is_suggested_only_where_the_other_end_still_turns_the_skin() {
        let sections = |h: f64| [bowed(0.0, 3.0), bowed(h, 4.1), bowed(20.0, 3.0)];
        let doc = Document::default();
        let leave = |angle: f64, strength| {
            let angle = angle.to_radians();
            LoftEnd::Leave(Leave { angle, strength })
        };
        for (other, want) in [(LoftEnd::Free, None), (leave(0.0, 1.5), Some(0.0))] {
            let how = Loft::new(LoftRules::as_saved()).with_ends(leave(80.0, 1.0), other);
            let (mut clear, mut crossed) = (10.0, 18.0);
            assert!(asked(&sections(clear), &how).1.is_some_and(|a| a > 0.0));
            assert!(!asked(&sections(crossed), &how).0);
            for _ in 0..52 {
                let h = 0.5 * (clear + crossed);
                if asked(&sections(h), &how).0 {
                    clear = h;
                } else {
                    crossed = h;
                }
            }
            let at = sections(clear);
            assert_eq!(asked(&at, &how), (true, want), "{other:?} {clear}");
            let made = |how: &Loft| match crate::loft::loft(&at, how, &mut PlainCx::new().cx(&doc))
            {
                Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross {
                    how: Crossed::Walls,
                    apart,
                    ..
                }))) => Some(apart),
                _ => None,
            };
            let zero = want.map(|angle| Apart {
                end: End::Start,
                angle,
            });
            assert_eq!(made(&how), Some(zero), "{other:?} {clear}");
            if want.is_some() {
                let how = how.with_ends(leave(0.0, 1.0), other);
                assert_eq!(made(&how), None, "{clear}: refused at the angle suggested");
            }
        }
    }

    /// The angle is looked for within the loft's own work: short of it, that is the answer, and not a
    /// refusal with no angle.
    #[test]
    fn a_budget_that_runs_out_while_an_angle_is_looked_for_is_said() {
        let doc = Document::default();
        let sections = [bowed(0.0, 3.0), bowed(18.0, 4.1), bowed(20.0, 3.0)];
        let leave = Leave {
            angle: 80_f64.to_radians(),
            strength: 1.0,
        };
        let how = Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Leave(leave), LoftEnd::Free);
        let made = |limit: u64| {
            let mut cx = PlainCx::with_budget(limit);
            crate::loft::loft(&sections, &how, &mut cx.cx(&doc)).unwrap_err()
        };
        let refused = |e: &MakeError| {
            matches!(
                e,
                MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross { .. }))
            )
        };
        let whole = made(u64::MAX);
        assert!(refused(&whole), "{whole:?}");
        let (mut short, mut enough) = (0, 1_u64 << 40);
        assert_eq!(made(enough), whole);
        while enough - short > 1 {
            let mid = u64::midpoint(short, enough);
            let e = made(mid);
            if refused(&e) {
                assert_eq!(e, whole, "{mid}");
                enough = mid;
            } else {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{mid}: {e:?}");
                short = mid;
            }
        }
        // Most of it goes to the angles tried.
        assert!(enough > 200, "{enough}");
    }

    #[test]
    fn an_angle_is_rounded_toward_zero_to_two_figures() {
        for (x, want) in [
            (0.827_1, 0.82),
            (8.850_5, 8.8),
            (11.685, 11.0),
            (0.058_7, 0.058),
            (-0.827_1, -0.82),
            (0.996, 0.99),
            (9.96, 9.9),
            (12.0, 12.0),
            (0.0, 0.0),
            // what a loft is said to pass through itself by, at least
            (2.061e-5, 2.0e-5),
            (9.99e-5, 9.9e-5),
        ] {
            assert!(
                (rounded_in(x) - want).abs() <= 1e-12 * want.abs(),
                "{x}: {}",
                rounded_in(x)
            );
        }
    }
}
