// Written for solidcorex. Apache-2.0.
//! The width along the axis of a thread's groove whose two flanks are moved, enclosed over a
//! range of radii (row `PF10713`): the pin's `section_order::Band` (its `state_cell` and
//! `positive_gap_through`), which orders the two moved sections of a periodic thread and asks
//! that the gap between them stay above nought and under the pitch.
//!
//! Each flank is a line swept by one screw. In the half-plane through the axis that holds both
//! lines a moved flank is a graph of its radius ([`Flank`]), at the height
//! [`super::section::MeridianBounds`] encloses with the turn's own lift taken off. The width is
//! the upper flank's height less the lower's, brought into the pitch by whole turns where the
//! flanks have not moved. Turns of the moved groove stand apart at a radius exactly where the
//! width there is under the pitch, and the groove is open exactly where it is above nought.
//!
//! **Two readings of one screw.** The heights are those of the first flank's screw. A second screw
//! that is not that one to the last bit, read back from a net of its own for one, carries its line
//! away from where the first would: a pitch a little greater adds up over the turns. How far, over
//! every turn of its flank and one more at each end, is enclosed ([`apart`], from the difference of the
//! two rises itself: two pitches a last bit apart may give one rise a radian), and the flank is read
//! at every distance that far to either side of the one asked. So is the little by which a line
//! stands out of the half-plane. The enclosure holds for each turn of one flank against each turn
//! of the other, not for the first pair alone. How near two screws must be to be tried at all is
//! asked beside the lines, not from the screws' own origins: where they stand along the axis says
//! nothing of how well they agree.
//!
//! Deviations: the pin proves the gap's sign by its rate along the radius, one sign over the
//! whole band, and refuses a thread without; here the radii are covered by cells, halved until
//! each is decided, so a square thread, whose width hardly changes, is read too. The pin moves
//! both flanks by one distance; here each has its own.

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::FlankLine;
use super::order::{Affine, Flank, SPENT, STOPPED};
use super::section::LineSection;
use crate::one_to_one::Halted;

/// The most cells the radii are cut into, and the most times one is halved (the pin's caps).
const CELLS: usize = 4096;
const DEPTH: u32 = 32;

/// How far, as a fraction of their size, the screws of two flanks read back from nets may
/// stand apart and be one: two readings of [`super::RECOGNISED`] each, and their rounding.
const ONE_SCREW: f64 = 4.0 * super::RECOGNISED;

/// The two flanks of a thread's groove (module docs).
pub struct ThreadGroove {
    flanks: [Side; 2],
    /// Which of the two bounds the groove from below along the axis.
    lower: usize,
    pitch: f64,
    /// The rise that brings the upper flank into the pitch above the lower.
    turns: f64,
    radial: Vec3,
}

/// One flank: its line's section, unmoved, and how the radius runs along the line.
struct Side {
    section: LineSection,
    /// Which way along the line's normal the groove grows, 1 or -1.
    grows: f64,
    /// The radius at the line's start, and its rate.
    radius: [f64; 2],
    /// How far the flank's own sweep may stand from this section carried by the first flank's
    /// screw, for a point of the line between its two ends.
    off: f64,
}

/// How far from where `screw` carries it a point within `size` of `at`, a point of `screw`'s axis,
/// may be carried by `other`, over every turn of `other`'s stations and one more at each end, from
/// above: over a turn by `t` the axes' directions `k`, `j` with a difference `e` turn it at most
/// `5 e size` apart, axes `g` apart `2 g`, and the rises `p k`, `q j` a turn `|p k - q j| |t| / 2 pi`.
///
/// `t` may be thousands of turns, so nothing is rounded before it is multiplied by: the difference
/// of the rises is `(p - q) k + q (k - j)`, each difference of two stored numbers enclosed to its
/// last bit and nought where the two are one.
fn apart(screw: &FlankLine, other: &FlankLine, at: Point3, size: f64) -> f64 {
    let (k, j) = (screw.axis.as_vec(), other.axis.as_vec());
    let (p, q) = (screw.pitch, other.pitch);
    let less = |x: Vec3, y: Vec3| {
        let of = Ivl::difference;
        Vec3::new(of(x.x, y.x), of(x.y, y.y), of(x.z, y.z))
    };
    let (kk, jj) = (k.map(Ivl::from), j.map(Ivl::from));
    let bend = less(k, j);
    let rise = kk * Ivl::difference(p, q) + bend * Ivl::from(q);
    let to = less(other.origin.to_vec(), at.to_vec());
    let across = to - jj * to.dot(jj);
    let turn = other.turn;
    let round = Ivl::new(TAU, TAU.next_up());
    let most = Ivl::from(turn.min().abs().max(turn.max().abs())) + round;
    let bend = Ivl::from(5.0) * bend.norm() * Ivl::from(size);
    (bend + Ivl::from(2.0) * across.norm() + rise.norm() * most / round).hi
}

/// Whether a condition holds over a range of radii.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OverRadii {
    /// At every radius, proved.
    Everywhere,
    /// Proved to fail at some radius.
    Fails,
    /// Neither is proved.
    Undecided,
}

/// Why a flank's height is not given.
enum Unread {
    /// It is not enclosed over so wide a range.
    Not,
    /// The search was cut short.
    Halted(Halted),
}

impl Side {
    /// The height of the flank moved by `by` out of the groove, over the radii `r`.
    fn height(
        &self,
        by: f64,
        r: Ivl,
        radial: Vec3,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Ivl, Unread> {
        let d = self.grows * by;
        let [start, rate] = self.radius;
        // A point moves by `|d|`, so its radius changes by no more; the ends of the line's piece
        // stand past the radii by a little more than that, for the root to lie strictly inside.
        let past = d.abs() + 1.0e-6 * r.hi;
        let (near, far) = (r.lo - past, r.hi + past);
        if near <= 0.0 {
            return Err(Unread::Not);
        }
        let (a, b) = ((near - start) / rate, (far - start) / rate);
        // Past the line's ends what its two points are off by grows as the line runs on.
        let on = |t: f64| t.abs() + (1.0 - t).abs();
        let off = (Ivl::from(self.off) * Ivl::from(on(a).max(on(b)))).hi;
        if off.is_nan() || off > 1.0e-7 * r.hi {
            return Err(Unread::Not);
        }
        let d = Ivl::from(d) + Ivl::new(-off, off);
        let flank = Flank {
            section: &self.section,
            radius: Affine {
                origin: Ivl::from(start),
                rate: Ivl::from(rate),
            },
            distance: Affine::fixed(d),
            radial,
            stop,
        };
        let family = Ivl::from(0.0);
        let at = flank.inverse(
            Ivl::new(a.min(b), a.max(b)),
            Affine::fixed(r),
            family,
            &mut *budget,
        );
        let limit = budget.limit();
        let at = at.map_err(|why| match why {
            STOPPED => Unread::Halted(Halted::Stopped),
            SPENT => Unread::Halted(Halted::Exhausted(Exhausted { limit })),
            _ => Unread::Not,
        })?;
        let found = (self.section).family_bounds(at.lo, at.hi, radial, d);
        (found.ok().flatten().map(|b| b.section.height)).ok_or(Unread::Not)
    }
}

impl ThreadGroove {
    /// The groove between two flanks, each with the way along its own normal in which the groove
    /// grows (1 or -1); `None` where the two are not lines of one screw in one half-plane
    /// through its axis, where one of them runs along the axis, or where they do not bound the
    /// groove from below and from above.
    #[must_use]
    pub fn new(flanks: [(&FlankLine, f64); 2]) -> Option<Self> {
        let [(first, _), (second, _)] = flanks;
        let (origin, axis, pitch) = (first.origin, first.axis.as_vec(), first.pitch);
        // The axis beside the first line: where a screw's own origin stands along it is no matter.
        let at = origin + axis * (first.points[0] - origin).dot(axis);
        let lines = || first.points.iter().chain(&second.points);
        let size = lines()
            .map(|&p| (p.map(Ivl::from) - at.map(Ivl::from)).norm().hi)
            .fold(pitch.abs(), f64::max);
        // Reading the points and the origins rounds each coordinate, and their differences.
        let rounding = 32.0
            * f64::EPSILON
            * lines().map(|p| p.to_vec().length()).fold(
                origin.to_vec().length() + second.origin.to_vec().length(),
                f64::max,
            );
        let near = ONE_SCREW * size;
        let out = |v: Vec3| v - axis * v.dot(axis);
        let one = (second.axis.as_vec() - axis).length() <= ONE_SCREW
            && (second.pitch - pitch).abs() <= near
            && out(second.origin - at).length() <= near + rounding;
        // one motion to the last bit, whatever turn each flank is swept over
        let off = if (second.origin, second.axis, second.pitch) == (origin, first.axis, pitch) {
            [0.0; 2]
        } else {
            [0.0, apart(first, second, at, size)]
        };
        let radial = out(first.points[0] - origin);
        let far = radial.length();
        if !one || pitch == 0.0 || far <= near {
            return None;
        }
        let radial = radial * (1.0 / far);
        let side = |(line, grows): (&FlankLine, f64), off: f64| {
            let [a, b] = line.points;
            // Both ends on the half-plane, so the radius runs evenly along the line.
            let on = |p| {
                let v = out(p - origin);
                let r = v.dot(radial);
                let beside = (v - radial * r).length();
                (r > 0.0 && beside <= near + rounding).then_some((r, beside))
            };
            let ((from, a_off), (to, b_off)) = (on(a)?, on(b)?);
            let section = LineSection::new((a, b), (0.0, 1.0), (origin, axis, pitch), 0.0)?;
            ((to - from).abs() > near).then_some(Side {
                section,
                grows,
                radius: [from, to - from],
                off: (Ivl::from(off) + Ivl::from(a_off.max(b_off)) + Ivl::from(rounding)).hi,
            })
        };
        let [a, b] = [side(flanks[0], off[0])?, side(flanks[1], off[1])?];
        // Which way each flank's height goes as the groove grows, and where it stands, halfway.
        let read = |s: &Side| {
            let b = s
                .section
                .family_bounds(0.5, 0.5, radial, Ivl::from(0.0))
                .ok()??;
            let up = b.height_distance * Ivl::from(s.grows);
            let up = if up.lo > 0.0 {
                true
            } else if up.hi < 0.0 {
                false
            } else {
                return None;
            };
            Some((up, b.section.height.mid()))
        };
        let (at_a, at_b) = (read(&a)?, read(&b)?);
        let (lower, width) = match (at_a.0, at_b.0) {
            (false, true) => (0, at_b.1 - at_a.1),
            (true, false) => (1, at_a.1 - at_b.1),
            _ => return None,
        };
        let pitch = pitch.abs();
        Some(Self {
            flanks: [a, b],
            lower,
            pitch,
            turns: -(width / pitch).floor(),
            radial,
        })
    }

    /// The rise of one turn, above nought.
    #[must_use]
    pub const fn pitch(&self) -> f64 {
        self.pitch
    }

    /// Which of the two flanks, in the order they were given, bounds the groove from below along
    /// the axis.
    #[must_use]
    pub const fn lower(&self) -> usize {
        self.lower
    }

    /// Over the radii `r` the width along the axis of the groove with its flanks, in the order
    /// they were given, moved out of it by `moves`: enclosed at every turn, and below nought where the flanks
    /// have passed each other. `Ok(None)` where it is not read over so wide a range.
    ///
    /// # Errors
    ///
    /// The stop, and the budget: a unit for the question and one for each cell and step of the two
    /// flanks' searches, each paid before it is read.
    pub fn width(
        &self,
        moves: [f64; 2],
        r: Ivl,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ivl>, Halted> {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(Halted::Exhausted)?;
        let mut heights = [Ivl::from(0.0); 2];
        for ((height, side), by) in heights.iter_mut().zip(&self.flanks).zip(moves) {
            *height = match side.height(by, r, self.radial, (&mut *budget, stop)) {
                Ok(h) => h,
                Err(Unread::Not) => return Ok(None),
                Err(Unread::Halted(h)) => return Err(h),
            };
        }
        let [first, second] = heights;
        let (low, high) = if self.lower == 0 {
            (first, second)
        } else {
            (second, first)
        };
        let lift = Ivl::from(self.turns) * Ivl::from(self.pitch);
        Ok(Some(high - low + lift))
    }

    /// Whether the groove with its flanks moved by `moves` is narrower than the pitch at every
    /// radius of `radii`, so that no two of its turns touch. The flanks are the sweeps: a net that
    /// stands for one is allowed for by the caller, in the moves.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn turns_apart(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OverRadii, Halted> {
        self.held(moves, radii, (budget, stop), |w| Ivl::from(self.pitch) - w)
    }

    /// Whether the groove with its flanks moved by `moves` is wider than nought at every radius
    /// of `radii`.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn open(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OverRadii, Halted> {
        self.held(moves, radii, (budget, stop), |w| w)
    }

    /// Whether the groove with its flanks moved by `moves` is at least `least` wide at every radius of
    /// `radii`.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn wider(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OverRadii, Halted> {
        self.kept(moves, radii, (budget, stop), |w| w - Ivl::from(least))
    }

    /// Whether at least `least` is left between one turn of the groove and the next, with its flanks
    /// moved by `moves`, at every radius of `radii`.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn land_wider(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OverRadii, Halted> {
        let rest = Ivl::from(self.pitch) - Ivl::from(least);
        self.kept(moves, radii, (budget, stop), |w| rest - w)
    }

    /// Whether less than `least` is left between one turn of the groove and the next, with its flanks
    /// moved by `moves`, at every radius of `radii`.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn land_gone(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<OverRadii, Halted> {
        let rest = Ivl::from(self.pitch) - Ivl::from(least);
        self.held(moves, radii, (budget, stop), |w| w - rest)
    }

    /// Whether `room` of the width is above nought at every radius (module docs).
    fn held(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        work: (&mut Budget, &Stop),
        room: impl Fn(Ivl) -> Ivl,
    ) -> Result<OverRadii, Halted> {
        self.over(moves, radii, work, |w| match room(w) {
            x if x.lo > 0.0 => Some(true),
            x if x.hi <= 0.0 => Some(false),
            _ => None,
        })
    }

    /// Whether `room` of the width is nought or above at every radius.
    fn kept(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        work: (&mut Budget, &Stop),
        room: impl Fn(Ivl) -> Ivl,
    ) -> Result<OverRadii, Halted> {
        self.over(moves, radii, work, |w| match room(w) {
            x if x.lo >= 0.0 => Some(true),
            x if x.hi < 0.0 => Some(false),
            _ => None,
        })
    }

    /// Whether `holds` says yes of the width at every radius, asked of cells of them: yes or no where
    /// that is proved of the whole cell.
    fn over(
        &self,
        moves: [f64; 2],
        [from, to]: [f64; 2],
        (budget, stop): (&mut Budget, &Stop),
        holds: impl Fn(Ivl) -> Option<bool>,
    ) -> Result<OverRadii, Halted> {
        let mut pending = vec![(Ivl::new(from.min(to), from.max(to)), 0_u32)];
        let mut decided = true;
        for _ in 0..CELLS {
            let Some((cell, depth)) = pending.pop() else {
                return Ok(if decided {
                    OverRadii::Everywhere
                } else {
                    OverRadii::Undecided
                });
            };
            match self.width(moves, cell, budget, stop)?.and_then(&holds) {
                Some(true) => continue,
                Some(false) => return Ok(OverRadii::Fails),
                None => {}
            }
            let mid = cell.mid();
            if depth >= DEPTH || !(cell.lo < mid && mid < cell.hi) {
                decided = false;
                continue;
            }
            pending.push((Ivl::new(mid, cell.hi), depth + 1));
            pending.push((Ivl::new(cell.lo, mid), depth + 1));
        }
        Ok(OverRadii::Undecided)
    }
}
