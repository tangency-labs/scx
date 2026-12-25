// Written for solidcorex. Apache-2.0.
//! Whether the sides of two patches meet the other patch along or at the rims of both alone
//! ([`Candidates::sides_on_sides`], row PF4788). scx's own: the pin has no such proof.
//!
//! With `Z` the coincidence, each side of each patch is cut into parts in order, and each part is
//!
//! - **off**: proved more than `Z` from the whole other patch, its rims too;
//! - on a **rim** of both: every point of it proved within `Z` of a rim of the other patch, as far as
//!   that patch has it (`Curve::coincident_within`). That is what makes the two one edge, and nothing
//!   wider does: the edges' own meeting has what lies there;
//! - on a **slope**: standing over the other patch at one end, on the one side of it, the part is nowhere on that
//!   patch from there on;
//! - or **open**, none of these.
//!
//! A run of parts that are neither off nor on a rim holds no meeting in two cases ([`Stretch`]):
//!
//! - It is at most `Z / 2` long and next to a part that is off. Every point of it is then at least
//!   `Z / 2` from the other patch.
//! - It leaves a rim of both by slopes that all go one way, and goes off, or the same read from its end. Where each
//!   begins, the side is proved not to be on the far side of the other patch, by however little: a slope may be so shallow that it
//!   makes up a hair only far inside the rim.
//!
//! **The slope.** Let `S_u`, `S_v` be boxes of the other patch's partials over one rectangle of its parameters that
//! holds every piece within `Z` of the part and the feet of its two ends, `N` their cross product and `T` a box of the side's tangent. The slope is
//! up where `N . T > 0` and `N . N > 0` for every choice in the boxes. Let the part start at `p`, let `q` be any place
//! of the patch in the rectangle (the foot of `p`), and `N . (p - q) >= 0` for every choice, both points enclosed with what
//! their evaluation may lack. Let the side be at a place `q'` of the patch later in the part. Then `q' - q = (p - q) + d t`
//! with `d > 0` and `t` in `T`; and, by the mean value along the line from `q` to `q'` in the rectangle, `q' - q` is in the
//! span of two vectors `a` of `S_u` and `b` of `S_v`. So `(a x b) . (q' - q)` is nought, and it is
//! `(a x b) . (p - q) + d (a x b) . t`, more than nought. A slope down is the same with the signs turned. That `q` is
//! nearest `p`, and square under it, is no part of this.
//!
//! Where the other patch bends away from the side at a rim of both, tangent to it there, `N . T` is nought on the rim, and a part a little
//! more than `Z` from it has the rim in its rectangle: no part there is on a strict slope, however small.
//! It is on one read from its nearer end alone where the start outweighs what `N . T` may lack: with `d` at most the part's
//! length `D` in its parameter, the sum above is at least `min N . (p - q) + D min(N . T)`.
//!
//! Anything else is undecided: a stretch that lies on the other patch's inside, whether or not it
//! leaves it further on; one that touches that inside at a point, or pierces it; one that stays within `Z`
//! from rim to rim. No use is made of a patch that may go on from the side: there may be none.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::{Candidates, Piece, PiecePair, sides_of};
use crate::error::SsiError;

/// The most pairs looked at for one side of a patch: a limit of effort, not of proof.
const MOST_SIDES: usize = 1 << 16;

/// The longest run next to a part that is off that needs no proof of its own, in coincidences: what is
/// left of one between the two is the least distance of its points from the other patch.
const SHORT: f64 = 0.5;

/// The size below which a part of a side is not cut, in coincidences: eight make [`SHORT`].
const PART: f64 = 1.0 / 16.0;

/// The size below which a piece of the other patch is not cut to prove a part off, in coincidences.
const OVER: f64 = 0.5;

/// What is proved of a part of a side (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in super::super) enum Part {
    Off,
    Rim,
    Slope {
        grows: bool,
        /// Whether, read from its start, it goes away from the other patch: the height there is not on the
        /// far side of nought.
        from: bool,
        /// The same, read back from its end.
        to: bool,
    },
    Open,
}

/// What a run of parts neither off nor on a rim began beside.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Since {
    /// The side's own start.
    Start,
    Off,
    Rim,
}

/// Parts one after the other on one slope.
#[derive(Clone, Copy, Debug)]
struct Sloped {
    grows: bool,
    long: f64,
    /// Whether each goes away from the other patch read back from its end.
    back: bool,
}

/// The run of parts neither off nor on a rim that the look along a side is in (module docs).
#[derive(Debug)]
pub(in super::super) struct Stretch {
    since: Since,
    /// The longest run that is far from the other patch for being next to a part that is off.
    short: f64,
    /// The length of the first parts, that near to a part before them that is off.
    head: f64,
    /// The parts on one slope after those.
    slope: Option<Sloped>,
    /// The length from the first part that has no proof yet: it has to be off after this.
    tail: f64,
}

impl Stretch {
    pub(in super::super) const fn new(short: f64) -> Self {
        Self::after(Since::Start, short)
    }

    const fn after(since: Since, short: f64) -> Self {
        Self {
            since,
            short,
            head: 0.0,
            slope: None,
            tail: 0.0,
        }
    }

    const fn is_empty(&self) -> bool {
        self.head == 0.0 && self.slope.is_none() && self.tail == 0.0
    }

    /// Takes the next part, `long` at most. `false` where the run can no longer be proved to hold no meeting.
    pub(in super::super) fn next(&mut self, part: Part, long: f64) -> bool {
        match part {
            Part::Off => {
                let kept = self.slope.map_or(0.0, |s| s.long);
                // A slope between two parts that are off may cross the other patch.
                let free = self.since == Since::Rim || self.tail > 0.0 || kept <= self.short;
                *self = Self::after(Since::Off, self.short);
                free
            }
            Part::Rim => {
                let free = match self.since {
                    _ if self.is_empty() => true,
                    Since::Off if self.tail == 0.0 => self.slope.is_none_or(|s| s.back),
                    _ => false,
                };
                *self = Self::after(Since::Rim, self.short);
                free
            }
            Part::Slope { .. } | Part::Open => {
                if self.tail > 0.0 {
                    self.tail += long;
                    return self.tail <= self.short;
                }
                if self.since == Since::Off
                    && self.slope.is_none()
                    && self.head + long <= self.short
                {
                    self.head += long;
                    return true;
                }
                if let Part::Slope { grows, from, to } = part {
                    let (goes_on, so_far, back) = match (self.slope, self.since) {
                        (Some(s), Since::Rim) => (s.grows == grows && from, s.long, true),
                        (Some(s), _) => (s.grows == grows, s.long, s.back),
                        (None, Since::Off) => (true, 0.0, true),
                        (None, Since::Rim) => (from, 0.0, true),
                        (None, Since::Start) => (false, 0.0, true),
                    };
                    if goes_on {
                        self.slope = Some(Sloped {
                            grows,
                            long: so_far + long,
                            back: back && to,
                        });
                        return true;
                    }
                }
                // From a rim the slope before this holds no meeting; from a part that is off it
                // has to be short too.
                let before = match (self.since, self.slope) {
                    (Since::Off, Some(s)) => s.long,
                    _ => 0.0,
                };
                self.tail = before + long;
                self.tail <= self.short
            }
        }
    }

    /// Whether the run holds no meeting where the side ends with it.
    pub(in super::super) fn ends(&self) -> bool {
        self.slope.is_none() && self.tail == 0.0
    }
}

/// A side of a patch as a curve.
struct Rim {
    curve: Curve,
    over: Extent1d,
    /// How far the side and the curve may be apart.
    off: f64,
}

/// The side being looked along.
struct Side<'r> {
    /// The patch it is a side of.
    of: usize,
    along_v: bool,
    rim: Option<&'r Rim>,
}

/// A place on a patch nearest a point, as far as Newton's steps find it.
struct Foot {
    at: Point2,
    /// How far the point is from it along the normal, signed, and aside.
    height: f64,
    aside: f64,
}

impl Candidates<'_> {
    /// Whether the patches are proved to meet along no side of either, and at no place of one, but where it is
    /// on a rim of both (module docs). `false` is "not proved". A side no longer than the coincidence is
    /// a point (a pole), which is on the sides beside it.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub(super) fn sides_on_sides(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let rims = [0, 1].map(|k| [0, 1, 2, 3].map(|at| self.rim(k, at)));
        let [ra, rb] = &rims;
        for (k, (own, other)) in [(ra, rb), (rb, ra)].into_iter().enumerate() {
            let Some(e) = self.extents.get(k) else {
                return Ok(false);
            };
            for ((at, line), rim) in sides_of(e, e).into_iter().enumerate().zip(own) {
                let Some(line) = line.and_then(|line| self.piece(k, line, None)) else {
                    return Ok(false);
                };
                if line.bbox.max_length() <= self.tol {
                    continue;
                }
                let side = Side {
                    of: k,
                    along_v: at < 2,
                    rim: rim.as_ref(),
                };
                if !self.side_free(&side, &line, other, budget, stop)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Side `at` of patch `side` ([`sides_of`]'s order) as a curve, a circle where it is proved one.
    fn rim(&self, side: usize, at: usize) -> Option<Rim> {
        let (s, e) = (self.surfaces.get(side)?, self.extents.get(side)?);
        let net = s.to_nurbs(e).ok()?;
        let axis = if at < 2 { ParamAxis::U } else { ParamAxis::V };
        let (lo, hi) = net.knot_vector(axis).ends();
        let curve = net
            .iso(axis, if at.is_multiple_of(2) { lo } else { hi })
            .ok()?;
        let over = curve.domain();
        let curve = Curve::Nurbs(curve.into());
        Some(match curve.as_arc_within(over, self.tol / 1024.0) {
            Some((circle, over, off)) => Rim {
                curve: Curve::Circle(circle),
                over,
                off,
            },
            None => Rim {
                curve,
                over,
                off: 0.0,
            },
        })
    }

    /// Whether the side `line` holds no meeting off the rims of both. Its parts are looked at in order, each
    /// halved until something is proved of it or it is as small as [`PART`], and the look
    /// ends with the first run that shows nothing.
    ///
    /// perf: a part within the coincidence of the other patch asks for the nearest place on each of its rims, and, on none
    /// of them, for the slope over the pieces near it.
    fn side_free(
        &self,
        side: &Side<'_>,
        line: &Piece,
        rims: &[Option<Rim>; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let mut overs: Vec<Piece> = Vec::new();
        for pair in &self.pairs {
            budget.charge(1)?;
            stop.check()?;
            let p = if side.of == 0 { pair.b } else { pair.a };
            if !overs.iter().any(|o| o.uv == p.uv) {
                overs.push(p);
            }
        }
        let (mut run, mut looked) = (Stretch::new(SHORT * self.tol), 0);
        let mut stack = vec![(*line, overs)];
        while let Some((line, overs)) = stack.pop() {
            let Some(near) = self.near(side.of, &line, overs, &mut looked, budget, stop)? else {
                return Ok(false);
            };
            let long = line.bbox.max_length();
            let small = long <= PART * self.tol;
            let part = if near.is_empty() || self.off_from_foot(side.of, &line, &near) {
                Part::Off
            } else if self.on_rim(side, &line, rims, budget, stop)? {
                Part::Rim
            } else {
                // Within the coincidence of a rim a part is cut to the end, so that where the side passes it, it is
                // seen on it.
                let by_rim = !self.off_rims(side.of, &line, &near);
                match self.slope(side, &line, &near) {
                    Some(slope) if small || !by_rim => slope,
                    _ if small => Part::Open,
                    _ => {
                        let Some([first, then]) = self.halved(side.of, &line) else {
                            return Ok(false);
                        };
                        stack.push((then, near.clone()));
                        stack.push((first, near));
                        continue;
                    }
                }
            };
            // The longest way through the part's box.
            let long = line.bbox.min().distance(line.bbox.max());
            if !run.next(part, long) {
                return Ok(false);
            }
        }
        Ok(run.ends())
    }

    /// The pieces of `overs`, of the other patch, not proved more than the coincidence off the part `line` of a side of patch
    /// `k`, cut to its size or to [`OVER`]. `None` past [`MOST_SIDES`] or where a piece cannot be cut.
    fn near(
        &self,
        k: usize,
        line: &Piece,
        mut overs: Vec<Piece>,
        looked: &mut usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Piece>>, SsiError> {
        let long = line.bbox.max_length().max(OVER * self.tol);
        let mut near = Vec::new();
        while let Some(over) = overs.pop() {
            budget.charge(1)?;
            stop.check()?;
            *looked += 1;
            if *looked > MOST_SIDES {
                return Ok(None);
            }
            if self.line_apart(k, line, &over) {
                continue;
            }
            if over.bbox.max_length() <= long {
                near.push(over);
                continue;
            }
            let Some(halves) = self.halved(1 - k, &over) else {
                return Ok(None);
            };
            overs.extend(halves);
        }
        Ok(Some(near))
    }

    /// Whether the part `line` of a side of patch `k` is proved more than the coincidence off every piece of `near` along
    /// the way to its middle from the place of the other patch nearest that. Past a rim that way is neither
    /// along the patch's normal nor square to its side, and along each of those the two may be nearer than
    /// the coincidence, however small the pieces are.
    fn off_from_foot(&self, k: usize, line: &Piece, near: &[Piece]) -> bool {
        let (Some(s), Some(o)) = (self.surfaces.get(k), self.surfaces.get(1 - k)) else {
            return false;
        };
        let mid = s.point(line.uv.mid());
        let Some(way) = self.foot(1 - k, mid, near).map(|f| mid - o.point(f.at)) else {
            return false;
        };
        way.length() > self.tol
            && near.iter().all(|over| {
                let (a, b) = if k == 0 {
                    (*line, *over)
                } else {
                    (*over, *line)
                };
                self.apart_by(&PiecePair::new(a, b), &[Some(way)])
            })
    }

    /// Whether the part `line` of a side of patch `k` and the piece `over` of the other patch are
    /// proved apart by more than the coincidence.
    fn line_apart(&self, k: usize, line: &Piece, over: &Piece) -> bool {
        let pair = if k == 0 {
            PiecePair::new(*line, *over)
        } else {
            PiecePair::new(*over, *line)
        };
        self.prove(&pair).is_none() || self.apart_sideways(&pair)
    }

    /// Whether the part `line` of a side of patch `k` is proved more than the coincidence off the other patch's
    /// rims, those of the pieces `near` that reach one: the rest are off with their pieces.
    fn off_rims(&self, k: usize, line: &Piece, near: &[Piece]) -> bool {
        self.extents.get(1 - k).is_some_and(|e| {
            near.iter()
                .flat_map(|p| sides_of(&p.uv, e))
                .flatten()
                .all(|rim| {
                    self.piece(1 - k, rim, None)
                        .is_some_and(|rim| self.line_apart(k, line, &rim))
                })
        })
    }

    /// Whether every point of the part `line` is proved within the coincidence of one of `rims`, the other
    /// patch's, between the feet of the part's ends on it.
    fn on_rim(
        &self,
        side: &Side<'_>,
        line: &Piece,
        rims: &[Option<Rim>; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let (Some(s), Some(own)) = (self.surfaces.get(side.of), side.rim) else {
            return Ok(false);
        };
        let ends = [line.uv.min(), line.uv.mid(), line.uv.max()].map(|uv| s.point(uv));
        let mut part = None;
        for rim in rims.iter().flatten() {
            let Some((on, _)) = between(rim, ends, self.tol, budget, stop)? else {
                continue;
            };
            // The part's ends on its own curve, asked for once: `gap` is how far they are off it, which the
            // curve between them may lack of the part.
            if part.is_none() {
                part = between(own, ends, self.tol, budget, stop)?;
            }
            let Some((of, gap)) = part else {
                return Ok(false);
            };
            let within = (Ivl::from(self.tol)
                - Ivl::from(own.off)
                - Ivl::from(rim.off)
                - Ivl::from(gap) * Ivl::from(2.0))
            .lo;
            if within <= 0.0 {
                continue;
            }
            let at = rim.curve.point(on.mid());
            if own.curve.stays_within(of.min(), of.max(), at, within)
                || own
                    .curve
                    .coincident_within(&of, &rim.curve, &on, within)
                    .is_some()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The part `line` as a slope over the other patch, up along its normal or down (module docs); `None` where it is not proved one.
    /// `near` holds every piece within the coincidence of the part.
    fn slope(&self, side: &Side<'_>, line: &Piece, near: &[Piece]) -> Option<Part> {
        let (s, o) = (self.surfaces.get(side.of)?, self.surfaces.get(1 - side.of)?);
        let ends = [line.uv.min(), line.uv.max()].map(|uv| s.point(uv));
        let feet = ends.map(|p| self.foot(1 - side.of, p, near));
        let mut over = near.iter().map(|p| p.uv).reduce(Extent2d::union)?;
        for foot in feet.iter().flatten() {
            over = over.union(Extent2d::from_corners(foot.at, foot.at)?);
        }
        let (own, jet) = (s.swept_jet_over(line.uv)?, o.swept_jet_over(over)?);
        let normal = jet.su.cross(jet.sv);
        let way = normal.dot(if side.along_v { own.sv } else { own.su });
        let known = way.lo.is_finite() && way.hi.is_finite() && normal.dot(normal).lo > 0.0;
        if !known {
            return None;
        }
        // `N . (p - q)` at the part's start and at its end.
        let point = |s: &Surface, uv: Point2| {
            let b = s.box_over(Extent2d::from_corners(uv, uv)?)?;
            let (lo, hi) = (b.min(), b.max());
            Some(Vec3::new(
                Ivl::new(lo.x, hi.x),
                Ivl::new(lo.y, hi.y),
                Ivl::new(lo.z, hi.z),
            ))
        };
        let over_foot = |uv: Point2, foot: &Option<Foot>| {
            let (p, q) = (point(s, uv)?, point(o, foot.as_ref()?.at)?);
            Some(normal.dot(p - q))
        };
        let [first, last] = &feet;
        let starts = [
            over_foot(line.uv.min(), first),
            over_foot(line.uv.max(), last),
        ];
        if way.lo <= 0.0 && way.hi >= 0.0 {
            let from = first.as_ref()?.height.abs() <= last.as_ref()?.height.abs();
            return outweighs(
                side,
                line,
                from,
                if from { starts[0] } else { starts[1] }?,
                way,
            );
        }
        let grows = way.lo > 0.0;
        // Read back from its end, a slope up goes down.
        let away = |start: Option<Ivl>, up: bool| {
            start.is_some_and(|start| if up { start.lo >= 0.0 } else { start.hi <= 0.0 })
        };
        Some(Part::Slope {
            grows,
            from: away(starts[0], grows),
            to: away(starts[1], !grows),
        })
    }

    /// The place on patch `side` nearest `p`, by Newton's steps from the nearest middle of the pieces `near`, kept on the
    /// patch. Wherever they end is a place of the patch.
    fn foot(&self, side: usize, p: Point3, near: &[Piece]) -> Option<Foot> {
        let (s, e) = (self.surfaces.get(side)?, self.extents.get(side)?);
        let far = |q: &Piece| s.point(q.uv.mid()).distance(p);
        let first = near.iter().min_by(|a, b| far(a).total_cmp(&far(b)))?;
        let mut uv = first.uv.mid();
        let mut best: Option<Foot> = None;
        for _ in 0..16 {
            let jet = s.jet::<1>(uv, [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let n = su.cross(sv).normalized().map(UnitVec3::as_vec)?;
            let to = p - s.point(uv);
            let height = to.dot(n);
            let now = Foot {
                at: uv,
                height,
                aside: (to - n * height).length(),
            };
            if best.as_ref().is_some_and(|b| b.aside <= now.aside) {
                break;
            }
            best = Some(now);
            // `su du + sv dv + n t = to`
            let det = su.cross(sv).dot(n);
            let (du, dv) = (to.cross(sv).dot(n) / det, su.cross(to).dot(n) / det);
            // A step past a side ends on it, at the place of the side nearest `p`: the other parameter is solved for
            // again, as the partials need not be square to each other.
            let onto = |at: f64, step: f64, lo: f64, hi: f64| {
                let end = (at + step).clamp(lo, hi);
                (end, end - at, end != at + step)
            };
            let (u, du, past_u) = onto(uv.x, du, e.x_min(), e.x_max());
            let dv = if past_u {
                (to - su * du).dot(sv) / sv.dot(sv)
            } else {
                dv
            };
            let (v, dv, past_v) = onto(uv.y, dv, e.y_min(), e.y_max());
            let u = if past_v && !past_u {
                let du = (to - sv * dv).dot(su) / su.dot(su);
                (uv.x + du).clamp(e.x_min(), e.x_max())
            } else {
                u
            };
            if !(u.is_finite() && v.is_finite()) {
                break;
            }
            uv = Point2::new(u, v);
        }
        best
    }
}

/// The part `line` as a slope read from its nearer end alone, its start where `from`, where `start`, `N . (p - q)` there,
/// outweighs what `way`, the slope over the whole part, may lack (module docs).
fn outweighs(side: &Side<'_>, line: &Piece, from: bool, start: Ivl, way: Ivl) -> Option<Part> {
    let above = start.lo > 0.0;
    // The slope as read from that end, to the side of the patch the part is on there.
    let away = if from == above { way } else { -way };
    let start = if above { start } else { -start };
    let (lo, hi) = (line.uv.min(), line.uv.max());
    let long = if side.along_v {
        Ivl::from(hi.y) - Ivl::from(lo.y)
    } else {
        Ivl::from(hi.x) - Ivl::from(lo.x)
    };
    let least = Ivl::from(start.lo) + Ivl::from(long.hi) * Ivl::from(away.lo.min(0.0));
    (least.lo > 0.0).then_some(Part::Slope {
        grows: from == above,
        from,
        to: !from,
    })
}

/// The part of `rim` between the feet of the first and the last of three points in order along another
/// curve, on either side of the middle one's, and how far those two are from their feet at most.
/// `None` where a foot is more than `within` off.
fn between(
    rim: &Rim,
    [first, mid, last]: [Point3; 3],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, f64)>, SsiError> {
    let mut foot = |p: Point3, over: Extent1d| -> Result<Option<(f64, f64)>, SsiError> {
        budget.charge(1)?;
        stop.check()?;
        match rim.curve.invert_within(p, Some(&over), budget, stop) {
            Ok(at) => {
                let t = at.foot().at.clamp(over.min(), over.max());
                Ok(Some((t, rim.curve.point(t).distance(p))))
            }
            Err(CurveError::Exhausted(x)) => Err(x.into()),
            Err(CurveError::Stopped) => Err(SsiError::Stopped),
            Err(_) => Ok(None),
        }
    };
    let Some((at, off)) = foot(mid, rim.over)? else {
        return Ok(None);
    };
    let (Some(before), Some(after)) = (
        Extent1d::new(rim.over.min(), at),
        Extent1d::new(at, rim.over.max()),
    ) else {
        return Ok(None);
    };
    if off.is_nan() || off > within {
        return Ok(None);
    }
    let mut best: Option<(Extent1d, f64)> = None;
    // The two curves may run either way along each other.
    for (p, q) in [(first, last), (last, first)] {
        let (Some((lo, a)), Some((hi, b))) = (foot(p, before)?, foot(q, after)?) else {
            continue;
        };
        let gap = a.max(b);
        if gap <= within
            && best.is_none_or(|(_, g)| gap < g)
            && let Some(on) = Extent1d::new(lo, hi)
        {
            best = Some((on, gap));
        }
    }
    Ok(best)
}
