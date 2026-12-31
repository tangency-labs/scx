// Written for solidcorex. Apache-2.0.
//! Corners out of one point that a draft doesn't take a resolution apart by the height a stage
//! ends at: one corner there (#2718, #3709).
//!
//! Where loops of a region touch ([`Region::pinches`]) each has a corner of its own above the
//! touch, and so has each end of a piece a corner rule put in at a corner. How far apart those
//! are depends on the draft, the height and the angles: two corners tip to tip may be ten times
//! as far apart as their walls have moved, two at a square corner less than three times. So their real distance is
//! read, between the places as they would be stored, with the full check's own bar
//! ([`least_apart_along`]): what is thinner than the resolution is one corner, and what is
//! exactly the resolution stays two.
//!
//! The one corner stands at the mean of those it stands for. The loops touch there as they did
//! below, so their walls share one straight edge up from the touch, the form the straight
//! extrusion of the same region has. A piece whose two ends are one corner has no wall.
//!
//! Refused by name ([`TaperUnsupported::CornerParts`]): a chain of corners, each near the next,
//! whose mean is too far from one of them; a piece's two ends at one corner with a corner
//! between them that is not; and a curved seam that goes further sideways than the resolution,
//! as the straight edge would not be shown to stand for it.

use std::collections::BTreeMap;

use scx_base::union_find::{join, root};
use scx_num::budget::{Budget, Stop};
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_num::{fmath, units::Resolution};
use scx_planar::{
    Joint, LoopId, PastError, PlanPiece, PlanRing, Region, RegionBooleanError, Segment, SegmentRef,
    circle_point,
};

use super::{Place, moved_circle};
use crate::{TaperDefect, TaperError, TaperUnsupported};

/// A joint: its ring, and its place among the ring's joints (0 for a whole circle's seam).
type JointAt = (usize, usize);

/// The corners at a stage's top that stand for several.
#[derive(Debug, Default)]
pub(super) struct Tips {
    /// The corner each joint has part in.
    of: BTreeMap<JointAt, usize>,
    /// Where each stands.
    at: Vec<Point2>,
    /// For a corner and a ring that comes to it, the ring the cap's boundary goes on along
    /// (only where the rings are the loops' own: those that go on as one are one already).
    onward: BTreeMap<(usize, usize), usize>,
    /// For each corner at a touch, the walls on the edge up to it, counter-clockwise round it.
    round: Vec<Vec<Wall>>,
}

/// A wall that stands on the edge up to a corner.
#[derive(Debug, Clone, Copy)]
pub(super) struct Wall {
    pub(super) ring: usize,
    pub(super) piece: usize,
    /// Whether it leaves the corner, along its ring, or comes to it.
    pub(super) leaves: bool,
}

/// Where a stage ends, for [`Tips::of`].
pub(super) struct Top<'a> {
    pub(super) region: &'a Region,
    pub(super) rings: &'a [PlanRing],
    /// Each ring's joints there.
    pub(super) joints: &'a [Vec<Point2>],
    pub(super) slope: f64,
    /// Whether a cap is there, or an event. At an event only a touch's corners are read: how a
    /// piece put in at a corner goes on there is the section's ([`scx_planar::Offset::past`]).
    pub(super) capped: bool,
    /// The stage's length, and the heights of its foot above the span's start.
    pub(super) h: f64,
    pub(super) h0: f64,
    /// The frame at the span's start.
    pub(super) place: &'a Place,
    pub(super) res: Resolution,
}

/// A joint out of a point other joints come from too.
struct Out {
    joint: JointAt,
    /// Its place at the top.
    top: Point2,
    /// Whether its seam is a conic.
    curved: bool,
    /// The piece that ends there and the one that starts there, and the segments they move.
    pieces: [usize; 2],
    between: [SegmentRef; 2],
}

/// Several joints that are one corner, or one alone.
struct Corner {
    at: Point2,
    stored: Point3,
    members: Vec<usize>,
}

impl Tips {
    /// The corner `joint` has part in, if it stands for several.
    pub(super) fn corner(&self, joint: JointAt) -> Option<usize> {
        self.of.get(&joint).copied()
    }

    /// Where the corners stand.
    pub(super) fn places(&self) -> &[Point2] {
        &self.at
    }

    /// The ring the cap goes on along from `ring` at `corner`, where it changes rings.
    pub(super) fn onward(&self, corner: usize, ring: usize) -> Option<usize> {
        self.onward.get(&(corner, ring)).copied()
    }

    /// For each corner, the walls on the edge up to it, counter-clockwise (none where it is at no
    /// touch: only two stand there).
    pub(super) fn round(&self) -> &[Vec<Wall>] {
        &self.round
    }

    /// Whether the cap goes from ring to ring anywhere.
    pub(super) fn joins_rings(&self) -> bool {
        !self.onward.is_empty()
    }

    /// The corners of `top` nearer to each other than the resolution, of those that come out of one
    /// point below. A unit a joint and a unit a pair looked at, the stop looked at with each.
    pub(super) fn of(top: &Top<'_>, budget: &mut Budget, stop: &Stop) -> Result<Self, TaperError> {
        let mut out = Self::default();
        let mut pay = |n: usize| -> Result<(), TaperError> {
            stop.check()?;
            budget
                .charge(n as u64)
                .map_err(|e| top.spent(RegionBooleanError::Exhausted(e)))
        };
        pay(top.rings.len())?;
        // no point has two joints out of it but at a touch or beside a piece put in
        let inserted = |r: &PlanRing| r.pieces.iter().any(|p| p.base.is_none());
        if top.region.pinches().is_empty() {
            let mut any = false;
            for r in top.rings {
                pay(r.pieces.len())?;
                any = any || inserted(r);
            }
            if !(any && top.capped) {
                return Ok(out);
            }
        }
        let mut touches = BTreeMap::new();
        for (k, &p) in top.region.pinches().iter().enumerate() {
            pay(1)?;
            touches.insert(bits(p), k);
        }
        let mut from: BTreeMap<(u64, u64), Vec<Out>> = BTreeMap::new();
        for (ri, (ring, joints)) in top.rings.iter().zip(top.joints).enumerate() {
            if let [p] = ring.pieces.as_slice()
                && p.end.is_none()
            {
                pay(1)?;
                // seamed at the touch, a vertex of both
                if let Some((foot, at)) = seam_ends(p, top)?
                    && touches.contains_key(&bits(foot))
                {
                    from.entry(bits(foot)).or_default().push(Out {
                        joint: (ri, 0),
                        top: at,
                        curved: false,
                        pieces: [0, 0],
                        between: [p.source; 2],
                    });
                }
                continue;
            }
            let next = ring.pieces.iter().cycle().skip(1);
            for (j, ((p, q), &at)) in ring.pieces.iter().zip(next).zip(joints).enumerate() {
                pay(1)?;
                let end = p.end.ok_or(TaperError::Defect(TaperDefect::Plan))?;
                from.entry(bits(end.at)).or_default().push(Out {
                    joint: (ri, j),
                    top: at,
                    curved: end.kind == Joint::Meet,
                    pieces: [j, (j + 1) % ring.pieces.len()],
                    between: [p.source, q.source],
                });
            }
        }
        for (foot, group) in &from {
            if group.len() < 2 || !(top.capped || touches.contains_key(foot)) {
                continue;
            }
            let point = Point2::new(f64::from_bits(foot.0), f64::from_bits(foot.1));
            for c in top.corners(group, &mut pay)? {
                if c.members.len() < 2 {
                    continue;
                }
                let own = out.at.len();
                out.at.push(c.at);
                for m in &c.members {
                    let Some(o) = group.get(*m) else { continue };
                    let zone = top.res.zone().mm();
                    if apart(o.top, c.at) >= zone || (o.curved && apart(o.top, point) >= zone) {
                        return Err(top.parts(o));
                    }
                    out.of.insert(o.joint, own);
                }
                let round = match touches.get(foot) {
                    Some(&k) => out.walls_round(top, k, group, &c, &mut pay)?,
                    None => Vec::new(),
                };
                if top.slope < 0.0 {
                    // the cap goes on along the next clockwise, as `Region::walks` does
                    for (i, w) in round.iter().enumerate().filter(|(_, w)| !w.leaves) {
                        let next = round.get((i + round.len() - 1) % round.len());
                        let next = next.filter(|n| n.leaves);
                        let next = next.ok_or(TaperError::Defect(TaperDefect::Plan))?;
                        if next.ring != w.ring {
                            out.onward.insert((own, w.ring), next.ring);
                        }
                    }
                }
                out.round.push(round);
            }
            // a piece's ends at one corner, and the corner between them at another
            for o in group {
                let (ring, j) = o.joint;
                let Some(ring) = top.rings.get(ring) else {
                    continue;
                };
                let n = ring.pieces.len();
                if n < 3 {
                    continue;
                }
                let put_in = |k: usize| ring.pieces.get(k % n).is_some_and(|p| p.base.is_none());
                let corner = |k: usize| out.corner((o.joint.0, k % n));
                if put_in(j)
                    && put_in(j + n - 1)
                    && corner(j).is_some()
                    && corner(j) == corner(j + n - 2)
                    && corner(j) != corner(j + n - 1)
                {
                    return Err(top.parts(o));
                }
            }
        }
        if out.joins_rings() {
            // the cap's walk from ring to ring (`Build::go_on`), a step an edge
            for r in top.rings {
                pay(r.pieces.len())?;
            }
        }
        Ok(out)
    }

    /// The walls on the edge up from the touch `k` to the corner `c` of `group`, counter-clockwise:
    /// each at the ray its loop has there, as certified when the region was built
    /// ([`Region::pinch_rays`]).
    fn walls_round(
        &self,
        top: &Top<'_>,
        k: usize,
        group: &[Out],
        c: &Corner,
        pay: &mut impl FnMut(usize) -> Result<(), TaperError>,
    ) -> Result<Vec<Wall>, TaperError> {
        let mut walls: BTreeMap<(LoopId, bool), Wall> = BTreeMap::new();
        for m in &c.members {
            pay(1)?;
            let Some(o) = group.get(*m) else { continue };
            let ring = o.joint.0;
            for ((piece, of), leaves) in o.pieces.into_iter().zip(o.between).zip([false, true]) {
                if !self.used_up(top, ring, piece) {
                    let wall = Wall {
                        ring,
                        piece,
                        leaves,
                    };
                    walls.insert((of.in_loop, leaves), wall);
                }
            }
        }
        let rays = top.region.pinch_rays(k);
        pay(rays.len())?;
        let round = rays.iter().filter_map(|(s, l)| walls.get(&(s.in_loop, *l)));
        Ok(round.copied().collect())
    }

    /// Whether `piece` was put in at a corner and both its ends are one corner here: it has no wall.
    fn used_up(&self, top: &Top<'_>, ring: usize, piece: usize) -> bool {
        top.rings.get(ring).is_some_and(|r| {
            let before = (piece + r.pieces.len() - 1) % r.pieces.len().max(1);
            r.pieces.get(piece).is_some_and(|p| p.base.is_none())
                && self.corner((ring, piece)).is_some()
                && self.corner((ring, piece)) == self.corner((ring, before))
        })
    }
}

impl Top<'_> {
    /// The corners the joints of `group` come to: those nearer to each other than the resolution are one, at
    /// their mean, until no two are. No order of the joints counts: they are taken by place.
    fn corners(
        &self,
        group: &[Out],
        pay: &mut impl FnMut(usize) -> Result<(), TaperError>,
    ) -> Result<Vec<Corner>, TaperError> {
        let corner = |mut members: Vec<usize>| -> Corner {
            let place = |m: &usize| group.get(*m).map_or(Point2::ORIGIN, |o| o.top);
            members.sort_by(|a, b| in_order(place(a), place(b)));
            let n = members.len() as f64;
            let sum = members
                .iter()
                .map(place)
                .fold((0.0, 0.0), |s, p| (s.0 + p.x, s.1 + p.y));
            let at = match members.as_slice() {
                [one] => place(one),
                _ => Point2::new(sum.0 / n, sum.1 / n),
            };
            Corner {
                at,
                stored: self.place.at(at, self.h0 + self.h),
                members,
            }
        };
        pay(group.len())?;
        let mut all: Vec<Corner> = (0..group.len()).map(|i| corner(vec![i])).collect();
        loop {
            all.sort_by(|a, b| in_order(a.at, b.at));
            let mut up: Vec<usize> = (0..all.len()).collect();
            let mut joined = false;
            let reach = 2.0 * self.res.zone().mm();
            for (i, a) in all.iter().enumerate() {
                for (j, b) in all.iter().enumerate().skip(i + 1) {
                    pay(1)?;
                    // in order along x: the rest are further
                    if b.at.x - a.at.x > reach {
                        break;
                    }
                    if self.one(a.stored, b.stored) {
                        join(&mut up, i, j);
                        joined = true;
                    }
                }
            }
            if !joined {
                return Ok(all);
            }
            let mut sets: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
            for (i, c) in all.iter().enumerate() {
                pay(c.members.len())?;
                sets.entry(root(&mut up, i)).or_default().extend(&c.members);
            }
            all = sets.into_values().map(corner).collect();
        }
    }

    /// Whether two stored places are one: nearer than the resolution, less what the rounding of the two
    /// can put under it.
    fn one(&self, a: Point3, b: Point3) -> bool {
        let n = b - a;
        let far = [
            a.x.abs().max(b.x.abs()),
            a.y.abs().max(b.y.abs()),
            a.z.abs().max(b.z.abs()),
        ];
        let d = n.length();
        let zone = self.res.zone().mm();
        d < zone && least_apart_along(self.res, n, far).is_none_or(|bar| d < bar.mm())
    }

    /// The corner `o` is at can be neither one with the others nor apart from them.
    fn parts(&self, o: &Out) -> TaperError {
        TaperError::Unsupported(TaperUnsupported::CornerParts {
            at: Length::from_mm(self.h0 + self.h),
            point: self.place.at(o.top, self.h0 + self.h),
            between: o.between,
        })
    }

    /// The work ran out here.
    fn spent(&self, why: RegionBooleanError) -> TaperError {
        TaperError::Unsupported(TaperUnsupported::Past {
            at: Length::from_mm(self.h0 + self.h),
            point: self.place.at(Point2::ORIGIN, self.h0 + self.h),
            why: PastError::Arrangement(why),
        })
    }
}

/// A whole circle's seam: its foot and its top, at the circle's own seam (a circle that touches
/// another loop is seamed at the touch).
fn seam_ends(p: &PlanPiece, top: &Top<'_>) -> Result<Option<(Point2, Point2)>, TaperError> {
    let Some(base @ Segment::Circle { seam, .. }) = p.base else {
        return Ok(None);
    };
    let (c, rho) = moved_circle(p, top.slope * top.h)?;
    Ok(Some((base.start(), circle_point(c, seam, rho, 0.0))))
}

/// A place as a key, the two zeros one number.
fn bits(p: Point2) -> (u64, u64) {
    ((p.x + 0.0).to_bits(), (p.y + 0.0).to_bits())
}

fn apart(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

/// By `x`, then by `y`, the two zeros one number.
fn in_order(a: Point2, b: Point2) -> core::cmp::Ordering {
    let by = |a: f64, b: f64| (a + 0.0).total_cmp(&(b + 0.0));
    by(a.x, b.x).then(by(a.y, b.y))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Corner as Rule, Draft, offset_within};

    /// `n` pointed holes round the origin, each touching the others there alone, in a square of 40.
    fn fan(n: u32) -> Region {
        let p = Point2::new;
        let lines = |q: &[Point2]| -> Vec<Segment> {
            let next = q.iter().cycle().skip(1);
            q.iter()
                .zip(next)
                .map(|(&a, &b)| Segment::line(a, b))
                .collect()
        };
        let hole = |k: u32| {
            let at = |part: f64| {
                let a = core::f64::consts::TAU * (f64::from(k) + part) / f64::from(n);
                p(15.0 * fmath::cos(a), 15.0 * fmath::sin(a))
            };
            lines(&[p(0.0, 0.0), at(0.6), at(0.3)])
        };
        let outer = lines(&[
            p(-20.0, -20.0),
            p(20.0, -20.0),
            p(20.0, 20.0),
            p(-20.0, 20.0),
        ]);
        Region::with_pinches(outer, (0..n).map(hole).collect(), Resolution::default()).unwrap()
    }

    /// What [`Tips::of`] says of `r` 5 high at the angle `a`, and what it cost.
    fn tips(r: &Region, a: f64, limit: u64, stop: &Stop) -> (Result<Tips, TaperError>, u64) {
        let off = offset_within(r, Draft::new(a).unwrap(), Rule::Extend, 5.1);
        let (rings, joints) = (off.plan(), off.joints_at(5.0).unwrap());
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let top = Top {
            region: r,
            rings: &rings,
            joints: &joints,
            slope: fmath::tan(a),
            capped: true,
            h: 5.0,
            h0: 0.0,
            place: &Place::of(&frame, 0.0, 1.0),
            res: Resolution::default(),
        };
        let mut budget = Budget::new(limit);
        let out = Tips::of(&top, &mut budget, stop);
        (out, budget.used())
    }

    /// All the corners out of the touch are one, its walls all round it and the cap once through every
    /// ring; it takes just the work it says, and one unit less or a stop comes out as itself.
    #[test]
    fn a_touch_is_paid_for() {
        for n in [2, 8, 32] {
            let r = fan(n);
            for a in [-1e-10, 1e-10] {
                let (got, used) = tips(&r, a, u64::MAX, &Stop::new());
                let got = got.unwrap();
                assert_eq!(got.at.len(), 1);
                assert_eq!(got.of.len(), n as usize);
                assert!(got.round.iter().all(|w| w.len() == 2 * n as usize));
                assert_eq!(got.onward.len(), if a < 0.0 { n as usize } else { 0 });
                // every pair of them is looked at
                assert!(used >= u64::from(n * (n - 1) / 2));
                assert!(tips(&r, a, used, &Stop::new()).0.is_ok());
                let short = tips(&r, a, used - 1, &Stop::new()).0.unwrap_err();
                assert!(
                    matches!(
                        &short,
                        TaperError::Unsupported(TaperUnsupported::Past {
                            why: PastError::Arrangement(RegionBooleanError::Exhausted(_)),
                            ..
                        })
                    ),
                    "{short}"
                );
                let stop = Stop::new();
                stop.set();
                let (stopped, spent) = tips(&r, a, u64::MAX, &stop);
                assert!(matches!(stopped, Err(TaperError::Stopped(_))) && spent == 0);
            }
        }
    }
}
