// Written for solidcorex. Apache-2.0.
//! A tapered round opening of a wall, or a tapered post on it (PF9112): its cone run on through raised text.
//!
//! Square to the wall the letter's side would leave the cone at the rim: over 1 mm a hole of radius 0.5 that
//! opens by 2 in 100 keeps 7.0e-2 mm³ too much. The cone goes on from the numbers it is stored with. Where it
//! comes to its apex inside the letter's height it would close, and there is no way on.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::slab::away;

/// The part of a cone that passes the slab: a solid cone about `frame`'s z from its origin.
pub(super) struct Drill {
    pub(super) frame: Frame,
    pub(super) radii: [f64; 2],
    pub(super) length: f64,
    pub(super) apex: Point3,
}

/// How a tapered opening goes on.
pub(super) enum Way {
    Through(Drill),
    /// It closes in the slab.
    Closes,
}

/// What the slab stands on.
pub(super) enum On<'a> {
    /// A plane through this point, and its normal towards the slab, so thick.
    Flat(Point3, Vec3, f64),
    /// About this axis, from the least radius to the most.
    Round(&'a Frame, [Ivl; 2]),
}

/// One nappe of a cone: its apex, the unit way it widens, and how much for each unit of it.
struct Nappe {
    apex: Point3,
    wide: Vec3,
    slope: f64,
}

/// The farthest apex read (mm). Its place is good to some 1e-7 there, well within the resolution.
const FAR: f64 = 1e8;

impl Nappe {
    /// The one cone all the sides of `run` are on, and how far from its apex the run is.
    fn of(body: &Brep, run: &[(EdgeId, FaceId)]) -> Option<(Self, f64)> {
        let first = body.face(run.first()?.1)?.surface();
        let Surface::Cone(c) = first else { return None };
        if !run
            .iter()
            .all(|(_, f)| body.face(*f).is_some_and(|f| f.surface() == first))
        {
            return None;
        }
        let axis = Vec3::from(c.frame().z()) * c.sense().sign();
        let apex = c.frame().origin() - axis * (c.radius().mm() / c.slope());
        let points: Vec<Point3> = run
            .iter()
            .filter_map(|(e, _)| super::rims::middle(body.edge(*e)?))
            .collect();
        let n = f64::from(u32::try_from(points.len()).ok()?);
        let at = points.iter().map(|p| (*p - apex).dot(axis)).sum::<f64>() / n;
        let wide = if at > 0.0 { axis } else { -axis };
        let slope = c.slope().abs();
        ((apex - c.frame().origin()).length() < FAR && at != 0.0)
            .then_some((Self { apex, wide, slope }, at.abs()))
    }

    /// Its part between two places from the apex.
    fn part(&self, from: f64, to: f64) -> Option<Way> {
        let frame = Frame::new(
            self.apex + self.wide * from,
            self.wide,
            super::slab::across(self.wide),
        )?;
        (from >= 0.0 && from < to && to.is_finite()).then_some(Way::Through(Drill {
            frame,
            radii: [self.slope * from, self.slope * to],
            length: to - from,
            apex: self.apex,
        }))
    }
}

/// How the opening `run` goes round goes on through the slab on `on`, where one cone holds all its sides. `None` where that
/// is not so, or where it is not proved to pass the slab once.
pub(super) fn way(body: &Brep, run: &[(EdgeId, FaceId)], on: &On<'_>, zone: f64) -> Option<Way> {
    let (cone, at) = Nappe::of(body, run)?;
    match *on {
        On::Flat(o, n, depth) => {
            let up = (cone.apex - o).dot(n);
            // The places on the two rulings in the plane of the axis and the normal, the least and the most
            // on each level: the rim is whole, so both leave the wall one way.
            let (s, t) = (cone.wide.dot(n), cone.slope * cone.wide.cross(n).length());
            if s.abs() <= t {
                return None;
            }
            if s < 0.0 && up <= depth + zone {
                return Some(Way::Closes);
            }
            let places = [0.0, depth].map(|h| [(h - up) / (s - t), (h - up) / (s + t)]);
            let lo = places
                .iter()
                .flatten()
                .fold(f64::INFINITY, |a, b| a.min(*b));
            let hi = places.iter().flatten().fold(0.0_f64, |a, b| a.max(*b));
            // 1 mm more leaves it clear of the slab
            cone.part((lo - 1.0).max(0.5 * lo), hi + 1.0)
        }
        On::Round(on, slab) => cone.through_ring(at, on, slab, zone),
    }
}

impl Nappe {
    /// Its part from a disc proved inside the slab's least radius to one proved past the most: a line of the cone
    /// leaves the inner circle once, and once past the outer it does not come back.
    fn through_ring(&self, at: f64, on: &Frame, [least, most]: [Ivl; 2], zone: f64) -> Option<Way> {
        let a = Vec3::from(on.z());
        let square = |v: Vec3| v - a * v.dot(a);
        let side = Vec3::from(self.wide.cross(a).normalized()?);
        let up = side.cross(self.wide);
        let start = square(self.apex - on.origin());
        let step = square(self.wide);
        let d = step * (1.0 / step.length());
        let held = |v: Vec3| v.map(Ivl::from);
        // the corners of a square round the disc at a place
        let corners = |place: f64| {
            [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)].map(|(x, y)| {
                let r = Ivl::from(self.slope) * Ivl::from(place);
                held(self.apex.to_vec())
                    + held(self.wide) * Ivl::from(place)
                    + held(side) * (r * Ivl::from(x))
                    + held(up) * (r * Ivl::from(y))
            })
        };
        // how far out the disc reaches: a largest of lengths of linear terms, so convex in the place
        let reach = |place: f64| {
            let (c, r) = (start + step * place, self.slope * place);
            [(r, r), (r, -r), (-r, r), (-r, -r)]
                .iter()
                .map(|(x, y)| (c + square(side) * *x + square(up) * *y).length())
                .fold(0.0, f64::max)
        };
        let widens = (start + step * at).dot(d) > 0.0;
        // inwards from the rim, no further than right across
        let (mut lo, mut hi) = if widens {
            (0.0, at)
        } else {
            (at, at + 2.0 * most.hi / step.length())
        };
        for _ in 0..100 {
            let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if reach(p) <= reach(q) {
                hi = q;
            } else {
                lo = p;
            }
        }
        // a disc no wider than a few resolutions is no face: the apex itself then
        let whole = |place: f64| {
            if place * self.slope <= 10.0 * zone {
                0.0
            } else {
                place
            }
        };
        let near = whole(0.5 * (lo + hi));
        let inside = corners(near).iter().all(|c| away(*c, on).hi < least.lo);
        let out = if widens { d } else { -d };
        let (from, lean) = (start.dot(out), self.slope * up.dot(d).abs());
        let past = most.hi + 1.0 - from;
        let far = if widens {
            past / (step.length() - lean)
        } else {
            whole((-past / (step.length() + lean)).max(0.0))
        };
        if !widens && far == 0.0 {
            let apex = away(held(self.apex.to_vec()), on);
            if apex.lo <= most.hi + zone {
                return Some(Way::Closes);
            }
        } else {
            let clear = corners(far).iter().all(|c| {
                ((*c - held(on.origin().to_vec())).dot(held(out)) / held(out).norm()).lo > most.hi
            });
            if !clear {
                return None;
            }
        }
        if !inside {
            // widening from an apex that is not inside the slab's inner circle, it closes on the way in
            let apex = away(held(self.apex.to_vec()), on);
            return (widens && apex.hi >= least.lo - zone).then_some(Way::Closes);
        }
        self.part(near.min(far), near.max(far))
    }
}
