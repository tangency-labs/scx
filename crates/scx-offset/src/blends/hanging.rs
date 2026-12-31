// Written for solidcorex. Apache-2.0.
//! The foot of a boss left hanging (row PF10364, the pin's `hanging_feet`, #39443 and #41009). A
//! plate's rounded corner can come off from under the foot blend of a boss that runs over it, and
//! go back where its side moves to, with the foot staying on. The new round takes the plate away
//! from under the foot and does not cut the foot: it is left whole, with an underside of its own on
//! the plate's plane, where the part made in that place has it cut by the corner.
//!
//! Read off the result's faces, as the cuts of a round are ([`super::cuts::held`]): what the blend
//! leaves under a foot is known only once it is made. It stands until such a foot comes off with
//! its corner and goes back last.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::feet::{beside, is_foot_shape, pay, rims, runs_along};
use super::{Carried, normal_at_middle, unsupported};
use crate::error::{BlendWhy, OffsetError};
use crate::margin::outward_sign;
use crate::thin::outward_plane;

/// A plane beside a foot.
#[derive(Debug, Clone, Copy)]
struct Side {
    /// A point of it.
    at: Point3,
    /// The way out of the material.
    out: Vec3,
    /// A stored plane; else the tangent plane of a net, read at one place.
    exact: bool,
}

/// Whether a foot hangs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Hang {
    No,
    /// Two planes that may be one, facing opposite ways: a tangent plane of a net among them, one
    /// that was not read, or two that are one over a part of the foot alone.
    Open,
    /// Two stored planes that are one all over the foot, facing opposite ways.
    Shown,
}

/// Whether the foot blend `f` of `b` hangs over an edge of what it stands on: along the edges that
/// can be its rails ([`runs_along`]) it has two planes that are one, facing opposite ways, the plate
/// and its own underside. A plane held as a net is read by its normal at the rail.
fn hangs(b: &Brep, f: FaceId, (budget, stop): (&mut Budget, &Stop)) -> Result<Hang, OffsetError> {
    let Some(face) = b.face(f) else {
        return Ok(Hang::No);
    };
    let zone = b.resolution().zone().mm();
    // (a rail in many pieces runs along one face)
    let mut along: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    for u in face.uses() {
        pay((&mut *budget, stop))?;
        let e = u.edge();
        if runs_along(face.surface(), e, zone) {
            for n in e.fins().filter(|n| n.face != f) {
                along.entry(n.face).or_insert_with(|| e.id());
            }
        }
    }
    let (mut sides, mut unread) = (Vec::with_capacity(along.len()), 0_usize);
    for (g, e) in along {
        let Some(on) = b.face(g) else { continue };
        if !matches!(on.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
            sides.extend(outward_plane(on).map(|(at, out)| Side {
                at,
                out,
                exact: true,
            }));
            continue;
        }
        let rims = rims(b, g, (&mut *budget, stop))?;
        let normal = rims.get(&e).and_then(|u| normal_at_middle(on, *u));
        let at = b.edge(e).and_then(scx_brep::Edge::middle);
        match at.zip(normal) {
            Some((at, n)) => sides.push(Side {
                at,
                out: n * outward_sign(on),
                exact: false,
            }),
            None => unread += 1,
        }
    }
    // (its box is wanted for a pair only)
    let over = (sides.len() > 1).then(|| face.bounding_box()).flatten();
    let told = opposed(&sides, over, zone, (budget, stop))?;
    // (one not read may face any of the others)
    let open = unread > 0 && unread + sides.len() > 1;
    Ok(if open { told.max(Hang::Open) } else { told })
}

/// How far apart the planes `a` and `b`, which face opposite ways, lie over the box `over`: a point
/// of one is as far from the other as the sum of its two heights, along both ways out. The height
/// between their stored points, and what the lean of the one to the other adds from there to the
/// box, both enclosed. Known parallel planes ask for no box; two others without one may lie anyhow.
fn apart(a: &Side, b: &Side, over: Option<Extent3d>) -> Ivl {
    let (n, m, p, q) = (a.out, b.out, a.at, b.at);
    let one = |c: f64| Ivl::new(c, c);
    let step = |from: f64, to: f64| Ivl::difference(to, from);
    let mut gap = one(n.x) * step(p.x, q.x) + one(n.y) * step(p.y, q.y) + one(n.z) * step(p.z, q.z);
    let lean = [(n.x, m.x), (n.y, m.y), (n.z, m.z)].map(|(n, m)| Ivl::difference(n, -m));
    if lean.iter().all(|l| l.mag() == 0.0) {
        return gap;
    }
    let Some(over) = over else {
        return Ivl::whole();
    };
    let (lo, hi) = (over.min(), over.max());
    let ends = [(lo.x, hi.x, q.x), (lo.y, hi.y, q.y), (lo.z, hi.z, q.z)];
    for (l, (lo, hi, q)) in lean.into_iter().zip(ends) {
        gap = gap + l * (Ivl::new(lo, hi) - one(q));
    }
    gap
}

/// Whether two of `sides` are one plane within `tol` over the box `over` of the foot, facing
/// opposite ways: shown, or shown not to be, only where that holds all over it ([`apart`]).
///
/// **Cost.** A unit a pair: each two once.
fn opposed(
    sides: &[Side],
    over: Option<Extent3d>,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Hang, OffsetError> {
    let reach = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
    let mut told = Hang::No;
    let mut rest = sides.iter();
    while let Some(a) = rest.next() {
        for b in rest.clone() {
            pay((&mut *budget, stop))?;
            let (n, m) = (a.out, b.out);
            if n.dot(m) >= 0.0 || n.cross(m).length() > scx_local::TANGENT_ANGLE {
                continue;
            }
            let gap = apart(a, b, over);
            let exact = a.exact && b.exact;
            if exact && gap.is_finite() && gap.mag() <= tol {
                return Ok(Hang::Shown);
            }
            // (a point read on a curve is rounded)
            let slack = if exact {
                0.0
            } else {
                8.0 * f64::EPSILON * (reach(a.at) + reach(b.at))
            };
            let parted = gap.is_finite() && gap.mig() > tol + slack;
            if !parted {
                told = Hang::Open;
            }
        }
    }
    Ok(told)
}

/// Refuses a result that leaves the foot blend of a boss hanging where it did not hang before. The
/// feet read are the blends of `carried` that are feet and those a round of `carried` ends on; `new`
/// holds the faces made again, each with the rounds it stands for.
///
/// # Errors
///
/// [`BlendWhy::Hanging`], naming the foot. Stopped or exhausted.
///
/// **Cost.** A walk of the edges of each carried round, of each cone beside one, and of each foot
/// before and after, and the pairs of planes beside a foot.
pub(super) fn refused(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    (out, changes): (&Brep, &Changes),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    // each face beside the rounds asked once
    let mut asked: BTreeMap<FaceId, bool> = BTreeMap::new();
    for c in carried {
        let around = beside(body, c.face, (&mut *budget, stop))?;
        for f in around.into_iter().chain([c.face]) {
            if !c.supports.contains(&f) && !asked.contains_key(&f) {
                asked.insert(f, is_foot_shape(body, f, (&mut *budget, stop))?);
            }
        }
    }
    let feet: Vec<FaceId> = asked.into_iter().filter(|a| a.1).map(|a| a.0).collect();
    if feet.is_empty() {
        return Ok(());
    }
    let mut made: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (n, of) in new {
        for f in of {
            pay((&mut *budget, stop))?;
            made.entry(*f).or_default().insert(*n);
        }
    }
    for f in feet {
        // (only two stored planes show that it hung before; a doubt does not excuse what follows)
        if hangs(body, f, (&mut *budget, stop))? == Hang::Shown {
            continue;
        }
        let mut now: BTreeSet<FaceId> = changes.faces.kept(f).into_iter().collect();
        now.extend(made.remove(&f).unwrap_or_default());
        for g in now {
            if hangs(out, g, (&mut *budget, stop))? != Hang::No {
                return Err(unsupported(f, BlendWhy::Hanging));
            }
        }
    }
    Ok(())
}

/// `done`, a move of faces of `body` by any route, where it leaves no foot blend hanging that did not hang before,
/// whether or not a carried round touched it at the start ([`scx_local::hanging_foot`], row `PF13159`). Asked once,
/// at each public entry.
///
/// # Errors
///
/// [`BlendWhy::Hanging`], naming the foot. Stopped or exhausted.
pub(crate) fn none_left<K>(
    body: &Brep,
    mut done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, OffsetError> {
    let mut budget = cx.budget();
    let made = (&done.body, &done.changes);
    let found = scx_local::hanging_foot(body, made, (&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used());
    if let Some(foot) = found.map_err(OffsetError::of_read)? {
        return Err(unsupported(foot, BlendWhy::Hanging));
    }
    done.report = done.report.plus_work(budget.used());
    Ok(done)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// Many planes that face one way are compared pair by pair, a unit each: all of it on enough
    /// budget, short of it `Exhausted`, and a stop ends the scan. One facing back is found, on its
    /// plane alone.
    #[test]
    fn the_planes_beside_a_foot_are_compared_on_the_budget() {
        let side = |x: f64, z: f64, out: Vec3| Side {
            at: Point3::new(x, 0.0, z),
            out,
            exact: true,
        };
        let mut sides: Vec<Side> = (0..100).map(|i| side(f64::from(i), 8.0, Vec3::Z)).collect();
        let go = Stop::new();
        let scan = |sides: &[Side], limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let found = opposed(sides, None, 1e-5, (&mut budget, stop));
            (found, budget.used())
        };
        assert_eq!(scan(&sides, 4950, &go), (Ok(Hang::No), 4950));
        for limit in [0, 1, 99, 100, 4949] {
            assert_eq!(scan(&sides, limit, &go).0, Err(OffsetError::Exhausted));
        }
        let halt = Stop::new();
        halt.set();
        assert_eq!(scan(&sides, 4950, &halt), (Err(OffsetError::Stopped), 0));
        sides.push(side(3.0, 7.0, -Vec3::Z));
        assert_eq!(scan(&sides, 10_000, &go).0, Ok(Hang::No));
        // a tangent plane of a net leaves it open, however well it fits; a stored plane shows it
        sides.push(Side {
            exact: false,
            ..side(3.0, 8.0, -Vec3::Z)
        });
        assert_eq!(scan(&sides, 10_000, &go).0, Ok(Hang::Open));
        sides.push(side(3.0, 8.0, -Vec3::Z));
        assert_eq!(scan(&sides, 10_000, &go).0, Ok(Hang::Shown));
        // far out a point read on a curve is rounded by more than the zone
        let far = 274_877_906_944.0_f64;
        for (exact, want) in [(true, Hang::No), (false, Hang::Open)] {
            let at = |x: f64, out: Vec3| Side {
                at: Point3::new(x, 0.0, 8.0),
                out,
                exact,
            };
            let off = far + 0.000_061_035_156_25;
            assert_eq!(
                scan(&[at(far, Vec3::X), at(off, -Vec3::X)], 1, &go).0,
                Ok(want)
            );
        }
    }

    /// Two planes that lean by less than the angle of a tangency are read over the foot, not where
    /// their stored points happen to lie: z = 0 and z = x / 2^27, each stored at x 0 or 4096. They
    /// are one near x 0 and three zones apart near x 4096, from whichever points and in either
    /// order; over both, or no box, it stays open, unless another pair shows it. Parallel planes
    /// need no box.
    #[test]
    fn leaning_planes_are_compared_over_the_foot() {
        const LEAN: f64 = 1.0 / 134_217_728.0;
        const FAR: f64 = 4096.0;
        let side = |x: f64, z: f64, out: Vec3| Side {
            at: Point3::new(x, 0.0, z),
            out,
            exact: true,
        };
        let long = Vec3::new(LEAN, 0.0, -1.0);
        let under = long / long.length();
        let over = |x0: f64, x1: f64| {
            let (lo, hi) = (Point3::new(x0, -9.0, -1.0), Point3::new(x1, 9.0, 1.0));
            Some(Extent3d::from_corners(lo, hi).unwrap())
        };
        let go = Stop::new();
        let read = |sides: &[Side], over: Option<Extent3d>| {
            opposed(sides, over, 1e-5, (&mut Budget::new(10), &go)).unwrap()
        };
        let (near, far) = (over(-9.0, 9.0), over(FAR - 9.0, FAR + 9.0));
        let both = over(-9.0, FAR + 9.0);
        for (a, b) in [(0.0, 0.0), (FAR, 0.0), (FAR, FAR), (0.0, FAR)] {
            let (top, lean) = (side(a, 0.0, Vec3::Z), side(b, LEAN * b, under));
            for pair in [[top, lean], [lean, top]] {
                assert_eq!(read(&pair, near), Hang::Shown, "{a} {b}");
                assert_eq!(read(&pair, far), Hang::No, "{a} {b}");
                assert_eq!(read(&pair, both), Hang::Open, "{a} {b}");
                assert_eq!(read(&pair, None), Hang::Open, "{a} {b}");
                // a net's tangent plane is never shown
                let net = pair.map(|s| Side { exact: false, ..s });
                assert_eq!(read(&net, near), Hang::Open, "{a} {b}");
                assert_eq!(read(&net, far), Hang::No, "{a} {b}");
                // a pair told apart after it leaves it open; one shown shows it
                let [p, q] = pair;
                let (up, down) = (side(b, 90.0, Vec3::Z), side(a, 90.0, -Vec3::Z));
                assert_eq!(read(&[p, q, up], both), Hang::Open, "{a} {b}");
                assert_eq!(read(&[p, q, up, down], both), Hang::Shown, "{a} {b}");
            }
            for (z, want) in [(0.0, Hang::Shown), (2e-5, Hang::No)] {
                let (top, flat) = (side(a, 0.0, Vec3::Z), side(b, z, -Vec3::Z));
                for pair in [[top, flat], [flat, top]] {
                    for over in [near, far, both, None] {
                        assert_eq!(read(&pair, over), want, "{a} {b} {z}");
                    }
                }
            }
        }
    }
}
