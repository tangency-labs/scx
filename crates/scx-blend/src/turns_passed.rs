// Written for solidcorex. Apache-2.0.
//! Row `PF1992`: two chamfers along the two sides of a slit, turned into each other at both its
//! tips, whose turns pass each other round the closed face the slit is cut in.
//!
//! Past each tip the two rails run on over the face to their crossing. On a face that closes on
//! itself (a tube) the two crossings come toward each other as the size grows, and past one size
//! they have passed: the strip the chamfers cut from the face reaches more than once round it.
//! Where the slit leans, the two ends of the strip may lie beside each other there. Where they
//! lap, no blend face trimmed at the two crossings bounds a body. It is read off the two rails alone, once the
//! turns are placed and before any face goes into the body.
//!
//! The rails and how the faces end decide it, not the section: a strip that laps itself bounds no
//! body between two rounds either, so rounds are read by the same rule as chamfers.

use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::geom::{BlendFace, FaceEnd, FaceRail};
use crate::insert::{InsertError, spend};

/// The face on which the strip between two shared rails laps itself, with the vertex at one of
/// the rails' two crossings, for the first pair of blend faces of `all` that has one.
///
/// Such a pair shares both ends of its rails on one face that closes along `u` or `v`. The two
/// rails bound the strip, so it laps itself just where they meet themselves or each other a
/// turn or more on: no copy of a strip lies inside another. That is decided over the rails' whole
/// runs by enclosures ([`meet`]), nothing read at stations: apart is proved, and a lap is two points
/// proved within `within` of each other a turn apart. `within` is the room for what the rails and
/// their crossings are read to: rails that near a turn on are not told apart, and count as
/// lapped. Where rails a turn on stand so near `within` that neither is shown, the answer says so
/// ([`Lap::Open`]). Where only a pole of the face keeps the turn from being told, no lap is claimed
/// and the insert goes on, its trims and check to judge the body.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], from the search.
// perf: PF1992, each pair of rails on one face compared by four end points; the search along the
// rails only for a pair that shares both ends on a closed face, a unit of the budget a pair of pieces
pub(crate) fn passed(
    body: &Brep,
    all: &[Vec<BlendFace>],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, VertexId, Lap)>, InsertError> {
    let faces: Vec<&BlendFace> = all.iter().flatten().collect();
    let mut rails: Vec<(usize, &FaceRail, [Point3; 2])> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        for r in f.rails.iter().filter(|r| !r.is_pole()) {
            rails.push((i, r, [r.end_point(0), r.end_point(1)]));
        }
    }
    rails.sort_by_key(|(_, r, _)| r.face);
    for (k, (i, a, [a0, a1])) in rails.iter().enumerate() {
        let on_face = rails
            .iter()
            .skip(k + 1)
            .take_while(|(_, b, _)| b.face == a.face);
        for (j, b, [b0, b1]) in on_face {
            let near = |p: &Point3, q: &Point3| p.distance(*q) <= within;
            let turned = |k: usize| faces.get(k).is_some_and(|f| turned_at_both_ends(f));
            if i == j
                || !((near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0)))
                || !(turned(*i) && turned(*j))
            {
                continue;
            }
            let Some(s) = body.face(a.face).map(scx_brep::Face::surface) else {
                continue;
            };
            for axis in [ParamAxis::U, ParamAxis::V] {
                let Some(l) = turn(s, axis, within) else {
                    continue;
                };
                if let Some(lap) = laps([a, b], axis, l, within, budget, stop)?
                    && let Some(edge) = faces.get(*i).and_then(|f| body.edge(f.lead()))
                {
                    return Ok(Some((a.face, edge.start().id(), lap)));
                }
            }
        }
    }
    Ok(None)
}

/// What is said of a strip that is not shown to stand clear of itself a turn on ([`passed`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Lap {
    /// Two points of its rails a turn apart are within the room of each other.
    Shown,
    /// Its rails come so near the room a turn on that neither that nor their standing clear is shown.
    Open,
}

/// Whether `f` ends at both its ends in another blend or on a face, not where its chain runs on or
/// closes: the ends of a strip are turns. A round of a whole circle's edge has rails that close, all
/// their ends one point; two such rails on one circle of a wall (a boss as high as its two rounds)
/// are two bands that touch, not a strip whose crossings are a turn apart, though their points are
/// the same. Told by how the faces end, never by how near the ends are: a slit's two crossings come
/// as near as that just where its turns meet.
fn turned_at_both_ends(f: &BlendFace) -> bool {
    !(f.ends.iter()).any(|e| matches!(e, FaceEnd::Join { .. } | FaceEnd::Seam { .. }))
}

/// The closed face round which two shared rails of the turn at `v` run a whole turn with no
/// crossing, where its mitre was not found: past the size at which the two turns meet on the
/// face's far side the strip between the rails goes all the way round, and there is no crossing
/// for a mitre to end at. `None` where they cross, a rail runs less than a turn, or they come
/// within `within` of each other: the mitre's own failure stands.
///
/// Apart is proved over both rails' whole runs ([`meet`]); where it is not, for whatever cause but
/// a stop, the failure stands too.
///
/// # Errors
///
/// [`InsertError::Stopped`], from the search.
pub(crate) fn uncrossed(
    body: &Brep,
    all: &[Vec<BlendFace>],
    v: VertexId,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let at_v = |f: &&BlendFace| f.edges().ends(body).is_some_and(|e| e.contains(&v));
    let faces: Vec<&BlendFace> = all.iter().flatten().filter(at_v).collect();
    for (i, fa) in faces.iter().enumerate() {
        for fb in faces
            .iter()
            .skip(i + 1)
            .filter(|f| !f.edges().same(fa.edges()))
        {
            for a in &fa.rails {
                let Some(b) = fb.rails.iter().find(|b| b.face == a.face) else {
                    continue;
                };
                let Some(s) = body.face(a.face).map(scx_brep::Face::surface) else {
                    continue;
                };
                for axis in [ParamAxis::U, ParamAxis::V] {
                    let Some(l) = turn(s, axis, within) else {
                        continue;
                    };
                    match apart_round([a, b], axis, l, within, budget, stop) {
                        Ok(true) => return Ok(Some(a.face)),
                        Ok(false) => {}
                        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
                        Err(_) => return Ok(None),
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Whether rails `a` and `b` each run the whole turn `l` along `axis` and nowhere come within
/// `within` of each other ([`uncrossed`]).
fn apart_round(
    [a, b]: [&FaceRail; 2],
    axis: ParamAxis,
    l: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let round = |r: &FaceRail| {
        let [lo, hi] = [r.over.min(), r.over.max()].map(|t| along(r, axis, t));
        (hi - lo).abs() >= l
    };
    Ok(round(a) && round(b) && meet([a, b], None, within, budget, stop)? == Meeting::Apart)
}

/// Rail `r`'s place along `axis` of its support at `t`.
fn along(r: &FaceRail, axis: ParamAxis, t: f64) -> f64 {
    let p = r.on_support.point(t);
    if axis == ParamAxis::U { p.x } else { p.y }
}

/// The length of `s`'s turn along `axis`, where it closes.
fn turn(s: &Surface, axis: ParamAxis, within: f64) -> Option<f64> {
    let d = s.domain();
    match if axis == ParamAxis::U { d.u } else { d.v } {
        ParamDomain::Periodic { period, .. } => Some(period),
        ParamDomain::Bounded(x) => match s {
            Surface::Nurbs(n) if scx_nurbs_surface::closure::ends_within(n, axis, within) => {
                Some(x.length())
            }
            _ => None,
        },
        _ => None,
    }
}

/// Whether the strip between two rails that share both ends laps itself along `axis`, whose
/// turn is `l` ([`passed`]): whether its boundary meets itself half a turn or more on along the
/// face. A meeting is a whole number of turns on, and any other two points of the boundary at one
/// place are none, so half a turn tells them apart. Rails that close round the face between them
/// bound no strip, and none laps.
fn laps(
    [a, b]: [&FaceRail; 2],
    axis: ParamAxis,
    l: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lap>, InsertError> {
    let ends = |r: &FaceRail| [r.over.min(), r.over.max()];
    // the two crossings on each other a turn apart
    let [w0, w1] = ends(a).map(|t| along(a, axis, t));
    // said only of two points enclosed (t2 1259N): a sum of squares that rounds down onto the room
    // is no meeting. Where the enclosures leave either open the search below reads the ends as any
    // other pair of points
    let [e0, e1] = ends(a).map(|t| Stretch::new(a, [t, t], Some((axis, 0.0))));
    if farthest(e0.at, e1.at) <= within {
        let on = e1.along - e0.along;
        if on.lo > 0.5 * l || on.hi < -0.5 * l {
            return Ok(Some(Lap::Shown));
        }
        if on.lo >= -0.5 * l && on.hi <= 0.5 * l {
            return Ok(None);
        }
    }
    // the other face's rail may be read a whole number of turns off this one's: from the end the
    // two share
    let x0 = a.end_point(0);
    let [b0, b1] = ends(b);
    let near = |t: f64| b.curve.point(t).distance(x0);
    let [shared, other] = if near(b0) <= near(b1) {
        [b0, b1]
    } else {
        [b1, b0]
    };
    let off = ((along(b, axis, shared) - w0) / l).round() * l;
    // two rails that go round the face together, one each way from the end they share, come to
    // their other end a turn apart: they bound no strip (the two halves of a mitred elbow's joint)
    if (along(b, axis, other) - off - w1).abs() >= 0.5 * l {
        return Ok(None);
    }
    let mut near = None;
    for (pair, off) in [([a, a], 0.0), ([b, b], 0.0), ([a, b], off)] {
        let on = Turn {
            axis,
            half: 0.5 * l,
            off,
        };
        match meet(pair, Some(on), within, budget, stop)? {
            Meeting::Met => return Ok(Some(Lap::Shown)),
            Meeting::Near => near = Some(Lap::Open),
            Meeting::Open | Meeting::Apart => {}
        }
    }
    Ok(near)
}

/// What two points of the rails must stand apart by along the face for their meeting to count
/// ([`meet`]).
#[derive(Clone, Copy)]
struct Turn {
    axis: ParamAxis,
    /// Half the face's turn along `axis`.
    half: f64,
    /// The whole turns the second rail is read on from the first.
    off: f64,
}

/// The longest a piece may still be, as a part of `within`, where a pair of them that is neither apart
/// nor shown to meet is left at that ([`Meeting::Near`]).
const FINEST: f64 = 1.0 / 256.0;

/// What [`meet`] found.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Meeting {
    /// Proved: no two points of the runs that count stand within `within`.
    Apart,
    /// Proved: two points that count, one of each run, are no farther than `within` apart.
    Met,
    /// Neither shown: two pieces that count, each no longer than [`FINEST`] of `within`, whose boxes
    /// stand within it and whose points looked at do not.
    Near,
    /// Neither: pieces no shorter in floating point that do not settle it, or a meeting at a
    /// pole of the face, whose turn is not told.
    Open,
}

/// A piece of a rail's run with the boxes that enclose it.
#[derive(Clone, Copy)]
struct Stretch {
    t: [f64; 2],
    at: Point3<Ivl>,
    /// Its place along the turn's axis, less the turns its rail is read on.
    along: Ivl,
    /// The box's diagonal.
    size: f64,
}

impl Stretch {
    fn new(r: &FaceRail, t: [f64; 2], on: Option<(ParamAxis, f64)>) -> Self {
        let at = r.curve.enclose_tight_over(t[0], t[1]);
        let along = on.map_or(Ivl::new(0.0, 0.0), |(axis, off)| {
            let p = r.on_support.enclose_boxed_over(t[0], t[1]);
            (if axis == ParamAxis::U { p.x } else { p.y }) - Ivl::new(off, off)
        });
        let [x, y, z] = [at.x, at.y, at.z].map(|i| i.hi - i.lo);
        let size = (x * x + y * y + z * z).sqrt();
        Self { t, at, along, size }
    }

    /// The least the two pieces can stand apart in space, by their boxes.
    fn apart(&self, o: &Self) -> f64 {
        let gap = |a: Ivl, b: Ivl| (a.lo - b.hi).max(b.lo - a.hi).max(0.0);
        let d = [
            gap(self.at.x, o.at.x),
            gap(self.at.y, o.at.y),
            gap(self.at.z, o.at.z),
        ];
        // each step rounded by at most half an ulp: held below the true gap
        let sum: f64 = d.iter().map(|x| x * x).sum();
        sum.sqrt() * (1.0 - 8.0 * f64::EPSILON)
    }

    /// A point of the piece: its middle, as an enclosure of no width in `t`.
    fn middle(&self, r: &FaceRail) -> Point3<Ivl> {
        let mid = 0.5 * (self.t[0] + self.t[1]);
        r.curve.enclose_tight_over(mid, mid)
    }

    fn halved(&self) -> Option<[[f64; 2]; 2]> {
        let [lo, hi] = self.t;
        let mid = 0.5 * (lo + hi);
        (lo < mid && mid < hi).then_some([[lo, mid], [mid, hi]])
    }
}

/// The farthest apart two points in these boxes can stand, never below it.
fn farthest(x: Point3<Ivl>, y: Point3<Ivl>) -> f64 {
    let d = [x.x - y.x, x.y - y.y, x.z - y.z].map(Ivl::mag);
    // each step rounded by at most half an ulp
    d.iter().map(|d| d * d).sum::<f64>().sqrt() * (1.0 + 8.0 * f64::EPSILON)
}

/// Whether two rails come within `within` of each other anywhere over their runs; `on` counts
/// only points that stand half a turn or more apart along the face. The runs are halved until
/// each pair of pieces is proved apart by the boxes that enclose them, or a pair near enough has two
/// points no farther apart than `within`; a pair as short as [`FINEST`] with neither is left as near.
/// The nearest pair is looked at first, so a meeting is found before the rest is proved.
// perf: PF1992, one budget unit a pair of pieces: about the runs' length over their gap where they
// run along each other, a few where they stand clear
fn meet(
    [a, b]: [&FaceRail; 2],
    on: Option<Turn>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meeting, InsertError> {
    let same = core::ptr::eq(a, b);
    let [of_a, of_b] = [0.0, on.map_or(0.0, |t| t.off)].map(|off| on.map(|t| (t.axis, off)));
    let first = |t: [f64; 2]| Stretch::new(a, t, of_a);
    let second = |t: [f64; 2]| Stretch::new(b, t, of_b);
    let whole = |r: &FaceRail| [r.over.min(), r.over.max()];
    let (mut open, mut near) = (false, false);
    let mut pairs = vec![(first(whole(a)), second(whole(b)))];
    while let Some((p, q)) = pairs.pop() {
        spend(budget, stop)?;
        if p.apart(&q) > within {
            continue;
        }
        // how far apart along the face: the same place, a turn on, or not told yet
        let turned = match on {
            None => true,
            Some(t) => {
                let d = p.along - q.along;
                if d.lo > -t.half && d.hi < t.half {
                    continue;
                }
                d.lo >= t.half || d.hi <= -t.half
            }
        };
        let longest = p.size.max(q.size);
        if longest <= 0.125 * within {
            if !turned {
                // at a pole of the face, where a turn is no length
                open = true;
                continue;
            }
            // boxes that near may still hold pieces that stand clear (t2 1257M point 3): a meeting is
            // two points, the farthest their enclosures allow
            if farthest(p.middle(a), q.middle(b)) <= within {
                return Ok(Meeting::Met);
            }
            if longest <= FINEST * within {
                near = true;
                continue;
            }
        }
        let mut next = Vec::with_capacity(4);
        if same && p.t == q.t {
            // one piece against itself: its halves, each pair once
            let Some([lo, hi]) = p.halved() else {
                open = true;
                continue;
            };
            let [lo, hi] = [lo, hi].map(|t| (first(t), second(t)));
            next.extend([(lo.0, lo.1), (lo.0, hi.1), (hi.0, hi.1)]);
        } else {
            let (hp, hq) = (p.halved(), q.halved());
            match (hp, hq) {
                (Some(h), other) if p.size >= q.size || other.is_none() => {
                    next.extend(h.map(|t| (first(t), q)));
                }
                (_, Some(h)) => next.extend(h.map(|t| (p, second(t)))),
                _ => {
                    open = true;
                    continue;
                }
            }
        }
        next.sort_by(|x, y| y.0.apart(&y.1).total_cmp(&x.0.apart(&x.1)));
        pairs.extend(next);
    }
    Ok(match (near, open) {
        (true, _) => Meeting::Near,
        (false, true) => Meeting::Open,
        (false, false) => Meeting::Apart,
    })
}

#[cfg(test)]
mod tests;
