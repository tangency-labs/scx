// Written for solidcorex. Apache-2.0.
//! The faces an offset of a body of planes used up on its way, where the winding rule built it
//! (`crate::planar`, row `PF7500`, Brett's D128), and where an empty strip among planes comes off
//! (`crate::lens`): which face closed, how far the move had gone,
//! and what met over it. The winding rule solves the end of the move alone and keeps no
//! distance, so the closing is read from the planes, once the result has no part of the face.
//!
//! **The rule.** Let every plane go its distance at one pace, plane `i` at
//! `n_i . x = h_i + d_i t / D` with `D` the largest distance and `t` how far the move has gone.
//! Inside face `f`'s moving plane the face is where the planes round it leave it, so it lives
//! while some point of its plane keeps to the right side of each:
//!
//! ```text
//! max t  subject to  x on f's plane at t,  +-(n_i . x - h_i - d_i t / D) <= 0  for every i
//! ```
//!
//! a linear programme in the plane's two coordinates and `t`. It is walked from a corner of the
//! face: each step follows an edge of the feasible set on which `t` grows, to the next plane it
//! meets. So `t` grows at every step, no corner comes twice, and the cost is the planes times
//! the corners passed. Where no edge goes on, the face has closed, and the planes that stand
//! there say so: a sum of their rows, none taken less than zero times, is `t` alone
//! ([`sums`]). Where no such sum is found the corner was not made out, and nothing is told.
//! That sum is a check in floating point. It is no proof of closure: what it leaves over, up to
//! [`SUM`], times a way along the plane that nothing here bounds, is a distance nobody has
//! looked at. So it serves the warning, and where a face is to come off a body it only picks the
//! route ([`shut_among_planes`]); the finished body is what shows it.
//!
//! **Which planes.** Of a convex body all of them: the offset is the meet of the moved
//! half-spaces. Of any other body those across the face's own edges, each on the side the
//! face's corners stand on, for a face whose corners stand on one side of each (a convex one
//! of one loop). Something else of the body may then have cut the face earlier, so how far the
//! move had gone is told only where the result shows the same faces meeting; the face is
//! gone by then either way.
//!
//! **Not stated:** a face whose own neighbours do not close it by the end of the move (another
//! part of the body grew over it), a face that is not convex on a body that is not, and one the
//! winding rule names itself (`FeatureRemoved`).

use scx_brep::op::{Closure, Done, Mm, UsedUp, WarningKind};
use scx_brep::{Brep, Entity, Face, FaceId};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use crate::join::Offset;

/// A plane of the body as it cuts the moving plane of the face read: `row . (u, v, t) <= c`.
struct Cut {
    face: FaceId,
    row: Vec3,
    c: f64,
}

impl Cut {
    /// How far `q` stands on the right side.
    fn slack(&self, q: Vec3) -> f64 {
        self.c - self.row.dot(q)
    }
}

/// A direction this near square to a plane runs along it: the rounding of a unit vector's
/// product, with room for the crossed rows it is made of.
const ALONG: f64 = 1e-12;

/// A sum of rows is the one asked for within this, of its length: the rounding of the rows, with
/// room for planes that lean to each other as little as a degree.
const SUM: f64 = 1e-9;

/// The faces of `body` that `done`, its offset by `asks`, has no part of and does not name yet,
/// as the events they closed in.
pub(crate) fn closures(
    body: &Brep,
    asks: &[(FaceId, Length)],
    done: &Done<Offset>,
) -> Vec<Closure> {
    let faces = &done.changes.faces;
    let named = |f: FaceId| {
        done.report.warnings.iter().any(|w| {
            w.entity == Entity::Face(f) && matches!(w.kind, WarningKind::FeatureRemoved { .. })
        })
    };
    let gone: Vec<Face<'_>> = body
        .faces()
        .filter(|f| faces.kept(f.id()).is_empty() && !named(f.id()))
        .collect();
    let far = farthest(asks);
    if gone.is_empty() || far <= 0.0 {
        return Vec::new();
    }
    let convex = crate::polygons::convex(body);
    let one = one_distance(asks, far);
    let zone = body.resolution().zone().mm();
    let mut told = true;
    let used = gone
        .into_iter()
        .filter_map(|f| {
            let (used, after) = closing(body, f, asks, far, convex)?;
            told &= convex || done.meet(&used).is_some();
            Some((used, after))
        })
        .collect();
    let mut out = Closure::events(body, used, zone);
    if !(one && told) {
        for c in &mut out {
            c.after = None;
        }
    }
    out
}

/// The largest distance asked.
pub(crate) fn farthest(asks: &[(FaceId, Length)]) -> f64 {
    asks.iter().map(|a| a.1.mm().abs()).fold(0.0, f64::max)
}

/// Whether every plane that moves goes `far`: with several distances, how far the move had
/// gone is no one length.
pub(crate) fn one_distance(asks: &[(FaceId, Length)], far: f64) -> bool {
    asks.iter()
        .all(|a| a.1.mm() == 0.0 || a.1.mm().abs().to_bits() == far.to_bits())
}

/// The tip that the neighbours of a flat face make in its place ([`shut_among_planes`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Tip {
    /// The face's unit normal toward the tip.
    pub(crate) n: Vec3,
    /// The face's height along it at the end of the move.
    pub(crate) height: f64,
    /// 1 where the tip is material, `n` out of the solid; -1 where it is air, a pocket's end
    /// under its floor, `n` into the solid.
    pub(crate) side: f64,
}

/// The tip in place of the flat face `face`, among flat faces, where it is empty at the end of
/// the move: its own neighbours close it, and moved they leave nothing past its moved plane
/// (`crate::lens`, rows `PF7962` and `PF7500`). The first is read with the zone's slack and only
/// finds which planes to ask; the second is read from those planes ([`top_of`]), within `tol`.
/// Both only pick the route. What shows it is the finished body: no face the walls became may
/// stand past the moved plane there, or the offset is refused (`crate::lens`, `tip_clear`). An
/// end between two level walls closes too, but they never meet: nothing takes its place, and
/// what lies behind it goes with it.
// perf: for each flat face at a moved one, a walk over its own neighbours, in every offset.
pub(crate) fn shut_among_planes(
    body: &Brep,
    face: Face<'_>,
    asks: &[(FaceId, Length)],
    tol: f64,
) -> Option<Tip> {
    let moves = |f: FaceId| asks.iter().any(|a| a.0 == f && a.1.mm() != 0.0);
    if !face
        .uses()
        .flat_map(|u| u.edge().fins())
        .any(|x| moves(x.face))
    {
        return None;
    }
    let (used, _) = closing(body, face, asks, farthest(asks), false)?;
    let (o, out) = face.outward_flat()?;
    let own = asks
        .iter()
        .find(|a| a.0 == face.id())
        .map_or(0.0, |a| a.1.mm());
    [1.0, -1.0].into_iter().find_map(|side| {
        let n = out * side;
        let height = n.dot(o.to_vec()) + own * side;
        let top = top_of(body, face, &used.met, asks, side)?;
        (top <= height + tol).then_some(Tip { n, height, side })
    })
}

/// The height along the flat face `face`'s normal, out of the solid or (`side` -1) into it, up to
/// which the planes of `met`, each moved by its ask, reach, to rounding: the least sum of their
/// distances over the sums of their normals to that side, none taken less than zero times, that
/// are the face's ([`sums`]), all read from a corner of the face, so that where the part lies in
/// space does not count. `None` where there is none, the planes leaving a way up without end, or
/// where the face is not within each of them.
fn top_of(
    body: &Brep,
    face: Face<'_>,
    met: &[FaceId],
    asks: &[(FaceId, Length)],
    side: f64,
) -> Option<f64> {
    let zone = body.resolution().zone().mm();
    let up = face.outward_flat()?.1 * side;
    let from = face.uses().next()?.start().point();
    let mut rows = Vec::with_capacity(met.len());
    let mut ends = Vec::with_capacity(met.len());
    for &f in met {
        let (p, m) = body.face(f)?.outward_flat()?;
        let m = m * side;
        let own = m.dot(p.to_vec());
        if face
            .uses()
            .any(|u| m.dot(u.start().point().to_vec()) > own + zone)
        {
            return None;
        }
        let ask = asks.iter().find(|a| a.0 == f).map_or(0.0, |a| a.1.mm());
        rows.push(m);
        ends.push(m.dot(p - from) + ask * side);
    }
    sums(&rows, up)
        .map(|sum| {
            sum.iter()
                .filter_map(|&(i, k)| Some(ends.get(i)? * k))
                .sum::<f64>()
        })
        .reduce(f64::min)
        .map(|over| up.dot(from.to_vec()) + over)
}

/// Where `face` closes and how far the move, `far` along at its end, has gone then; `None`
/// where it does not by the end, or is not read (module docs).
pub(crate) fn closing(
    body: &Brep,
    face: Face<'_>,
    asks: &[(FaceId, Length)],
    far: f64,
    convex: bool,
) -> Option<(UsedUp, f64)> {
    let zone = body.resolution().zone().mm();
    let asked = |f: FaceId| asks.iter().find(|a| a.0 == f).map(|a| a.1.mm());
    let pace = |f: FaceId| asked(f).unwrap_or(0.0) / far;
    let (_, n) = face.outward_flat()?;
    let corners: Vec<Vec3> = face.uses().map(|u| u.start().point().to_vec()).collect();
    let o = *corners.first()?;
    let hint = if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let frame = Frame::new(o.to_point(), n, hint)?;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let own = pace(face.id());

    let beside: Vec<FaceId> = if convex {
        body.faces()
            .map(Face::id)
            .filter(|&f| f != face.id())
            .collect()
    } else {
        if face.loops().len() != 1 {
            return None;
        }
        let mut fs: Vec<FaceId> = face
            .uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face))
            .filter(|&f| f != face.id())
            .collect();
        fs.sort_unstable();
        fs.dedup();
        fs
    };
    let mut cuts = Vec::with_capacity(beside.len());
    for f in beside {
        let (p, m) = body.face(f)?.outward_flat()?;
        let over = |q: &Vec3| (*q - p.to_vec()).dot(m);
        let side = if corners.iter().all(|q| over(q) <= zone) {
            1.0
        } else if corners.iter().all(|q| over(q) >= -zone) {
            -1.0
        } else {
            return None;
        };
        let row = Vec3::new(m.dot(x), m.dot(y), m.dot(n) * own - pace(f)) * side;
        // A neighbour in the face's own plane bounds it by a line no plane here gives.
        if !convex && hypot(row.x, row.y) <= ALONG {
            return None;
        }
        cuts.push(Cut {
            face: f,
            row,
            c: -over(&o) * side,
        });
    }

    // The corner's own planes stand on it within what the body holds it to, far under the
    // zone; a closing read this much early is no other place.
    let (q, after) = walked(&cuts, zone * 1e-3, far + zone)?;
    let q = middle(&cuts, q, zone);
    let at = o + x * q.x + y * q.y + n * (own * after);
    let met = cuts
        .iter()
        .filter(|c| c.slack(q).abs() <= zone)
        .map(|c| c.face)
        .collect();
    Some((
        UsedUp {
            face: face.id(),
            at: [at.x, at.y, at.z].map(Mm::new),
            met,
            asked: asked(face.id()).filter(|&d| d != 0.0).map(Mm::new),
        },
        after.min(far),
    ))
}

/// The point of the feasible set of `cuts` farthest along `t`, from the origin, a corner of
/// it, and its `t`; `None` where that is past `end`, or where the planes there do not show that
/// `t` goes no farther. Slacks under `eps` are none.
fn walked(cuts: &[Cut], eps: f64, end: f64) -> Option<(Vec3, f64)> {
    let mut q = Vec3::ZERO;
    // `t` grows at every step, so no corner comes twice: the bound only stops a walk that
    // rounding keeps going, of a face so thin that its closing is not told.
    for _ in 0..=4 * cuts.len() {
        let tight: Vec<&Cut> = cuts.iter().filter(|c| c.slack(q) <= eps).collect();
        let along = tight
            .iter()
            .enumerate()
            .flat_map(|(i, a)| tight.iter().skip(i + 1).map(move |b| a.row.cross(b.row)))
            .filter_map(|d| {
                let l = d.length();
                (l > ALONG).then(|| d * (d.z.signum() / l))
            })
            .filter(|d| d.z > ALONG && tight.iter().all(|c| c.row.dot(*d) <= ALONG))
            .reduce(|a, b| if b.z > a.z { b } else { a });
        let Some(d) = along else {
            let rows: Vec<Vec3> = tight.iter().map(|c| c.row).collect();
            return (q.z <= end && sums(&rows, Vec3::Z).next().is_some()).then_some((q, q.z));
        };
        let step = cuts
            .iter()
            .filter(|c| c.row.dot(d) > ALONG)
            .map(|c| c.slack(q).max(0.0) / c.row.dot(d))
            .reduce(f64::min)?;
        q += d * step;
        if q.z > end {
            return None;
        }
    }
    None
}

/// The ways to make `to` a sum of at most three of `rows`, none taken less than zero times: which,
/// and how many times each. If any sum of them does it, one of at most three does. Were the sum
/// exact, nothing on the right side of the rows (`row . x <= c`) would go farther along `to` than
/// the same sum of the `c`; within [`SUM`] it is a numerical check, and no proof.
fn sums(rows: &[Vec3], to: Vec3) -> impl Iterator<Item = Vec<(usize, f64)>> {
    let shown = move |sum: Vec<(usize, f64)>| {
        let made = sum
            .iter()
            .filter_map(|&(i, k)| Some(*rows.get(i)? * k))
            .fold(Vec3::ZERO, |a, b| a + b);
        let holds = sum.iter().all(|s| s.1 >= 0.0) && (made - to).length() <= SUM * to.length();
        holds.then_some(sum)
    };
    let from = move |k: usize| rows.iter().enumerate().skip(k);
    let pairs = move || from(0).flat_map(move |a| from(a.0 + 1).map(move |b| (a, b)));
    let one = from(0).map(move |(i, a)| vec![(i, a.dot(to) / a.dot(*a))]);
    let two = pairs().map(move |((i, a), (j, b))| {
        let n = a.cross(*b);
        let l = n.dot(n);
        vec![(i, to.cross(*b).dot(n) / l), (j, a.cross(to).dot(n) / l)]
    });
    let three = pairs().flat_map(move |((i, a), (j, b))| {
        from(j + 1).map(move |(k, c)| {
            let det = a.cross(*b).dot(*c);
            vec![
                (i, to.cross(*b).dot(*c) / det),
                (j, a.cross(to).dot(*c) / det),
                (k, a.cross(*b).dot(to) / det),
            ]
        })
    });
    one.chain(two).chain(three).filter_map(shown)
}

/// The middle of the longest line the closed face leaves at `q`, where it closed along one, or
/// `q`: on each plane that meets it there, the stretch every other one leaves.
fn middle(cuts: &[Cut], q: Vec3, zone: f64) -> Vec3 {
    let mut best = (zone, q);
    for a in cuts.iter().filter(|c| c.slack(q).abs() <= zone) {
        let l = hypot(a.row.x, a.row.y);
        if l <= ALONG {
            continue;
        }
        let d = Vec3::new(-a.row.y / l, a.row.x / l, 0.0);
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for c in cuts {
            let (r, s) = (c.row.dot(d), c.slack(q).max(0.0));
            if r > ALONG {
                hi = hi.min(s / r);
            } else if r < -ALONG {
                lo = lo.max(s / r);
            }
        }
        if hi - lo > best.0 && (hi - lo).is_finite() {
            best = (hi - lo, q + d * (0.5 * (lo + hi)));
        }
    }
    best.1
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn cut(row: Vec3, c: f64) -> Cut {
        Cut {
            face: FaceId::from_raw(0),
            row,
            c,
        }
    }

    /// Two level walls 2 apart that close at pace 1 each meet at 1, shown by the two alone. One
    /// wall square to the corner bounds nothing, and a corner no plane stands on is not made out.
    #[test]
    fn a_closing_is_told_only_where_the_planes_bound_it() {
        let (x, y, t) = (Vec3::X, Vec3::Y, Vec3::Z);
        let walls = [cut(x + t, 0.0), cut(-x + t, 2.0), cut(y, 0.0), cut(-y, 1.0)];
        let (at, after) = walked(&walls, 1e-9, 5.0).unwrap();
        assert!((after - 1.0).abs() < 1e-12 && (at.x + 1.0).abs() < 1e-12);
        assert_eq!(walked(&[cut(x, 0.0)], 1e-9, 5.0), None);
        assert_eq!(walked(&[cut(x + t, 1.0)], 1e-9, 5.0), None);
        let sum = sums(&[x + t, -x + t], t).next().unwrap();
        assert!(sum.iter().all(|s| (s.1 - 0.5).abs() < 1e-12) && sum.len() == 2);
    }
}
