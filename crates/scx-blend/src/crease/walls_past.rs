// Written for solidcorex. Apache-2.0.
//! A curved end face carried on past the first piece of its chain (#3241).
//!
//! Each round of a chain has a region of its own, from one vertex to the next, and the curved end
//! face at the chain's end ends the region of the round it stands at ([`super::end_walls`]). That
//! face turns away from the edge as it is carried on over the blend. Over a wide blend, or a short
//! first piece, it passes the joint, and stands in the next round's region too. Left whole, that
//! region took what lies behind the end face as well: a step at the joint, and a body that checks.
//!
//! So each such face is followed from its round over the joints, and ends every region it comes to
//! through the section two rounds share.
//!
//! A turn can take a short piece before it away: from some distance off the edge on, the section at
//! the turn lies before the joint the piece starts at, and the rounds on either side of the piece
//! meet there. So a joint the wall does not come to is not the end of the way. The later rounds are
//! asked too, each by the section it shares with the last round the wall ended ([`met`]), as far as
//! that lies before the joints passed over.
//!
//! Past a turn it can come close to the edge again without
//! passing the joint. Nothing of the part ends there, so it cuts nothing.

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use super::{
    Check, CreaseError, Cut, Round, at_end, end_hull, ended_on, in_one_piece, on_round, unit,
};
use crate::InsertError;
use crate::crease_end::EndWall;
use crate::overflow::RollWhy;

/// The steps of a search along one line: the last is `0.618^40`, under `1e-8`, of its length.
/// It is a search by numbers: where the depth is just the resolution it encloses nothing.
const STEPS: usize = 40;
/// The points such a search reads.
const READS: usize = STEPS + 4;

/// The end walls that stand in the regions of rounds past their own, by round.
///
/// What a wall takes less deep than `tol`, the resolution, is nothing: the region stays whole, as it
/// does for a blend just too small to reach the wall.
///
/// Refused as [`RollWhy::Crowded`] where such a wall does not end that region alone: it stands on
/// the round's edge too, or the round turns.
// perf: a unit for each round, and as many again for each wall; then one search by arithmetic over a section
// for each joint a wall comes to and the next one, and a clip of four points for each after that; a chain of
// one round, or without a curved end face, pays the first only
pub(super) fn passed(
    body: &Brep,
    rounds: &[Round],
    ends_of: &[[Option<Cut>; 2]],
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Check<Vec<Vec<EndWall>>>, InsertError> {
    let mut pay = |units: usize| -> Result<(), InsertError> {
        stop.check()?;
        Ok(budget.charge(units as u64)?)
    };
    pay(rounds.len())?;
    let mut out = vec![Vec::new(); rounds.len()];
    for (i, (r, cuts)) in rounds.iter().zip(ends_of).enumerate() {
        // (a turned round's wall is carried on by [`super::carry_wall_on`])
        if r.turned.is_some() {
            continue;
        }
        for ((k, cut), &start) in cuts.iter().enumerate().zip(&r.ends) {
            let Some(wall) = cut.and_then(|c| c.end_wall).filter(|w| w.foot().is_none()) else {
                continue;
            };
            // the wall stands where the rounds end
            pay(rounds.len())?;
            if beyond(rounds, (i, k)).is_some() {
                continue;
            }
            let mut at = (i, 1 - k);
            // the last round the wall ends, with its end the wall comes from
            let mut from = (r, start);
            // the joints on the way that the wall does not come to
            let mut clear: Vec<Plane> = Vec::new();
            for _ in 1..rounds.len() {
                pay(rounds.len() + clear.len())?;
                let Some(next) = beyond(rounds, at) else {
                    break;
                };
                let (Some(o), Some(&v)) = (rounds.get(next.0), r_end(rounds, next)) else {
                    break;
                };
                let Some(ours) = ends_of.get(next.0) else {
                    break;
                };
                // the same face stands at the chain's other end, and ends that region there
                let same = |w: &EndWall| w.solid == wall.solid && w.inside == wall.inside;
                if ours
                    .iter()
                    .flatten()
                    .filter_map(|c| c.end_wall)
                    .any(|w| same(&w))
                {
                    break;
                }
                let Some(part) = Part::of(o, v, ours, next.1) else {
                    // a round that turns: only the section it starts at is known
                    let near = rounds
                        .get(at.0)
                        .zip(r_end(rounds, at))
                        .zip(ends_of.get(at.0))
                        .and_then(|((a, &v), cuts)| Part::of(a, v, cuts, at.1));
                    let stands = match near {
                        Some(p) => stands_in(&wall, &before(&p.near, &clear), tol, &mut pay)?,
                        None => false,
                    };
                    if stands {
                        return Ok(Err(RollWhy::Crowded { vertex: v }));
                    }
                    break;
                };
                at = (next.0, 1 - next.1);
                // past a round it does not come to, where the ended one and this one meet
                let shared = if clear.is_empty() {
                    None
                } else {
                    met(from, (o, v), tol)
                };
                let (near, joint) = shared.unwrap_or((part.near, part.joint));
                if !stands_in(&wall, &before(&near, &clear), tol, &mut pay)? {
                    clear.push(joint);
                    continue;
                }
                clear.clear();
                from = (o, v);
                pay(READS)?;
                if !part.ended_by(&wall, body, o, tol) {
                    return Ok(Err(RollWhy::Crowded { vertex: v }));
                }
                if let Some(slot) = out.get_mut(next.0)
                    && !slot.iter().any(same)
                {
                    slot.push(wall);
                }
            }
        }
    }
    Ok(Ok(out))
}

/// `made`, the region of `r` and the face of it on the round, ended on `walls` too.
pub(super) fn end(
    made: (Brep, FaceId),
    walls: &[EndWall],
    (r, body): (&Round, &Brep),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let (mut w, mut round) = made;
    let tol = cx.doc.resolution().approx().mm();
    let short = RollWhy::Short { edge: r.edge };
    for e in walls {
        w = match ended_on(&w, e, body, cx)? {
            Ok(w) => w,
            Err(why) => return Ok(Err(why)),
        };
        if !in_one_piece(&w, budget, cx.stop)? {
            return Ok(Err(short));
        }
        let left = w.faces().find(|f| on_round(r, f.surface(), tol));
        let Some(left) = left else {
            return Ok(Err(short));
        };
        round = left.id();
    }
    Ok(Ok((w, round)))
}

/// An end of a round: the round's index, and which of its ends.
type End = (usize, usize);

fn r_end(rounds: &[Round], (i, k): End) -> Option<&VertexId> {
    rounds.get(i)?.ends.get(k)
}

/// The one other round's end at the vertex of `at`, of its chain or past a turn, whose two sides are
/// chains of their own. `None` at an open end, and at a corner of more rounds.
fn beyond(rounds: &[Round], at: End) -> Option<End> {
    let v = r_end(rounds, at)?;
    let mut met = rounds.iter().enumerate().flat_map(|(j, o)| {
        (0..2)
            .filter(move |&m| j != at.0 && o.ends.get(m) == Some(v))
            .map(move |m| (j, m))
    });
    let next = met.next()?;
    met.next().is_none().then_some(next)
}

/// A plane by a point of it and its normal.
type Plane = (Point3, Vec3);

/// The part of the convex `section` before every plane of `joints`.
fn before(section: &[Point3; 4], joints: &[Plane]) -> Vec<Point3> {
    let whole = section.to_vec();
    joints.iter().fold(whole, |s, &(at, n)| clip(&s, at, -n))
}

/// Where the straight rounds `a` and `b` would meet if every round between them were gone: the corners
/// of the section they share, and its plane, the normal into `b`. Each comes with its end nearer to
/// where the chain starts.
///
/// The plane is that of a mitre, through the point the two edges' lines have in common. `None` where
/// the edges run alike or miss each other, and where the two sections do not agree in that plane, as
/// those of two sizes.
fn met(
    (a, from_a): (&Round, VertexId),
    (b, from_b): (&Round, VertexId),
    tol: f64,
) -> Option<([Point3; 4], Plane)> {
    let ((da, ha), (db, hb)) = (end_hull(a, from_a)?, end_hull(b, from_b)?);
    let across = da.cross(db);
    let square = across.dot(across);
    let along = unit(across)?;
    let gap = b.start - a.start;
    // the lines run through each other
    if gap.dot(along).abs() > tol {
        return None;
    }
    let at = a.start + da * (gap.cross(db).dot(across) / square);
    let n = unit(da + db)?;
    let cut = |start: Point3, d: Vec3, hull: [Vec3; 4]| {
        hull.map(|q| {
            let o = start + q;
            o + d * ((at - o).dot(n) / d.dot(n))
        })
    };
    let (ours, theirs) = (cut(a.start, da, ha), cut(b.start, db, hb));
    let agree = |p: &Point3| theirs.iter().any(|q| (*p - *q).length() <= tol);
    ours.iter().all(agree).then_some((ours, (at, n)))
}

/// The region of a straight round, between the planes it is cut at.
struct Part {
    /// The direction along the edge from the end the wall comes from.
    d: Vec3,
    /// The corners of the hull of its sections: at that end, and at the other.
    near: [Point3; 4],
    far: [Point3; 4],
    /// The plane of the section at that end, its normal into the region.
    joint: Plane,
}

impl Part {
    /// The region of `r` cut by `cuts`, from its end `v`, the `k`th. `None` for a round that turns.
    fn of(r: &Round, v: VertexId, cuts: &[Option<Cut>; 2], k: usize) -> Option<Self> {
        if r.turned.is_some() {
            return None;
        }
        let (d, hull) = end_hull(r, v).unwrap_or_else(|| {
            let (d, [a, b], _) = at_end(r, v);
            (d, [Vec3::new(0.0, 0.0, 0.0), a, b, b])
        });
        let start = r.start;
        let on = |k: usize| -> Option<[Point3; 4]> {
            let c = cuts.get(k)?.as_ref()?;
            let den = d.dot(c.normal);
            (den != 0.0).then(|| {
                hull.map(|q| {
                    let o = start + q;
                    o + d * ((c.at - o).dot(c.normal) / den)
                })
            })
        };
        let c = cuts.get(k)?.as_ref()?;
        let into = if d.dot(c.normal) < 0.0 {
            -c.normal
        } else {
            c.normal
        };
        Some(Self {
            d,
            near: on(k)?,
            far: on(1 - k)?,
            joint: (c.at, into),
        })
    }

    /// Whether `wall` ends the region at its near end alone: the edge runs clear of it, and no line
    /// of the region meets it again on the way to the far end.
    fn ended_by(&self, wall: &EndWall, body: &Brep, r: &Round, tol: f64) -> bool {
        if !wall.is_capped() {
            let all: Vec<Point3> = self.near.iter().chain(&self.far).copied().collect();
            if !wall.solid.within(&all) {
                return false;
            }
        }
        let [Some(p), Some(q)] = r.ends.map(|v| body.vertex(v).map(scx_brep::Vertex::point)) else {
            return false;
        };
        if wall.inside {
            return [p, q].iter().all(|&p| out_of(wall, p) <= tol)
                && self
                    .far
                    .iter()
                    .all(|&p| wall.solid.chord(p, self.d).is_some_and(|[_, hi]| hi > 0.0));
        }
        least(0.0, 1.0, |x| out_of(wall, p + (q - p) * x)) >= -tol
    }
}

/// How far `p` stands out of the solid behind `wall` ([`crate::crease_end::EndSolid::off_along`]).
fn out_of(wall: &EndWall, p: Point3) -> f64 {
    let (_, d, _) = wall.lines();
    wall.solid.off_along(p, d).unwrap_or(f64::INFINITY)
}

/// Whether `wall` takes something of the section with these corners, `tol` deep or more: as
/// [`ended_on`] ends a region, the solid on this side of a crease, the plane beyond it.
fn stands_in(
    wall: &EndWall,
    section: &[Point3],
    tol: f64,
    pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let below = |poly: &[Point3], at: Point3, up: Vec3| {
        poly.len() > 2 && poly.iter().any(|p| (*p - at).dot(up) <= -tol)
    };
    let Some(c) = wall.crease() else {
        return solid_in(wall, section, tol, pay);
    };
    let past = clip(section, c.at, c.beyond);
    Ok(solid_in(wall, &clip(section, c.at, -c.beyond), tol, pay)?
        || (c.both && solid_in(wall, &past, tol, pay)?)
        || match c.then {
            Some((at, up)) => {
                below(&clip(&past, at, -c.beyond), c.at, c.up)
                    || below(&clip(&past, at, c.beyond), at, up)
            }
            None => below(&past, c.at, c.up),
        })
}

/// Whether the solid behind `wall` takes something of the convex polygon `poly`.
///
/// How far a point is out of a convex solid is a convex function of the point. So where the region
/// is kept inside, the polygon's corners decide; where it is kept outside, the least over the
/// polygon does, found by one search within another, as the least along each line across a triangle
/// is convex in turn. That search is paid for as it is asked: a unit for each point it reads.
fn solid_in(
    wall: &EndWall,
    poly: &[Point3],
    tol: f64,
    pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let [first, rest @ ..] = poly else {
        return Ok(false);
    };
    if poly.len() < 3 {
        return Ok(false);
    }
    let mut corners = poly.iter().map(|&p| out_of(wall, p));
    if wall.inside {
        return Ok(corners.any(|o| o >= tol));
    }
    // a band's depth is not known everywhere: the Boolean finds what it takes
    if corners.any(|o| o <= -tol || o.is_infinite()) {
        return Ok(true);
    }
    for (a, b) in rest.iter().zip(rest.iter().skip(1)) {
        pay(READS * READS)?;
        if deepest(|s, t| out_of(wall, on_triangle([*first, *a, *b], s, t))) <= -tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The convex polygon `poly` on the side of the plane through `at` that `n` points to.
fn clip(poly: &[Point3], at: Point3, n: Vec3) -> Vec<Point3> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (p, q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (a, b) = ((*p - at).dot(n), (*q - at).dot(n));
        if a >= 0.0 {
            out.push(*p);
        }
        if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
            out.push(*p + (*q - *p) * (a / (a - b)));
        }
    }
    out
}

/// The point `s` along the first side of a triangle and `t` along the second, from its first corner.
fn on_triangle([p, a, b]: [Point3; 3], s: f64, t: f64) -> Point3 {
    p + (a - p) * s + (b - p) * t
}

/// The least of the convex `f(s, t)` over the triangle `s >= 0`, `t >= 0`, `s + t <= 1`.
fn deepest(f: impl Fn(f64, f64) -> f64) -> f64 {
    least(0.0, 1.0, |s| least(0.0, 1.0 - s, |t| f(s, t)))
}

/// The least of the convex `f` over `[lo, hi]`, by golden sections.
fn least(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const R: f64 = 0.618_033_988_749_894_9;
    let mut best = f(lo).min(f(hi));
    let (mut a, mut b) = (hi - R * (hi - lo), lo + R * (hi - lo));
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..STEPS {
        best = best.min(fa).min(fb);
        if fa <= fb {
            (hi, b, fb) = (b, a, fa);
            a = hi - R * (hi - lo);
            fa = f(a);
        } else {
            (lo, a, fa) = (a, b, fb);
            b = lo + R * (hi - lo);
            fb = f(b);
        }
    }
    best.min(fa).min(fb)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The least of a cone over a triangle, inside it, on a side and at a corner.
    #[test]
    fn the_deepest_point_of_a_triangle_is_found() {
        let at = |x: f64, y: f64| deepest(|s, t| (s - x).abs().max((t - y).abs()));
        assert!(at(0.3, 0.2) < 1e-7);
        assert!(at(0.0, 0.7) < 1e-7);
        assert!((at(1.0, 1.0) - 0.5).abs() < 1e-7);
        assert!((at(-1.0, 0.5) - 1.0).abs() < 1e-7);
    }

    #[test]
    fn a_polygon_is_clipped_to_a_side() {
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let square = [p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)];
        let x = Vec3::new(1.0, 0.0, 0.0);
        let half = clip(&square, p(0.5, 0.0), x);
        assert_eq!(half, [p(0.5, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.5, 2.0)]);
        assert_eq!(clip(&square, p(0.0, 0.0), x).len(), 4);
        assert!(clip(&square, p(3.0, 0.0), x).is_empty());
    }
}
