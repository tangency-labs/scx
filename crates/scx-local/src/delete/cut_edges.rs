// Written for solidcorex. Apache-2.0.
//! Gaps that cut the edges between their neighbours: a hole drilled across the line where a flat
//! runs into a round, or across a part's edge (row `PF9349`).
//!
//! Each opening cuts one edge between two neighbours in two, and the gap's edges are part of both
//! their loops. The part before the opening was made has the edge whole and each neighbour on its
//! own surface over the opening. So each stretch of a loop on the gap gives way to the edge run
//! on across it, on its own curve, from the piece on one side to the piece on the other; the two
//! neighbours use it once each. An opening that only touches the edge has one stretch, from the
//! touched point back to it, and it gives way to nothing. An opening inside one neighbour is
//! that neighbour's loop, taken off. A through hole's openings each close so, however the others
//! do. (The pin lays a patch in each opening and stitches it to both, `offset_faces`'
//! `through_holes.rs`, #37621.)
//!
//! It is read from the topology and exact: no surface is met with another, so neighbours that
//! run into each other smoothly, whose meet is not theirs to find again, close as any do. The
//! two pieces must be one curve, or two lines or conics bounded within the resolution over the whole. An edge the opening takes the end of, a
//! corner in the opening, or two pieces on different curves leave the gap to the other routes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::across_seam::{Ends, Met, Run, Stretch, cover, run_on};
use super::{
    Bound, DeleteUnsupported, Ins, Plan, Reach, loop_cover, nth, out_reversed, outer_loop,
    whole_loop,
};
use crate::error::LocalError;
use crate::replace::{Work, absent};

/// Plans the closure of `cycles`, each a loop of its own inside its neighbour or an opening that
/// cuts or touches edges (module docs); `None` where one is neither, or none meets an edge.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    // Every cycle read, and every run made, before anything is written.
    let mut read: Vec<(Vec<Met>, Vec<Run>)> = Vec::with_capacity(cycles.len());
    for c in cycles {
        if whole_loop(body, c) {
            if outer_loop(body, *nth(c, 0)?)? {
                return Ok(None);
            }
            read.push((Vec::new(), Vec::new()));
            continue;
        }
        let Some(met) = stretches(body, faces, c)? else {
            return Ok(None);
        };
        let Some(runs) = runs(work, &met)? else {
            return Ok(None);
        };
        read.push((met, runs));
    }
    if read.iter().all(|(met, _)| met.is_empty()) {
        return Ok(None);
    }
    // One box for each opening: a face that stands clear of each may lie across a box over all.
    let mut parts: Vec<Extent3d> = Vec::with_capacity(cycles.len());
    for (c, (met, runs)) in cycles.iter().zip(read) {
        let boxed = if met.is_empty() {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            if !plan.drops.entry(b.face).or_default().insert(b.lp) {
                return Err(DeleteUnsupported::Interacting {
                    face: *nth(faces, 0)?,
                }
                .into());
            }
            plan.filled.insert((b.face, b.lp));
            loop_cover(body, work.held, &rec.surface, nth(&rec.loops, b.lp)?)?
        } else {
            let mut boxed: Option<Extent3d> = None;
            for m in &met {
                let on: Vec<Bound> = c
                    .iter()
                    .copied()
                    .filter(|b| (b.face, b.lp) == (m.face, m.lp))
                    .collect();
                let b = cover(work, m, &on)?;
                boxed = Some(boxed.map_or(b, |x| x.union(b)));
            }
            write(body, &met, runs, plan)?;
            boxed.ok_or(crate::error::LocalDefect::Boundary)?
        };
        parts.push(boxed);
    }
    let mut reach = Reach::whole(*nth(&parts, 0)?);
    reach.parts = parts;
    reach.split = true;
    Ok(Some(reach))
}

/// The cycle `c` by the loops it lies on, each with its stretches between edges off the gap;
/// `None` where the gap takes a whole loop of several, or an edge beside a stretch goes with it.
fn stretches(body: &Brep, faces: &[FaceId], c: &[Bound]) -> Result<Option<Vec<Met>>, LocalError> {
    let mut on: BTreeMap<(FaceId, usize), BTreeSet<usize>> = BTreeMap::new();
    for b in c {
        on.entry((b.face, b.lp)).or_default().insert(b.pos);
    }
    let mut out = Vec::with_capacity(on.len());
    for ((face, lp), gap) in on {
        let rec = body.face(face).ok_or_else(|| absent(face.into()))?.record();
        let uses = &nth(&rec.loops, lp)?.uses;
        let n = uses.len();
        if gap.len() == n {
            return Ok(None);
        }
        let end = |u: &scx_brep::EdgeUse, sense| -> Result<VertexId, LocalError> {
            let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            Ok(e.geometry().end(sense))
        };
        let stays = |e: EdgeId| {
            body.edge(e).is_some_and(|e| {
                e.fins().count() == 2 && e.fins().all(|f| !faces.contains(&f.face))
            })
        };
        let mut list = Vec::new();
        for &s in gap.iter().filter(|&&s| !gap.contains(&((s + n - 1) % n))) {
            let mut at = vec![s];
            let mut k = (s + 1) % n;
            while gap.contains(&k) {
                at.push(k);
                k = (k + 1) % n;
            }
            let before = nth(uses, (s + n - 1) % n)?.clone();
            let after = nth(uses, k)?.clone();
            if before.edge == after.edge || !stays(before.edge) || !stays(after.edge) {
                return Ok(None);
            }
            let from = end(&before, before.sense)?;
            let to = end(&after, after.sense.reversed())?;
            list.push(Stretch {
                at,
                before,
                after,
                from,
                to,
            });
        }
        out.push(Met {
            face,
            lp,
            stretches: list,
            ends: Ends::Along,
        });
    }
    Ok(Some(out))
}

/// The cut edges of a cycle run on across it, each from one end of a stretch to the other, and
/// each asked for by two stretches, one either way; `None` where one is not.
fn runs(work: &mut Work<'_, '_>, met: &[Met]) -> Result<Option<Vec<Run>>, LocalError> {
    let all: Vec<&Stretch> = met.iter().flat_map(|m| &m.stretches).collect();
    let mut out: Vec<Run> = Vec::new();
    for (i, s) in all.iter().enumerate() {
        let (a, b) = (s.before.edge, s.after.edge);
        if s.from == s.to {
            // The point of an edge the opening touches: the two pieces are one curve.
            if !one_curve(work, a, b)? {
                return Ok(None);
            }
            continue;
        }
        let mut twins = all.iter().enumerate().filter(|&(j, t)| {
            j != i && (t.from, t.to) == (s.to, s.from) && (t.before.edge, t.after.edge) == (b, a)
        });
        let (Some((j, _)), None) = (twins.next(), twins.next()) else {
            return Ok(None);
        };
        if j < i {
            continue;
        }
        let at = work
            .body
            .vertex(s.to)
            .ok_or_else(|| absent(s.to.into()))?
            .point();
        let Some(run) = run_on(work, a, s.from, (Some(s.to), at))? else {
            return Ok(None);
        };
        if !one_curve(work, a, b)? {
            return Ok(None);
        }
        out.push(run);
    }
    Ok(Some(out))
}

/// Whether edges `a` and `b` are pieces of one curve: the same curve, or two lines, circles or
/// ellipses nowhere farther apart than the resolution, by a bound over the whole of both (two
/// lines over both pieces and the gap between) that reads the same either way round. Two nets that
/// are not one net are not shown to be, however near they pass at places.
pub(super) fn one_curve(work: &Work<'_, '_>, a: EdgeId, b: EdgeId) -> Result<bool, LocalError> {
    let shape = |e: EdgeId| -> Result<_, LocalError> {
        Ok(work.body.edge(e).ok_or_else(|| absent(e.into()))?.shape())
    };
    let (
        EdgeShape::Curve {
            curve: p,
            interval: i,
        },
        EdgeShape::Curve {
            curve: q,
            interval: j,
        },
    ) = (shape(a)?, shape(b)?)
    else {
        return Ok(false);
    };
    Ok(p == q || apart((p, i), (q, j)).is_some_and(|d| d <= work.tol))
}

/// A bound on how far the ends of line `l` over `i` are from the whole line `m`; `None` where none
/// is finite. It is taken from the lines as stored: an end of a short piece, rounded far from the
/// origin, no longer has the piece's slope.
fn off_line(l: &Line, i: &Extent1d, m: &Line) -> Option<f64> {
    let along = m.direction().map(Ivl::from);
    let (from, to) = (m.origin(), l.origin());
    let between = Vec3::new(
        Ivl::difference(to.x, from.x),
        Ivl::difference(to.y, from.y),
        Ivl::difference(to.z, from.z),
    );
    let square = |v: Vec3<Ivl>| v.x.square() + v.y.square() + v.z.square();
    [i.min(), i.max()]
        .into_iter()
        .map(|t| {
            let end = between + l.direction().map(Ivl::from) * Ivl::from(t);
            let off = (square(end.cross(along)) / square(along)).sqrt().hi;
            off.is_finite().then_some(off)
        })
        .try_fold(0.0, |most: f64, off| Some(most.max(off?)))
}

/// A bound on how far two lines over their stretches, circles or ellipses are apart; `None` for
/// any other two.
fn apart((p, i): (&Curve, &Extent1d), (q, j): (&Curve, &Extent1d)) -> Option<f64> {
    // how far a point turned by the frames' lean moves, `reach` out along each axis
    let lean = |f: &Frame, g: &Frame, [x, y]: [f64; 2]| {
        let along = |u: Vec3, v: Vec3| (u - v).length().min((u + v).length());
        (f.origin() - g.origin()).length()
            + x * along(f.x().as_vec(), g.x().as_vec())
            + y * along(f.y().as_vec(), g.y().as_vec())
    };
    Some(match (p, q) {
        // the distance of a line's point from another line is convex along it: its most over a
        // stretch is at an end
        (Curve::Line(l), Curve::Line(m)) => off_line(l, i, m)?.max(off_line(m, j, l)?),
        (Curve::Circle(c), Curve::Circle(d)) => {
            let (f, g) = (c.frame(), d.frame());
            let (r, s) = (c.radius().mm(), d.radius().mm());
            // a circle has no x of its own: only its centre and its plane's turn count
            let turn = f.z().as_vec().cross(g.z().as_vec()).length();
            (f.origin() - g.origin()).length() + (r - s).abs() + 2.0 * r.max(s) * turn
        }
        (Curve::Ellipse(c), Curve::Ellipse(d)) => {
            let ([x, y], [u, v]) = (
                [c.semi_x().mm(), c.semi_y().mm()],
                [d.semi_x().mm(), d.semi_y().mm()],
            );
            lean(c.frame(), d.frame(), [x.max(u), y.max(v)]) + (x - u).abs() + (y - v).abs()
        }
        _ => return None,
    })
}

/// The loops of `met` edited in `plan`: each stretch gives way to the run between its ends.
fn write(body: &Brep, met: &[Met], runs: Vec<Run>, plan: &mut Plan) -> Result<(), LocalError> {
    let base = plan.edges.len();
    for m in met {
        let flip = out_reversed(body, m.face)?;
        let ed = plan.edits.entry((m.face, m.lp)).or_default();
        for s in &m.stretches {
            let mut list = Vec::new();
            if s.from != s.to {
                let (k, sense) = runs
                    .iter()
                    .enumerate()
                    .find_map(|(k, r)| match (r.from, r.to) {
                        (a, Some(b)) if (a, b) == (s.from, s.to) => Some((k, r.sense)),
                        (a, Some(b)) if (b, a) == (s.from, s.to) => Some((k, r.sense.reversed())),
                        _ => None,
                    })
                    .ok_or(crate::error::LocalDefect::Boundary)?;
                // The edits are read the way out ([`super::apply`]).
                list.push((
                    Ins::New(base + k),
                    if flip { sense.reversed() } else { sense },
                ));
            }
            ed.out.extend(s.at.iter().copied());
            ed.new.entry(*nth(&s.at, 0)?).or_default().extend(list);
            plan.open.extend([s.before.edge, s.after.edge]);
            plan.seams.extend([s.from, s.to]);
        }
        plan.touched.insert(m.face);
    }
    plan.edges.extend(runs.into_iter().map(Run::edge));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// The cubic crosses the line at both ends and the middle and is 0.0028 off at a quarter.
    #[test]
    fn a_curve_that_meets_a_line_at_places_is_not_the_line() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = NurbsCurve::new(
            knots,
            vec![
                [0.0; 3],
                [1.0 / 3.0, 0.01, 0.0],
                [2.0 / 3.0, -0.01, 0.0],
                [1.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        let cubic = Curve::Nurbs(cubic.into());
        for t in [0.0, 0.5, 1.0] {
            assert!(cubic.point(t).y.abs() < 1e-15);
        }
        assert_eq!(apart((&line, &over), (&cubic, &over)), None);
        assert_eq!(apart((&cubic, &over), (&line, &over)), None);
        // a short piece of a leaning line near the crossing is judged over the long one too
        let lean = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 1e-4, 0.0)).unwrap());
        let (short, long) = (
            Extent1d::new(0.0, 0.01).unwrap(),
            Extent1d::new(0.0, 100.0).unwrap(),
        );
        let d = apart((&line, &long), (&lean, &short)).unwrap();
        assert!(d > 9e-3, "{d}");
        assert_eq!(apart((&lean, &short), (&line, &long)), Some(d));
    }

    /// A short piece keeps its slope however far from the origin it lies: 2e-7 over the 101 to the
    /// far end of the other line, there and mirrored.
    #[test]
    fn a_short_lines_slope_counts_far_from_the_origin() {
        let long = Extent1d::new(0.0, 100.0).unwrap();
        let short = Extent1d::new(0.0, 1e-4).unwrap();
        for height in [0.0, 1e6] {
            for side in [1.0, -1.0] {
                let line = |x: f64, slope: f64| {
                    let from = Point3::new(side * x, height, 0.0);
                    Curve::Line(Line::new(from, Vec3::new(side, slope, 0.0)).unwrap())
                };
                let (a, b) = (line(0.0, 0.0), line(101.0, 2e-7));
                let d = apart((&a, &long), (&b, &short)).unwrap();
                assert!((d - 2.02e-5).abs() < 1e-12, "{height} {side}: {d}");
                assert_eq!(apart((&b, &short), (&a, &long)), Some(d));
            }
        }
    }
}
