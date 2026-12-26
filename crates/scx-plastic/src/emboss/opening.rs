// Written for solidcorex. Apache-2.0.
//! The boundary of an emboss's wall in closed runs of edges, and which of them go round an opening
//! ([`Around`]).
//!
//! The wall is connected and does not cross its boundary, so all of it lies on one side of a run, and a point of
//! another run says which: laid out flat, the wall is outside a run that does not go round that point. Whether it
//! does is exact: each piece of the run is halved until an enclosure of it is
//! clear of the point, and then the piece may be drawn as its chord. Everything is read in the one frame
//! of the wall's first face, whatever frames its other faces have. What cannot be decided so is
//! [`Around::Unread`], never taken for an end of the wall.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// Edges of the wall joined at their ends, each with the face across it.
pub(super) struct Run {
    pub(super) edges: Vec<(EdgeId, FaceId)>,
    pub(super) around: Around,
}

/// A run's edges, and each end of each.
type Joined = (Vec<(EdgeId, FaceId)>, Vec<VertexId>);

/// What a run of the wall's edges goes round.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Around {
    /// An opening: the wall lies outside it.
    Opening,
    /// The wall, or the wall's axis: it is an end of the wall.
    End,
    /// Not decided.
    Unread,
}

/// Halvings of an edge before it is not decided on which side of a point it passes.
const HALVINGS: u32 = 40;

/// The boundary `rims` of `wall` in its runs. Each of `apart` is a run by itself already: another that meets it
/// at a vertex stays another, with its own answer.
pub(super) fn runs(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    rims: &[Edge<'_>],
    apart: &[&BTreeSet<EdgeId>],
) -> Vec<Run> {
    let own = |e: EdgeId| apart.iter().position(|of| of.contains(&e));
    let mut found: Vec<(Option<usize>, Joined)> = Vec::new();
    for e in rims {
        let Some(by) = e.fins().map(|f| f.face).find(|f| !wall.contains(f)) else {
            continue;
        };
        let of = own(e.id());
        let mut run = (vec![(e.id(), by)], vec![e.start().id(), e.end().id()]);
        let (joins, others): (Vec<_>, Vec<_>) = found
            .into_iter()
            .partition(|(o, (_, at))| *o == of && at.iter().any(|v| run.1.contains(v)));
        for (_, (edges, at)) in joins {
            run.0.extend(edges);
            run.1.extend(at);
        }
        found = others;
        found.push((of, run));
    }
    let found: Vec<Joined> = found.into_iter().map(|(_, run)| run).collect();
    let arounds: Vec<Around> = (0..found.len())
        .map(|k| around(body, wall, &found, k))
        .collect();
    let with = found.into_iter().zip(arounds);
    with.map(|((edges, _), around)| Run { edges, around })
        .collect()
}

/// The edges of the closed run `run` one after another, each with whether it is walked from its start.
/// `None` where they do not make one closed walk.
pub(super) fn walk<'b>(
    body: &'b Brep,
    run: &[(EdgeId, FaceId)],
) -> Option<Vec<(Edge<'b>, FaceId, bool)>> {
    let mut left = run.to_vec();
    let first: VertexId = body.edge(run.first()?.0)?.start().id();
    let mut at = first;
    let mut out = Vec::new();
    while !left.is_empty() {
        let next = left.iter().position(|(e, _)| {
            body.edge(*e)
                .is_some_and(|e| e.start().id() == at || e.end().id() == at)
        })?;
        let (e, by) = left.remove(next);
        let e = body.edge(e)?;
        let ahead = e.start().id() == at;
        at = if ahead { e.end().id() } else { e.start().id() };
        out.push((e, by, ahead));
    }
    (at == first).then_some(out)
}

/// What the run `found[k]` goes round.
fn around(body: &Brep, wall: &BTreeSet<FaceId>, found: &[Joined], k: usize) -> Around {
    let Some((run, ends)) = found.get(k) else {
        return Around::Unread;
    };
    // a vertex it passes twice pinches it into several
    let closed = ends
        .iter()
        .all(|v| ends.iter().filter(|w| *w == v).count() == 2);
    let (Some(walk), true) = (walk(body, run), closed) else {
        return Around::Unread;
    };
    let part = connected(body, wall, run);
    let Some(on) = part.first().and_then(|&f| body.face(f)) else {
        return Around::Unread;
    };
    let Some(flat) = Flat::of(on) else {
        return in_one_loop(body, &part, run);
    };
    let along: Option<Vec<Vec<Point2>>> = walk
        .iter()
        .map(|(e, _, ahead)| flat.drawn(*e, *ahead, None))
        .collect();
    let Some(along) = along else {
        return Around::Unread;
    };
    let turns: f64 = along
        .iter()
        .flat_map(|e| e.windows(2))
        .map(|w| {
            if let [a, b] = w {
                flat.step(*a, *b)
            } else {
                0.0
            }
        })
        .sum();
    if flat.round && turns.abs() > PI {
        return Around::End;
    }
    let mut others = found
        .iter()
        .enumerate()
        .filter(|(j, (edges, _))| *j != k && !connected(body, wall, edges).is_disjoint(&part))
        .flat_map(|(_, (_, at))| at)
        .filter_map(|v| body.vertex(*v))
        .map(|v| flat.laid(v.point()))
        .peekable();
    // A plane or a cylinder bounded by one run that does not go round it is what the run encloses.
    if others.peek().is_none() {
        return Around::End;
    }
    others
        .find_map(|q| flat.goes_round(&walk, q))
        .map_or(Around::Unread, |round| {
            if round { Around::End } else { Around::Opening }
        })
}

/// The faces of `wall` reached from the edges of `run` across the edges they share.
fn connected(body: &Brep, wall: &BTreeSet<FaceId>, run: &[(EdgeId, FaceId)]) -> BTreeSet<FaceId> {
    let beside = |e: Edge<'_>| -> Vec<FaceId> {
        let faces = e.fins().map(|f| f.face);
        faces.filter(|f| wall.contains(f)).collect()
    };
    let mut next: Vec<FaceId> = run
        .iter()
        .filter_map(|(e, _)| body.edge(*e))
        .flat_map(beside)
        .collect();
    let mut out = BTreeSet::new();
    while let Some(f) = next.pop() {
        if out.insert(f)
            && let Some(f) = body.face(f)
        {
            next.extend(f.uses().flat_map(|u| beside(u.edge())));
        }
    }
    out
}

/// What `run` goes round on a wall that is neither a plane nor a cylinder: an end where one flat face is across
/// all of it, since an opening's sides go round it and the body beside a flat face is all on one side; else
/// read where it is one loop of one face, by the loop's own area.
fn in_one_loop(body: &Brep, wall: &BTreeSet<FaceId>, run: &[(EdgeId, FaceId)]) -> Around {
    if let Some((_, by)) = run.first()
        && run.iter().all(|(_, f)| f == by)
        && let Some(Surface::Plane(_)) = body.face(*by).map(Face::surface)
    {
        return Around::End;
    }
    let of = |e: EdgeId| run.iter().any(|(r, _)| *r == e);
    let outer = wall
        .iter()
        .filter_map(|&f| body.face(f))
        .find_map(|f| {
            f.loops()
                .find(|l| l.uses().len() == run.len() && l.uses().all(|u| of(u.edge().id())))
                .map(|l| l.record().is_outer(f.surface()))
        })
        .flatten();
    match outer {
        Some(true) => Around::End,
        Some(false) => Around::Opening,
        None => Around::Unread,
    }
}

/// A plane, or a cylinder laid out flat: its points as (angle, height), in one frame.
struct Flat {
    origin: Point3,
    axes: [Vec3; 3],
    round: bool,
}

impl Flat {
    fn of(wall: Face<'_>) -> Option<Self> {
        let (f, round) = match wall.surface() {
            Surface::Plane(p) => (p.frame(), false),
            Surface::Cylinder(c) => (c.frame(), true),
            _ => return None,
        };
        Some(Self {
            origin: f.origin(),
            axes: [f.x().into(), f.y().into(), f.z().into()],
            round,
        })
    }

    fn laid(&self, p: Point3) -> Point2 {
        let w = p - self.origin;
        let [x, y, z] = self.axes.map(|a| w.dot(a));
        if self.round {
            Point2::new(fmath::atan2(y, x), z)
        } else {
            Point2::new(x, y)
        }
    }

    /// From `a` to `b` across: the short way round on a cylinder.
    fn step(&self, a: Point2, b: Point2) -> f64 {
        let d = b.x - a.x;
        if self.round {
            d - TAU * (d / TAU).round()
        } else {
            d
        }
    }

    /// How far `curve` over `[a, b]` can lie from `at`, a point of it, along each of the two coordinates; `None`
    /// where it is not shown to stay within a quarter turn of it.
    fn reach(&self, curve: &Curve, [a, b]: [f64; 2], at: Point2) -> Option<[f64; 2]> {
        let p = curve.enclose_over(a, b);
        let o = self.origin;
        let w = Vec3::new(
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        );
        let [x, y, z] = self.axes.map(|a| w.dot(a.map(Ivl::from)));
        let off = |v: Ivl, from: f64| (v - Ivl::from(from)).mag();
        let out = if self.round {
            let (s, c) = fmath::sin_cos(at.x);
            let (s, c) = (Ivl::from(s), Ivl::from(c));
            let (ahead, aside) = (x * c + y * s, y * c - x * s);
            if ahead.lo <= 0.0 {
                return None;
            }
            [fmath::atan2(aside.mag(), ahead.lo), off(z, at.y)]
        } else {
            [off(x, at.x), off(y, at.y)]
        };
        (out[0] < if self.round { FRAC_PI_2 } else { f64::INFINITY } && out[1].is_finite())
            .then_some(out)
    }

    /// The ends of pieces of `e`, walked from its start (`ahead`) or its end, each piece short enough to be drawn as
    /// its chord: within a quarter turn of its middle, and clear of `clear` where that is given.
    fn drawn(&self, e: Edge<'_>, ahead: bool, clear: Option<Point2>) -> Option<Vec<Point2>> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Some(Vec::new());
        };
        let mut out = vec![self.laid(curve.point(interval.min()))];
        let mut left = vec![(interval.min(), interval.max(), 0)];
        while let Some((a, b, halved)) = left.pop() {
            let mid = 0.5 * (a + b);
            let at = self.laid(curve.point(mid));
            let holds = self.reach(curve, [a, b], at).is_some_and(|[x, y]| {
                clear.is_none_or(|q| {
                    // clear by more than the roundings of the points and of the sweep about `q`
                    let slack = |v: f64, w: f64| 1e-9 * (1.0 + v.abs().max(w.abs()));
                    self.step(at, q).abs() > 1.001 * x + slack(at.x, q.x)
                        || (q.y - at.y).abs() > 1.001 * y + slack(at.y, q.y)
                })
            });
            if holds {
                out.push(self.laid(curve.point(b)));
            } else if halved < HALVINGS && a < mid && mid < b {
                left.push((mid, b, halved + 1));
                left.push((a, mid, halved + 1));
            } else {
                return None;
            }
        }
        if !ahead {
            out.reverse();
        }
        Some(out)
    }

    /// Whether the closed walk goes round `q`, on a cylinder round any of the places `q` has where it is laid
    /// out. `None` where a piece is not shown to pass clear of it.
    fn goes_round(&self, walk: &[(Edge<'_>, FaceId, bool)], q: Point2) -> Option<bool> {
        let mut pieces: Vec<Point2> = Vec::new();
        for (e, _, ahead) in walk {
            for p in self.drawn(*e, *ahead, Some(q))? {
                let x = pieces.last().map_or(p.x, |l| l.x + self.step(*l, p));
                pieces.push(Point2::new(x, p.y));
            }
        }
        let (lo, hi) = pieces
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.x), hi.max(p.x))
            });
        let mut at = vec![q.x];
        if self.round {
            let mut x = q.x + TAU * ((lo - q.x) / TAU).ceil();
            at.clear();
            while x <= hi {
                at.push(x);
                x += TAU;
            }
        }
        Some(at.into_iter().any(|x| {
            let sweep: f64 = pieces
                .windows(2)
                .map(|w| {
                    let [a, b] = w else { return 0.0 };
                    let (a, b) = ((a.x - x, a.y - q.y), (b.x - x, b.y - q.y));
                    fmath::atan2(a.0 * b.1 - a.1 * b.0, a.0 * b.0 + a.1 * b.1)
                })
                .sum();
            sweep.abs() > PI
        }))
    }
}
