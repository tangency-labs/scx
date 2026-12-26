// Written for solidcorex. Apache-2.0.
//! Whether two points that slide along their boundaries come nearer than they are stored.
//!
//! An edge or a vertex may be stored a little off its faces, nearer to the other body than any point
//! of them beside it. The slope at the start ([`super::slide`]) does not tell that such a point is
//! no place: it may vanish before the faces make up the step. So the way down is followed for a
//! length: from the feet of the two points on their faces, along straight lines and circles that
//! stay in the trims, to a pair that is nearer than the stored one.
//!
//! **The proof.** Let the two ways start `m` apart, `d` long, and let `v`, `b` and `t` be the first
//! three derivatives of the second less those of the first. After the length `h` the points are
//! apart by no more than `|m + h v + h² b / 2 + h³ t / 6| + r h⁴`, where `24 r` bounds the fourth
//! derivatives: 0 on a line, `1 / radius³` on a circle. With `|m + ..|² = d² + h Q(h)` and
//! `sqrt(d² + z) <= d + z / 2d`, that is at most `d + h (Q(h) / 2d + r h³)`. The coefficients of `Q`
//! past the second are taken as no less than 0, so the bracket is convex: below 0 at the start and
//! at the end, it is so all along the way, and the points are at no time farther apart than at the
//! start. On any other edge the rate of the distance is enclosed over pieces of it, with the other
//! point at rest, and before the first piece the points themselves are ([`Bent::falls`]).

use scx_brep::{Edge, EdgeShape, Entity, Face, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Budget;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use super::Work;
use super::cover::Ground;
use super::least::Halt;
use super::parts::{Find, Side, Sizes};
use super::shape::Shape;
use crate::geom::surface_foot;

/// How often a way is halved in search of the length that brings the points nearest.
const HALVINGS: usize = 40;

/// Two ways are followed together where the cosine between them is above this.
const TOGETHER: f64 = 0.5;

/// The share of the way so far that a piece of a bent edge is long.
const PIECE: f64 = 0.25;

/// The lengths of a bent edge that are tried.
const TRIES: usize = 4;

/// The units one find may take to cut its ways to their trims. (A way from a spline edge takes some
/// hundreds.)
const LOOK: u64 = 4000;

/// The start of a way counts as on the trim this many roundings outside of it.
const NEAR: f64 = 4.0;

/// Where a way runs.
enum Path {
    /// Along an edge, which is of the boundary all the way.
    Edge,
    /// Along the curve in the face, `per` of its parameter to a unit of length.
    In {
        face: FaceId,
        curve: Curve,
        per: f64,
    },
}

/// A straight line or a circle a point may move on.
struct Way {
    at: Point3,
    /// The unit direction at the start.
    run: Vec3,
    /// The second derivative by the length there.
    bend: Vec3,
    /// How long it is: at first of the whole curve, once read (`read`) of what is in the trim.
    long: f64,
    /// Where it enters the trim, 0 but for what the edges stand off.
    first: f64,
    read: bool,
    path: Path,
}

/// A stretch of an edge that is neither straight nor a circle, from the parameter `t` to the end at
/// `to`.
struct Bent<'a> {
    curve: &'a Curve,
    t: f64,
    to: f64,
}

/// What a point may move on: the ways, the bent edges, and the faces that are open all round.
#[derive(Default)]
struct Out<'a> {
    ways: Vec<Way>,
    bent: Vec<Bent<'a>>,
    open: Vec<Open>,
}

impl Bent<'_> {
    /// The parameter at the length `h` from the start, never past the end: a sum may round onto the
    /// next span of a spline, which is no part of the edge.
    fn at(&self, h: f64) -> f64 {
        let Self { t, to, .. } = *self;
        if h >= (to - t).abs() {
            to
        } else if to < t {
            (t - h).max(to)
        } else {
            (t + h).min(to)
        }
    }

    /// Whether a point that follows it comes nearer to `q` than `goal`, and at no time goes farther
    /// off by more than a rounding `slack`.
    fn falls(&self, q: Point3, goal: f64, slack: f64, work: &mut Work<'_>) -> Result<bool, Halt> {
        let Self { curve, t, to } = *self;
        let Some(skip) = self.still(slack, work)? else {
            return Ok(false);
        };
        let ends = core::iter::successors(Some((to - t).abs()), |h| Some(0.5 * h))
            .take(HALVINGS)
            .take_while(|&h| h > 2.0 * skip)
            .filter(|h| curve.point(self.at(*h)).distance(q) <= goal);
        for long in ends.take(TRIES) {
            // pieces that grow with the distance from the start
            let mut end = long;
            let mut nearer = true;
            while nearer && end > skip {
                work.charge(1)?;
                let from = (end * (1.0 - PIECE)).max(skip);
                let [x, y] = [from, end].map(|h| self.at(h));
                let j = curve.enclose_jet_over(x.min(y), x.max(y));
                let [d] = j.d;
                let away = (j.point.to_vec() - q.to_vec().map(Ivl::from)).dot(d);
                nearer = if to < t {
                    away.lo >= 0.0
                } else {
                    away.hi <= 0.0
                };
                end = from;
            }
            if nearer {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// How far in the parameter it is proved to stay within `slack` of its start, if anywhere.
    ///
    /// The rate is not asked there: at a knot its enclosure has the other side of a corner in it.
    /// The speed at the start only says where to begin: it may be next to nothing on an edge that
    /// turns away at once.
    fn still(&self, slack: f64, work: &mut Work<'_>) -> Result<Option<f64>, Halt> {
        let Self { curve, t, to } = *self;
        let side = if to < t {
            Approach::Below
        } else {
            Approach::Above
        };
        let start = curve.point(t).to_vec().map(Ivl::from);
        let speed = curve.jet::<1>(t, side).d[0].length();
        // (`min` takes the length of the edge where there is no speed)
        let mut h = (0.5 * slack / speed).min((to - t).abs());
        for _ in 0..HALVINGS {
            let x = self.at(h);
            if x == t {
                break;
            }
            work.charge(1)?;
            let off = curve.enclose_over(x.min(t), x.max(t)).to_vec() - start;
            if off.dot(off).hi <= slack * slack {
                return Ok(Some(h));
            }
            h *= 0.5;
        }
        Ok(None)
    }
}

/// How two ways part: the coefficients of `Q(h) / 2d + r h³` (see the module).
struct Parting {
    d: f64,
    q: [f64; 6],
}

impl Parting {
    /// The parting of the points `m` apart, by the first three derivatives of their difference and
    /// `r`.
    fn of(m: Vec3, [v, b, t]: [Vec3; 3], r: f64) -> Self {
        let d = m.length();
        let by = |x: f64| x / (2.0 * d);
        let q = [
            by(2.0 * m.dot(v)),
            by(v.dot(v) + m.dot(b)),
            by(v.dot(b) + m.dot(t) / 3.0).max(0.0),
            by(0.25 * b.dot(b) + v.dot(t) / 3.0).max(0.0) + r,
            by(b.dot(t) / 6.0).max(0.0),
            by(t.dot(t) / 36.0),
        ];
        Self { d, q }
    }

    /// How much nearer than at the start the points are proved to be after the length `h`.
    fn fall(&self, h: f64) -> f64 {
        -h * self.q.iter().rev().fold(0.0, |sum, q| sum * h + q)
    }

    /// Whether some length of `from..to` brings the points nearer by `need`, with no more than a
    /// rounding `slack` of rise before.
    fn gains(&self, need: f64, [from, to]: [f64; 2], slack: f64) -> bool {
        core::iter::successors(Some(to), |h| Some(0.5 * h))
            .take(HALVINGS)
            .take_while(|&h| h > 0.0 && h >= from)
            .any(|h| self.fall(h) >= need && self.q[0] * h <= slack)
    }
}

/// Whether the points of `f` are proved to slide along the trims to a pair nearer than its gap.
/// `false` where that is not shown, as beside a spline.
pub(super) fn leads_nearer<'a>(
    a: &mut Side<'a>,
    b: &mut Side<'a>,
    f: &Find,
    sizes: &Sizes,
    work: &mut Work<'_>,
) -> Result<bool, Halt> {
    for [p, q] in f.tried() {
        work.charge(1)?;
        if p.distance(q) <= sizes.touch {
            continue;
        }
        let [on_a, on_b] = f.on;
        let from_a = start(a, on_a, p, q, sizes, work)?;
        let from_b = start(b, on_b, q, p, sizes, work)?;
        let goal = f.gap.lo - sizes.slack;
        for (out, other) in [(&from_a, q), (&from_b, p)] {
            for e in &out.bent {
                if e.falls(other, goal, sizes.slack, work)? {
                    return Ok(true);
                }
            }
        }
        let (mut xs, mut ys) = (from_a.ways, from_b.ways);
        // the ways of the flat and the round faces of both, each along those of the other too
        let mut runs: Vec<Vec3> = xs.iter().chain(&ys).map(|w| w.run).collect();
        runs.extend([q - p, p - q]);
        along(&mut xs, &from_a.open, &runs, sizes);
        along(&mut ys, &from_b.open, &runs, sizes);
        let mut own = Budget::new(LOOK.min(work.budget.remaining()));
        let mut look = Work {
            budget: &mut own,
            ..*work
        };
        let nearer = is_followed([a, b], [&mut xs, &mut ys], [p, q], goal, sizes, &mut look);
        let used = own.used();
        work.charge(used)?;
        if nearer {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether one of the ways of the point `p`, of `q` or of both together comes nearer than `goal`.
fn is_followed(
    [a, b]: [&mut Side<'_>; 2],
    [xs, ys]: [&mut [Way]; 2],
    [p, q]: [Point3; 2],
    goal: f64,
    sizes: &Sizes,
    look: &mut Work<'_>,
) -> bool {
    xs.iter_mut()
        .any(|x| follow(a, x, None, q, goal, sizes, look))
        || ys
            .iter_mut()
            .any(|y| follow(b, y, None, p, goal, sizes, look))
        || xs.iter_mut().any(|x| {
            ys.iter_mut().any(|y| {
                x.run.dot(y.run) > TOGETHER && follow(a, x, Some((b, y)), q, goal, sizes, look)
            })
        })
}

/// Whether the way `x` of `side`, with the way of the other side beside it or that side's point `q`
/// at rest, comes nearer than `goal`.
fn follow(
    side: &mut Side<'_>,
    x: &mut Way,
    other: Option<(&mut Side<'_>, &mut Way)>,
    q: Point3,
    goal: f64,
    sizes: &Sizes,
    work: &mut Work<'_>,
) -> bool {
    let Some((other, y)) = other else {
        let (d, r) = x.derivatives(1.0);
        let part = Parting::of(q - x.at, d.map(|v| -v), r);
        let need = part.d - goal;
        return part.gains(need, [x.first, x.long], sizes.slack) && {
            x.read_in(side, sizes, work);
            part.gains(need, [x.first, x.long], sizes.slack)
        };
    };
    let m = y.at - x.at;
    // the speed at which the second point stays the foot of the first
    let speed = x.run.dot(y.run) / (1.0 + m.dot(y.bend));
    if !(speed > 0.0 && speed.is_finite()) {
        return false;
    }
    let ([u, j, s], r) = x.derivatives(1.0);
    let ([v, k, t], w) = y.derivatives(speed);
    let part = Parting::of(m, [v - u, k - j, t - s], r + w);
    let need = part.d - goal;
    let over = |x: &Way, y: &Way| {
        let first = x.first.max(y.first / speed);
        [first, x.long.min(y.long / speed)]
    };
    if !part.gains(need, over(x, y), sizes.slack) {
        return false;
    }
    x.read_in(side, sizes, work);
    y.read_in(other, sizes, work);
    part.gains(need, over(x, y), sizes.slack)
}

impl Way {
    /// Its first three derivatives at the start, at `speed`, and what bounds the fourth over 24.
    fn derivatives(&self, speed: f64) -> ([Vec3; 3], f64) {
        let square = speed * speed;
        let turn = self.bend.dot(self.bend);
        let d = [
            self.run * speed,
            self.bend * square,
            self.run * (-turn * square * speed),
        ];
        (d, turn * turn.sqrt() * square * square / 24.0)
    }

    /// Cuts it where it leaves the trim of its face.
    fn read_in(&mut self, side: &mut Side<'_>, sizes: &Sizes, work: &mut Work<'_>) {
        if self.read {
            return;
        }
        self.read = true;
        let Path::In { face, curve, per } = &self.path else {
            return;
        };
        let Some((ground, stands)) = side.ground_of(*face) else {
            self.long = 0.0;
            return;
        };
        // the foot of a stored point may lie outside the trim by what its edges stand off
        let from = (stands.min(sizes.touch) + NEAR * sizes.slack) * per;
        // one whose rims take too long to read is no way: the point stays listed
        let on = ground
            .stretches(curve, [0.0, self.long * per], None, sizes.slack, work)
            .unwrap_or_default();
        let [first, long] = on.into_iter().find(|[s, _]| *s <= from).unwrap_or_default();
        (self.first, self.long) = (first / per, long / per);
    }

    /// The straight line from `at` along the unit `run` in `face`.
    fn line(face: FaceId, at: Point3, run: Vec3, long: f64) -> Option<Self> {
        Some(Self {
            at,
            run,
            bend: Vec3::ZERO,
            long,
            first: 0.0,
            read: false,
            path: Path::In {
                face,
                curve: Curve::Line(Line::new(at, run).ok()?),
                per: 1.0,
            },
        })
    }

    /// The circle about `centre` from `at` along the unit `run`, half a turn of it.
    fn circle(face: FaceId, centre: Point3, at: Point3, run: Vec3) -> Option<Self> {
        let (r, out) = (at - centre).length_and_unit()?;
        let out = out.as_vec();
        let frame = Frame::new(centre, out.cross(run), out)?;
        let curve = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
        Some(Self {
            at,
            run,
            bend: out * (-1.0 / r),
            long: core::f64::consts::PI * r,
            first: 0.0,
            read: false,
            path: Path::In {
                face,
                curve: Curve::Circle(curve),
                per: 1.0 / r,
            },
        })
    }

    /// The way along `edge` from its parameter `t` to the end at `to`.
    fn edge(edge: Edge<'_>, t: f64, to: f64) -> Option<Self> {
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        let back = to < t;
        let side = if back {
            Approach::Below
        } else {
            Approach::Above
        };
        let [d, dd] = curve.jet::<2>(t, side).d;
        let (speed, run) = d.length_and_unit()?;
        let mut long = (to - t).abs() * speed;
        let bend = match curve {
            Curve::Circle(c) => {
                long = long.min(core::f64::consts::PI * c.radius().mm());
                dd / (speed * speed)
            }
            _ if curve.as_line().is_some() => Vec3::ZERO,
            _ => return None,
        };
        let run = run.as_vec();
        Some(Self {
            at: curve.point(t),
            run: if back { -run } else { run },
            bend,
            long,
            first: 0.0,
            read: true,
            path: Path::Edge,
        })
    }
}

/// A flat or a ball a point may leave in any direction.
struct Open {
    face: FaceId,
    at: Point3,
    normal: Vec3,
    /// The middle of a ball.
    centre: Option<Point3>,
}

/// The ways of the point `p` of `on`, `q` across from it: along its edges, and along the straight
/// lines and circles of the round faces beside it; and the faces that have one in each direction.
fn start<'a>(
    side: &mut Side<'a>,
    on: Entity,
    p: Point3,
    q: Point3,
    sizes: &Sizes,
    work: &mut Work<'_>,
) -> Result<Out<'a>, Halt> {
    let Out {
        mut ways,
        mut bent,
        mut open,
    } = Out::default();
    let mut edge = |e: Edge<'a>, t: f64, to: f64| match (Way::edge(e, t, to), e.shape()) {
        (Some(w), _) => ways.push(w),
        (None, EdgeShape::Curve { curve, .. }) if t != to => bent.push(Bent { curve, t, to }),
        _ => {}
    };
    let on = match on {
        Entity::Face(id) => match side.ground_of(id) {
            Some((Ground::Face(f), _)) => f.boundary_at(p, sizes.slack, work)?.unwrap_or(on),
            _ => on,
        },
        _ => on,
    };
    let (body, faces) = (side.body, side.faces);
    let searched = |f: &Face<'_>| faces.binary_search(&f.id()).is_ok();
    let mut beside: Vec<Face<'_>> = Vec::new();
    match on {
        Entity::Face(id) => beside.extend(body.face(id)),
        Entity::Edge(id) => {
            if let Some(e) = body.edge(id) {
                beside.extend(e.uses().map(scx_brep::Use::face));
                if let EdgeShape::Curve { interval, .. } = e.shape()
                    && let Some((t, _, _)) = crate::geom::edge_foot(e, p, work.budget, work.stop)?
                {
                    let ends = [interval.min(), interval.max()];
                    for to in ends {
                        edge(e, t, to);
                    }
                }
            }
        }
        Entity::Vertex(id) => {
            if let Some(v) = body.vertex(id) {
                for e in v.edges() {
                    let mut uses = e
                        .uses()
                        .map(scx_brep::Use::face)
                        .filter(searched)
                        .peekable();
                    if uses.peek().is_none() {
                        continue;
                    }
                    beside.extend(uses);
                    if let EdgeShape::Curve { interval, .. } = e.shape() {
                        let (from, to) = (interval.min(), interval.max());
                        let [s, t] = e.ends();
                        let is_here = |x: scx_brep::VertexId| x == id;
                        if is_here(s) {
                            edge(e, from, to);
                        }
                        if is_here(t) {
                            edge(e, to, from);
                        }
                    }
                }
            }
        }
        _ => {}
    }
    beside.retain(searched);
    beside.sort_by_key(|f| f.id());
    beside.dedup_by_key(|f| f.id());
    for f in beside {
        let Some(shape) = Shape::of_surface(f.surface()) else {
            continue;
        };
        let (_, at, _) = surface_foot(f, p, work.budget, work.stop)?;
        let id = f.id();
        let mut both = |make: &dyn Fn(Vec3) -> Option<Way>, run: Vec3| {
            ways.extend([run, -run].into_iter().filter_map(make));
        };
        // the direction out from the axis, and the circle about it
        let out = |o: Point3, a: Vec3| {
            let foot = o + a * (at - o).dot(a);
            let e = (at - foot).normalized().map(UnitVec3::as_vec)?;
            Some((foot, e, a.cross(e)))
        };
        let far = sizes.far + p.distance(q);
        match shape {
            Shape::Plane { n, .. } => open.push(Open {
                face: id,
                at,
                normal: n,
                centre: None,
            }),
            Shape::Ball { o, .. } => {
                if let Some(n) = (at - o).normalized() {
                    open.push(Open {
                        face: id,
                        at,
                        normal: n.as_vec(),
                        centre: Some(o),
                    });
                }
            }
            Shape::Rod { o, a, .. } => {
                both(&|run| Way::line(id, at, run, far), a);
                if let Some((c, _, round)) = out(o, a) {
                    both(&|run| Way::circle(id, c, at, run), round);
                }
            }
            Shape::Cone { o, a, cos, sin, .. } => {
                let foot = o + a * (at - o).dot(a);
                if at.distance(foot) <= NEAR * sizes.slack {
                    // the apex: the lines that leave it nearest to the other point, the farthest
                    // from it, and between
                    let e = (q - at).cross(a).normalized();
                    let e = e.map_or_else(|| a.any_perp().as_vec(), UnitVec3::as_vec);
                    let f = a.cross(e);
                    for e in [e, -e, f, -f] {
                        let run = (a * cos + e * sin) * sin.signum();
                        ways.extend(Way::line(id, at, run, far));
                    }
                } else if let Some((c, e, round)) = out(o, a) {
                    both(&|run| Way::line(id, at, run, far), a * cos + e * sin);
                    both(&|run| Way::circle(id, c, at, run), round);
                }
            }
            Shape::Ring { o, a, big, .. } => {
                if let Some((c, e, round)) = out(o, a) {
                    both(&|run| Way::circle(id, c, at, run), round);
                    let middle = o + e * big;
                    if let Some(n) = (at - middle).normalized() {
                        let run = round.cross(n.as_vec());
                        both(&|run| Way::circle(id, middle, at, run), run);
                    }
                }
            }
        }
    }
    Ok(Out { ways, bent, open })
}

/// Adds the ways in the faces `open` that run as `runs` do, each as it lies in the face.
fn along(ways: &mut Vec<Way>, open: &[Open], runs: &[Vec3], sizes: &Sizes) {
    for f in open {
        for &r in runs {
            let flat = r - f.normal * r.dot(f.normal);
            // (twice, as what is left of a direction all but square to the face is rounding)
            let Some(run) = flat.normalized().map(UnitVec3::as_vec) else {
                continue;
            };
            let Some(run) = (run - f.normal * run.dot(f.normal)).normalized() else {
                continue;
            };
            let run = run.as_vec();
            ways.extend(match f.centre {
                Some(o) => Way::circle(f.face, o, f.at, run),
                None => Way::line(f.face, f.at, run, 2.0 * sizes.far),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::budget::Stop;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// Whether a point that follows the spline from `t` to `to` is proved to come from 1 to under
    /// 0.999999 of the origin.
    fn spline_falls(
        degree: usize,
        knots: Vec<f64>,
        poles: Vec<[f64; 3]>,
        [t, to]: [f64; 2],
        slack: f64,
    ) -> bool {
        let knots = KnotVector::new(degree, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(knots, poles, None).unwrap()));
        let bent = Bent {
            curve: &curve,
            t,
            to,
        };
        let (mut budget, stop) = (Budget::new(10_000), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        bent.falls(Point3::ORIGIN, 0.999_999, slack, &mut work)
            .unwrap()
    }

    /// 1321S: an edge that ends at a knot, its curve falling steeply right after it. The start plus
    /// the length rounds past the knot (-1 + 1.1 is over 0.1), to a point the edge does not have.
    #[test]
    fn an_edge_does_not_fall_past_its_end() {
        let slack = 10.0 * 512.0 * f64::EPSILON;
        let last = 0.100_000_000_001;
        let knots = vec![-1.0, -1.0, 0.1, last, last];
        let poles = vec![[1.0, 0.0, 0.0], [0.999_999_9, 1e-4, 0.0], [0.8, 1e-4, 0.0]];
        for (to, want) in [(0.1, false), (last, true)] {
            let on = spline_falls(1, knots.clone(), poles.clone(), [-1.0, to], slack);
            assert_eq!(on, want, "to {to}");
            let turned = knots.iter().rev().map(|k| -k).collect();
            let back = poles.iter().rev().copied().collect();
            let back = spline_falls(1, turned, back, [1.0, -to], slack);
            assert_eq!(back, want, "back to {to}");
        }
    }

    /// 1319F: an edge whose speed at the start is next to nothing turns away from the point before
    /// it comes nearer, by 7e-5 after 0.08 of it. The speed says nothing of the way it goes.
    #[test]
    fn an_edge_that_turns_away_at_once_does_not_fall() {
        let slack = 10.0 * 512.0 * f64::EPSILON;
        let falls = |mut poles: Vec<[f64; 3]>, mut knots: Vec<f64>, back: bool| {
            let last = knots[knots.len() - 1];
            if back {
                poles.reverse();
                knots = knots.iter().rev().map(|k| last - k).collect();
            }
            let run = if back { [last, 0.0] } else { [0.0, last] };
            spline_falls(3, knots, poles, run, slack)
        };
        let one = || [vec![0.0; 4], vec![1.0; 4]].concat();
        for back in [false, true] {
            for by in [-1.0, 0.0, 1.0, 1000.0] {
                let second = [1.0 + by * slack, 0.0, 0.0];
                let start = [1.0, 0.0, 0.0];
                let away = vec![start, second, [1.01, 0.01, 0.0], [0.8, 0.02, 0.0]];
                assert!(!falls(away, one(), back), "{by} {back}");
                if by <= 0.0 {
                    // the same start on an edge that does come nearer
                    let near = vec![start, second, [0.95, 0.01, 0.0], [0.8, 0.02, 0.0]];
                    assert!(falls(near, one(), back), "{by} {back}");
                }
            }
            // it falls from the first, and turns away at a knot a tenth of the slack on
            let knot = 0.1 * slack;
            let knots = [vec![0.0; 4], vec![knot; 3], vec![1.0; 4]].concat();
            let x = |x: f64, y: f64| [x, y, 0.0];
            let to_knot = [0.0, 1.0, 2.0, 3.0].map(|k| x(1.0 - knot * k / 3.0, 0.0));
            let mut away = to_knot.to_vec();
            away.extend([x(1.03, 0.0), x(1.01, 0.01), x(0.8, 0.02)]);
            assert!(!falls(away, knots, back), "knot {back}");
        }
    }

    /// The bound of the module's proof holds two points on circles of any lean and speed, and is no
    /// looser than the exact figure over a flat: a slope of 0.0013 at 0.003
    /// gains 0.003 (1 / cos - 1) and no more.
    #[test]
    fn two_points_on_circles_are_no_farther_than_proved() {
        let mut seed = 9296_u64;
        let mut unit = || {
            seed = seed
                .wrapping_mul(0x5851_f42d_4c95_7f2d)
                .wrapping_add(0x1405_7b7e_f767_814f);
            (seed >> 33) as f64 / f64::from(1_u32 << 31)
        };
        let mut falls = 0;
        for _ in 0..2000 {
            let mut vec = || Vec3::new(unit() - 0.5, unit() - 0.5, unit() - 0.5);
            // a unit direction, and one square to it
            let mut circle = |at: Vec3| {
                let run = vec().normalized().unwrap().as_vec();
                let up = vec();
                let out = (up - run * up.dot(run)).normalized().unwrap().as_vec();
                (at, run, out)
            };
            let (p, x, e) = circle(Vec3::ZERO);
            let (q, y, f) = circle(Vec3::new(0.0, 0.0, 1.0));
            let (r, s, speed) = (0.2 + unit(), 0.2 + unit(), 0.5 + unit());
            let on = |(at, run, out): (Vec3, Vec3, Vec3), r: f64, h: f64| {
                let (sin, cos) = scx_num::fmath::sin_cos(h / r);
                at + run * (r * sin) + out * (r * (1.0 - cos))
            };
            let way = |run: Vec3, bend: Vec3| Way {
                at: Point3::ORIGIN,
                run,
                bend,
                long: 1.0,
                first: 0.0,
                read: true,
                path: Path::Edge,
            };
            let ([u, j, l], a) = way(x, e * (1.0 / r)).derivatives(1.0);
            let ([v, k, t], b) = way(y, f * (1.0 / s)).derivatives(speed);
            let part = Parting::of(q - p, [v - u, k - j, t - l], a + b);
            for k in 0..=20 {
                let h = 0.02 * f64::from(k);
                let d = (on((q, y, f), s, h * speed) - on((p, x, e), r, h)).length();
                let least = 1.0 - part.fall(h);
                assert!(d <= least + 1e-14, "{d} {least} after {h}");
                falls += usize::from(least < 1.0);
            }
        }
        assert!(falls > 5000, "{falls}");
        // the flat over a ball: 1315R
        let m = Vec3::new(4e-6, 0.0, -0.003);
        let part = Parting::of(m, [-Vec3::X, Vec3::ZERO, Vec3::ZERO], 0.0);
        let most = m.length() - 0.003;
        assert!(part.gains(0.99 * most, [0.0, 4e-6], 0.0));
        assert!(!part.gains(1.01 * most, [0.0, 0.1], 0.0));
    }
}
