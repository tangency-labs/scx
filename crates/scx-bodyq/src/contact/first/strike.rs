// Written for solidcorex. Apache-2.0.
//! The place on the way where two boundaries are proved to meet ([`strikes`]).
//!
//! Before it no pair of parts proves anything: two bodies that come within rounding of each other
//! may still pass. So a first touch is a root. A point that is fixed on the one body runs through a
//! face of the other, which is three equations for the two parameters of the face and the place on
//! the way; or an edge of the one runs through an edge of the other, three equations for the two
//! parameters and the place. Newton's steps find it and Krawczyk's test ([`scx_algo::krawczyk`])
//! proves it: the box it holds in has a root, and there the two boundaries share a point. Two bodies that only graze have a
//! double root, for which the test fails, as it must.

use std::collections::BTreeSet;

use scx_algo::krawczyk::{inverse3, krawczyk};
use scx_brep::{Edge, EdgeShape, Face, FaceId, Use, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::ROUND;
use super::near::{At, Near, On, on_edge, on_face};
use super::travel::{Pose, Travel};
use crate::error::BodyqError;
use crate::geom::surface_foot;

/// Newton's steps toward a root: each doubles the digits, from a start a few parts of the span off.
pub(super) const STEPS: usize = 12;

/// The ways a point is moved into a face from its edge, as turns of the `u` direction: even ones,
/// off the directions a face's edges usually run along.
const WAYS: [f64; 8] = [0.3, 1.1, 1.9, 2.7, 3.5, 4.3, 5.1, 5.9];

/// A root: the place on the way, no farther along than `at`, and the point of each body there.
#[derive(Clone, Copy)]
pub(super) struct Strike<'a> {
    /// At or past the place where the two points meet.
    pub(super) at: f64,
    pub(super) near: Near<'a>,
}

/// The way of the second body as the first sees it, the way of the first as the second sees it, and
/// the size of the numbers of both.
#[derive(Clone, Copy)]
pub(super) struct Ways<'t> {
    pub(super) there: &'t Travel,
    pub(super) back: &'t Travel,
    pub(super) size: f64,
}

/// The first place near `s` at which two points near those of `near` are proved to meet. `beside`
/// is how far from the two a point is taken, into the faces there, for two points on edges that run
/// along each other; `None` for the points themselves. Two faces of a pair in `out` are not asked
/// about: a point beside an edge may be in one of them.
pub(super) fn strike<'a>(
    near: &Near<'a>,
    s: f64,
    beside: Option<f64>,
    out: &BTreeSet<(FaceId, FaceId)>,
    ways: Ways<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Strike<'a>>, BodyqError> {
    let mut best: Option<Strike<'a>> = None;
    let mut keep = |got: Option<Strike<'a>>| {
        if let Some(g) = got
            && best.as_ref().is_none_or(|b| g.at < b.at)
        {
            best = Some(g);
        }
    };
    for (goal, runner, flip) in [(near.a, near.b, false), (near.b, near.a, true)] {
        if let Some(by) = beside {
            let goals = faces_at(&goal);
            for p in around(&runner, by, budget, stop)? {
                let asked = |f: &&Face<'_>| match p.at {
                    At::Face(g) if flip => !out.contains(&(g.id(), f.id())),
                    At::Face(g) => !out.contains(&(f.id(), g.id())),
                    _ => true,
                };
                for &f in goals.iter().filter(asked) {
                    keep(through(f, p, flip, s, ways, budget, stop)?);
                }
            }
        } else if let At::Face(f) = goal.at
            && runner.real
        {
            keep(through(f, runner, flip, s, ways, budget, stop)?);
        }
    }
    if beside.is_none()
        && let (At::Edge(a, c, t), At::Edge(b, d, u)) = (near.a.at, near.b.at)
    {
        let system = System::Edges([(a, c), (b, d)]);
        keep(system.root([t, u, s], ways, budget)?);
    }
    Ok(best)
}

/// The faces a point lies on.
fn faces_at<'a>(p: &On<'a>) -> Vec<Face<'a>> {
    if let At::Face(f) = p.at {
        return vec![f];
    }
    let mut out: Vec<Face<'a>> = match (p.corner(), p.at) {
        (Some(v), _) => v.edges().flat_map(Edge::uses).map(Use::face).collect(),
        (_, At::Edge(e, ..) | At::Still(e)) => e.uses().map(Use::face).collect(),
        (_, At::Face(f)) => vec![f],
    };
    out.sort_by_key(|f| f.id());
    out.dedup_by_key(|f| f.id());
    out
}

/// Points `by` from `p`, inside the faces it lies on.
fn around<'a>(
    p: &On<'a>,
    by: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<On<'a>>, BodyqError> {
    let mut out = Vec::new();
    for f in faces_at(p) {
        let (uv, ..) = surface_foot(f, p.point, budget, stop)?;
        let [du, dv] = partials(f.surface(), uv);
        for (sin, cos) in WAYS.map(fmath::sin_cos) {
            let step = |x: f64, d: Vec3| x * by / d.length();
            let at = Point2::new(uv.x + step(cos, du), uv.y + step(sin, dv));
            if at.x.is_finite() && at.y.is_finite() {
                budget.charge(1)?;
                let q = on_face(f, at, false);
                if q.real {
                    out.push(q);
                }
            }
        }
    }
    Ok(out)
}

/// The place near `s` where the fixed point `p` of one body runs through `face` of the other: of
/// the first body for `flip` false, of the second for true.
fn through<'a>(
    face: Face<'a>,
    p: On<'a>,
    flip: bool,
    s: f64,
    ways: Ways<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Strike<'a>>, BodyqError> {
    let system = System::Face { face, p, flip };
    let q = Pose::new(system.way(ways), s, 0.0, ways.size).point(p.point);
    let (uv, ..) = surface_foot(face, q, budget, stop)?;
    system.root([uv.x, uv.y, s], ways, budget)
}

pub(super) fn partials(s: &Surface, uv: Point2) -> [Vec3; 2] {
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    [(1, 0), (0, 1)].map(|(i, k)| j.get(i, k).unwrap_or(Vec3::ZERO))
}

/// Three equations in three unknowns, the last of them the place on the way.
enum System<'a> {
    /// `S(u, v) = P(s) p`: the point `p` of one body on the face of the other.
    Face {
        face: Face<'a>,
        p: On<'a>,
        flip: bool,
    },
    /// `C(t) = P(s) D(u)`: a point of an edge of the first body and one of the second's.
    Edges([(Edge<'a>, &'a Curve); 2]),
}

/// The value of a system and its derivatives by the three unknowns.
type Read = (Vec3, [Vec3; 3]);

impl<'a> System<'a> {
    /// The motion of what runs, as the body of what stands still sees it.
    fn way<'t>(&self, ways: Ways<'t>) -> &'t Travel {
        match self {
            Self::Face { flip: true, .. } => ways.back,
            _ => ways.there,
        }
    }

    /// The system and its derivatives at `x`.
    fn read(&self, [x, y, s]: [f64; 3], ways: Ways<'_>) -> Read {
        let pose = Pose::new(self.way(ways), s, 0.0, ways.size);
        match self {
            Self::Face { face, p, .. } => {
                let uv = Point2::new(x, y);
                let q = pose.point(p.point);
                let [du, dv] = partials(face.surface(), uv);
                (face.surface().point(uv) - q, [du, dv, -pose.velocity(q)])
            }
            Self::Edges([(_, c), (_, d)]) => {
                let [ct] = c.jet::<1>(x, Approach::Above).d;
                let [dt] = d.jet::<1>(y, Approach::Above).d;
                let q = pose.point(d.point(y));
                (c.point(x) - q, [ct, -pose.direction(dt), -pose.velocity(q)])
            }
        }
    }

    /// The system at `x`, enclosed.
    fn value(&self, [x, y, s]: [f64; 3], ways: Ways<'_>) -> Option<Vec3<Ivl>> {
        let pose = Pose::new(self.way(ways), s, 0.0, ways.size);
        match self {
            Self::Face { face, p, .. } => {
                let at = Extent2d::from_bounds(x, y, x, y)?;
                let [px, py, pz] =
                    [Vec3::X, Vec3::Y, Vec3::Z].map(|n| face.surface().range_along(n, at));
                let q = pose.point(p.point);
                Some(Vec3::new(px?, py?, pz?) - about(q.to_vec(), pose.rounding() + p.off))
            }
            Self::Edges([(_, c), (_, d)]) => {
                let q = pose.point(d.point(y));
                let on = c.point_over(Ivl::from(x)).to_vec();
                Some(on - about(q.to_vec(), pose.rounding() + stands_off(d, y)))
            }
        }
    }

    /// The derivatives over the box `x - r` to `x + r`, enclosed. `None` where the box leaves the
    /// face or the edges.
    fn slopes(&self, [x, y, s]: [f64; 3], r: [f64; 3], ways: Ways<'_>) -> Option<[Vec3<Ivl>; 3]> {
        let pose = Pose::new(self.way(ways), s, r[2], ways.size);
        let turn = pose.turn().length();
        // the velocity of a point near `q`, over the box: `moves` is the most the point moves in
        // its own body
        let velocity = |q: Point3, moves: f64| {
            let v = pose.velocity(q);
            let by = turn * (moves + v.length() * r[2] * (1.0 + turn * r[2])) + ROUND * v.length();
            about(-v, by + turn * pose.rounding())
        };
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];
        match self {
            Self::Face { face, p, .. } => {
                let over = inside([x, y], [r[0], r[1]], *face)?;
                let [dx, dy, dz] = axes.map(|n| face.surface().along(n, over));
                let (dx, dy, dz) = (dx?, dy?, dz?);
                Some([
                    Vec3::new(dx.du, dy.du, dz.du),
                    Vec3::new(dx.dv, dy.dv, dz.dv),
                    velocity(pose.point(p.point), p.off),
                ])
            }
            Self::Edges([(e, c), (g, d)]) => {
                let inside = |e: &Edge<'_>, t: f64, r: f64| match e.shape() {
                    EdgeShape::Curve { interval, .. } => {
                        interval.min() <= t - r && t + r <= interval.max()
                    }
                    EdgeShape::Collapsed => false,
                };
                if !(inside(e, x, r[0]) && inside(g, y, r[1])) {
                    return None;
                }
                let over = |c: &Curve, t: f64, r: f64| {
                    let [d] = c
                        .jet_over::<Ivl, 1>(Ivl::new(t - r, t + r), Approach::Above)
                        .d;
                    d
                };
                let ct = over(c, x, r[0]);
                let dt = over(d, y, r[1]);
                let long = dt.x.mag().max(dt.y.mag()).max(dt.z.mag()) * 2.0;
                let lean = turn * r[2] * long + 4.0 * ROUND * long;
                // (the turned derivative: along each axis, the derivative along the axis turned
                // back)
                let [tx, ty, tz] = axes.map(|n| {
                    let v = pose.back(n);
                    let k = dt.x * Ivl::from(v.x) + dt.y * Ivl::from(v.y) + dt.z * Ivl::from(v.z);
                    Ivl::new(-k.hi - lean, -k.lo + lean)
                });
                let q = pose.point(d.point(y));
                Some([
                    ct,
                    Vec3::new(tx, ty, tz),
                    velocity(q, long * r[1] + stands_off(d, y)),
                ])
            }
        }
    }

    /// A root near `x`, by Newton's steps, and its proof.
    fn root(
        &self,
        mut x: [f64; 3],
        ways: Ways<'_>,
        budget: &mut Budget,
    ) -> Result<Option<Strike<'a>>, BodyqError> {
        let pad = Pose::new(self.way(ways), 0.0, 0.0, ways.size).rounding();
        for _ in 0..STEPS {
            budget.charge(1)?;
            let (f, d) = self.read(x, ways);
            let Some(inverse) = inverse3(d) else {
                return Ok(None);
            };
            let step = inverse.map(|[x, y, z]| Vec3::new(x, y, z).dot(f));
            let [dx, dy, ds] = step;
            x = [x[0] - dx, x[1] - dy, (x[2] - ds).clamp(0.0, 1.0)];
            if !x.iter().all(|x| x.is_finite()) {
                return Ok(None);
            }
            let moved = d
                .iter()
                .zip(step)
                .map(|(d, s)| d.length() * s.abs())
                .fold(0.0, f64::max);
            if moved <= pad {
                break;
            }
        }
        let at = self.proved(x, ways, budget)?;
        // (all of the places that may have the root are on the way: two bodies that lie rounding
        // apart and only part have theirs just before it)
        Ok(at
            .filter(|s| s.lo >= 0.0 && s.hi <= 1.0)
            .and_then(|s| self.strike(x, s.hi, ways)))
    }

    /// Whether a box about `x` is proved to hold a root, and the places, which may lie off the way,
    /// that one of them has it.
    fn proved(
        &self,
        x: [f64; 3],
        ways: Ways<'_>,
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, BodyqError> {
        let (_, d) = self.read(x, ways);
        let Some(c) = inverse3(d) else {
            return Ok(None);
        };
        let root = krawczyk(
            x,
            c,
            |_| Ok::<_, BodyqError>(self.value(x, ways).map(row)),
            |over| {
                budget.charge(1)?;
                Ok(self.slopes(x, reach(x, over), ways).map(|j| j.map(row)))
            },
        )?;
        Ok(root.map(|[_, _, s]| s))
    }

    /// The two points at `x`, which meet no later than `at`.
    fn strike(&self, [x, y, _]: [f64; 3], at: f64, ways: Ways<'_>) -> Option<Strike<'a>> {
        let pose = Pose::new(ways.there, at, 0.0, ways.size);
        let (a, b) = match *self {
            Self::Face { face, p, flip } => {
                let q = on_face(face, Point2::new(x, y), true);
                if flip { (p, q) } else { (q, p) }
            }
            Self::Edges([(e, c), (g, d)]) => (on_edge(e, c, x), on_edge(g, d, y)),
        };
        Some(Strike {
            at,
            near: Near::of(a, b, &pose)?,
        })
    }
}

/// The box of radii `r` about the parameters `x`, where all of it is inside `face`.
pub(super) fn inside([x, y]: [f64; 2], [rx, ry]: [f64; 2], face: Face<'_>) -> Option<Extent2d> {
    let over = Extent2d::from_bounds(x - rx, y - ry, x + rx, y + ry)?;
    // perf: near a graze the box asked for may be a million turns wide, and a face's boundary is
    // read once for each turn of a box
    let (all, wide) = (face.uv_box()?, over.max() - over.min());
    let most = all.max() - all.min();
    let fits = wide.x <= most.x && wide.y <= most.y;
    (fits && face.side_of_cell(over) == Some(UvSide::Inside)).then_some(over)
}

/// `v` with each coordinate off by up to `by`.
fn about(v: Vec3, by: f64) -> Vec3<Ivl> {
    v.map(|x| Ivl::new(x - by, x + by))
}

/// How far the point of `c` at `t` may stand off the curve's own there.
fn stands_off(c: &Curve, t: f64) -> f64 {
    let off = c.point_over(Ivl::from(t)).to_vec() - c.point(t).to_vec().map(Ivl::from);
    off.x.mag() + off.y.mag() + off.z.mag()
}

pub(super) fn row(v: Vec3<Ivl>) -> [Ivl; 3] {
    [v.x, v.y, v.z]
}

/// How far the box `over` reaches from the point `x` in it, along each unknown.
pub(super) fn reach(x: [f64; 3], over: [Ivl; 3]) -> [f64; 3] {
    let [a, b, c] = x;
    let far = |x: f64, over: Ivl| (over - Ivl::from(x)).mag();
    let [i, j, k] = over;
    [far(a, i), far(b, j), far(c, k)]
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_brep::{Brep, Document};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::block;

    /// The point in the middle of an edge.
    fn halfway(e: Edge<'_>) -> On<'_> {
        let EdgeShape::Curve {
            curve, interval, ..
        } = e.shape()
        else {
            panic!("no curve");
        };
        on_edge(e, curve, 0.5 * (interval.min() + interval.max()))
    }

    /// Two cubes of 2 face each other 0.001 apart and close in: the two edges at `y = 1` run along
    /// each other, and a point beside the one goes through the face at the other. These two faces
    /// left out, nothing is met there; with the same two numbers the other way about, which are
    /// other faces, it is.
    #[test]
    fn faces_left_out_are_not_met_beside_their_edges() {
        let mm = Length::from_mm;
        let cube = |x: f64| {
            let f = Frame::new(Point3::new(x, -1.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            block(&f, [mm(2.0); 3], &Document::default()).unwrap().body
        };
        let (a, b) = (cube(-2.0), cube(0.001));
        // the face square to x at `x`, and its edge at y = 1
        let side = |body: &Brep, x: f64| {
            let on = |p: Point3| (p.x - x).abs() < 1e-9;
            let ends = |e: &Edge<'_>| [e.start().point(), e.end().point()];
            let face = body
                .faces()
                .find(|f| f.uses().all(|u| ends(&u.edge()).into_iter().all(on)));
            let edge = body
                .edges()
                .find(|e| ends(e).into_iter().all(|p| on(p) && p.y > 0.9));
            (face.unwrap().id(), edge.unwrap().id())
        };
        let ((fa, ea), (fb, eb)) = (side(&a, 0.0), side(&b, 0.001));
        assert_ne!(fa, fb);
        let way = Travel::shift(-Vec3::X, mm(1.0)).unwrap();
        let back = way.reversed();
        let ways = Ways {
            there: &way,
            back: &back,
            size: 3.0,
        };
        let (pa, pb) = (halfway(a.edge(ea).unwrap()), halfway(b.edge(eb).unwrap()));
        let pose = Pose::new(&way, 0.001, 0.0, 3.0);
        let near = Near::of(pa, pb, &pose).unwrap();
        let met = |out: &[(FaceId, FaceId)]| {
            let out = out.iter().copied().collect();
            let (mut budget, stop) = (Budget::new(10_000), Stop::new());
            let got = strike(&near, 0.001, Some(0.01), &out, ways, &mut budget, &stop);
            got.unwrap().map(|s| s.at)
        };
        for out in [&[][..], &[(fb, fa)]] {
            let at = met(out).unwrap();
            assert!((at - 0.001).abs() < 1e-9, "{at}");
        }
        assert_eq!(met(&[(fa, fb)]), None);
    }
}
