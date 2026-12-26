// Written for solidcorex. Apache-2.0.
//! How much a blend all round a plane face leaves of it where the face's loop holds arcs (issue
//! #636): the lens two round posts have in common, a D, a plate with bowed ends. The polygon's
//! rule ([`crate::taken_whole`]) for the shapes its linear programme does not read.
//!
//! Read is a face of one loop, each edge a line or a circle's arc bowed out of the face, the face
//! within every one of their half planes and discs, so it is what these have in common; and each
//! edge's wall a plane or a cylinder square to the face. Beside such a wall a round of `r` and a
//! chamfer of setback `r` both stand `r` in from the edge, so what a blend of `s` all round leaves
//! is where every edge is at least `s` away, and the largest size that leaves some of it is the
//! radius of the largest circle in the face:
//!
//! `best = max over q of min over i of g_i(q)`, `g_i = R_i - |q - c_i|`, or `a_i . q + b_i`.
//!
//! Each `g_i` is concave. Two edges alone hold the circle where it touches them at the two ends of
//! a diameter: on the line of two centres, on the perpendicular to a line through a centre, half
//! way between two parallel lines. That is the largest for these two, so it is the face's once no
//! other edge is nearer. Otherwise three hold it, and Newton's steps on the programme of the lines
//! tangent there find it.
//!
//! At the bound the blends are built each alone and intersected, as a polygon's
//! ([`crate::taken_whole`]). The two that hold the circle touch there along one tangent; between two
//! arcs' rounds `scx_ssi` has the section in closed form.
//!
//! Of what a size `best - left` leaves, `left` is the largest circle's radius, and the area of a
//! convex region is no more than that radius times its length round.

use std::f64::consts::PI;

use scx_brep::{Brep, EdgeShape, FaceId, Use};
use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::flat::line_of;

/// An edge as it bounds the face, in the face's own axes.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `a . q + b >= 0`, `a` a unit.
    Line([f64; 3]),
    /// Within `radius` of the centre.
    Arc([f64; 2], f64),
}

impl Side {
    /// How far within the side `q` is.
    fn within(&self, q: [f64; 2]) -> f64 {
        match *self {
            Self::Line([ax, ay, b]) => ax * q[0] + ay * q[1] + b,
            Self::Arc(c, r) => r - fmath::hypot(q[0] - c[0], q[1] - c[1]),
        }
    }

    /// The line tangent to it on `q`'s side of its centre, as [`Side::Line`]'s; `None` at the
    /// centre.
    fn tangent(&self, q: [f64; 2]) -> Option<[f64; 3]> {
        match *self {
            Self::Line(l) => Some(l),
            Self::Arc(c, r) => {
                let [x, y] = [c[0] - q[0], c[1] - q[1]];
                let far = fmath::hypot(x, y);
                (far > 0.0).then(|| {
                    let (ax, ay) = (x / far, y / far);
                    [ax, ay, r - (ax * c[0] + ay * c[1])]
                })
            }
        }
    }
}

/// The largest circle in the face.
#[derive(Debug, Clone, Copy)]
struct Deepest {
    /// Its radius.
    best: f64,
    /// The two edges at the ends of its diameter where they alone hold it.
    pair: Option<[Side; 2]>,
}

/// A face read (module docs).
#[derive(Debug, Clone)]
pub(crate) struct Top {
    /// The largest size that leaves some of the face.
    pub(crate) best: f64,
    /// The largest accuracy of its edges.
    pub(crate) accuracy: f64,
    /// The least.
    least: f64,
    deepest: Deepest,
    /// The way round the face.
    round: f64,
    /// The least radius of its arcs.
    bow: f64,
}

/// Where a size stands against the face's bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Fit {
    /// Some of the face is left.
    Short,
    /// Nothing of it but what is narrower than its edges' accuracy; with the width and the area
    /// of that, upper bounds.
    At {
        /// The width.
        width: f64,
        /// The area.
        area: f64,
    },
    /// Past the bound.
    Past,
}

impl Top {
    /// The face `f` of `body` on `plane` with the loop `uses`; `None` for any face the module does
    /// not read, a polygon and a disc with a split rim among them.
    pub(crate) fn of<'b>(
        body: &'b Brep,
        f: FaceId,
        plane: &Plane,
        uses: &[Use<'b>],
    ) -> Option<Self> {
        if uses.len() < 2 {
            return None;
        }
        let frame = plane.frame();
        let (x, y, up) = (*frame.x(), *frame.y(), Vec3::from(frame.z()));
        let origin = uses.first()?.start().point();
        let local = |p: Point3| [(p - origin).dot(x), (p - origin).dot(y)];
        let (mut sides, mut seen, mut round) = (Vec::new(), Vec::new(), 0.0);
        // each arc's middle and half its turn
        let mut bows: Vec<([f64; 2], [f64; 2], f64, f64)> = Vec::new();
        let (mut accuracy, mut least) = (0.0_f64, f64::INFINITY);
        for u in uses {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let own = crate::chain::accuracy(body, edge);
            (accuracy, least) = (accuracy.max(own), least.min(own));
            let half = local(curve.point(interval.mid()));
            seen.extend([local(u.start().point()), half]);
            let wall = edge.fins().map(|x| x.face).find(|&g| g != f)?;
            let wall = body.face(wall)?.surface();
            let length = curve
                .point(interval.min())
                .distance(curve.point(interval.max()));
            if let Curve::Circle(c) = curve {
                let Surface::Cylinder(w) = wall else {
                    return None;
                };
                let (o, r) = (c.frame().origin(), c.radius().mm());
                let z = Vec3::from(w.frame().z());
                let off = w.frame().origin() - o;
                let beside = (off - z * off.dot(z)).length() + (w.radius().mm() - r).abs();
                if !square(z, up, r, own) || beside > own {
                    return None;
                }
                let turn = (interval.max() - interval.min()).abs();
                bows.push((local(o), half, r, 0.5 * turn));
                sides.push(Side::Arc(local(o), r));
                round += r * turn;
            } else {
                let (at, along) = line_of(curve, *interval, own)?;
                let Surface::Plane(w) = wall else {
                    return None;
                };
                // the wall holds the line, so it is square where its normal lies in the face
                if !(length > own && w.frame().z().as_vec().dot(up).abs() * length <= own) {
                    return None;
                }
                let inward: Vec3 = up.cross(along).normalized()?.into();
                let (ax, ay) = (inward.dot(x), inward.dot(y));
                let [px, py] = local(at);
                sides.push(Side::Line([ax, ay, -(ax * px + ay * py)]));
                round += length;
            }
        }
        // each line's normal toward the face
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = seen.len() as f64;
        let middle = seen
            .iter()
            .fold([0.0, 0.0], |m, c| [m[0] + c[0] / n, m[1] + c[1] / n]);
        for s in &mut sides {
            if let Side::Line(l) = s
                && Side::Line(*l).within(middle) < 0.0
            {
                *l = l.map(|v| -v);
            }
        }
        let arcs = |s: &Side| match *s {
            Side::Arc(c, r) => Some((c, r)),
            Side::Line(_) => None,
        };
        let first = sides.iter().find_map(arcs)?;
        // the rim of one disc, however it is split, is a ball's or a dome's top
        let one = sides.iter().all(|s| {
            arcs(s).is_some_and(|(c, r)| {
                fmath::hypot(c[0] - first.0[0], c[1] - first.0[1]) + (r - first.1).abs() <= accuracy
            })
        });
        // the face within every side: its corners, its edges' middles and each arc's place farthest
        // out of the side
        for s in &sides {
            seen.extend(bows.iter().filter_map(|b| farthest(b, s)));
        }
        let holds = sides
            .iter()
            .all(|s| seen.iter().all(|&q| s.within(q) >= -accuracy));
        if one || !holds {
            return None;
        }
        let bow = sides
            .iter()
            .filter_map(arcs)
            .fold(f64::INFINITY, |m, (_, r)| m.min(r));
        let deepest = deepest(&sides, middle)?;
        Some(Self {
            best: deepest.best,
            accuracy,
            least,
            deepest,
            round,
            bow,
        })
    }

    /// Whether the blends build at the bound itself: a chamfer's cones do, and a round's tubes
    /// where every one is a ring. A tube wider than its centre circle folds over at its middle,
    /// where the section at the bound is not found.
    pub(crate) fn builds(&self, rounds: bool) -> bool {
        !rounds || self.bow > 2.0 * self.best * (1.0 + gamma(1024))
    }

    /// Where `size` all round stands against the bound (as `taken_whole`'s `judged`).
    pub(crate) fn fit(&self, size: f64) -> Fit {
        let left = self.best - size;
        if (left.abs() - gamma(1024) * self.best).max(0.0) > self.least {
            return if left < 0.0 { Fit::Past } else { Fit::Short };
        }
        let left = left.max(0.0);
        let (width, round) = match self.deepest.pair {
            Some(pair) => (2.0 * left, self.across(pair, size, left)),
            None => (3.0 * left, self.round),
        };
        let area = left * round * (1.0 + gamma(1024)) + gamma(1024) * self.round * self.best;
        Fit::At { width, area }
    }

    /// The way round what `pair` leaves at `size`, `left` short of the bound: within a box over the
    /// chord where the two inner arcs cross.
    fn across(&self, pair: [Side; 2], size: f64, left: f64) -> f64 {
        let half = match pair {
            [Side::Arc(c, r), Side::Arc(o, q)] => {
                let d = fmath::hypot(o[0] - c[0], o[1] - c[1]);
                let (r, q) = (r - size, q - size);
                let x = 0.5 * (d + (r - q) * (r + q) / d);
                (r - x) * (r + x)
            }
            [Side::Arc(c, r), l @ Side::Line(_)] | [l @ Side::Line(_), Side::Arc(c, r)] => {
                let (r, x) = (r - size, l.within(c) - size);
                (r - x) * (r + x)
            }
            [Side::Line(_), Side::Line(_)] => return self.round,
        };
        (4.0 * (half.max(0.0).sqrt() + left)).min(self.round)
    }

    /// An upper bound on the volume between the blends of `size` and of the bound, on a body whose
    /// box is `extent` on its sides: each edge's own section between the two, square walls'
    /// (`taken_whole`'s `between`), all along the longest way a convex line goes in that box.
    pub(crate) fn between(&self, size: f64, rounds: bool, edges: usize, extent: Vec3) -> f64 {
        let (way, most) = ((self.best - size).abs(), self.best.max(size));
        let section = if rounds {
            2.0 * way * most * (1.0 - 0.25 * PI)
        } else {
            2.0 * way * (most + way)
        };
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = edges as f64;
        n * section * PI * extent.length() * (1.0 + gamma(1024))
    }
}

/// The place of an arc (its centre, its middle, its radius and half its turn) farthest out of `side`
/// where that is not one of its ends.
fn farthest(&(c, half, r, turn): &([f64; 2], [f64; 2], f64, f64), side: &Side) -> Option<[f64; 2]> {
    let [x, y] = match *side {
        Side::Line([ax, ay, _]) => [-ax, -ay],
        Side::Arc(o, _) => [c[0] - o[0], c[1] - o[1]],
    };
    let far = fmath::hypot(x, y);
    let [mx, my] = [half[0] - c[0], half[1] - c[1]];
    let off = fmath::atan2((x * my - y * mx).abs(), x * mx + y * my);
    (far > 0.0 && off < turn).then(|| [c[0] + x / far * r, c[1] + y / far * r])
}

/// Whether the axis `z` of a wall of radius `r` stands square to a face of normal `up`: over the
/// radius it leans by no more than `near`.
fn square(z: Vec3, up: Vec3, r: f64, near: f64) -> bool {
    z.cross(up).length() * r <= near
}

/// Newton's steps on the three edges that hold the circle: each doubles the digits.
const TANGENTS: usize = 12;

/// The largest circle within all the `sides` (module docs), sought from `middle`.
fn deepest(sides: &[Side], middle: [f64; 2]) -> Option<Deepest> {
    let held = |best: f64, q: [f64; 2]| {
        let near = gamma(4096) * (best + fmath::hypot(q[0], q[1]));
        best > 0.0 && sides.iter().all(|s| s.within(q) >= best - near)
    };
    for (i, a) in sides.iter().enumerate() {
        for b in sides.iter().skip(i + 1) {
            let found = match [*a, *b] {
                [Side::Line(l), Side::Line(m)] => {
                    strip(l, m).and_then(|(best, at, run)| Some((best, along(sides, at, run)?)))
                }
                pair => diameter(pair),
            };
            if let Some((best, q)) = found
                && held(best, q)
            {
                return Some(Deepest {
                    best,
                    pair: Some([*a, *b]),
                });
            }
        }
    }
    let (mut q, mut last) = (middle, f64::INFINITY);
    for _ in 0..TANGENTS {
        let lines: Vec<[f64; 4]> = sides
            .iter()
            .map(|s| s.tangent(q).map(|[ax, ay, b]| [ax, ay, b, 1.0]))
            .collect::<Option<_>>()?;
        let (best, at) = crate::taken_whole::deepest(&lines)?;
        let at = at.first()?;
        q = [at.x, at.y];
        if (best - last).abs() <= gamma(1024) * best && held(best, q) {
            return Some(Deepest { best, pair: None });
        }
        last = best;
    }
    None
}

/// The largest circle between two sides, one an arc, and its centre: on the line of the two
/// centres, or on the perpendicular through the one. `None` where one side holds it alone.
fn diameter(pair: [Side; 2]) -> Option<(f64, [f64; 2])> {
    match pair {
        [Side::Arc(c, r), Side::Arc(o, s)] => {
            let (x, y) = (o[0] - c[0], o[1] - c[1]);
            let d = fmath::hypot(x, y);
            let (best, on) = (0.5 * (r + s - d), 0.5 * (d + r - s));
            (d > 0.0 && on >= 0.0 && on <= d)
                .then(|| (best, [c[0] + x / d * on, c[1] + y / d * on]))
        }
        [Side::Arc(c, r), l @ Side::Line([ax, ay, _])]
        | [l @ Side::Line([ax, ay, _]), Side::Arc(c, r)] => {
            let best = 0.5 * (r + l.within(c));
            (best <= r).then(|| (best, [c[0] + ax * (r - best), c[1] + ay * (r - best)]))
        }
        [Side::Line(_), Side::Line(_)] => None,
    }
}

/// Half the way between two lines that run along one another, facing, with a place on the line
/// half way and its direction.
fn strip(l: [f64; 3], m: [f64; 3]) -> Option<(f64, [f64; 2], [f64; 2])> {
    let turn = l[0] * m[1] - l[1] * m[0];
    let facing = l[0] * m[0] + l[1] * m[1] < 0.0;
    (facing && turn.abs() <= gamma(1024)).then(|| {
        let best = 0.5 * (l[2] + m[2]);
        let to = best - l[2];
        (best, [l[0] * to, l[1] * to], [-l[1], l[0]])
    })
}

/// The place on the line through `at` along `run` where the nearest of the `sides` is farthest: the
/// least of concave functions, so halved to it by thirds from the ends of all the sides.
fn along(sides: &[Side], at: [f64; 2], run: [f64; 2]) -> Option<[f64; 2]> {
    let on = |t: f64| [at[0] + run[0] * t, at[1] + run[1] * t];
    let nearest = |t: f64| {
        sides
            .iter()
            .map(|s| s.within(on(t)))
            .fold(f64::INFINITY, f64::min)
    };
    // an arc bounds the line on both sides
    let (mut lo, mut hi) = sides.iter().find_map(|s| match *s {
        Side::Arc(c, r) => {
            let t = (c[0] - at[0]) * run[0] + (c[1] - at[1]) * run[1];
            Some((t - r, t + r))
        }
        Side::Line(_) => None,
    })?;
    for _ in 0..200 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if nearest(a) < nearest(b) {
            lo = a;
        } else {
            hi = b;
        }
    }
    Some(on(0.5 * (lo + hi)))
}
