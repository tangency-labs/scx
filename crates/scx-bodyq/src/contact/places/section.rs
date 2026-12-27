// Written for solidcorex. Apache-2.0.
//! Two shapes that share an axis or a direction, read in the plane across it.
//!
//! Shapes that keep their form along one direction (parallel cylinders, a cylinder along a plane)
//! are circles and lines in the plane square to it. Shapes round one axis (a pin in its bore, a
//! cone and its seat, a rim over a flat) are circles and lines in the half-plane beside it. What is
//! nearest there has a closed form, and holds all along the direction or all round the axis.

use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::shape::Shape;

/// What two shapes share.
#[derive(Debug, Clone, Copy)]
pub(super) enum Shared {
    /// Both keep their form along `a`: `o` is a point to count from, `x` and `y` span the section.
    Direction {
        o: Point3,
        a: Vec3,
        x: Vec3,
        y: Vec3,
    },
    /// Both are round about the line through `o` along `a`: `x` and `y` are square to it.
    Axis {
        o: Point3,
        a: Vec3,
        x: Vec3,
        y: Vec3,
    },
}

/// A shape in the section.
#[derive(Debug, Clone, Copy)]
enum Flat {
    /// The circle of radius `r` about `c`, or the point where `r` is 0.
    Disc { c: Point2, r: f64 },
    /// The line through `p` along the unit `d`.
    Bar { p: Point2, d: Vec2 },
}

/// How two shapes lie in the section.
#[derive(Debug, Clone, Copy)]
pub(super) enum Meet {
    /// A nearest pair, the unit normal from the first to the second, and how far it turns for each
    /// millimetre the shapes are off.
    Near {
        a: Point2,
        b: Point2,
        n: Vec2,
        turn: f64,
    },
    /// One distance everywhere.
    Level,
    /// They cross here.
    Cross(Point2),
}

/// How far off a shared direction or axis two shapes may lie: `slack` over the length `far` they
/// reach.
#[derive(Clone, Copy)]
pub(super) struct Reach {
    pub(super) slack: f64,
    pub(super) far: f64,
}

impl Reach {
    /// Whether the unit vectors `a` and `b` are parallel over the length read.
    pub(super) fn parallel(self, a: Vec3, b: Vec3) -> bool {
        a.cross(b).length() * self.far <= self.slack
    }

    /// Whether they are square over it.
    fn square(self, a: Vec3, b: Vec3) -> bool {
        a.dot(b).abs() * self.far <= self.slack
    }

    /// Whether the point `p` lies on the line through `o` along `a`.
    fn on(self, p: Point3, o: Point3, a: Vec3) -> bool {
        (p - o).cross(a).length() <= self.slack
    }
}

fn across(a: Vec3) -> (Vec3, Vec3) {
    let x = a.any_perp().as_vec();
    (x, a.cross(x))
}

impl Shared {
    /// What `s` and `t` share, `None` where they share nothing.
    pub(super) fn of(s: &Shape, t: &Shape, reach: Reach) -> Option<Self> {
        Self::direction(s, t, reach).or_else(|| Self::axis(s, t, reach))
    }

    fn direction(s: &Shape, t: &Shape, reach: Reach) -> Option<Self> {
        let along = |a: Vec3, o: Point3| {
            let (x, y) = across(a);
            Self::Direction { o, a, x, y }
        };
        match (s, t) {
            (Shape::Plane { n, .. }, Shape::Plane { n: m, o }) => {
                reach.parallel(*n, *m).then(|| along(across(*n).0, *o))
            }
            (Shape::Rod { a, o, .. }, Shape::Rod { a: b, .. }) => {
                reach.parallel(*a, *b).then(|| along(*a, *o))
            }
            (Shape::Rod { a, o, .. }, Shape::Plane { n, .. })
            | (Shape::Plane { n, .. }, Shape::Rod { a, o, .. }) => {
                reach.square(*a, *n).then(|| along(*a, *o))
            }
            _ => None,
        }
    }

    fn axis(s: &Shape, t: &Shape, reach: Reach) -> Option<Self> {
        let round = |o: Point3, a: Vec3| {
            let (x, y) = across(a);
            Self::Axis { o, a, x, y }
        };
        let line = |s: &Shape| match *s {
            Shape::Rod { o, a, .. } | Shape::Cone { o, a, .. } | Shape::Ring { o, a, .. } => {
                Some((o, a))
            }
            Shape::Ball { .. } | Shape::Plane { .. } => None,
        };
        let about = |s: &Shape, o: Point3, a: Vec3| match *s {
            Shape::Ball { o: c, .. } => reach.on(c, o, a),
            Shape::Plane { n, .. } => reach.parallel(n, a),
            Shape::Rod { o: c, a: b, .. }
            | Shape::Cone { o: c, a: b, .. }
            | Shape::Ring { o: c, a: b, .. } => reach.parallel(a, b) && reach.on(c, o, a),
        };
        if let Some((o, a)) = line(s).or_else(|| line(t)) {
            if about(s, o, a) && about(t, o, a) {
                return Some(round(o, a));
            }
            return Self::tube(s, t, reach).or_else(|| Self::tube(t, s, reach));
        }
        match (s, t) {
            (Shape::Ball { o, .. }, Shape::Ball { o: p, .. }) => {
                let a = (*p - *o)
                    .normalized()
                    .map_or(Vec3::new(0.0, 0.0, 1.0), UnitVec3::as_vec);
                Some(round(*o, a))
            }
            (Shape::Ball { o, .. }, Shape::Plane { n, .. })
            | (Shape::Plane { n, .. }, Shape::Ball { o, .. }) => Some(round(*o, *n)),
            _ => None,
        }
    }

    /// A ball centred on the circle in the middle of a ring's tube: it is nearest to the ring all
    /// round the tube there, about the circle's tangent.
    fn tube(s: &Shape, t: &Shape, reach: Reach) -> Option<Self> {
        let (&Shape::Ball { o: c, .. }, &Shape::Ring { o, a, big, r }) = (s, t) else {
            return None;
        };
        let q = c - o;
        let away = q - a * q.dot(a);
        let e = away.normalized()?.as_vec();
        let off = (away.length() - big).abs() + q.dot(a).abs();
        (r > 0.0 && off <= reach.slack).then(|| Self::Axis {
            o: c,
            a: a.cross(e),
            x: e,
            y: a.cross(e).cross(e),
        })
    }

    /// The shape in the section; `None` for one that does not share the axis.
    fn flat(&self, s: &Shape) -> Option<Flat> {
        match *self {
            Self::Direction { o, x, y, .. } => {
                let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
                Some(match *s {
                    Shape::Rod { o: c, r, .. } => Flat::Disc { c: at(c), r },
                    Shape::Plane { o: p, n } => Flat::Bar {
                        p: at(p),
                        d: Vec2::new(-n.dot(y), n.dot(x)).normalized()?.as_vec(),
                    },
                    _ => return None,
                })
            }
            Self::Axis { o, a, .. } => {
                let up = |p: Point3| (p - o).dot(a);
                Some(match *s {
                    Shape::Ball { o: c, r } => Flat::Disc {
                        c: Point2::new(0.0, up(c)),
                        r,
                    },
                    Shape::Ring { o: c, a: b, big, r } => {
                        if a.cross(b).length() > 0.5 {
                            // the tube about its own circle's tangent
                            return Some(Flat::Bar {
                                p: Point2::new(r, 0.0),
                                d: Vec2::new(0.0, 1.0),
                            });
                        }
                        Flat::Disc {
                            c: Point2::new(big, up(c)),
                            r,
                        }
                    }
                    Shape::Plane { o: p, .. } => Flat::Bar {
                        p: Point2::new(0.0, up(p)),
                        d: Vec2::new(1.0, 0.0),
                    },
                    Shape::Rod { r, .. } => Flat::Bar {
                        p: Point2::new(r, 0.0),
                        d: Vec2::new(0.0, 1.0),
                    },
                    Shape::Cone {
                        o: c,
                        a: b,
                        r,
                        cos,
                        sin,
                    } => Flat::Bar {
                        p: Point2::new(r, up(c)),
                        d: Vec2::new(sin, cos * b.dot(a).signum()),
                    },
                })
            }
        }
    }

    /// How `s` and `t` lie in the section. Two that cross by no more than `touch` are nearest where
    /// they cross the deepest; `slack` is the distance two centres or lines count as one at.
    pub(super) fn meets(
        &self,
        s: &Shape,
        t: &Shape,
        reach: Reach,
        touch: f64,
    ) -> Option<Vec<Meet>> {
        let (s, t) = (self.flat(s)?, self.flat(t)?);
        let meets = match (s, t) {
            (Flat::Disc { c, r }, Flat::Disc { c: d, r: q }) => {
                discs(c, r, d, q, reach.slack, touch)
            }
            (Flat::Disc { c, r }, Flat::Bar { p, d }) => disc_bar(c, r, p, d, touch),
            (Flat::Bar { p, d }, Flat::Disc { c, r }) => disc_bar(c, r, p, d, touch)
                .into_iter()
                .map(|m| match m {
                    Meet::Near { a, b, n, turn } => Meet::Near {
                        a: b,
                        b: a,
                        n: -n,
                        turn,
                    },
                    m => m,
                })
                .collect(),
            (Flat::Bar { p, d }, Flat::Bar { p: q, d: e }) => {
                let k = d.x * e.y - d.y * e.x;
                if k.abs() * reach.far <= reach.slack {
                    vec![Meet::Level]
                } else {
                    let w = q - p;
                    let at = (w.x * e.y - w.y * e.x) / k;
                    vec![Meet::Cross(p + d * at)]
                }
            }
        };
        let kept = meets.into_iter().filter(|m| match (self, m) {
            (Self::Axis { .. }, Meet::Near { a, b, .. }) => a.x.min(b.x) >= -reach.slack,
            (Self::Axis { .. }, Meet::Cross(p)) => p.x >= -reach.slack,
            _ => true,
        });
        Some(kept.collect())
    }

    /// The point `p` of the section at the start of the direction, or on the side `x` of the axis.
    pub(super) fn lift(&self, p: Point2) -> Point3 {
        match *self {
            Self::Direction { o, x, y, .. } => o + x * p.x + y * p.y,
            Self::Axis { o, a, x, .. } => o + x * p.x + a * p.y,
        }
    }

    /// The vector `v` of the section in space, as [`Self::lift`] places it.
    pub(super) fn lift_vec(&self, v: Vec2) -> Vec3 {
        match *self {
            Self::Direction { x, y, .. } => x * v.x + y * v.y,
            Self::Axis { a, x, .. } => x * v.x + a * v.y,
        }
    }
}

/// How the circle `c`, `r` and the circle `d`, `q` lie.
fn discs(c: Point2, r: f64, d: Point2, q: f64, slack: f64, touch: f64) -> Vec<Meet> {
    let w = d - c;
    let l = w.length();
    if l <= slack {
        // two points on one another are one pair, and all round each other otherwise
        if r == 0.0 && q == 0.0 {
            let n = Vec2::new(0.0, 1.0);
            return vec![Meet::Near {
                a: c,
                b: d,
                n,
                turn: 0.0,
            }];
        }
        return vec![Meet::Level];
    }
    let u = w / l;
    let turn = 1.0 / l;
    // beside each other, the second in the first, the first in the second
    if l - r - q >= -touch {
        return vec![Meet::Near {
            a: c + u * r,
            b: d - u * q,
            n: u,
            turn,
        }];
    }
    if r - q - l >= -touch {
        return vec![Meet::Near {
            a: c + u * r,
            b: d + u * q,
            n: -u,
            turn,
        }];
    }
    if q - r - l >= -touch {
        return vec![Meet::Near {
            a: c - u * r,
            b: d - u * q,
            n: -u,
            turn,
        }];
    }
    let along = (l * l + r * r - q * q) / (2.0 * l);
    let half = (r * r - along * along).max(0.0).sqrt();
    let v = Vec2::new(-u.y, u.x);
    [half, -half]
        .map(|h| Meet::Cross(c + u * along + v * h))
        .to_vec()
}

/// How the circle `c`, `r` and the line through `p` along `d` lie, the circle first.
fn disc_bar(c: Point2, r: f64, p: Point2, d: Vec2, touch: f64) -> Vec<Meet> {
    let foot = p + d * (c - p).dot(d);
    let w = foot - c;
    let l = w.length();
    if l - r >= -touch {
        // (a centre on the line has a radius of no more than a touch: either side serves)
        let square = Vec2::new(-d.y, d.x);
        let n = if w.dot(square) < 0.0 { -square } else { square };
        return vec![Meet::Near {
            a: c + n * r,
            b: foot,
            n,
            turn: 0.0,
        }];
    }
    let half = (r * r - l * l).max(0.0).sqrt();
    [half, -half].map(|h| Meet::Cross(foot + d * h)).to_vec()
}
