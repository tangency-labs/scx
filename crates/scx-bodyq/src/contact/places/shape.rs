// Written for solidcorex. Apache-2.0.
//! The kinds of face and edge whose distance from a point has a closed form, and that distance with
//! its two derivatives over a box.
//!
//! Each is a point, a line, a circle or a plane, thickened by a radius: a sphere is a ball about a
//! point, a cylinder a rod about a line, a torus a ring about a circle. A cone's distance is that
//! from its ruling. With a radius of 0 the same three are a vertex, a straight edge and a round
//! edge. The distance is signed, below 0 inside, so it is smooth through the surface; its gradient
//! is the unit normal.

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::super::{ROUND, exact};

/// A point, line, circle or plane with a radius, or a cone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Shape {
    /// The points at `r` from the point `o`.
    Ball { o: Point3, r: f64 },
    /// The plane through `o` square to the unit `n`.
    Plane { o: Point3, n: Vec3 },
    /// The points at `r` from the line through `o` along the unit `a`.
    Rod { o: Point3, a: Vec3, r: f64 },
    /// The cone about the line through `o` along the unit `a`: at height `h` over `o` its radius is
    /// `(r cos + h sin) / cos`, `cos` and `sin` of its half-angle.
    Cone {
        o: Point3,
        a: Vec3,
        r: f64,
        cos: f64,
        sin: f64,
    },
    /// The points at `r` from the circle of radius `big` about `o`, square to the unit `a`.
    Ring {
        o: Point3,
        a: Vec3,
        big: f64,
        r: f64,
    },
}

/// The signed distance of the points of a box from a [`Shape`].
pub(super) struct Near {
    /// The distance.
    pub(super) s: Ivl,
    /// Its derivatives, `None` where the box may hold a point as near to more than one point of the
    /// shape's core.
    pub(super) bend: Option<Bend>,
    /// For a cone, how far the foot is from the axis: a foot below 0 is past the apex and none of
    /// the cone's. 0 for the other shapes.
    pub(super) wide: Ivl,
}

impl Near {
    /// Whether every foot is proved to lie past the apex of a cone.
    pub(super) const fn is_past(&self) -> bool {
        self.wide.hi < 0.0
    }
}

/// The first two derivatives of a signed distance.
pub(super) struct Bend {
    /// The gradient: the unit normal.
    pub(super) n: Vec3<Ivl>,
    second: Second,
}

/// The second derivative of a signed distance, as a form in two vectors.
enum Second {
    /// `(u . v - (n . u) (n . v)) k`.
    Around(Ivl),
    /// The sum of `(w . u) (w . v) k` over two unit vectors `w`.
    Across([(Vec3<Ivl>, Ivl); 2]),
}

const ZERO: Ivl = Ivl::new(0.0, 0.0);

impl Bend {
    /// The size of the second derivative along unit vectors, at most.
    pub(super) fn size(&self) -> f64 {
        match &self.second {
            Second::Around(k) => k.mag(),
            Second::Across(w) => w.iter().map(|(_, k)| k.mag()).sum(),
        }
    }

    /// The second derivative along `u` and `v`.
    pub(super) fn form(&self, u: Vec3<Ivl>, v: Vec3<Ivl>) -> Ivl {
        match &self.second {
            Second::Around(k) => (u.dot(v) - self.n.dot(u) * self.n.dot(v)) * *k,
            Second::Across(w) => w
                .iter()
                .fold(ZERO, |s, (w, k)| s + w.dot(u) * w.dot(v) * *k),
        }
    }

    /// The second derivative along `u` twice.
    pub(super) fn along(&self, u: Vec3<Ivl>) -> Ivl {
        match &self.second {
            Second::Around(k) => {
                let left = u.norm_squared() - self.n.dot(u).square();
                Ivl::new(left.lo.max(0.0), left.hi) * *k
            }
            Second::Across(w) => w.iter().fold(ZERO, |s, (w, k)| s + w.dot(u).square() * *k),
        }
    }

    /// The change of the gradient along `v`.
    pub(super) fn times(&self, v: Vec3<Ivl>) -> Vec3<Ivl> {
        match &self.second {
            Second::Around(k) => (v - self.n * self.n.dot(v)) * *k,
            Second::Across(w) => w
                .iter()
                .fold(Vec3::splat(ZERO), |s, (w, k)| s + *w * (w.dot(v) * *k)),
        }
    }
}

/// `v / |v|` where `v`, with the enclosed length `size`, is proved not 0.
fn unit(v: Vec3<Ivl>, size: Ivl) -> Option<Vec3<Ivl>> {
    (size.lo > 0.0 && size.is_finite()).then(|| v / size)
}

impl Shape {
    /// The shape of a surface; `None` for one without a closed form here, and for a torus that
    /// crosses itself.
    pub(super) fn of_surface(s: &Surface) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Plane {
                o: p.frame().origin(),
                n: p.frame().z().as_vec(),
            },
            Surface::Cylinder(c) => Self::Rod {
                o: c.frame().origin(),
                a: c.frame().z().as_vec(),
                r: c.radius().mm(),
            },
            Surface::Cone(c) => {
                // the radius grows by the slope along the frame's z in the cone's sense
                let k = c.slope() * c.sense().sign();
                let cos = 1.0 / (1.0 + k * k).sqrt();
                Self::Cone {
                    o: c.frame().origin(),
                    a: c.frame().z().as_vec(),
                    r: c.radius().mm(),
                    cos,
                    sin: k * cos,
                }
            }
            Surface::Sphere(s) => Self::Ball {
                o: s.frame().origin(),
                r: s.radius().mm(),
            },
            Surface::Torus(t) if t.minor().mm() < t.major().mm() => Self::Ring {
                o: t.frame().origin(),
                a: t.frame().z().as_vec(),
                big: t.major().mm(),
                r: t.minor().mm(),
            },
            _ => return None,
        })
    }

    /// The shape of a curve, of radius 0; `None` for one that is no line and no circle.
    pub(super) fn of_curve(c: &Curve) -> Option<Self> {
        if let Curve::Circle(k) = c {
            return Some(Self::Ring {
                o: k.frame().origin(),
                a: k.frame().z().as_vec(),
                big: k.radius().mm(),
                r: 0.0,
            });
        }
        let l = c.as_line()?;
        Some(Self::Rod {
            o: l.origin(),
            a: l.direction().normalized()?.as_vec(),
            r: 0.0,
        })
    }

    /// The point, line or circle the shape is thickened about; `None` for a plane and a cone.
    pub(super) const fn core(&self) -> Option<Self> {
        Some(match *self {
            Self::Ball { o, .. } => Self::Ball { o, r: 0.0 },
            Self::Rod { o, a, .. } => Self::Rod { o, a, r: 0.0 },
            Self::Ring { o, a, big, .. } => Self::Ring { o, a, big, r: 0.0 },
            Self::Plane { .. } | Self::Cone { .. } => return None,
        })
    }

    /// The radius the shape's core is thickened by.
    pub(super) const fn radius(&self) -> f64 {
        match self {
            Self::Ball { r, .. } | Self::Rod { r, .. } | Self::Ring { r, .. } => *r,
            Self::Plane { .. } | Self::Cone { .. } => 0.0,
        }
    }

    /// Whether the shape is a surface, with two sides, and not a point or a curve.
    pub(super) fn is_surface(&self) -> bool {
        match self {
            Self::Ball { r, .. } | Self::Rod { r, .. } | Self::Ring { r, .. } => *r > 0.0,
            Self::Plane { .. } | Self::Cone { .. } => true,
        }
    }

    /// Where the shape's own frame starts.
    pub(super) const fn origin(&self) -> Point3 {
        match self {
            Self::Ball { o, .. }
            | Self::Plane { o, .. }
            | Self::Rod { o, .. }
            | Self::Cone { o, .. }
            | Self::Ring { o, .. } => *o,
        }
    }

    /// The order two shapes are read in, the one whose distance is the simplest first.
    pub(super) const fn rank(&self) -> u8 {
        match self {
            Self::Ball { .. } => 0,
            Self::Plane { .. } => 1,
            Self::Rod { .. } => 2,
            Self::Cone { .. } => 3,
            Self::Ring { .. } => 4,
        }
    }

    /// The part of `q` square to the axis `a`, its length, and the part along the axis.
    ///
    /// The axis is unit to a few ulps only. Far along it that is much against a small part square to
    /// it, whose direction is read, so the part along it is taken off by the axis's own length.
    fn split(q: Vec3<Ivl>, a: Vec3<Ivl>) -> (Vec3<Ivl>, Ivl, Ivl) {
        let h = q.dot(a);
        let away = q - a * (h / a.norm_squared());
        (away, away.norm(), h)
    }

    /// The signed distance of the points `p` (a box of them) from the shape.
    pub(super) fn near(&self, p: Vec3<Ivl>) -> Near {
        let q = p - exact(self.origin().to_vec());
        let near = self.at(q);
        // the stored axes are unit and square to a few ulps
        let by = ROUND * (q.norm().hi + self.radius());
        Near {
            s: near.s + Ivl::new(-by, by),
            wide: near.wide + Ivl::new(-by, by),
            ..near
        }
    }

    /// [`Self::near`] at `q` from the shape's origin.
    fn at(&self, q: Vec3<Ivl>) -> Near {
        match *self {
            Self::Ball { r, .. } => {
                let rho = q.norm();
                let bend = unit(q, rho).map(|n| Bend {
                    n,
                    second: Second::Around(Ivl::from(1.0) / rho),
                });
                Near {
                    s: rho - Ivl::from(r),
                    bend,
                    wide: ZERO,
                }
            }
            Self::Plane { n, .. } => {
                let n = exact(n);
                let flat = (Vec3::splat(ZERO), ZERO);
                Near {
                    s: q.dot(n),
                    bend: Some(Bend {
                        n,
                        second: Second::Across([flat; 2]),
                    }),
                    wide: ZERO,
                }
            }
            Self::Rod { a, r, .. } => {
                let a = exact(a);
                let (away, rho, _) = Self::split(q, a);
                let bend = unit(away, rho).map(|e| Bend {
                    n: e,
                    second: Second::Across([
                        (a.cross(e), Ivl::from(1.0) / rho),
                        (Vec3::splat(ZERO), ZERO),
                    ]),
                });
                Near {
                    s: rho - Ivl::from(r),
                    bend,
                    wide: ZERO,
                }
            }
            Self::Cone { a, r, cos, sin, .. } => {
                let (a, cos, sin) = (exact(a), Ivl::from(cos), Ivl::from(sin));
                let (away, rho, h) = Self::split(q, a);
                let bend = unit(away, rho).map(|e| Bend {
                    n: e * cos - a * sin,
                    second: Second::Across([(a.cross(e), cos / rho), (Vec3::splat(ZERO), ZERO)]),
                });
                Near {
                    s: (rho - Ivl::from(r)) * cos - h * sin,
                    bend,
                    // the foot is the point less the normal times the distance
                    wide: (rho * sin + h * cos) * sin + Ivl::from(r) * cos.square(),
                }
            }
            Self::Ring { a, big, r, .. } => {
                let a = exact(a);
                let (away, rho, h) = Self::split(q, a);
                let out = rho - Ivl::from(big);
                let dist = (out.square() + h.square()).sqrt();
                let bend = unit(away, rho).and_then(|e| {
                    let w = unit(e * out + a * h, dist)?;
                    let (nr, nh) = (out / dist, h / dist);
                    Some(Bend {
                        n: w,
                        second: Second::Across([
                            (a.cross(e), nr / rho),
                            (a * nr - e * nh, Ivl::from(1.0) / dist),
                        ]),
                    })
                });
                Near {
                    s: dist - Ivl::from(r),
                    bend,
                    wide: ZERO,
                }
            }
        }
    }

    /// For a core with no radius: half the square of the distance of the points `p`, the vector
    /// from the core's point to them, and its rate of change along two vectors as a form. It is
    /// smooth where the distance is not, at 0.
    pub(super) fn squared(&self, p: Vec3<Ivl>) -> Option<Squared> {
        let q = p - exact(self.origin().to_vec());
        Some(match *self {
            Self::Ball { .. } => Squared {
                w: q,
                less: [(Vec3::splat(ZERO), ZERO); 2],
                line: false,
            },
            Self::Rod { a, .. } => {
                let a = exact(a);
                Squared {
                    w: Self::split(q, a).0,
                    less: [(a, Ivl::from(1.0)), (Vec3::splat(ZERO), ZERO)],
                    line: true,
                }
            }
            Self::Ring { a, big, .. } => {
                let a = exact(a);
                let (away, rho, h) = Self::split(q, a);
                let e = unit(away, rho)?;
                Squared {
                    w: e * (rho - Ivl::from(big)) + a * h,
                    less: [
                        (a.cross(e), Ivl::from(big) / rho),
                        (Vec3::splat(ZERO), ZERO),
                    ],
                    line: false,
                }
            }
            Self::Plane { .. } | Self::Cone { .. } => return None,
        })
    }
}

/// Half the square of a distance from a point or a curve ([`Shape::squared`]).
pub(super) struct Squared {
    /// The vector from the nearest point of the curve: the gradient.
    pub(super) w: Vec3<Ivl>,
    /// The second derivative is `u . v` less the sum of `(x . u) (x . v) k` over these.
    less: [(Vec3<Ivl>, Ivl); 2],
    /// Whether it is the distance from a line, the first of `less` along it.
    line: bool,
}

impl Squared {
    /// Half the square of the distance.
    pub(super) fn half(&self) -> Ivl {
        self.w.norm_squared() * Ivl::from(0.5)
    }

    /// How far the nearest points on the curve lie apart at most, over how far the points do.
    pub(super) fn stretch(&self) -> f64 {
        self.less.iter().map(|(_, k)| k.hi).fold(1.0, f64::max)
    }

    /// The second derivative along `u` and `v`.
    pub(super) fn form(&self, u: Vec3<Ivl>, v: Vec3<Ivl>) -> Ivl {
        self.less
            .iter()
            .fold(u.dot(v), |s, (x, k)| s - x.dot(u) * x.dot(v) * *k)
    }

    /// The second derivative along `u` twice.
    pub(super) fn along(&self, u: Vec3<Ivl>) -> Ivl {
        if self.line {
            // the same as below, and as exact as the angle is where `u` runs nearly along the line
            let [(a, _), _] = self.less;
            return u.cross(a).norm_squared();
        }
        self.less
            .iter()
            .fold(u.norm_squared(), |s, (x, k)| s - x.dot(u).square() * *k)
    }
}
