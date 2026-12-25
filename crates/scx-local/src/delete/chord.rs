// Written for solidcorex. Apache-2.0.
//! Faces the heal of a straight round never reaches (row PF7800, pin #37215): a sheet's bend has a
//! round on each side, their boxes one inside the other, and one of them is deleted.
//!
//! A cylinder round between two planes tangent to it heals to the two planes' meeting line. All
//! the heal adds lies on those two planes and on the planes its ends stand on, between the
//! round's arc and that line: outside the round's cylinder, and past the plane through its two
//! rails. So a face strictly inside the cylinder, or strictly on the near side of the rails'
//! plane, is clear of it.
//!
//! Both are shown over the real extent, in intervals from the edges' evaluated points and the held
//! box on: a surface's own origin may lie far
//! from the faces, where an angle too small to see at the origin is a distance.

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use super::held::Held;

/// How far a unit direction may lean on the round's axis and still be taken to run square to it.
/// It only tells the planes beside the round from those across its ends: what the lean moves over
/// the faces' extent is in the bounds.
const SQUARE: f64 = 1e-12;

/// `p`, enclosed.
fn over(p: Point3) -> Vec3<Ivl> {
    p.to_vec().map(Ivl::from)
}

/// `scale` times `v`.
fn times(v: Vec3<Ivl>, scale: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * scale)
}

/// The least interval holding all of `x`; `None` for none, or where one is not finite.
fn hull(x: impl IntoIterator<Item = Ivl>) -> Option<Ivl> {
    x.into_iter()
        .reduce(Ivl::hull)
        .filter(|all| all.is_finite())
}

/// A line, enclosed: a cylinder's axis.
struct Axis {
    origin: Vec3<Ivl>,
    along: Vec3<Ivl>,
}

impl Axis {
    fn of(c: &Cylinder) -> Self {
        Self {
            origin: over(c.frame().origin()),
            along: c.frame().z().as_vec().map(Ivl::from),
        }
    }

    /// The parameter of `p`'s foot on it.
    fn foot(&self, p: Vec3<Ivl>) -> Ivl {
        (p - self.origin).dot(self.along) / self.along.norm_squared()
    }

    fn at(&self, t: Ivl) -> Vec3<Ivl> {
        self.origin + times(self.along, t)
    }

    /// The most any of `points` lies from it.
    fn farthest(&self, points: &[Vec3<Ivl>]) -> Option<f64> {
        let off = |p: &Vec3<Ivl>| (*p - self.origin).cross(self.along).norm() / self.along.norm();
        hull(points.iter().map(off)).map(|d| d.hi)
    }
}

/// A plane beside the round.
struct Side {
    /// Its unit normal, away from the round's axis.
    normal: Vec3<Ivl>,
    /// A point of it.
    origin: Vec3<Ivl>,
}

impl Side {
    /// How far the plane lies from the point of `axis` at `t`.
    fn height(&self, axis: &Axis, t: Ivl) -> Ivl {
        (self.origin - axis.at(t)).dot(self.normal)
    }
}

/// What bounds the heal of one deleted round.
struct Fill {
    axis: Axis,
    radius: f64,
    sides: [Side; 2],
    /// Unit, the two planes' normals' sum: every point of the edge the heal makes is equally far
    /// along it, however the planes lean.
    out: Vec3<Ivl>,
    /// A point of a rail, from which distances along `out` are taken.
    from: Vec3<Ivl>,
    /// Nothing the heal adds lies less far along `out`.
    rails: f64,
}

impl Fill {
    /// The heal's bounds where the deleted face `g` is such a round, else `None`.
    fn of(body: &Brep, g: FaceId, gone: &[FaceId], tol: f64) -> Option<Self> {
        let face = body.face(g)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let axis = c.frame().z().as_vec();
        let (mut beside, mut across) = (Vec::new(), Vec::new());
        for u in face.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let [lo, mid, hi] =
                [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            for n in e.fins().map(|x| x.face).filter(|&n| n != g) {
                let Surface::Plane(p) = body.face(n)?.surface() else {
                    return None;
                };
                if gone.contains(&n) {
                    return None;
                }
                if p.frame().z().as_vec().dot(axis).abs() > SQUARE {
                    across.push([lo, mid, hi]);
                } else if matches!(curve, Curve::Line(_)) {
                    beside.push((p, [lo, hi]));
                } else {
                    return None;
                }
            }
        }
        Self::between(c, &beside, &across, tol)
    }

    /// The bounds of a round `c` with the planes `beside` it, each with its rail's ends, and the
    /// ends and middles of its edges `across`.
    fn between(
        c: &Cylinder,
        beside: &[(&Plane, [Point3; 2])],
        across: &[[Point3; 3]],
        tol: f64,
    ) -> Option<Self> {
        let (axis, radius) = (Axis::of(c), c.radius().mm());
        let mut sides: Vec<(&Plane, Side)> = Vec::new();
        for (p, rail) in beside {
            let [x, y] = [p.frame().x(), p.frame().y()].map(|v| v.as_vec().map(Ivl::from));
            let mut side = Side {
                normal: x.cross(y).unit()?,
                origin: over(p.frame().origin()),
            };
            let heights = rail.map(|q| side.height(&axis, axis.foot(over(q))));
            let h = hull(heights)?;
            if h.hi < 0.0 {
                side.normal = times(side.normal, Ivl::from(-1.0));
            }
            // tangent along the whole rail
            if !(h.mig() >= radius - tol && h.mag() <= radius + tol) {
                return None;
            }
            if sides.iter().all(|(q, _)| q != p) {
                sides.push((p, side));
            }
        }
        let sides: [Side; 2] = sides
            .into_iter()
            .map(|(_, s)| s)
            .collect::<Vec<_>>()
            .try_into()
            .ok()?;
        let [a, b] = &sides;
        let out = (a.normal + b.normal).unit()?;
        if (a.normal.dot(out) * Ivl::from(radius)).lo <= tol {
            return None;
        }
        let from = over(beside.first()?.1[0]);
        let along = |p: Vec3<Ivl>| (p - from).dot(out);
        let ends = hull(beside.iter().flat_map(|(_, r)| r.map(|q| along(over(q)))))?;
        // the edges' middles tell which arc the face is: the one towards that edge
        let near = across
            .iter()
            .all(|[_, mid, _]| along(over(*mid)).lo > ends.hi);
        if !near || across.is_empty() {
            return None;
        }
        // the edge `a . q = da, b . q = db`: `(a + b) . q` is `da + db` all along it
        let edge = ((a.origin - from).dot(a.normal) + (b.origin - from).dot(b.normal))
            / (a.normal + b.normal).norm();
        // The added faces lie in the hull of the round's own edges and that edge; an arc of less
        // than half a turn about `out` is nowhere less far along it than at its ends.
        let arcs = across.iter().flat_map(|[lo, _, hi]| [*lo, *hi]);
        let rails = hull(arcs.map(|q| along(over(q))).chain([ends, edge]))?.lo;
        Some(Self {
            axis,
            radius,
            sides,
            out,
            from,
            rails,
        })
    }

    /// Whether a face on `surface`, held by the box with `corners`, is clear of the heal.
    fn clears(&self, surface: &Surface, corners: &[Vec3<Ivl>], tol: f64) -> bool {
        self.inside(surface, corners, tol) == Some(true)
            || corners
                .iter()
                .all(|p| (*p - self.from).dot(self.out).hi < self.rails - tol)
    }

    /// Whether it lies nearer the round's axis than anything the heal adds beside it. At the
    /// heights of the corners the heal is outside the cylinder and on the far side of what the two
    /// planes, leaning, take off it.
    fn inside(&self, surface: &Surface, corners: &[Vec3<Ivl>], tol: f64) -> Option<bool> {
        let run = hull(corners.iter().map(|p| self.axis.foot(*p)))?;
        // a plane's height over the axis is linear: least at an end
        let heights = self
            .sides
            .iter()
            .flat_map(|s| [run.lo, run.hi].map(|t| s.height(&self.axis, Ivl::from(t))));
        let within = hull(heights)?.lo.min(self.radius);
        let boxed = self.axis.farthest(corners)?;
        let reach = match surface {
            // The distance from a line is convex: on the stretch of the other axis beside the
            // box it is greatest at an end, and the surface is its radius from there.
            Surface::Cylinder(c) => {
                let other = Axis::of(c);
                let beside = hull(corners.iter().map(|p| other.foot(*p)))?;
                let ends = [beside.lo, beside.hi].map(|t| other.at(Ivl::from(t)));
                let round = Ivl::from(self.axis.farthest(&ends)?) + Ivl::from(c.radius().mm());
                boxed.min(round.hi)
            }
            _ => boxed,
        };
        Some(reach < within - tol)
    }
}

/// Of `near`, the faces clear of all that healing over the deleted faces `faces` adds, where each
/// of those is a straight round between planes (module docs); none otherwise.
pub(super) fn clear_of_rounds(
    body: &Brep,
    near: &[FaceId],
    faces: &[FaceId],
    held: Held,
    zone: f64,
    tol: f64,
) -> Vec<FaceId> {
    if near.is_empty() {
        return Vec::new();
    }
    let fills: Option<Vec<Fill>> = faces
        .iter()
        .map(|&g| Fill::of(body, g, faces, tol))
        .collect();
    let Some(fills) = fills else {
        return Vec::new();
    };
    let clear = |f: FaceId| {
        let face = body.face(f)?;
        let corners = held.corners_over(&held.face(face, zone)?);
        Some(
            fills
                .iter()
                .all(|x| x.clears(face.surface(), &corners, tol)),
        )
    };
    near.iter()
        .copied()
        .filter(|&f| clear(f) == Some(true))
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    const TOL: f64 = 1e-7;
    /// Where the far frames have their origin.
    const FAR: f64 = -7.5e8;

    fn frame(origin: [f64; 3], z: [f64; 3], x: Vec3) -> Frame {
        Frame::new(origin.into(), z.into(), x).unwrap()
    }

    fn cylinder(origin: [f64; 3], z: [f64; 3], r: f64) -> Cylinder {
        Cylinder::new(
            frame(origin, z, Vec3::X),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    }

    /// The quarter of a cylinder of 10 about Z, from -1 to 1, between `x` and `y = 10`.
    fn quarter(x: &Plane) -> Option<Fill> {
        let y = Plane::new(frame([0.0, 10.0, 0.0], [0.0, 1.0, 0.0], Vec3::X));
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let rails = [
            (x, [at(10.0, 0.0, -1.0), at(10.0, 0.0, 1.0)]),
            (&y, [at(0.0, 10.0, -1.0), at(0.0, 10.0, 1.0)]),
        ];
        let half = 50.0_f64.sqrt();
        let arc = |z: f64| [at(10.0, 0.0, z), at(half, half, z), at(0.0, 10.0, z)];
        Fill::between(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0),
            &rails,
            &[arc(-1.0), arc(1.0)],
            TOL,
        )
    }

    fn upright() -> Plane {
        Plane::new(frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], Vec3::Y))
    }

    /// The corners of the box from `lo` to `hi`.
    fn corners(lo: [f64; 3], hi: [f64; 3]) -> Vec<Vec3<Ivl>> {
        (0..8)
            .map(|k| {
                let pick = |i: usize| if k >> i & 1 == 0 { lo[i] } else { hi[i] };
                over(Point3::new(pick(0), pick(1), pick(2)))
            })
            .collect()
    }

    /// Beside a round of 10, a patch of a cylinder whose axis leans 8e-13 on the round's and
    /// passes 0.0006 from it there. Of radius 9.9999 the patch crosses the plane `x = 10` the round
    /// heals to, of 9.99 it stays inside the round; either way whether its frame's origin is
    /// beside the patch or 7.5e8 down the axis, where the two axes meet.
    #[test]
    fn a_leaning_cylinder_is_read_beside_the_patch_wherever_its_origin_is() {
        let fill = quarter(&upright()).unwrap();
        let lean = [8e-13, 0.0, 1.0];
        for (r, clear) in [(9.9999, false), (9.99, true)] {
            let [a, b] = [0.008_f64, 0.012].map(|t| (6e-4 + r * fmath::cos(t), r * fmath::sin(t)));
            assert_eq!(
                a.0 > 10.0,
                !clear,
                "the patch crosses the plane or it does not"
            );
            let patch = corners([b.0, a.1, -0.5], [a.0, b.1, 0.5]);
            for origin in [[0.0, 0.0, FAR], [6e-4, 0.0, 0.0]] {
                let other = Surface::Cylinder(cylinder(origin, lean, r));
                assert_eq!(
                    fill.clears(&other, &patch, TOL),
                    clear,
                    "{r} from {origin:?}"
                );
            }
        }
    }

    /// A plane leaning 8e-13 that touches the round at its own far origin is 0.0006 inside it at
    /// the round: no such round, nor with the same plane's origin beside it. One that touches it
    /// at the round is, from either origin, and a face inside is clear.
    #[test]
    fn a_leaning_plane_is_read_at_the_round_wherever_its_origin_is() {
        let normal = [1.0, 0.0, 8e-13];
        let plane = |x: f64, z: f64| Plane::new(frame([x, 0.0, z], normal, Vec3::Y));
        for (x, z) in [(10.0, FAR), (10.0 - 6e-4, 0.0)] {
            assert!(quarter(&plane(x, z)).is_none(), "{x} at {z}");
        }
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 9.0));
        let patch = corners([6.0, 6.0, -0.5], [6.5, 6.5, 0.5]);
        assert!(
            quarter(&plane(10.0, 0.0))
                .unwrap()
                .clears(&inner, &patch, TOL)
        );
        // from afar the rounding of its origin may leave the round to the other checks
        if let Some(fill) = quarter(&plane(10.0 + 6e-4, FAR)) {
            assert!(fill.clears(&inner, &patch, TOL));
        }
    }

    /// The plane touches the round and leans 9e-13 into it: 1e6 up it has taken 9e-7 off the
    /// round, and a cylinder 5e-7 thinner than the round, clear of it beside the round, is not
    /// there.
    #[test]
    fn what_a_leaning_plane_takes_off_the_round_counts_over_the_face_s_extent() {
        let leaning = Plane::new(frame([10.0, 0.0, 0.0], [1.0, 0.0, 9e-13], Vec3::Y));
        let fill = quarter(&leaning).unwrap();
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0 - 5e-7));
        for (up, clear) in [(1.0, true), (1e6, false)] {
            let face = corners([9.0, 0.0, 0.0], [10.0, 4.0, up]);
            assert_eq!(fill.clears(&inner, &face, TOL), clear, "{up} up");
        }
    }
}
