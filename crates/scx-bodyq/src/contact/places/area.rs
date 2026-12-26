// Written for solidcorex. Apache-2.0.
//! Where two faces that keep one distance lie over each other.
//!
//! Two parallel planes, two cylinders about one axis, two spheres about one centre are as far apart
//! as each other at every pair of facing points. The place is then the part of the one face over
//! the other. Its rim is made of stretches of the edges of both, each cut to the other face
//! ([`Strip`]), and that is all the rate needs: on planes, cylinders and cones the rate is linear
//! along the straight lines of the surface, so it is least on the rim. An edge or a vertex may take
//! the place of one face where it runs along the middle of a round one (the edge of a block at the
//! centre of a fillet).

use scx_brep::{Entity, Face};
use scx_curve::{Circle, Curve, Line, ParamShift};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::Work;
use super::cover::{Ground, Rim};
use super::least::Halt;
use super::shape::Shape;

/// The first step from an edge into a face in the search for a point inside an area, as a share of
/// the size of the face, and the most steps, each a quarter of the last: the last is some `1e-7` of
/// the size. An area narrower than that is reported by the runs along its rim.
const STEP_IN: f64 = 0.25;
const STEPS_IN: usize = 12;

/// The share of a piece of a rim at which a step into the face is tried.
const TRIED: [f64; 3] = [0.5, 0.21, 0.83];

/// A stretch of the rim of an area: an edge of one side over the other.
#[derive(Clone)]
pub(super) struct Strip {
    /// The side the curve lies on, 0 the first body's.
    pub(super) side: usize,
    /// The edge, or the edge whose end the curve is about.
    pub(super) entity: Entity,
    pub(super) curve: Curve,
    /// Its feet on the other side, at the same parameters, where that is a curve of a known form.
    pub(super) feet: Option<Curve>,
    pub(super) from: f64,
    pub(super) to: f64,
}

/// An area where two sides keep one distance.
pub(super) struct Area {
    /// A pair of points inside it.
    pub(super) witness: [Point3; 2],
    pub(super) strips: Vec<Strip>,
}

/// One side of an area.
pub(super) struct Sheet<'s, 'a> {
    pub(super) entity: Entity,
    pub(super) ground: &'s mut Ground<'a>,
    pub(super) shape: Shape,
}

/// The feet of `curve` over `from..to` on `shape`, which keeps one distance from it, as a curve on
/// the same parameter. `None` where they have no form known here.
pub(super) fn feet_of(
    curve: &Curve,
    [from, to]: [f64; 2],
    shape: &Shape,
    slack: f64,
) -> Option<Curve> {
    let foot = |t: f64| shape.foot(curve.point(t)).map(|f| f.point);
    let made = if curve.as_line().is_some() {
        let (p, q) = (foot(from)?, foot(to)?);
        let run = (q - p) / (to - from);
        Curve::Line(Line::new(p - run * from, run).ok()?)
    } else if let Curve::Circle(c) = curve {
        // the feet of a circle about the shape's own axis lie on another, at the same angles
        let third = core::f64::consts::TAU / 3.0;
        let at = [0.0, third, 2.0 * third].map(|by| foot(from + by));
        let [Some(p), Some(q), Some(r)] = at else {
            return None;
        };
        let mid = p + ((q - p) + (r - p)) / 3.0;
        let f = c.frame();
        let frame = Frame::from_axes(mid, f.x().as_vec(), f.z().as_vec()).ok()?;
        Curve::Circle(Circle::new(frame, Length::from_mm(mid.distance(p)), c.sense()).ok()?)
    } else {
        let start = curve.point(from);
        let map = match *shape {
            Shape::Plane { .. } => Affine::translation(foot(from)? - start),
            Shape::Ball { o, r } if r > 0.0 => {
                Affine::uniform_scaling(o, r / start.distance(o)).ok()?
            }
            _ => return None,
        };
        let (made, shift) = curve.transformed(&map).ok()?;
        if shift != ParamShift::NONE {
            return None;
        }
        made
    };
    let agrees = TRIED.iter().all(|k| {
        let t = from + k * (to - from);
        foot(t).is_some_and(|p| p.distance(made.point(t)) <= slack)
    });
    agrees.then_some(made)
}

/// The one foot all points of `curve`, a circle about the axis `shape`, have on it.
fn one_foot(curve: &Curve, [from, to]: [f64; 2], shape: &Shape, slack: f64) -> Option<Point3> {
    if !matches!(curve, Curve::Circle(_)) {
        return None;
    }
    let foot = |k: f64| shape.foot(curve.point(from + k * (to - from)));
    let first = foot(0.0)?.point;
    TRIED
        .iter()
        .all(|&k| foot(k).is_some_and(|f| f.point.distance(first) <= slack))
        .then_some(first)
}

/// The stretches of `rim` over `other`.
pub(super) fn strips_of(
    side: usize,
    rim: &Rim<'_>,
    other: &mut Sheet<'_, '_>,
    slack: f64,
    work: &mut Work<'_>,
) -> Result<Vec<Strip>, Halt> {
    let over = [rim.from, rim.to];
    let feet = feet_of(rim.curve, over, &other.shape, slack);
    let pieces = match &feet {
        Some(f) => other.ground.stretches(f, over, None, slack, work)?,
        None => match one_foot(rim.curve, over, &other.shape, slack) {
            Some(p) if other.ground.is_inside(p, slack, work)? => vec![over],
            Some(_) => Vec::new(),
            None => {
                let on = other.shape;
                other
                    .ground
                    .stretches(rim.curve, over, Some(&on), slack, work)?
            }
        },
    };
    let strip = |[from, to]: [f64; 2]| Strip {
        side,
        entity: Entity::Edge(rim.id),
        curve: rim.curve.clone(),
        feet: feet.clone(),
        from,
        to,
    };
    Ok(pieces.into_iter().map(strip).collect())
}

/// The area of the pairs of facing points of `a` and `b`, two sides whose shapes keep one distance,
/// one of them a face at least. `None` where they lie over each other nowhere, or along a line
/// only.
pub(super) fn overlap<'s, 'a>(
    mut a: Sheet<'s, 'a>,
    mut b: Sheet<'s, 'a>,
    far: f64,
    slack: f64,
    work: &mut Work<'_>,
) -> Result<Option<Area>, Halt> {
    let mut strips = Vec::new();
    let mut witness = None;
    for side in [0, 1] {
        let (own, other) = if side == 0 {
            (&mut a, &mut b)
        } else {
            (&mut b, &mut a)
        };
        if let Ground::Edge(rim) = &*own.ground {
            let rim = rim.clone();
            strips.extend(rounds(1 - side, &rim, other, slack, work, &mut witness)?);
        }
        let rims = match &*own.ground {
            Ground::Face(f) => f.rims.clone(),
            _ => Vec::new(),
        };
        for rim in &rims {
            let found = strips_of(side, rim, other, slack, work)?;
            for s in &found {
                if witness.is_none() {
                    witness = inside(own, other, s, far, slack, work)?;
                }
            }
            strips.extend(found);
        }
        if let (None, Ground::Face(f), true) = (&witness, &*own.ground, rims.is_empty()) {
            // the whole surface: the other side is over it where it is at all
            let p = any_point(f.face);
            let q = p.and_then(|p| other.shape.foot(p)).map(|f| f.point);
            if let (Some(p), Some(q)) = (p, q)
                && other.ground.is_deep(q, slack, work)?
            {
                witness = Some([p, q]);
            }
        }
    }
    Ok(witness.map(|w| Area {
        witness: ordered(w, &a),
        strips,
    }))
}

/// `w` with the point of `a` first.
fn ordered(w: [Point3; 2], a: &Sheet<'_, '_>) -> [Point3; 2] {
    let [p, q] = w;
    let off = |p: Point3| a.shape.foot(p).map_or(f64::INFINITY, |f| f.s.abs());
    if off(p) <= off(q) { [p, q] } else { [q, p] }
}

/// A point of a face with no edges but seams.
fn any_point(face: Face<'_>) -> Option<Point3> {
    let uv = face.uv_box()?;
    // off the middle, which may be a pole's or a seam's
    let at = uv.evaluate(0.37, 0.41);
    Some(face.surface().point(at))
}

/// A pair of points inside the area beside the strip `s` of `own`'s rim: a step from it into the
/// face, where the foot lies inside `other` as well.
fn inside(
    own: &mut Sheet<'_, '_>,
    other: &mut Sheet<'_, '_>,
    s: &Strip,
    far: f64,
    slack: f64,
    work: &mut Work<'_>,
) -> Result<Option<[Point3; 2]>, Halt> {
    let mut step = STEP_IN * far;
    for _ in 0..STEPS_IN {
        for k in TRIED {
            let t = s.from + k * (s.to - s.from);
            let j = s.curve.jet::<1>(t, Approach::Above);
            let [run] = j.d;
            let Some(n) = own.shape.foot(j.point).and_then(|f| f.n) else {
                continue;
            };
            let Some(way) = n.cross(run).normalized() else {
                continue;
            };
            for by in [step, -step] {
                let Some(p) = own.shape.foot(j.point + way.as_vec() * by) else {
                    continue;
                };
                let Some(q) = other.shape.foot(p.point) else {
                    continue;
                };
                let deep = 4.0 * slack;
                if own.ground.is_deep(p.point, deep, work)?
                    && other.ground.is_deep(q.point, deep, work)?
                {
                    return Ok(Some([p.point, q.point]));
                }
            }
        }
        step *= STEP_IN;
    }
    Ok(None)
}

/// Where an edge runs along the middle of the round face `other`: the circles on the face about the
/// edge's ends, the rims of the area, and a point of the area on the circle about its middle.
fn rounds(
    side: usize,
    rim: &Rim<'_>,
    other: &mut Sheet<'_, '_>,
    slack: f64,
    work: &mut Work<'_>,
    witness: &mut Option<[Point3; 2]>,
) -> Result<Vec<Strip>, Halt> {
    let mut out = Vec::new();
    let mid = 0.5 * (rim.from + rim.to);
    let ends = if rim.round {
        vec![mid]
    } else {
        vec![mid, rim.from, rim.to]
    };
    let whole = [0.0, core::f64::consts::TAU];
    for (i, t) in ends.into_iter().enumerate() {
        let j = rim.curve.jet::<1>(t, Approach::Above);
        let [run] = j.d;
        let Some(circle) = circle_about(j.point, run, other.shape.radius()) else {
            return Err(Halt::Fine);
        };
        let pieces = other.ground.stretches(&circle, whole, None, slack, work)?;
        if i == 0 {
            if let Some([from, to]) = pieces.first() {
                *witness = Some([j.point, circle.point(0.5 * (from + to))]);
            }
            continue;
        }
        out.extend(pieces.into_iter().map(|[from, to]| Strip {
            side,
            entity: other.entity,
            curve: circle.clone(),
            feet: None,
            from,
            to,
        }));
    }
    Ok(out)
}

/// The circle of radius `r` about `o`, square to `a`.
pub(super) fn circle_about(o: Point3, a: Vec3, r: f64) -> Option<Curve> {
    let a = a.normalized()?.as_vec();
    let frame = Frame::new(o, a, a.any_perp().as_vec())?;
    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    Some(Curve::Circle(c))
}

/// The foot of a point on a shape.
pub(super) struct ShapeFoot {
    /// The signed distance.
    pub(super) s: f64,
    /// The unit normal; `None` at a point as near to many points of the core.
    pub(super) n: Option<Vec3>,
    pub(super) point: Point3,
}

impl Shape {
    /// The foot of `p`; `None` where it has more than one, or where that of a cone is past its
    /// apex.
    pub(super) fn foot(&self, p: Point3) -> Option<ShapeFoot> {
        let near = self.near(p.to_vec().map(Ivl::from));
        let s = near.s.mid();
        if near.is_past() {
            return None;
        }
        match near.bend {
            Some(b) => {
                let n = self.squared_up(p, b.n.map(Ivl::mid));
                Some(ShapeFoot {
                    s,
                    n: Some(n),
                    point: p - n * s,
                })
            }
            // a point of a core with no radius is its own foot
            None if self.core().is_some()
                && !self.is_surface()
                && near.s.mag() <= SAME * (1.0 + p.max_dimension()) =>
            {
                Some(ShapeFoot {
                    s,
                    n: None,
                    point: p,
                })
            }
            None => None,
        }
    }

    /// The unit normal `n` at `p` with the part along the shape's axis it has by the form. Beside
    /// an axis and far along it the rounding of the direction away from it lies along it too, and
    /// the radius carries that to the foot.
    fn squared_up(&self, p: Point3, n: Vec3) -> Vec3 {
        let (a, up) = match *self {
            Self::Ball { .. } | Self::Plane { .. } => return n,
            Self::Rod { a, .. } => (a, 0.0),
            Self::Cone { a, sin, .. } => (a, -sin),
            Self::Ring { o, a, big, .. } => {
                let q = p - o;
                let h = q.dot(a);
                let out = (q - a * h).length() - big;
                (a, h / fmath::hypot(out, h))
            }
        };
        let away = n - a * (n.dot(a) / a.length_squared());
        let wide = (1.0 - up * up).max(0.0).sqrt();
        match away.normalized() {
            Some(e) => e.as_vec() * wide + a * up,
            None => n,
        }
    }
}

/// How near a point is on a core, as a share of the coordinates.
const SAME: f64 = 1024.0 * f64::EPSILON;

#[cfg(test)]
mod tests {
    use super::*;

    /// A point a hair beside the axis of a long cylinder has its foot at its own height, whichever
    /// way the axis leans: its rounding over the length is as great as that hair.
    #[test]
    fn a_foot_far_along_an_axis_is_at_the_height_of_its_point() {
        for (x, y) in [(0.0, 0.0), (0.3, -0.2), (-0.7, 0.45), (0.11, 0.93)] {
            let a = Vec3::new(x, y, 1.0) / (x * x + y * y + 1.0_f64).sqrt();
            let e = a.any_perp().as_vec();
            let o = Point3::new(3.0, -7.0, 11.0);
            let rod = Shape::Rod { o, a, r: 10.0 };
            for by in [1e-9, 1e-10, 3e-11] {
                let foot = rod.foot(o + a * 5000.0 + e * by).unwrap();
                let v = foot.point - o;
                let h = v.dot(a);
                assert!((h - 5000.0).abs() < 1e-9, "{x} {y} {by}: {h}");
                assert!(((v - a * h).length() - 10.0).abs() < 1e-9, "{x} {y} {by}");
            }
        }
    }
}
