// Written for solidcorex. Apache-2.0.
//! The faces a moved flat face went past and left where they are (row `PF8520`), for the
//! warning [`WarningKind::LeftStanding`].
//!
//! A flat face moved past a face beside it keeps its own footprint (rulings D108 and D129): a top
//! lowered past a shelf at the side leaves the shelf standing over it as a ledge, and a boss
//! raised past a taller one beside it leaves that one below. The body is right and nothing
//! was refused, so it is said.
//!
//! **Read once, at the operation's public entry** ([`move_faces`](crate::move_faces), and
//! `scx-offset`'s face offset and direct edits), off the body given, the faces moved and the
//! finished body, so it does not matter which route built it. A face is said where
//! - it faces as the moved face does, bounds the same piece of the body, and was not picked;
//! - its plane lies between where the moved face was and where it was asked to go, not within
//!   the resolution of either (level with it at the end, the two are one face);
//! - the finished body still has a part of it, on the plane it was on;
//! - that part ends at the moved face's footprint: one of its edges shares a stretch with the
//!   footprint's outline ([`along`]). A face farther off, not come near, is not said.
//!
//! So a face that goes along (the floor of a hole in the moved face) is not said, as it moved,
//! nor is one with nothing left of it, which is used up (`FaceUsedUp`).
//!
//! **The outline** is the moved face's own edges in the finished body, each carried along the wall
//! behind it: straight back for a wall square to the face, down the slope of a plane or a cone that
//! leans. The moved face may have come out at the far side and be gone, there or altogether, so
//! the edges it had in the body given are asked next, but for those at a wall that was picked as
//! well, which is somewhere else at the end.
//!
//! **Only what is shown is said.** Two edges share a stretch where they lie on one line, on one
//! circle, or on one stored net (cut down or reversed too), to the tolerance all along it by a
//! bound ([`Path::shared`]). Any other pair is passed over: an ellipse, a circle against a net,
//! two different nets of one shape. So a face may be left standing and not be named; one that
//! is named was. Nothing is refused for it.
use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Mm, Warning, WarningKind};
use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId, Use};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::math::UnitVec3;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::Surface;

use crate::Motion;

/// How far the normals of two parallel planes may part, a sine.
const PARALLEL: f64 = 64. * f64::EPSILON;

/// The surface of `face`, a net that is an analytic one read as that.
fn reading(face: Face<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Surface {
    let s = face.surface();
    if !matches!(s, Surface::Nurbs(_)) {
        return s.clone();
    }
    // Out of budget or stopped, the net stays a net: nothing is refused for a warning.
    match scx_boolean::analytic_reading(s, cx.doc.resolution(), budget, cx.stop) {
        Ok(Some(r)) => r.surface,
        _ => s.clone(),
    }
}

/// A flat face: a point of it, its normal out of the material and the piece of the body
/// behind it.
fn flat(face: Face<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Option<(Point3, Vec3, RegionId)> {
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region());
    if front.is_solid() == back.is_solid() {
        return None;
    }
    let Surface::Plane(p) = reading(face, budget, cx) else {
        return None;
    };
    let z = p.frame().z().as_vec();
    let (n, stock) = if back.is_solid() {
        (z, back)
    } else {
        (-z, front)
    };
    Some((p.frame().origin(), n, stock.id()))
}

/// A stretch of the footprint's outline: the edge, and the wall it is carried along.
struct Rim<'b> {
    edge: Edge<'b>,
    wall: Option<Surface>,
}

/// `p` carried by `rise` along `out`, down `wall`; straight back where there is none or it is square
/// to the face. `None` where the wall does not reach: a cone has one nappe, and ends at its apex.
fn carry(wall: Option<&Surface>, p: Point3, out: Vec3, rise: f64) -> Option<Point3> {
    match wall {
        Some(Surface::Plane(w)) => {
            let m = w.frame().z().as_vec();
            let slope = out - m * m.dot(out);
            let up = slope.dot(out);
            if up > PARALLEL {
                return Some(p + slope * (rise / up));
            }
        }
        Some(Surface::Cone(c)) if c.frame().z().as_vec().cross(out).length() <= PARALLEL => {
            // The radius is `r + k v` along the axis, which is the frame's z or, by the cone's
            // sense, its opposite. So a ring at another height is the same ring scaled about
            // the apex, whichever way the axis points.
            let axis = c.frame().z().as_vec() * c.sense().sign();
            let apex = c.frame().origin() - axis * (c.radius().mm() / c.slope());
            let high = (p - apex).dot(out);
            let share = (high + rise) / high;
            return (share.is_finite() && share > 0.).then(|| apex + (p - apex) * share);
        }
        _ => {}
    }
    Some(p + out * rise)
}

/// Where a picked face was asked to go ([`say_left_standing`]).
#[derive(Debug, Clone)]
pub enum Goes {
    /// So far along its normal out of the material.
    Out(f64),
    /// By a vector.
    By(Vec3),
    /// Onto a surface.
    Onto(Surface),
    /// Not told.
    Somewhere,
}

impl Goes {
    /// Where `by` takes `face`.
    #[must_use]
    pub fn of(face: Face<'_>, by: Motion) -> Self {
        match by {
            Motion::Offset(d) => Self::Out(d.mm()),
            Motion::Translate(v) => Self::By(v),
            _ => by
                .rigid()
                .and_then(|m| face.surface().transformed(&m).ok())
                .map_or(Self::Somewhere, |to| Self::Onto(to.0)),
        }
    }

    /// How far that takes a plane through `at` with the normal `out`, along it; `None` where
    /// the plane turns.
    pub(crate) fn travel(&self, at: Point3, out: Vec3) -> Option<f64> {
        let far = match self {
            Self::Out(d) => *d,
            Self::By(v) => v.dot(out),
            Self::Onto(Surface::Plane(p))
                if p.frame().z().as_vec().cross(out).length() <= PARALLEL =>
            {
                (p.frame().origin() - at).dot(out)
            }
            Self::Onto(_) | Self::Somewhere => return None,
        };
        far.is_finite().then_some(far)
    }

    /// Whether `face`, read off its surface alone, may be a flat one that goes further than `least` along its
    /// normal. A net is not read, and may.
    pub(crate) fn may_travel(&self, face: Face<'_>, least: f64) -> bool {
        match face.surface() {
            Surface::Plane(p) => self
                .travel(p.frame().origin(), p.frame().z().as_vec())
                .is_some_and(|d| d.abs() > least),
            Surface::Nurbs(_) => true,
            _ => false,
        }
    }
}

/// A moved face on its way.
struct Way<'b> {
    id: FaceId,
    at: Point3,
    out: Vec3,
    stock: RegionId,
    /// How far it was asked to go along `out`.
    travel: f64,
    outline: Vec<Rim<'b>>,
}

/// The outline of the footprint of the face `end` of `body` in `made`: its own edges there first,
/// then those it had.
fn outline<'b, K>(
    body: &'b Brep,
    end: Face<'b>,
    picks: &BTreeSet<FaceId>,
    made: &'b Done<K>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Vec<Rim<'b>> {
    let mut rims = Vec::new();
    let mut add = |of: &'b Brep, face: Face<'b>, skip: &BTreeSet<FaceId>| {
        for edge in face.uses().map(Use::edge) {
            let wall = edge.fins().map(|f| f.face).find(|&f| f != face.id());
            if wall.is_none_or(|w| skip.contains(&w)) {
                continue;
            }
            let wall = wall.and_then(|w| of.face(w));
            let wall = wall.map(|w| reading(w, budget, cx));
            rims.push(Rim { edge, wall });
        }
    };
    for f in made.changes.faces.kept(end.id()) {
        if let Some(f) = made.body.face(f) {
            add(&made.body, f, &BTreeSet::new());
        }
    }
    add(body, end, picks);
    rims
}

/// An edge's curve over its interval, of a kind that is compared with a bound.
#[derive(Debug)]
enum Path {
    /// From one end to the other, no point of the edge farther off than `off`.
    Line { ends: [Point3; 2], off: f64 },
    /// In the frame of the unit vectors `x`, `y` and `z`, `half` an angle to both sides of `mid`.
    Arc {
        centre: Point3,
        axes: [Vec3; 3],
        radius: f64,
        mid: f64,
        half: f64,
    },
    /// A net that is no straight line.
    Net(NurbsCurve<3>, Extent1d),
}

impl Path {
    /// `None` for a curve of another kind.
    fn of(edge: Edge<'_>, tol: f64) -> Option<Self> {
        match edge.shape() {
            EdgeShape::Curve { curve, interval } => Self::over(curve, *interval, tol),
            EdgeShape::Collapsed => None,
        }
    }

    fn over(curve: &Curve, over: Extent1d, tol: f64) -> Option<Self> {
        let ends = [over.min(), over.max()].map(|t| curve.point(t));
        match curve {
            Curve::Line(_) => Some(Self::Line { ends, off: 0. }),
            Curve::Circle(c) => {
                let f = c.frame();
                let [x, z] = [f.x(), f.z()].map(UnitVec3::as_vec);
                let axes = [x, z.cross(x), z];
                let centre = f.origin();
                Some(Self::Arc {
                    centre,
                    axes,
                    radius: c.radius().mm(),
                    mid: angle(curve.point(over.mid()) - centre, axes),
                    half: (0.5 * over.length()).min(PI),
                })
            }
            Curve::Nurbs(n) => Some(match curve.line_within(over, 0.25 * tol) {
                Some(_) => Self::Line {
                    ends,
                    off: 0.25 * tol,
                },
                None => Self::Net((**n).clone(), over),
            }),
            _ => None,
        }
    }

    /// Its height along `out`, where it lies in one plane square to that within `tol`.
    fn level(&self, out: Vec3, tol: f64) -> Option<f64> {
        let (at, flat) = match self {
            Self::Line { ends: [a, b], .. } => (*a, (*b - *a).dot(out).abs() <= tol),
            Self::Arc {
                centre,
                axes: [.., z],
                radius,
                ..
            } => (*centre, z.cross(out).length() * radius <= tol),
            Self::Net(n, _) => {
                let mut p = n.points().iter().map(|&[x, y, z]| Point3::new(x, y, z));
                let a = p.next()?;
                (a, p.all(|q| (q - a).dot(out).abs() <= tol))
            }
        };
        flat.then_some((at - Point3::ORIGIN).dot(out))
    }

    /// This carried by `rise` down `wall` ([`carry`]): shifted, or scaled about a cone's apex, so
    /// it stays of its kind.
    fn carried(self, wall: Option<&Surface>, out: Vec3, rise: f64) -> Option<Self> {
        let go = |p: Point3| carry(wall, p, out, rise);
        Some(match self {
            Self::Line { ends: [a, b], off } => {
                let ends = [go(a)?, go(b)?];
                let [was, is] = [b - a, ends[1] - ends[0]].map(Vec3::length);
                let off = off * (is / was).max(1.);
                Self::Line { ends, off }
            }
            Self::Arc {
                centre,
                axes,
                radius,
                mid,
                half,
            } => {
                let c = go(centre)?;
                Self::Arc {
                    centre: c,
                    axes,
                    radius: (go(centre + axes[0] * radius)? - c).length(),
                    mid,
                    half,
                }
            }
            Self::Net(n, over) => {
                let point =
                    |&[x, y, z]: &[f64; 3]| go(Point3::new(x, y, z)).map(|p| [p.x, p.y, p.z]);
                let points: Option<Vec<_>> = n.points().iter().map(point).collect();
                let weights = n.weights().map(<[f64]>::to_vec);
                let n = NurbsCurve::new(n.knot_vector().clone(), points?, weights).ok()?;
                Self::Net(n, over)
            }
        })
    }

    /// The middle of a stretch longer than `tol` that this and `other` have in common, to `tol`
    /// all along it. `None` where that is not shown: two paths that touch, cross or run close
    /// for a while on different curves have nothing in common, however many places of the one lie
    /// on the other.
    fn shared(&self, other: &Self, tol: f64) -> Option<Point3> {
        match (self, other) {
            (
                Self::Line { ends: [a, b], off },
                Self::Line {
                    ends: [c, d],
                    off: o,
                },
            ) => {
                let [way, back] = [*b - *a, *d - *c];
                let (long, short) = (way.length(), back.length());
                if !(long > tol && short > tol) {
                    return None;
                }
                let (way, back) = (way / long, back / short);
                let [s, t] = [c, d].map(|p| (*p - *a).dot(way));
                let (low, high) = (s.min(t).max(0.), s.max(t).min(long));
                // The distance to a line is convex along another, so the ends bound it.
                let gap = |s: f64| {
                    let v = *a + way * s - *c;
                    (v - back * v.dot(back)).length()
                };
                let near = gap(low).max(gap(high)) + off + o <= tol;
                (high - low > tol && near).then(|| *a + way * (0.5 * (low + high)))
            }
            (
                Self::Arc {
                    centre,
                    axes,
                    radius,
                    mid,
                    half,
                },
                Self::Arc {
                    centre: c,
                    axes: [x, y, z],
                    radius: r,
                    mid: m,
                    half: h,
                },
            ) => {
                // Points of one angle part by no more than the centres, the radii and the
                // planes do.
                let tilt = z.cross(axes[2]).length() * r;
                let gap = (*c - *centre).length() + (r - radius).abs() + tilt;
                if gap > tol {
                    return None;
                }
                // The other's middle in this frame, the turn from here to there either way round.
                let turn = angle(*x * cos(*m) + *y * sin(*m), *axes) - mid;
                let turn = turn - TAU * (turn / TAU).round();
                let stretch = |by: f64| ((-half).max(by - h), half.min(by + h));
                let [one, two] = [turn, turn - TAU.copysign(turn)].map(stretch);
                let (low, high) = if two.1 - two.0 > one.1 - one.0 {
                    two
                } else {
                    one
                };
                ((high - low) * radius > tol + gap).then(|| {
                    let at = mid + 0.5 * (low + high);
                    *centre + (axes[0] * cos(at) + axes[1] * sin(at)) * *radius
                })
            }
            (Self::Net(n, over), Self::Net(m, by)) => {
                let back = Extent1d::new(-by.max(), -by.min());
                same_run((n, *over), (m, *by), tol)
                    .or_else(|| same_run((n, *over), (&m.reversed(), back?), tol))
            }
            _ => None,
        }
    }
}

/// The angle of `v` in the frame `axes`.
fn angle(v: Vec3, [x, y, _]: [Vec3; 3]) -> f64 {
    atan2(v.dot(y), v.dot(x))
}

/// The middle of what two nets have in common where they are one curve on one parameter: cut down
/// to the parameters both have, they have the same knots and weights, and poles within `tol`,
/// which bounds how far the curves part.
fn same_run(
    (n, over): (&NurbsCurve<3>, Extent1d),
    (m, by): (&NurbsCurve<3>, Extent1d),
    tol: f64,
) -> Option<Point3> {
    let both = Extent1d::new(over.min().max(by.min()), over.max().min(by.max()))?;
    let (n, m) = (n.trimmed(both).ok()?, m.trimmed(both).ok()?);
    let positive = |w: &[f64]| w.iter().all(|&w| w > 0.);
    let same = n.knots() == m.knots()
        && n.weights() == m.weights()
        && n.weights().is_none_or(positive)
        && n.points().len() == m.points().len()
        && n.points().iter().zip(m.points()).all(|(p, q)| {
            let [x, y, z] = [0, 1, 2].map(|i| p.get(i).zip(q.get(i)).map_or(0., |(a, b)| a - b));
            Vec3::new(x, y, z).length() <= tol
        });
    let n = Curve::Nurbs(Arc::new(n));
    let [a, mid, b] = [both.min(), both.mid(), both.max()].map(|t| n.point(t));
    (same && (mid - a).length() + (b - mid).length() > 2. * tol).then_some(mid)
}

/// A point of a stretch that `edge` shares with `rim` carried down its wall to the height of
/// `edge`, `None` where none is shown ([`Path::shared`]).
fn along(
    edge: &Path,
    rim: Path,
    wall: Option<&Surface>,
    (out, tol): (Vec3, f64),
) -> Option<Point3> {
    let rise = edge.level(out, tol)? - rim.level(out, tol)?;
    edge.shared(&rim.carried(wall, out, rise)?, tol)
}

/// A picked face that went past a part still standing: the face the part is of, where the two
/// meet, and how far the part stands over it.
#[derive(Debug, Clone, Copy)]
struct Past {
    by: FaceId,
    passed: FaceId,
    at: Point3,
    above: f64,
}

/// The one word for a part: of the faces that went past it the one farthest off, and of those within
/// `zone` of the farthest the one with the least id, whichever was picked first. Ids are those of
/// the body given: the same shape built another way may name the other of two equal ones.
fn farthest(pasts: &[Past], zone: f64) -> Option<&Past> {
    let most = pasts.iter().map(|p| p.above.abs()).fold(0., f64::max);
    pasts
        .iter()
        .filter(|p| p.above.abs() >= most - zone)
        .min_by_key(|p| (p.by, p.passed))
}

/// Says on `made` each face of `body` that a flat face of `asks` went past and that still
/// stands ([`WarningKind::LeftStanding`]), for the public entry of an operation. What a step of
/// it said of its own body is taken off: this reads the whole.
#[must_use]
pub fn say_left_standing<K>(
    mut made: Done<K>,
    body: &Brep,
    asks: &[(FaceId, Goes)],
    cx: &mut Cx<'_>,
) -> Done<K> {
    let step = |w: &Warning| matches!(w.kind, WarningKind::LeftStanding { .. });
    made.report.warnings.retain(|w| !step(w));
    let zone = body.resolution().zone().mm();
    // Two edges, each within the zone of where it should be.
    let tol = 2. * zone;
    let picks: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    let mut budget = cx.budget();
    // perf: one pass over the body's faces for each picked face that moves by more than the
    // resolution, and the edges of the few that it passed.
    let mut ways: Vec<Way<'_>> = Vec::new();
    for (id, goes) in asks {
        if let Some(end) = body.face(*id)
            && let Some((at, out, stock)) = flat(end, &mut budget, cx)
            && let Some(travel) = goes.travel(at, out)
            && travel.abs() > 2. * zone
        {
            ways.push(Way {
                id: *id,
                at,
                out,
                stock,
                travel,
                outline: Vec::new(),
            });
        }
    }
    let mut passed: Vec<(usize, FaceId, f64)> = Vec::new();
    if !ways.is_empty() {
        for face in body.faces().filter(|f| !picks.contains(&f.id())) {
            let Some((q, n, stock)) = flat(face, &mut budget, cx) else {
                continue;
            };
            for (i, w) in ways.iter().enumerate() {
                let gone = (q - w.at).dot(w.out) * w.travel.signum();
                if stock == w.stock
                    && gone > zone
                    && gone < w.travel.abs() - zone
                    && n.dot(w.out) > 0.
                    && n.cross(w.out).length() <= PARALLEL
                {
                    passed.push((i, face.id(), (q - w.at).dot(w.out)));
                }
            }
        }
    }
    // The part that stands, the face it is of, the face that went past, and where.
    let mut said: BTreeMap<FaceId, Vec<Past>> = BTreeMap::new();
    let mut read = BTreeSet::new();
    for (i, face, height) in passed {
        let Some(end) = ways.get(i).and_then(|w| body.face(w.id)) else {
            continue;
        };
        if read.insert(i) {
            let rims = outline(body, end, &picks, &made, &mut budget, cx);
            if let Some(w) = ways.get_mut(i) {
                w.outline = rims;
            }
        }
        let Some(w) = ways.get(i) else { continue };
        let above = height - w.travel;
        for part in made.changes.faces.kept(face) {
            let Some(view) = made.body.face(part) else {
                continue;
            };
            let stays = flat(view, &mut budget, cx).is_some_and(|(q, n, _)| {
                n.dot(w.out) > 0.
                    && n.cross(w.out).length() <= PARALLEL
                    && ((q - w.at).dot(w.out) - height).abs() <= zone
            });
            if !stays {
                continue;
            }
            // Of a pair that is not known either way nothing is said.
            let edges = view.uses().map(Use::edge);
            let edges: Vec<Path> = edges.filter_map(|e| Path::of(e, tol)).collect();
            let place = w.outline.iter().find_map(|r| {
                edges.iter().find_map(|e| {
                    let rim = Path::of(r.edge, tol)?;
                    along(e, rim, r.wall.as_ref(), (w.out, tol))
                })
            });
            let Some(at) = place else { continue };
            let (passed, by) = (face, w.id);
            said.entry(part).or_default().push(Past {
                by,
                passed,
                at,
                above,
            });
        }
    }
    drop(ways);
    let used = budget.used();
    if used > 0 {
        cx.scratch.note_charged(used);
        made.report.work = made.report.work.saturating_add(used);
    }
    if !said.is_empty() {
        let new = said.into_iter().filter_map(|(part, pasts)| {
            let p = farthest(&pasts, zone)?;
            Some(Warning {
                entity: Entity::Face(part),
                kind: WarningKind::LeftStanding {
                    at: [p.at.x, p.at.y, p.at.z].map(Mm::new),
                    above: Mm::new(p.above),
                    passed: p.passed,
                    by: p.by,
                },
            })
        });
        made.report.warnings.extend(new);
        made.report.warnings.sort();
    }
    made
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Circle, Line};
    use scx_num::fmath::atan;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_surface::Cone;

    use super::*;

    const TOL: f64 = 2e-6;

    /// The least id within the zone of the farthest is named, in whatever order they come: a
    /// comparison one by one, each with the last, may stop at one that is not.
    #[test]
    fn of_faces_equally_far_off_the_least_is_named() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let size = [Length::from_mm(1.); 3];
        let block = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc)).unwrap();
        let mut ids: Vec<FaceId> = block.body.faces().map(Face::id).collect();
        ids.sort_unstable();
        let past = |i: usize, above: f64| Past {
            by: ids[i],
            passed: ids[5],
            at: Point3::ORIGIN,
            above,
        };
        // In steps of 0.8 of the zone: the first is not within it of the last.
        let zone = 1e-5;
        let mut three = [past(0, 1.), past(1, 1. + 0.8e-5), past(2, 1. + 1.6e-5)];
        for turn in 0..6 {
            three.rotate_left(1);
            if turn == 3 {
                three.reverse();
            }
            assert_eq!(farthest(&three, zone).unwrap().by, ids[1]);
        }
        assert_eq!(farthest(&three[..0], zone).map(|p| p.by), None);
    }

    fn at(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    type Edge = (Curve, Extent1d);

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The circle of radius 5 about the z axis, its seam at the angle `seam`.
    fn ring(seam: f64) -> Curve {
        let x = Vec3::new(cos(seam), sin(seam), 0.);
        let f = Frame::new(at(0., 0., 0.), Vec3::Z, x).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(5.), Sense::Forward).unwrap())
    }

    fn line(a: Point3, b: Point3) -> Edge {
        let way = b - a;
        let l = Line::new(a, way * (1. / way.length())).unwrap();
        (Curve::Line(l), over(0., way.length()))
    }

    fn net(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
        let p = points.len() - 1;
        let knots = [vec![0.; p + 1], vec![1.; p + 1]].concat();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
    }

    fn edge(n: NurbsCurve<3>) -> Edge {
        let over = n.domain();
        (Curve::Nurbs(Arc::new(n)), over)
    }

    /// What the two share, asked in both orders: both must find a stretch or neither.
    fn shared(a: &Edge, b: &Edge) -> Option<[Point3; 2]> {
        let ask = |a: &Edge, b: &Edge| {
            let [a, b] = [a, b].map(|(c, over)| Path::over(c, *over, TOL).unwrap());
            along(&a, b, None, (Vec3::Z, TOL))
        };
        let (one, two) = (ask(a, b), ask(b, a));
        assert_eq!(one.is_some(), two.is_some(), "{one:?} {two:?}");
        Some([one?, two?])
    }

    /// An arc from -30 to 30 degrees of a full circle is shared wherever the circle's seam is: in
    /// the arc, at its end or away from it. So is one given past the end of the period.
    #[test]
    fn an_arc_is_on_its_circle_wherever_the_seam_is() {
        let sixth = PI / 6.;
        let arcs = [
            (ring(-sixth), over(0., 2. * sixth)),
            (ring(0.), over(11. * sixth, 13. * sixth)),
        ];
        for arc in &arcs {
            for seam in [0., 0.2, sixth, PI / 2., PI, 4.] {
                let full = (ring(seam), over(0., TAU));
                for p in shared(arc, &full).unwrap() {
                    let far = (p - at(0., 0., 0.)).length();
                    assert!((far - 5.).abs() < 1e-9 && p.x > 4.3, "{seam}: {p:?}");
                }
            }
        }
        // Two long arcs that overlap at both their ends, and two that only meet end to end.
        let most = (ring(0.), over(0.5, 6.));
        assert!(shared(&most, &(ring(PI), over(0.5, 6.))).is_some());
        let [low, high] = [(0., 1.), (1., 2.)].map(|(a, b)| (ring(0.), over(a, b)));
        assert!(shared(&low, &high).is_none());
        // The same arc drawn the other way round, and a circle a little wider.
        let f = Frame::new(at(0., 0., 0.), -Vec3::Z, Vec3::X).unwrap();
        let round = |r: f64| Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let back = |r: f64| (Curve::Circle(round(r)), over(-1., 0.));
        let [p, q] = shared(&low, &back(5.)).unwrap();
        assert!((p - q).length() < 1e-9 && (p - low.0.point(0.5)).length() < 1e-9);
        assert!(shared(&low, &back(5. + 2. * TOL)).is_none());
    }

    /// Curves of different kinds that touch or cross share nothing, however close they stay: a
    /// line that starts on the circle and crosses it at its seam, a chord of an arc, a tangent at
    /// the seam and just beside it, where most of a short piece is within the tolerance.
    #[test]
    fn a_line_and_a_circle_share_nothing() {
        let full = (ring(0.), over(0., TAU));
        assert!(shared(&line(at(-5., 0., 0.), at(10., 0., 0.)), &full).is_none());
        let arc = (ring(0.), over(0., 1.));
        let [a, b] = [0., 1.].map(|t| arc.0.point(t));
        assert!(shared(&line(a, b), &arc).is_none());
        let tangent = line(at(5., 0., 0.), at(5., 10., 0.));
        for seam in [0., 0.00094, PI] {
            assert!(shared(&(ring(seam), over(0., TAU)), &tangent).is_none());
        }
    }

    /// A part of a line, an overlap, end to end, beside it, and one that crosses at a slant.
    #[test]
    fn lines_share_where_they_overlap() {
        let whole = line(at(0., 0., 0.), at(10., 0., 0.));
        let part = |a, b, y| shared(&line(at(a, y, 0.), at(b, y, 0.)), &whole);
        assert!(part(3., 4., 0.).is_some_and(|p| p.iter().all(|p| p.x > 3. && p.x < 4.)));
        assert!(part(8., 14., 0.).is_some_and(|p| p.iter().all(|p| p.x > 8. && p.x < 10.)));
        assert!(part(14., 8., 0.).is_some());
        assert!(part(10., 14., 0.).is_none());
        assert!(part(3., 4., 0.01).is_none());
        assert!(shared(&line(at(0., -1e-5, 0.), at(10., 1e-5, 0.)), &whole).is_none());
        // A straight net is a line.
        let bent = |y: f64| edge(net(vec![[2., 0., 0.], [3., y, 0.], [6., 0., 0.]]));
        assert!(shared(&bent(0.), &whole).is_some());
        assert!(shared(&bent(0.01), &whole).is_none());
    }

    /// A net is on itself, cut down and reversed too, and on no other curve: not on a line it
    /// crosses at five places spread evenly over it, nor on itself moved a little.
    #[test]
    fn a_net_shares_only_with_itself() {
        let y = [-0.945, 2.433, -3.689, 3.689, -2.433, 0.945];
        let wave = |up: f64| {
            let place = |(i, y): (u8, f64)| [2. * f64::from(i), y + up, 0.];
            net((0..).zip(y).map(place).collect())
        };
        let n = wave(0.);
        let flat = line(at(-1., 0., 0.), at(11., 0., 0.));
        for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
            assert!(edge(n.clone()).0.point(t).y.abs() < 1e-12);
        }
        assert!(shared(&edge(n.clone()), &flat).is_none());
        let part = |a, b| edge(n.trimmed(over(a, b)).unwrap());
        let whole = edge(n.clone());
        for other in [
            edge(n.clone()),
            edge(n.reversed()),
            part(0.2, 0.7),
            (whole.0.clone(), over(0.2, 0.7)),
            edge(n.reversed().trimmed(over(-0.7, -0.2)).unwrap()),
        ] {
            assert!(shared(&whole, &other).is_some());
        }
        assert!(shared(&part(0., 0.4), &part(0.3, 1.)).is_some());
        assert!(shared(&part(0., 0.4), &part(0.4, 1.)).is_none());
        assert!(shared(&whole, &edge(wave(0.01))).is_none());
    }

    /// A ring carried down a cone that is 6 wide at 20 and narrows by 1 in 5, the axis up or
    /// down, by the frame or by the cone's sense: 5 wide at 25, 7 at 15, and nowhere from the
    /// apex at 50 on. The four are one cone, by its own points too.
    #[test]
    fn a_cone_carries_up_to_its_apex() {
        let lean = atan(0.2);
        for (axis, angle, sense) in [
            (Vec3::Z, -lean, Sense::Forward),
            (-Vec3::Z, lean, Sense::Forward),
            (Vec3::Z, lean, Sense::Reversed),
            (-Vec3::Z, -lean, Sense::Reversed),
        ] {
            let f = Frame::new(at(0., 0., 20.), axis, Vec3::X).unwrap();
            let cone = Cone::new(f, Length::from_mm(6.), angle, sense).unwrap();
            for v in [-5., 5.] {
                let p = cone.point(Point2::new(0.1, v));
                let r = (p.x * p.x + p.y * p.y).sqrt();
                assert!((r - (6. - 0.2 * (p.z - 20.))).abs() < 1e-9, "{p:?}");
            }
            let wall = Surface::Cone(cone);
            let from = at(3.6, 4.8, 20.);
            for (rise, r) in [(5., 5.), (-5., 7.), (29., 0.2)] {
                let p = carry(Some(&wall), from, Vec3::Z, rise).unwrap();
                let want = at(0.6 * r, 0.8 * r, 20. + rise);
                assert!((p - want).length() < 1e-9, "{rise}: {p:?}");
            }
            for rise in [30. + 1e-9, 31., 60.] {
                assert_eq!(carry(Some(&wall), from, Vec3::Z, rise), None, "{rise}");
            }
        }
    }
}
