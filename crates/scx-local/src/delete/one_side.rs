// Written for solidcorex. Apache-2.0.
//! Whether a face that ends on a new flat stays on one side of it and meets it only there.
//!
//! The height over the flat's plane is read on the face's parameters. Where the face is nearer to the
//! plane than the resolution, or past it, the height must climb toward the plane with no place where
//! it stands still: then its greatest value is on the face's boundary. The other edges must climb in
//! the same way to a corner of the flat or stay the resolution away. So every such place climbs on to
//! the rim, nothing passes the plane, and it is touched at the rim alone. A ring that goes over its
//! top and comes down to the plane from the far side has a place where the height stands still, and
//! is not shown.
//!
//! Everything is read by enclosures, a surface's in a frame along the flat, where the height is one
//! coordinate and does not change along a rim round that axis. A face that touches the flat along its
//! rim, as a round that ends at its top does, stands still on the rim itself. There a strip no wider
//! than [`STRIP`] of the resolution is not asked, as no number tells a top on the rim from one a
//! rounding away.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, UseGeom, UvSide, VertexId};
use scx_curve::{CurveError, enclosure_units};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, UvMap};

use super::{Curve, Held, Work, interrupted};
use crate::error::LocalError;

/// The width along the rim that is not asked, as a share of the resolution.
const STRIP: f64 = 1.0 / 1024.0;

/// The most parts a face or an edge is read in; past it nothing is shown.
const PARTS: usize = 1024;

/// A flat seen from the side a face beside it lies on.
pub(super) struct OneSide<'a> {
    pub flat: Face<'a>,
    /// The flat's unit normal, away from the side the face is on.
    pub up: Vec3,
    /// A frame whose z is `up` or its opposite.
    pub held: Held,
    /// What counts as apart from the flat, in millimetres.
    pub need: f64,
}

/// The flat's own edges and corners, and the height of its plane along `up`.
struct Rim {
    edges: BTreeSet<EdgeId>,
    corners: BTreeSet<VertexId>,
    /// In the world's coordinates, where the edges are read.
    at: f64,
}

/// A face's surface in the frame of the flat.
struct Turned {
    surface: Surface,
    /// What takes a parameter of the face to it, the first one first.
    maps: [UvMap; 2],
    /// The way up in the frame.
    up: Vec3,
}

/// A part of a face's parameters with the height and its two slopes over it.
struct Part {
    over: Extent2d,
    height: Ivl,
    slopes: [Ivl; 2],
}

impl Part {
    /// How wide the two slopes are, which the signs asked for are read from.
    fn unsure(&self) -> f64 {
        self.slopes.iter().map(|d| d.hi - d.lo).sum()
    }
}

/// The ways along the parameters a height climbs: up and down `u`, up and down `v`.
type Ways = [bool; 4];

impl OneSide<'_> {
    /// Whether `f` is shown to stay below the flat and to meet it at the flat's own edges and corners
    /// only (module docs).
    pub(super) fn holds(&self, f: Face<'_>, work: &mut Work<'_, '_>) -> Result<bool, LocalError> {
        let Surface::Plane(p) = self.flat.surface() else {
            return Ok(false);
        };
        let mut rim = Rim {
            edges: BTreeSet::new(),
            corners: BTreeSet::new(),
            at: p.frame().origin().to_vec().dot(self.up),
        };
        for u in self.flat.uses() {
            interrupted::pay(work)?;
            rim.edges.insert(u.edge().id());
            rim.corners.insert(u.start().id());
            rim.corners.insert(u.end().id());
        }
        for u in f.uses() {
            interrupted::pay(work)?;
            let e = u.edge();
            if !rim.edges.contains(&e.id()) && !self.edge_climbs(e, &rim, work)? {
                return Ok(false);
            }
        }
        self.face_climbs(f, &rim, work)
    }

    /// Whether `e` keeps away from the flat, or climbs to a corner of it wherever it does not.
    fn edge_climbs(
        &self,
        e: Edge<'_>,
        rim: &Rim,
        work: &mut Work<'_, '_>,
    ) -> Result<bool, LocalError> {
        let low = rim.at - self.need - e.accuracy().map_or(0.0, |a| a.acc.length().mm());
        let ends = [e.start(), e.end()].map(|v| {
            let far = v.point().to_vec().dot(self.up) < low;
            (rim.corners.contains(&v.id()), far)
        });
        if ends.iter().any(|&(corner, far)| !corner && !far) {
            return Ok(false);
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(ends.iter().all(|&(_, far)| far));
        };
        let [starts, stops] = ends.map(|(corner, _)| corner);
        let (lo, hi) = (interval.min(), interval.max());
        let held = match curve {
            Curve::Nurbs(n) => n.points().len() as u64,
            _ => 0,
        };
        let up = self.up.map(Ivl::from);
        // where the last part read that climbs forward ended
        let mut climbing = None;
        let mut todo = vec![(lo, hi)];
        for _ in 0..PARTS {
            // the parts come in order, from the start on
            let Some((a, b)) = todo.pop() else {
                return Ok(true);
            };
            pay(work, held + enclosure_units(curve))?;
            let jet = curve.enclose_derivs_over::<1>(Ivl::new(a, b));
            let [d] = jet.d;
            if jet.point.to_vec().dot(up).hi < low {
                continue;
            }
            let slope = d.dot(up);
            if slope.lo > 0.0 {
                climbing = Some(b);
                continue;
            }
            if slope.hi < 0.0 {
                if climbing == Some(a) {
                    return Ok(false);
                }
                continue;
            }
            let at_corner = (a <= lo && starts) || (b >= hi && stops);
            if at_corner && d.norm().hi * (b - a) <= strip(work) {
                continue;
            }
            let mid = a.midpoint(b);
            if !(a < mid && mid < b) {
                return Ok(false);
            }
            todo.extend([(mid, b), (a, mid)]);
        }
        Ok(false)
    }

    /// Whether the height climbs on all of `f` that is not away from the flat, the strip at the rim
    /// left out.
    fn face_climbs(
        &self,
        f: Face<'_>,
        rim: &Rim,
        work: &mut Work<'_, '_>,
    ) -> Result<bool, LocalError> {
        f.read_region_within(work.budget, work.stop)?;
        // the whole box reads the uses' stored numbers once more
        interrupted::pay_face(work, f)?;
        let Some(whole) = f.uv_whole().and_then(|uv| one_turn(f.surface(), uv)) else {
            return Ok(false);
        };
        let Surface::Plane(plane) = self.flat.surface() else {
            return Ok(false);
        };
        // a smooth surface climbs on from any place that is not still; a net may have a crease, so
        // all of it must climb one way
        let smooth = !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_));
        let mut ways: Ways = [true; 4];
        let sides = rim_sides(f, rim, whole, work)?;
        let Some((surface, first, then)) = self.held.turned(f.surface()) else {
            return Ok(false);
        };
        let z = self.held.vec(self.up).z;
        let s = &Turned {
            surface,
            maps: [first, then],
            up: Vec3::new(0.0, 0.0, z.signum()),
        };
        let low = self.held.point(plane.frame().origin()).z * z.signum() - self.need;
        let Some(first) = s.part(whole, work)? else {
            return Ok(false);
        };
        let mut todo = vec![first];
        for _ in 0..PARTS {
            let Some(part) = todo.pop() else {
                return Ok(true);
            };
            if part.height.hi < low {
                continue;
            }
            let [du, dv] = part.slopes;
            let here = [du.lo > 0.0, du.hi < 0.0, dv.lo > 0.0, dv.hi < 0.0];
            if here.contains(&true) {
                if smooth {
                    continue;
                }
                let both: Ways = core::array::from_fn(|i| {
                    ways.get(i) == Some(&true) && here.get(i) == Some(&true)
                });
                if both.contains(&true) {
                    ways = both;
                    continue;
                }
            }
            if s.in_strip(part.over, whole, &sides, work)? {
                continue;
            }
            let side = f.side_of_cell_by(part.over, |units| pay(work, units))?;
            if side == Some(UvSide::Outside) {
                continue;
            }
            // cut the way that tells more of the slopes: on a ring round the rim the height and its
            // slopes do not change along the rim
            let mut best: Option<(f64, [Part; 2])> = None;
            for axis in [ParamAxis::U, ParamAxis::V] {
                let Some([a, b]) = halves(part.over, axis) else {
                    continue;
                };
                let (Some(a), Some(b)) = (s.part(a, work)?, s.part(b, work)?) else {
                    return Ok(false);
                };
                let wide = a.unsure().max(b.unsure());
                if best.as_ref().is_none_or(|(w, _)| wide < *w) {
                    best = Some((wide, [a, b]));
                }
            }
            let Some((_, both)) = best else {
                return Ok(false);
            };
            todo.extend(both);
        }
        Ok(false)
    }
}

impl Turned {
    /// `over` on the surface here, which a turn may move by a rounding or scale.
    fn here(&self, over: Extent2d) -> Option<Extent2d> {
        let (lo, hi) = (over.min(), over.max());
        let corners = [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)];
        let [first, then] = self.maps;
        Extent2d::hull(corners.map(|p| then.apply(first.apply(p))))
    }

    /// The height and its slopes over `over`; `None` where they are not enclosed.
    fn part(&self, over: Extent2d, work: &mut Work<'_, '_>) -> Result<Option<Part>, LocalError> {
        let Some(at) = self.here(over) else {
            return Ok(None);
        };
        pay(work, self.surface.partials_units(at))?;
        if let Some(a) = self.surface.along(self.up, at) {
            return Ok(Some(Part {
                over,
                height: a.range,
                slopes: [a.du, a.dv],
            }));
        }
        // a surface told by its definition has its box and its partials apart
        pay(work, self.surface.partials_units(at))?;
        pay(work, self.surface.box_work(at) as u64)?;
        let (Some(b), Some((su, sv))) = (self.surface.box_over(at), self.surface.partials_over(at))
        else {
            return Ok(None);
        };
        let up = Ivl::from(self.up.z);
        Ok(Some(Part {
            over,
            height: Ivl::new(b.min().z, b.max().z) * up,
            slopes: [su.z * up, sv.z * up],
        }))
    }

    /// Whether every place of the surface over `part` is within the strip of one of the `sides` of `whole`,
    /// along the surface.
    fn in_strip(
        &self,
        part: Extent2d,
        whole: Extent2d,
        sides: &[Side],
        work: &mut Work<'_, '_>,
    ) -> Result<bool, LocalError> {
        for side in sides {
            let ((lo, hi), (least, most)) = (along(part, side.axis), along(whole, side.axis));
            let far = if side.top { most - lo } else { hi - least };
            let touches = if side.top { hi >= most } else { lo <= least };
            if !touches {
                continue;
            }
            let Some(at) = self.here(part) else {
                continue;
            };
            pay(work, self.surface.partials_units(at))?;
            let Some((su, sv)) = self.surface.partials_over(at) else {
                continue;
            };
            let speed = match side.axis {
                ParamAxis::U => su,
                ParamAxis::V => sv,
            };
            if speed.norm().hi * (far + side.off) <= strip(work) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// How far along the surface from the rim nothing is asked, in millimetres.
fn strip(work: &Work<'_, '_>) -> f64 {
    work.res.zone().mm() * STRIP
}

/// A side of a face's parameter box that the flat's rim runs along from end to end.
struct Side {
    axis: ParamAxis,
    /// Whether it is the upper end of `axis`.
    top: bool,
    /// How far the rim strays from it, in parameters.
    off: f64,
}

/// The sides of `whole`, the parameter box of `f`, that the edges of `rim` run along. Uses of a face
/// overlap nowhere, so those along a side cover it where their lengths add up to its own.
fn rim_sides(
    f: Face<'_>,
    rim: &Rim,
    whole: Extent2d,
    work: &mut Work<'_, '_>,
) -> Result<Vec<Side>, LocalError> {
    let mut images = Vec::new();
    for u in f.uses() {
        interrupted::pay(work)?;
        if rim.edges.contains(&u.edge().id()) {
            // the region read before has paid for the use's points
            if let UseGeom::Pcurve { curve, interval } = u.geom() {
                images.push(curve.enclose_over(interval.min(), interval.max()));
            }
        }
    }
    let mut sides = Vec::new();
    for (axis, other) in [(ParamAxis::U, ParamAxis::V), (ParamAxis::V, ParamAxis::U)] {
        let ((least, most), (from, to)) = (along(whole, axis), along(whole, other));
        for top in [false, true] {
            let (mut off, mut covered) = (0.0_f64, 0.0);
            for p in &images {
                interrupted::pay(work)?;
                let (x, y) = match axis {
                    ParamAxis::U => (p.x, p.y),
                    ParamAxis::V => (p.y, p.x),
                };
                let strays = if top { most - x.lo } else { x.hi - least };
                // a use across the side is no part of it
                if strays <= 1e-6 * (most - least) {
                    off = off.max(strays);
                    covered += y.hi - y.lo;
                }
            }
            if covered >= (to - from) * (1.0 - 1e-9) {
                sides.push(Side { axis, top, off });
            }
        }
    }
    Ok(sides)
}

/// `uv` with a side that holds a turn of `s` or more as the one turn `s` tells it by: the same places, and
/// no part of it a rounding past the cut.
fn one_turn(s: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let domain = s.domain();
    let side = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Periodic { period, base, .. } if hi - lo >= period => (base, base + period),
        _ => (lo, hi),
    };
    let (u0, u1) = side(domain.u, uv.x_min(), uv.x_max());
    let (v0, v1) = side(domain.v, uv.y_min(), uv.y_max());
    Extent2d::from_bounds(u0, v0, u1, v1)
}

fn along(b: Extent2d, axis: ParamAxis) -> (f64, f64) {
    match axis {
        ParamAxis::U => (b.x_min(), b.x_max()),
        ParamAxis::V => (b.y_min(), b.y_max()),
    }
}

/// `b` cut in the middle of `axis`; `None` where no number lies between its ends.
fn halves(b: Extent2d, axis: ParamAxis) -> Option<[Extent2d; 2]> {
    let (lo, hi) = along(b, axis);
    let mid = lo.midpoint(hi);
    if !(lo < mid && mid < hi) {
        return None;
    }
    let of = |lo, hi| match axis {
        ParamAxis::U => Extent2d::from_bounds(lo, b.y_min(), hi, b.y_max()),
        ParamAxis::V => Extent2d::from_bounds(b.x_min(), lo, b.x_max(), hi),
    };
    Some([of(lo, mid)?, of(mid, hi)?])
}

/// `units` of work, the stop read first.
fn pay(work: &mut Work<'_, '_>, units: u64) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget.charge(units).map_err(CurveError::Exhausted)?;
    Ok(())
}
