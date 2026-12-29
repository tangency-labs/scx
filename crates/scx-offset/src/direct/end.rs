// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{
    Entity, FaceSide, Origin, Origins, PartError,
    op::{Removed, Report, Warning, WarningKind},
};
use std::collections::BTreeSet;

pub(super) mod corner;
pub(super) mod flat;
mod reopen;
mod resize;
mod station;
pub(super) use resize::resize;
pub(super) mod taper;

struct Plan {
    lift: scx_num::vector3d::Vec3,
    behind: bool,
    base: FaceId,
    toward_lid: scx_num::vector3d::Vec3,
    minimum: f64,
    cos: f64,
}

fn plan(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
    reach: f64,
) -> Option<Plan> {
    let f = b.face(id)?;
    let (Surface::Plane(old), Surface::Plane(new)) = (f.surface(), target) else {
        return None;
    };
    let side = match (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let n = old.frame().z().as_vec() * side;
    let m = new.frame().z().as_vec() * side;
    if b.lumps().take(2).count() != 1 {
        return None;
    }
    let adjacent = |g: scx_brep::Face<'_>| {
        g.uses()
            .flat_map(|u| u.edge().fins())
            .filter(|u| u.face != g.id())
            .map(|u| u.face)
            .collect::<BTreeSet<_>>()
    };
    let walls = adjacent(f);
    // The moving lid may have been tilted in an earlier edit. Read
    // the extrusion direction from the fixed end and certify every
    // ruling. No intermediate shelf or other shell may be swallowed.
    let base = b
        .faces()
        .find(|g| g.id() != id && !walls.contains(&g.id()))?;
    if adjacent(base) != walls || walls.len() + 2 != b.faces().len() {
        return None;
    }
    let Surface::Plane(bottom) = base.surface() else {
        return None;
    };
    let dir = bottom.frame().z().as_vec()
        * if base.shell(FaceSide::Front).region().is_solid() {
            1.
        } else {
            -1.
        };
    let lower = if let Some((other_id, Surface::Plane(lower))) = other {
        if *other_id != base.id()
            || n.cross(dir).length() > 64. * f64::EPSILON
            || lower.frame().z().as_vec().dot(bottom.frame().z().as_vec()) <= f64::EPSILON.sqrt()
        {
            return None;
        }
        lower
    } else {
        bottom
    };
    let axis = lower.frame().z().as_vec();
    let (before, cos) = (n.dot(dir), m.dot(dir));
    if before <= f64::EPSILON.sqrt() || cos <= f64::EPSILON.sqrt() {
        return None;
    }
    let eps = 64. * f64::EPSILON;
    for id in walls {
        match b.face(id)?.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().dot(dir).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(dir).length() <= eps => {}
            _ => return None,
        }
    }
    let p = old.frame().origin();
    let mut h = 0_f64;
    // Projection to the old plane followed by the signed distance
    // along a ruling is affine. Its maximum over the box is at a corner.
    let mut lift = 0_f64;
    let mut minimum = f64::INFINITY;
    for x in b.bounding_box()?.corners() {
        let y = x - dir * ((x - p).dot(n) / before);
        let height = (x - bottom.frame().origin()).dot(dir);
        h = h.max(height);
        let low = (lower.frame().origin() - x).dot(axis) / axis.dot(dir);
        minimum = minimum.min((new.frame().origin() - x).dot(m) / cos - low);
        lift = lift.max((lower.frame().origin() - y).dot(axis) / axis.dot(dir));
        lift = lift.max((new.frame().origin() - y).dot(m) / cos);
    }
    // The target height above the fixed end is affine along the
    // projected stock box. Ordinary edits clear of the base stay local.
    // Reserve room for a roll's centre when there is a carried radius.
    if minimum > b.resolution().zone().mm() + reach / cos || m.cross(axis).length() <= eps {
        return None;
    }
    let step = lift + h;
    if !step.is_finite() || step * eps > b.resolution().zone().mm() {
        return None;
    }
    Some(Plan {
        lift: dir * step,
        behind: side > 0.,
        base: base.id(),
        toward_lid: dir,
        minimum,
        cos,
    })
}

/// Order the constructions from the original rails alone. The reblend
/// and section still have to meet their own geometric checks.
fn reaches_base(
    body: &Brep,
    face: scx_brep::Face<'_>,
    fixed: scx_brep::Face<'_>,
    plane: scx_surface::Plane,
    toward_lid: scx_num::vector3d::Vec3,
) -> bool {
    // A round on a square-ended prism has its centre line
    // directly under the old top rail. Read the rail's extent
    // projected onto the base against the target plane.
    let Surface::Plane(lower) = fixed.surface() else {
        return false;
    };
    let Surface::Plane(old) = face.surface() else {
        return false;
    };
    let eps = 64. * f64::EPSILON;
    let normal = plane.frame().z().as_vec();
    let outward = normal * normal.dot(toward_lid).signum();
    let height = (old.frame().origin() - lower.frame().origin()).dot(toward_lid);
    let raised = plane.frame().origin() + toward_lid * height;
    // perf: when a centre crosses the base before its rail can
    // run out, avoid rolling once on the cropped rail and again
    // on full stock. A partly cropped round returning on itself
    // well beyond the ball's reach can still use the local edit.
    old.frame().z().as_vec().cross(toward_lid).length() <= eps
        && face.uses().any(|u| {
            let edge = u.edge();
            let Some(other) = edge
                .fins()
                .find(|f| f.face != face.id())
                .and_then(|f| body.face(f.face))
            else {
                return false;
            };
            let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                return false;
            };
            let radius = match other.surface() {
                Surface::Cylinder(c) if c.frame().z().as_vec().dot(toward_lid).abs() <= eps => {
                    c.radius().mm()
                }
                Surface::Torus(t) if t.frame().z().as_vec().cross(toward_lid).length() <= eps => {
                    t.minor().mm()
                }
                _ => return false,
            };
            scx_curve::circle_gap::distance_range(curve, *interval, raised, -outward)
                .is_some_and(|(lo, hi)| hi <= radius || lo.abs() <= radius)
        })
}

/// A whole round proven outside the section. The sharp wall itself
/// must disappear in the cut too, as checked by its history below.
struct Outside {
    plane: scx_num::vector3d::Point3,
    normal: scx_num::vector3d::Vec3,
    base: FaceId,
    lid: FaceId,
    zone: f64,
}

impl Outside {
    /// At a junction tangent along the ruling, the centre stays
    /// on the same radial half-plane for every lid inclination.
    /// On a cylindrical bore its projection therefore runs on the
    /// base arc enlarged by the radius. If that projected path lies
    /// strictly beyond the cut, the whole ball is below the base:
    /// its centre lies another radius under the target (measured
    /// normally), hence at least a radius lower along a ruling.
    fn bore(
        &self,
        stock: &Brep,
        wall: scx_brep::Face<'_>,
        roll: &scx_surface::Torus,
        radii: &std::collections::BTreeMap<FaceId, scx_num::units::Length>,
    ) -> bool {
        let Surface::Cylinder(c) = wall.surface() else {
            return false;
        };
        let r = c.radius().mm();
        let Some(radius) = radii.get(&wall.id()) else {
            return false;
        };
        let reach = r + radius.mm();
        if (reach - roll.major().mm()).abs() > self.zone {
            return false;
        }
        let mut found = false;
        for u in wall.uses() {
            let edge = u.edge();
            let Some(neighbour) = edge.fins().find(|f| f.face != wall.id()) else {
                continue;
            };
            if neighbour.face == self.lid {
                continue;
            }
            if neighbour.face == self.base {
                let scx_brep::EdgeShape::Curve {
                    curve: curve @ scx_curve::Curve::Circle(arc),
                    interval,
                } = edge.shape()
                else {
                    return false;
                };
                let Some((lo, _)) = scx_curve::circle_gap::distance_range(
                    curve,
                    *interval,
                    self.plane,
                    self.normal,
                ) else {
                    return false;
                };
                let d = (arc.frame().origin() - self.plane).dot(self.normal);
                if !(lo > self.zone && d + (lo - d) * (reach / r) > self.zone * (1. + reach / r)) {
                    return false;
                }
                found = true;
            } else {
                let Some((p, n)) = stock
                    .face(neighbour.face)
                    .and_then(scx_brep::Face::outward_flat)
                else {
                    return false;
                };
                let Some(other) = radii.get(&neighbour.face) else {
                    return false;
                };
                if (other.mm() - radius.mm()).abs() > self.zone
                    || !matches!(
                        edge.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Line(_),
                            ..
                        }
                    )
                    || ((c.frame().origin() - p).dot(n) - r).abs() > self.zone
                    || [edge.start(), edge.end()].iter().any(|v| {
                        let d = v.point() - c.frame().origin() + n * r;
                        d.cross(c.frame().z().as_vec()).length() > self.zone
                    })
                {
                    return false;
                }
            }
        }
        found
    }

    /// Two tangent bores of the same carried size bound the straight
    /// centre path at their rulings. For a contact already beyond
    /// the cut, the centre moves farther out (k > 0) and at least
    /// a radius below the floor. A mitre or another continuation
    /// has no such bound and must use the whole projected stock.
    fn between_bores(
        stock: &Brep,
        wall: scx_brep::Face<'_>,
        radii: &std::collections::BTreeMap<FaceId, scx_num::units::Length>,
        zone: f64,
    ) -> bool {
        let (Some((p, n)), Some(size)) = (wall.outward_flat(), radii.get(&wall.id())) else {
            return false;
        };
        let mut sides = 0;
        if wall.loops().count() != 1 || wall.uses().count() != 4 {
            return false;
        }
        for u in wall.uses() {
            let edge = u.edge();
            if !matches!(
                edge.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(_),
                    ..
                }
            ) {
                return false;
            }
            let Some(other) = edge
                .fins()
                .find(|f| f.face != wall.id())
                .and_then(|f| stock.face(f.face))
            else {
                return false;
            };
            if let Surface::Cylinder(c) = other.surface() {
                let axis = c.frame().z().as_vec();
                let radius = c.radius().mm();
                if radii.get(&other.id()) != Some(size)
                    || ((c.frame().origin() - p).dot(n) - radius).abs() > zone
                    || [edge.start(), edge.end()].iter().any(|v| {
                        (v.point() - c.frame().origin() + n * radius)
                            .cross(axis)
                            .length()
                            > zone
                    })
                {
                    return false;
                }
                sides += 1;
            }
        }
        sides == 2
    }

    /// The roll is in the material half-space (x - p) . w <= 0.
    /// Adding any nonnegative multiple of that expression gives
    /// a lower bound on signed distance to the target. Choose the
    /// multiplier cancelling the wall-normal component. The bound
    /// is affine over the projected stock box. Along a ruling the
    /// target distance can only increase.
    fn flat(
        &self,
        fixed: scx_brep::Face<'_>,
        toward_lid: scx_num::vector3d::Vec3,
        bounds: scx_num::extent3d::Extent3d,
        wall: scx_brep::Face<'_>,
        roll: &scx_surface::Cylinder,
        short: impl FnOnce() -> bool,
    ) -> bool {
        use scx_num::interval::Ivl;
        let (Some((p, w)), Some((origin, _))) = (wall.outward_flat(), fixed.outward_flat()) else {
            return false;
        };
        let k = -self.normal.dot(w);
        if k <= 0. || (roll.frame().origin() - p).dot(w) >= -self.zone {
            return false;
        }
        let dir = toward_lid.map(Ivl::from);
        let at = self.plane.map(Ivl::from);
        let from = origin.map(Ivl::from);
        let a = w.map(Ivl::from);
        let v = self.normal.map(Ivl::from);
        let weight = Ivl::from(k);
        let side = p.map(Ivl::from);
        let beyond = |corner: scx_num::vector3d::Point3| {
            let q = corner.map(Ivl::from);
            let foot = q - dir * ((q - from).dot(dir) / dir.norm_squared());
            let d = (foot - at).dot(v) + (foot - side).dot(a) * weight;
            d.is_finite() && d.lo > (1. + k) * self.zone
        };
        bounds.corners().into_iter().all(beyond)
            || (short()
                && wall
                    .uses()
                    .all(|u| beyond(u.edge().start().point()) && beyond(u.edge().end().point())))
    }
}

/// Replace the hidden end of a bore arc by the two tangents meeting
/// over it. Used only on auxiliary stock. The roll keeps its radius;
/// its locus on the untouched arc and the surviving flat is unchanged.
struct Tangent {
    lid: FaceId,
    support: FaceId,
    flat: FaceId,
    frame: scx_num::frame::Frame,
    region: scx_planar::Region,
}

impl Outside {
    fn tangent(
        &self,
        stock: &Brep,
        wall: scx_brep::Face<'_>,
        roll: &scx_surface::Torus,
        radii: &std::collections::BTreeMap<FaceId, scx_num::units::Length>,
    ) -> Option<Tangent> {
        use scx_num::frame::Frame;
        use scx_num::vector2d::Point2;
        use scx_planar::{Region, Segment};
        let Surface::Cylinder(c) = wall.surface() else {
            return None;
        };
        let r = c.radius().mm();
        let b = radii.get(&wall.id())?.mm();
        // An internal roll runs on the cylinder of radius r + b.
        // On the inclined plane the centre follows an ellipse whose
        // smallest curvature radius is (r + b) cos(inclination).
        // A regular roll needs no change of working stock.
        if (r + b - roll.major().mm()).abs() > self.zone
            || (r + b) * c.frame().z().as_vec().dot(self.normal).abs() >= b
        {
            return None;
        }
        let mut rim = wall
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| e.fins().any(|f| f.face == self.base));
        let arc = rim.next()?;
        if rim.next().is_some() {
            return None;
        }
        let scx_brep::EdgeShape::Curve {
            curve: curve @ scx_curve::Curve::Circle(a),
            interval,
        } = arc.shape()
        else {
            return None;
        };
        let o = a.frame().origin();
        let axis = c.frame().z().as_vec();
        let g = (self.normal - axis * self.normal.dot(axis))
            .normalized()?
            .as_vec();
        if (a.radius().mm() - r).abs() > self.zone
            || (o - c.frame().origin()).cross(axis).length() > self.zone
            || a.frame().z().as_vec().cross(axis).length() > 64. * f64::EPSILON
            || interval.length() > core::f64::consts::PI + 64. * f64::EPSILON
        {
            return None;
        }
        for u in wall.uses() {
            let e = u.edge();
            let Some(flat) = e.fins().find(|f| f.face != wall.id()).map(|f| f.face) else {
                continue;
            };
            if flat == self.lid || flat == self.base {
                continue;
            }
            let (p, n) = stock.face(flat)?.outward_flat()?;
            if (radii.get(&flat)?.mm() - b).abs() > self.zone
                || ((o - p).dot(n) - r).abs() > self.zone
                || !matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            {
                return None;
            }
            let i = -n;
            let at = o + i * r;
            if ![e.start(), e.end()]
                .iter()
                .any(|v| (v.point() - at).length() <= self.zone)
            {
                return None;
            }
            // The arc starts at a tangent ruling. Orient the local
            // y axis into the arc, even on a reversed periodic face.
            let mid = curve.point(interval.mid()) - o;
            let across = axis.cross(i).normalized()?.as_vec();
            let j = across * across.dot(mid).signum();
            let x = i.dot(g);
            let y = j.dot(g);
            if x <= 0. || y <= 0. {
                continue;
            }
            // On the base, let d be signed distance to the new lid
            // and e a radial direction on this bore. The centre of
            // the roll is at projected radius r + b, one ball radius
            // under the lid. Even its highest point stays below the
            // floor if d(o + (r + b)e) + b (1 - cos) > 0.
            let cos = axis.dot(self.normal).abs();
            let at_axis = (o - self.plane).dot(self.normal);
            let slope = self.normal.dot(g);
            let clearance = at_axis + b * (1. - cos);
            let swing = (r + b) * slope;
            // Stay on the hidden side with clearance for the final
            // distance test; do not extend beyond the normal diameter.
            let a = ((2. * self.zone - clearance) / swing).max(0.);
            if !a.is_finite() || a >= x {
                continue;
            }
            let h = (1. - a * a).sqrt();
            let mut cs = x * a - y * h;
            let mut sn = y * a + x * h;
            // The offset tangents meet at (r + b) tan(turn/2)
            // along j. The straight roll's section lies normal to
            // its centre line, inclined by at most the lid angle.
            // A radius in that section projects at most b sin(angle)
            // along j. Use the actual rim's support in that direction.
            // This selects a candidate only: the tool and both
            // neighbouring rolls still have to fit the stock.
            let mut extent = f64::NEG_INFINITY;
            for side in stock.face(self.base)?.uses() {
                let scx_brep::EdgeShape::Curve { curve, interval } = side.edge().shape() else {
                    return None;
                };
                let (_, far) = scx_curve::circle_gap::distance_range(curve, *interval, o, j)?;
                extent = extent.max(far);
            }
            let limit = (extent - b * slope) / (r + b);
            if !limit.is_finite() || limit <= 0. {
                continue;
            }
            if sn > limit * (1. + cs) {
                let den = 1. + limit * limit;
                cs = (1. - limit * limit) / den;
                sn = 2. * limit / den;
            }
            if !(cs > scx_num::fmath::cos(interval.length()) && sn > 0.) {
                continue;
            }
            let end = i * cs + j * sn;
            let rise = r * sn / (1. + cs);
            let corner = at + j * rise;
            // Between the two contacts the radial projection toward
            // g has no interior minimum. Both the removed roll and
            // the wall below it are hidden. The original flat is
            // extended only into the low half-space. After sectioning
            // check that neither the added wall nor its roll survives.
            if [at, corner]
                .into_iter()
                .any(|q| (q - self.plane).dot(self.normal) <= self.zone)
                || [i, end]
                    .into_iter()
                    .any(|e| clearance + swing * e.dot(g) <= self.zone)
                || end.dot(j) * x <= end.dot(i) * y
            {
                continue;
            }
            let pts = [
                Point2::new(0., 0.),
                Point2::new(r, 0.),
                Point2::new(r, rise),
                Point2::new(r * cs, r * sn),
            ];
            let edges = pts
                .iter()
                .zip(pts.iter().cycle().skip(1))
                .map(|(&p, &q)| Segment::line(p, q))
                .collect();
            let frame = Frame::new(o, axis * axis.dot(i.cross(j)).signum(), i)?;
            return Some(Tangent {
                lid: self.lid,
                support: wall.id(),
                flat,
                frame,
                region: Region::new(edges, Vec::new(), stock.resolution()).ok()?,
            });
        }
        None
    }
}

impl Tangent {
    fn relieve(
        &self,
        stock: Done<Moved>,
        base: FaceId,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Moved>, OffsetError> {
        use scx_num::units::Length;
        let mut budget = cx.budget();
        let bad = || super::topology(&[self.support]);
        let mut low = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for q in stock.body.bounding_box().ok_or_else(bad)?.corners() {
            let h = self.frame.to_local(q).z;
            low = low.min(h);
            hi = hi.max(h);
        }
        let span = scx_make::Span::new(
            Length::from_mm(low - (hi - low)),
            Length::from_mm(hi + (hi - low)),
        );
        let tool = cx
            .metered(&mut budget, |cx| {
                scx_make::extrude(&self.region, &self.frame, span, cx)
            })
            .map_err(|e| super::feature::construction(&e))?;
        let mut cut: Done<Moved> = super::stage(
            cx,
            &mut budget,
            |cx| {
                crate::shell::solid_boolean(
                    &stock.body,
                    &tool.body,
                    scx_boolean::BooleanOp::Subtract,
                    cx,
                )
                .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?
        .kind();
        // Exactly two walls may change the contour. The tangent
        // prolongs the old flat; its partner replaces only the end
        // of the old cylindrical wall. Some cuts renumber that wall.
        let f = &mut cut.changes.faces;
        if !f.split.is_empty()
            || f.removed.iter().any(|id| *id != self.support)
            || f.replaced.iter().any(|(id, change)| {
                *change != scx_brep::Touch::Boundary
                    || ![base, self.lid, self.flat, self.support].contains(id)
            })
            || f.merged
                .iter()
                .any(|m| !m.absorbed.is_empty() || m.survivor != self.flat)
        {
            return Err(bad());
        }
        let kept = f.kept(self.support);
        let &[cylinder] = kept.as_slice() else {
            return Err(bad());
        };
        if !cut
            .body
            .face(cylinder)
            .is_some_and(|w| matches!(w.surface(), Surface::Cylinder(_)))
        {
            return Err(bad());
        }
        let mut extra = f.created.iter_mut().filter(|(id, _)| *id != cylinder);
        let Some((added, orig)) = extra.next() else {
            return Err(bad());
        };
        if extra.next().is_some()
            || !cut
                .body
                .face(*added)
                .is_some_and(|w| matches!(w.surface(), Surface::Plane(_)))
        {
            return Err(bad());
        }
        // Both pieces of the cylinder carry the same radius. Their
        // shared origin keeps the two requests together. Every other
        // entity of the temporary cutter has no external operand.
        *orig = Origins::new(vec![Origin::Face(self.support)]);
        cut.changes = scx_brep::Changes::default().join(
            &scx_brep::Changes::made(&tool.body),
            cut.changes,
            &cut.body,
            scx_brep::Operand::from_raw(1),
        );
        Ok(stock.then(cut))
    }

    /// The new plane and the roll it carries must both disappear.
    /// No part of the auxiliary mitre may reach the restored floor.
    fn disposable(&self, made: &Done<Moved>, base: FaceId) -> Option<[FaceId; 2]> {
        let kept = made.changes.faces.kept(self.support);
        let [a, b] = kept.as_slice() else { return None };
        let (plane, arc) = if matches!(made.body.face(*a)?.surface(), Surface::Plane(_)) {
            (*a, *b)
        } else {
            (*b, *a)
        };
        let side = made.body.face(plane)?;
        if !matches!(side.surface(), Surface::Plane(_))
            || !matches!(made.body.face(arc)?.surface(), Surface::Cylinder(_))
        {
            return None;
        }
        let mut neighbours = side
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|f| f.face)
            .filter(|&f| f != plane)
            .collect::<BTreeSet<_>>();
        if !neighbours.remove(&arc) || !neighbours.remove(&base) || !neighbours.remove(&self.flat) {
            return None;
        }
        // A mitre may also touch the end of the neighbouring flat's
        // roll. Its axis lies in that flat, not in this tangent.
        let (_, n) = side.outward_flat()?;
        let mut rolls = neighbours.into_iter().filter(|&id| {
            matches!(made.body.face(id).map(scx_brep::Face::surface),
            Some(Surface::Cylinder(c)) if c.frame().z().as_vec().dot(n).abs()<=64.*f64::EPSILON)
        });
        let roll = rolls.next()?;
        rolls.next().is_none().then_some([plane, roll])
    }
}

/// A round carried by the lid can meet the base before its rail has
/// room to run out. Roll it on the full prism first, then section at
/// precisely the original base. The extrusion proof excludes shelves,
/// lateral openings, and any second shell.
pub(super) fn roll_past(
    body: &Brep,
    faces: &[FaceId],
    request: super::Request<'_>,
    turn: std::borrow::Cow<'_, crate::blends::Turn>,
    cx: &mut Cx<'_>,
    step: impl Fn(&Brep, &mut Cx<'_>) -> Result<Done<Moved>, OffsetError>,
) -> Result<Done<Moved>, OffsetError> {
    let ready = (|| {
        let &[lid] = faces else { return None };
        let (sharp, r) = turn.rounded_lid(lid)?;
        let opening = turn.on_openings(body, lid);
        if !opening && matches!(turn, std::borrow::Cow::Borrowed(_)) {
            return None;
        }
        let plane = super::rim_target(body, lid, request)?;
        let target = Surface::Plane(plane);
        let Plan {
            base,
            minimum,
            cos,
            toward_lid,
            ..
        } = plan(sharp, lid, &target, None, if opening { r } else { 0. })?;
        let fixed = body.face(base)?;
        if fixed.surface() != sharp.face(base)?.surface() {
            return None;
        }
        // The ball centre is at most r below the target, its lowest
        // point another r below that. Project the clearance onto the
        // rulings. The temporary face is strictly below both envelopes.
        let depth = (2. * r + body.resolution().zone().mm()) / cos - minimum;
        if !(depth > 0. && depth * 64. * f64::EPSILON <= body.resolution().zone().mm()) {
            return None;
        }
        let past = opening && reaches_base(body, body.face(lid)?, fixed, plane, toward_lid);
        let n = plane.frame().z().as_vec();
        let outside = Outside {
            plane: plane.frame().origin(),
            normal: n * n.dot(toward_lid).signum(),
            base,
            lid,
            zone: body.resolution().zone().mm(),
        };
        let bounds = sharp.bounding_box()?;
        let mut relief = None;
        let cropped = past
            .then(|| {
                turn.cropped(body, lid, |wall, roll, radii| match roll {
                    Surface::Cylinder(c) => {
                        outside.flat(fixed, toward_lid, bounds, wall, c, || {
                            Outside::between_bores(sharp, wall, radii, outside.zone)
                        })
                    }
                    Surface::Torus(t) => {
                        if relief.is_none() {
                            relief = outside.tangent(sharp, wall, t, radii);
                        }
                        outside.bore(sharp, wall, t, radii)
                    }
                    _ => false,
                })
            })
            .flatten();
        Some((
            base,
            fixed,
            toward_lid * (-depth),
            past,
            cropped,
            opening,
            relief,
        ))
    })();
    let Some((base, fixed, delta, past, cropped, opening, relief)) = ready else {
        return match turn {
            std::borrow::Cow::Borrowed(t) => t.apply(body, cx, step),
            std::borrow::Cow::Owned(t) => t.once(body, cx, step),
        };
    };
    let mut budget = cx.budget();
    if !past || cropped.is_some() {
        let mark = cx.scratch.owed_mark();
        let local = cropped.as_ref().map_or(&*turn, |(cut, _)| cut);
        match cx.metered(&mut budget, |cx| local.apply(body, cx, &step)) {
            Ok(made)
                if cropped.as_ref().is_some_and(|(_, walls)| {
                    walls
                        .iter()
                        .any(|&w| !made.changes.faces.kept(w).is_empty())
                }) =>
            {
                let _ = cx.scratch.take_owed(mark);
            }
            Err(e) if e.spent() => return Err(e),
            // A whole rail can be swallowed before the reblend is
            // even asked. Restore it on extended stock in either case.
            Err(OffsetError::Unsupported(crate::OffsetUnsupported::Blend {
                why: crate::BlendWhy::NoEdge,
                ..
            })) if opening => {
                let _ = cx.scratch.take_owed(mark);
            }
            Err(OffsetError::Reblend(_)) => {
                let _ = cx.scratch.take_owed(mark);
            }
            other => return other,
        }
    }
    let roll = |sharp: &Brep, cx: &mut Cx<'_>, tangent: Option<&Tangent>| {
        let mut left = cx.budget();
        let mut stock = super::stage(
            cx,
            &mut left,
            |cx| {
                scx_local::move_faces_unread(sharp, &[base], Motion::Translate(delta), cx)
                    .map_err(OffsetError::of_move)
            },
            |done| Some(&done.report),
        )?;
        stock.report.closed.clear();
        if let Some(extra) = tangent {
            stock = cx.metered(&mut left, |cx| extra.relieve(stock, base, cx))?;
        }
        let tilted = cx.metered(&mut left, |cx| step(&stock.body, cx))?;
        Ok(stock.then(tilted))
    };
    let mut extended = None;
    if let Some(extra) = relief {
        let mark = cx.scratch.owed_mark();
        let made = cx.metered(&mut budget, |cx| {
            turn.apply(body, cx, |stock, cx| roll(stock, cx, Some(&extra)))
        });
        match made {
            Err(e) if e.spent() => return Err(e),
            Err(_) => {}
            Ok(out) => {
                if let Some(ids) = extra.disposable(&out, base) {
                    extended = Some((out, Some(ids)));
                }
            }
        }
        if extended.is_none() {
            let _ = cx.scratch.take_owed(mark);
        }
    }
    let (made, temporary) = match extended {
        Some(ready) => ready,
        None => (
            cx.metered(&mut budget, |cx| {
                turn.into_owned()
                    .once(body, cx, |stock, cx| roll(stock, cx, None))
            })?,
            None,
        ),
    };
    let behind = fixed.shell(FaceSide::Back).region().is_solid();
    // The full roll was gated, including all its pairs. A plain
    // section only restricts its faces. Carry proven old joints through
    // this cut, then compose history back to the original body. An
    // unresolved pair on the stock precludes reusing its check.
    let restricted = made.body.face(base).is_some()
        && !made.body.noted().iter().any(|b| {
            b.debts()
                .sampled()
                .any(|o| o == scx_num::cert::Owed::EditPairs)
        });
    if restricted || temporary.is_some() {
        let stock = Done::new(
            made.body.clone(),
            scx_brep::Changes::default(),
            Report::empty(0),
        );
        let restore = super::Request::Motion(Motion::Translate(-delta));
        let cut = section(
            stock,
            base,
            fixed.surface(),
            behind,
            restricted.then_some((restore, Stock::Restricted(&made.body))),
            cx,
            budget,
        )?
        .ok_or_else(|| super::topology(faces))?;
        if temporary.is_some_and(|ids| {
            ids.into_iter()
                .any(|id| !cut.changes.faces.kept(id).is_empty())
        }) {
            return Err(super::topology(faces));
        }
        return Ok(made.then(cut));
    }
    section(made, base, fixed.surface(), behind, None, cx, budget)?
        .ok_or_else(|| super::topology(faces))
}

pub(super) fn trim(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    if let Some(done) = reopen::part(b, id, target, other, cx)? {
        return Ok(Some(done));
    }
    let Some(Plan { lift, behind, .. }) = plan(b, id, target, other, 0.) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    if other.is_none() {
        let before = budget.used();
        let clipped = scx_local::clip_end(b, id, target, cx, &mut budget);
        cx.scratch.note_charged(budget.used() - before);
        if let Some(mut done) = clipped.map_err(OffsetError::Local)? {
            cx.metered(&mut budget, |cx| {
                crate::join::gate_moved(&mut done.body, cx)
            })?;
            return Ok(Some(done));
        }
    }
    let mut raised = super::stage(
        cx,
        &mut budget,
        |cx| {
            if let Some(other) = other {
                let raised = b
                    .face(id)
                    .ok_or_else(|| super::topology(&[id]))?
                    .surface()
                    .transformed(&scx_num::math::Affine::translation(lift))
                    .map_err(|_| super::topology(&[id]))?
                    .0;
                scx_local::replace_faces(b, &[(id, raised), other.clone()], cx)
                    .map(Done::kind)
                    .map_err(OffsetError::Local)
            } else {
                scx_local::move_faces_unread(b, &[id], Motion::Translate(lift), cx)
                    .map_err(OffsetError::of_move)
            }
        },
        |d| Some(&d.report),
    )?;
    // Raised past the end asked for: what closed on the way there may stand past it.
    raised.report.closed.clear();
    section(raised, id, target, behind, None, cx, budget)
}

/// A disconnected boss can project above the new plane as well.
/// Locate the offcut against the original bevel, or the ridge exposed
/// by healing it. Reject missing or ambiguous ownership.
fn offcut(
    original: &Brep,
    stock: &Done<Moved>,
    id: FaceId,
    cut: &scx_boolean::Sides,
    front: &[scx_brep::RegionId],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<scx_brep::RegionId> {
    let mut owner = None;
    let mut note = |face: FaceId| {
        let f = cut.done.body.face(face)?;
        for side in [FaceSide::Front, FaceSide::Back] {
            let part = f.shell(side).region().id();
            if front.binary_search(&part).is_ok()
                && owner.replace(part).is_some_and(|old| old != part)
            {
                return None;
            }
        }
        Some(())
    };
    if stock.body.face(id).is_some() {
        for fid in cut.done.changes.faces.kept(id) {
            tick()?;
            note(fid)?;
        }
    } else {
        for (edge, _) in &stock.changes.edges.created {
            tick()?;
            for next in cut.done.changes.edges.kept(*edge) {
                tick()?;
                for fin in cut.done.body.edge(next)?.fins() {
                    tick()?;
                    note(fin.face)?;
                }
            }
        }
    }
    let part = owner?;
    // A bridge above the cutter can connect the waste to another
    // post. Even a unique owner need not be local to this bevel.
    let (local, sides) = bevel_faces(original, id, stock, cut, tick)?;
    let zone = original.resolution().zone().mm();
    let mut section = false;
    for face in cut.done.body.faces() {
        tick()?;
        let [a, b] = [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region());
        let other = if a.id() == part {
            b
        } else if b.id() == part {
            a
        } else {
            continue;
        };
        if other.is_solid() {
            if section || front.binary_search(&other.id()).is_ok() {
                return None;
            }
            section = true;
        } else if !local.contains(&face.id()) && !behind_all(face, sides.as_deref()?, zone, tick)? {
            return None;
        }
    }
    section.then_some(part)
}

/// A point of a face's plane and its outward normal.
type OutwardPlane = (scx_num::vector3d::Point3, scx_num::vector3d::Vec3);

/// Whether all of `face` is behind every plane of `sides`: a bore through
/// the corner that goes, and not a boss standing out of it. The planes hold
/// a convex part of the corner, so its edges speak for a flat or ruled face.
fn behind_all(
    face: scx_brep::Face<'_>,
    sides: &[OutwardPlane],
    zone: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    // Height peaks on the edges of a plane and of a ruled wall.
    let ruled = matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    );
    for &(p, n) in sides {
        if !ruled {
            charge_trim(face, tick)?;
            if face.bounding_box()?.span_along(p, n)[1] > zone {
                return Some(false);
            }
        }
        for u in face.uses() {
            tick()?;
            if edge_top(u.edge(), p, n)? > zone {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The plane through the two outermost rails of a round, given as points of
/// lines along `u`. What is behind it and behind the round's flanks is inside
/// the round; between it and the flanks a boss can stand outside the round.
fn chord(
    rails: &[scx_num::vector3d::Point3],
    u: scx_num::vector3d::Vec3,
    out: scx_num::vector3d::Vec3,
) -> Option<OutwardPlane> {
    let across = |a, b| {
        let w: scx_num::vector3d::Vec3 = b - a;
        w - u * w.dot(u)
    };
    let from = |a| {
        rails.iter().copied().max_by(|&x, &y| {
            let [x, y] = [x, y].map(|q| across(a, q).length());
            x.total_cmp(&y)
        })
    };
    let a = from(*rails.first()?)?;
    let n = across(a, from(a)?).cross(u).normalized()?.as_vec();
    let side = n.dot(out);
    (side != 0.).then(|| (a, n * side.signum()))
}

/// The bevel, its supports and the flanks across the round's rulings
/// bound the waste, with what lies behind all of their planes and each
/// round's chord. Without a chord to read there are no planes, and nothing
/// else may go. Follow the faces through both the optional healing step and
/// the split, including pieces with a new identity.
fn bevel_faces(
    original: &Brep,
    id: FaceId,
    stock: &Done<Moved>,
    cut: &scx_boolean::Sides,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(BTreeSet<FaceId>, Option<Vec<OutwardPlane>>)> {
    let mut walls = BTreeSet::from([id]);
    let mut chords = Some(Vec::new());
    // A boss on the bevel or on the round meets it in a corner that opens
    // outwards: its side is no side of the stock.
    let stands = |e: scx_brep::Edge<'_>| {
        let turn = scx_bodyq::convex_mid(original, e.id(), scx_num::math::EFF_ZERO_RAD).ok()?;
        Some(!matches!(
            turn,
            scx_bodyq::Convexity::Convex | scx_bodyq::Convexity::Tangent
        ))
    };
    for u in original.face(id)?.uses() {
        tick()?;
        let wall = u.edge().fins().find(|fin| fin.face != id)?.face;
        if stands(u.edge())? {
            continue;
        }
        if walls.insert(wall)
            && matches!(
                original.face(wall)?.surface(),
                Surface::Cylinder(_) | Surface::Nurbs(_)
            )
        {
            let round = original.face(wall)?;
            let mut rails = Vec::new();
            let mut along = None;
            let mut out = scx_num::vector3d::Vec3::ZERO;
            for v in round.uses() {
                tick()?;
                if let scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(line),
                    ..
                } = v.edge().shape()
                {
                    // A bore's own seam has no face across it.
                    let Some(flank) = v.edge().fins().map(|fin| fin.face).find(|&f| f != wall)
                    else {
                        continue;
                    };
                    let Some((_, m)) = crate::thin::outward_plane(original.face(flank)?) else {
                        continue;
                    };
                    if stands(v.edge())? {
                        continue;
                    }
                    walls.insert(flank);
                    rails.push(v.edge().start().point());
                    along = Some(line.direction());
                    out += m;
                }
            }
            // Nothing stands outside a bore but the stock.
            let bore = matches!(round.surface(), Surface::Cylinder(c)
                if round.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.));
            if !bore {
                let plane = along.and_then(|u| chord(&rails, u, out));
                chords = chords.zip(plane).map(|(mut all, one)| {
                    all.push(one);
                    all
                });
            }
        }
    }
    // Healing takes the bevel off: the corner then runs on past its plane.
    let healed = stock.body.face(id).is_none();
    let mut sides = Vec::new();
    let mut local = BTreeSet::new();
    for wall in walls {
        tick()?;
        if !(healed && wall == id) {
            sides.extend(crate::thin::outward_plane(original.face(wall)?));
        }
        for raised in stock.changes.faces.kept(wall) {
            tick()?;
            local.extend(cut.done.changes.faces.kept(raised));
        }
    }
    Some((
        local,
        chords.map(|chords| {
            sides.extend(chords);
            sides
        }),
    ))
}

#[derive(Clone, Copy)]
enum Stock<'a> {
    Rebuilt,
    Isolated(&'a Brep),
    Restricted(&'a Brep),
}

fn section(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    cap: Option<(super::Request<'_>, Stock<'_>)>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let (request, isolated) = match cap {
        Some((ask, Stock::Isolated(b))) => (Some((ask, None)), Some(b)),
        Some((ask, Stock::Restricted(b))) => (Some((ask, Some(b))), None),
        Some((ask, Stock::Rebuilt)) => (Some((ask, None)), None),
        None => (None, None),
    };
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_boolean::split(&raised.body, &scx_boolean::Tool::Surface(target), cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.done.report),
    )?;
    let (keep, front) = if behind {
        (&cut.back, &cut.front)
    } else {
        (&cut.front, &cut.back)
    };
    if keep.is_empty() {
        return Err(OffsetError::NoSolid);
    }
    // Selecting both sides of a remote cut would leave an internal
    // partition. Only subtract the solid attached to this selection.
    let selected;
    let take = if let Some(original) = isolated {
        selected = [scan(cx, &mut budget, |tick| {
            offcut(original, &raised, id, &cut, front, tick)
        })?
        .ok_or_else(|| super::topology(&[id]))?];
        &selected[..]
    } else {
        keep.as_slice()
    };
    let (part, changes) = cut.done.body.part(take, cx.doc).map_err(|e| match e {
        PartError::TableFull(t) => OffsetError::Defect(OffsetDefect::Table(t)),
        PartError::Unfinished(u) => OffsetError::Defect(OffsetDefect::Finish(u.cause)),
        _ => OffsetError::NoSolid,
    })?;
    let made = if isolated.is_some() {
        let clipped = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_boolean::boolean(&raised.body, &part, scx_boolean::BooleanOp::Subtract, cx)
                    .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        raised.then(clipped.kind())
    } else {
        raised
            .then(cut.done.kind())
            .then(Done::new(part, changes, Report::empty(0)))
    };
    capped(made, id, target, request, cx, budget)
}

/// `made`, just cut at `target`, with the section as the face `id`, gated.
fn capped(
    mut made: Done<Moved>,
    id: FaceId,
    target: &Surface,
    request: Option<(super::Request<'_>, Option<&Brep>)>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    // Before the cutter is attributed to the old cap, collect
    // restrictions of original faces. Only a section of the untouched
    // stock qualifies. A union or coincident patch could grow a face.
    let mut clips = std::collections::BTreeMap::new();
    let input = request.and_then(|(_, b)| b);
    let fc = &made.changes.faces;
    if let Some(b) = input
        && fc.merged.is_empty()
        && fc.coincident.is_empty()
    {
        for face in made.body.faces() {
            super::tick(cx, &mut budget)?;
            let id = face.id();
            let source = match fc.origins(id).map(Origins::as_slice) {
                None => id,
                Some([Origin::Face(f)]) => *f,
                _ => continue,
            };
            if b.face(source).is_some_and(|old| old.same_surface(face)) {
                clips.insert(id, source);
            }
        }
    }
    // A cut creates its own surface. It replaces the original support
    // even when one top loop separates into several islands.
    let mut found = false;
    let bounds = made.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    for (g, src) in &mut made.changes.faces.created {
        if src
            .as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(|x| {
                scx_surface::same_surface(x.surface(), target, &bounds, cx.doc.resolution())
            })
        {
            *src = Origins::new(vec![Origin::Face(id)]);
            found = true;
        }
    }
    if !found || made.body.face(id).is_some() {
        return Err(super::topology(&[id]));
    }
    // The cutter supplies its own plane frame. Reapply an explicit
    // replacement to every retained cap before checking the result.
    if let Some((request, _)) = request {
        made = super::support_chart(made, id, request, cx, &mut budget)?;
    }
    if let Some(b) = input
        && !clips.is_empty()
    {
        let pairs = scx_check::pairs_since(&made.body, b);
        let mut clear = BTreeSet::new();
        super::clear_clips(b, &made, &clips, &pairs, &mut clear, cx, &mut budget)?;
        cx.metered(&mut budget, |cx| {
            crate::join::gate_since(b, &mut made.body, &pairs, &clear, cx)
        })?;
    } else {
        cx.metered(&mut budget, |cx| {
            crate::join::gate_moved(&mut made.body, cx)
        })?;
    }
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

/// Both recess planners can inspect remote stock. A geometric miss
/// returns None, but cancellation and exhaustion must end the edit.
pub(super) fn scan<T>(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
    plan: impl FnOnce(&mut dyn FnMut() -> Option<()>) -> Option<T>,
) -> Result<Option<T>, OffsetError> {
    let mut status = Ok(());
    let out = plan(&mut || {
        status = cx
            .stop
            .check()
            .map_err(|_| OffsetError::Stopped)
            .and_then(|()| {
                cx.scratch.note_charged(1);
                budget.charge(1).map_err(|_| OffsetError::Exhausted)
            });
        status.as_ref().ok().copied()
    });
    status?;
    Ok(out)
}

fn shift_kept(
    body: &Brep,
    pick: (FaceId, Surface),
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Done<Moved>, OffsetError> {
    super::stage(
        cx,
        budget,
        |cx| {
            scx_local::replace_faces(body, &[pick], cx)
                .map(Done::kind)
                .map_err(|e| match e {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
        },
        |done| Some(&done.report),
    )
}

/// The one face that came of `id`. An edit's records can be long: each entry
/// read is charged, and a stop ends the reading there.
fn kept_alone(
    done: &Done<Moved>,
    id: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<FaceId>, OffsetError> {
    let index = scan(cx, budget, |tick| {
        let faces = &done.changes.faces;
        faces.kept_index(|_| tick().ok_or(())).ok()
    })?;
    Ok(index.and_then(|index| {
        let mut to = index.of(id);
        to.next().filter(|_| to.next().is_none())
    }))
}

// A cap and a side flat can cross their common chord in a single
// edit. Keep the target planes together, including their chart frames.
// Do not infer a flat from which of the two faces was picked first.
pub(super) fn paired(
    b: &Brep,
    ids: [FaceId; 2],
    request: super::Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let read = |i: usize, id| {
        let f = b.face(id)?;
        let (p, n) = crate::thin::outward_plane(f)?;
        let target = match request {
            super::Request::Supports(with) => {
                let (_, plane @ Surface::Plane(_)) = with.get(i)? else {
                    return None;
                };
                plane.clone()
            }
            super::Request::Motion(by) => {
                let v = match by {
                    Motion::Offset(d) => n * d.mm(),
                    Motion::Translate(v) => v,
                    _ => return None,
                };
                f.surface()
                    .transformed(&scx_num::math::Affine::translation(v))
                    .ok()?
                    .0
            }
        };
        let Surface::Plane(t) = &target else {
            return None;
        };
        let d = flat::travel(t.frame().origin(), p, n);
        if !d.is_finite()
            || d.abs() <= b.resolution().zone().mm()
            || t.frame().z().as_vec().cross(n).length() > 64. * f64::EPSILON
            || !super::parallel_target(b, f.surface(), &target, n * d)
        {
            return None;
        }
        Some(((id, target), n, d))
    };
    let [a, z] = ids;
    let (Some(left), Some(right)) = (read(0, a), read(1, z)) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let (left, right) = if a < z { (left, right) } else { (right, left) };
    // An end and a side flat are never parallel. Two side flats can be.
    let parallel = left.1.cross(right.1).length() <= 64. * f64::EPSILON;
    // At most one choice of end has its normal along the cylinder.
    // A failed construction is final. Only a declined plan can pass.
    for ((side, _, d), (end, _, _)) in [(&left, &right), (&right, &left)] {
        if *d <= 0. || parallel {
            continue;
        }
        let single = super::Request::Supports(std::slice::from_ref(side));
        if let Some(done) = cx.metered(&mut budget, |cx| {
            with_cap(b, side.0, single, Some(&side.1), Some(end), cx)
        })? {
            return Ok(Some(done));
        }
    }
    // Two side flats can also be independent. Close a disappearing
    // one first. The other can itself run off the wall, so give it
    // the same single-flat plan on the rejoined cylinder.
    for ((side, _, d), (other, _, _)) in [(&left, &right), (&right, &left)] {
        if *d <= 0. || scan(cx, &mut budget, |tick| flat::apart(b, side, other, tick))?.is_none() {
            continue;
        }
        let single = |body: &Brep, pick: &(FaceId, Surface), cx: &mut Cx<'_>| {
            let one = super::Request::Supports(std::slice::from_ref(pick));
            recess(body, pick.0, one, Some(&pick.1), cx)
        };
        let Some(healed) = cx.metered(&mut budget, |cx| single(b, side, cx))? else {
            return Ok(None);
        };
        let id = kept_alone(&healed, other.0, cx, &mut budget)?;
        let pick = (id.ok_or_else(|| super::topology(&ids))?, other.1.clone());
        let next = match cx.metered(&mut budget, |cx| single(&healed.body, &pick, cx))? {
            Some(moved) => moved,
            None => shift_kept(&healed.body, pick, cx, &mut budget)?,
        };
        let mut done = healed.then(next);
        done.report = Report {
            work: budget.used(),
            ..done.report
        };
        return Ok(Some(done));
    }
    Ok(None)
}

/// What one of two opposite square ends of a bar does as it moves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Clipped {
    /// Its section changes, and the single end's plan makes it.
    Cut,
    /// A corner comes to stand within the resolution of a sloping cut and apart from the new
    /// one there, or an edit before this one left a corner that far off the end's plane. A
    /// section can read the two as one point and as two, or leave an edge between them that
    /// blocks the way back; the faces' own move reads them alike.
    Beside,
}

// Opposite square ends of one convex bar bound separate intervals
// along each ruling. A sloping cut on one end can take a chord from
// it, or give one back. Use the same event test as for a single end.
// perf: a plain pair of ends reads their incident faces only.
pub(super) fn clipped_end(
    b: &Brep,
    id: FaceId,
    d: f64,
    moved: Option<&Surface>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Clipped> {
    use scx_num::vector3d::{Point3, Vec3};
    let face = b.face(id)?;
    let (p, n) = crate::thin::outward_plane(face)?;
    let eps = 64. * f64::EPSILON;
    let mut bar = None;
    let mut held = false;
    let mut cuts = Vec::new();
    let mut chords = Vec::new();
    for u in face.uses() {
        tick()?;
        let e = u.edge();
        let v = u.start().point();
        let off = flat::travel(v, p, n).abs();
        held |= off > scx_num::tol::rounding_of_copies(v.to_vec().length()).mm();
        let f = b.face(e.fins().find(|f| f.face != id)?.face)?;
        match f.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(n).length() <= eps => {
                bar = Some((c.frame().origin(), c.radius().mm()));
            }
            Surface::Plane(plane) if plane.frame().z().as_vec().dot(n).abs() > eps => {
                cuts.push((f, crate::thin::outward_plane(f)?));
            }
            Surface::Plane(plane) => {
                let along = n.cross(plane.frame().z().as_vec()).normalized()?.as_vec();
                chords.push(([e.start().point(), e.end().point()], along));
            }
            _ => return None,
        }
    }
    let (axis, r) = bar?;
    if cuts.is_empty() {
        return None;
    }
    let to = match moved {
        Some(Surface::Plane(plane)) => {
            let z = plane.frame().z().as_vec();
            if z.cross(n).length() > eps {
                return None;
            }
            (plane.frame().origin(), if z.dot(n) > 0. { z } else { -z })
        }
        Some(_) => return None,
        None => (p + n * d, n),
    };
    // A spent budget or a stop inside ends the scan here, not in the next walk.
    let mut ended = false;
    let mut watched = || {
        let go = tick();
        ended |= go.is_none();
        go
    };
    let event = flat::event(b, id, (p, n), to, d, None, &mut watched);
    let cut = matches!(
        event,
        Some(flat::Event::Inward | flat::Event::Lift(_) | flat::Event::Clear(..))
    );
    if ended {
        return None;
    }
    if cut && held {
        return Some(Clipped::Beside);
    }
    let zone = b.resolution().zone().mm();
    // Whether a corner of a flat, one of `ends`, comes to stand beside the cut `(q, m)` as the
    // end goes.
    let near = |ends: [Point3; 2], along: Vec3, (q, m): (Point3, Vec3)| {
        // How far each goes along the bar, how far it then stands over the cut, and what
        // rounding leaves open there. Read at the corner: where the planes' own origins lie
        // says nothing of it.
        ends.into_iter().any(|v| {
            let by = moved.map_or_else(
                || flat::travel(p, v, n) + d,
                |_| flat::travel(to.0, v, to.1),
            );
            let h = (flat::travel(v, q, m) + by * n.dot(m)).abs();
            let round = eps * (v.to_vec().length() + by.abs());
            // The cut's line leaves the corner along the flat and along the wall. Within the
            // resolution on both, the new corners are the old one; from there on one of them
            // stands apart from it.
            let out_of = v - axis;
            let out_of = out_of - n * out_of.dot(n);
            let wall = n.cross(out_of) * (1. / r);
            let mut slope = m.dot(along).abs();
            if (out_of.length() - r).abs() <= zone {
                slope = slope.min(m.dot(wall).abs());
            }
            h <= zone + round && h >= zone * slope - round
        })
    };
    for &(ends, along) in &chords {
        for &(_, side) in &cuts {
            // Neither list is bounded, so each pair is paid for.
            tick()?;
            if near(ends, along, side) {
                return Some(Clipped::Beside);
            }
        }
    }
    // Going in, the end reaches the corners where a cut leaves a flat below it.
    for &(f, side) in &cuts {
        for u in f.uses() {
            tick()?;
            let e = u.edge();
            let g = b.face(e.fins().find(|g| g.face != f.id())?.face)?;
            let Surface::Plane(plane) = g.surface() else {
                continue;
            };
            let z = plane.frame().z().as_vec();
            if g.id() == id || z.dot(n).abs() > eps {
                continue;
            }
            let along = n.cross(z).normalized()?.as_vec();
            let ends = [e.start().point(), e.end().point()];
            if near(ends, along, side) {
                return Some(Clipped::Beside);
            }
        }
    }
    cut.then_some(Clipped::Cut)
}

/// An inward plane can run into a new rim on a neighbouring wall.
/// Extending only the old rails would then leave a self-crossing
/// loop. Split only if the moving face supports the whole cap and
/// unrelated features stay clear of its sweep.
pub(super) fn recess(
    b: &Brep,
    id: FaceId,
    request: super::Request<'_>,
    moved: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    with_cap(b, id, request, moved, None, cx)
}

fn with_cap(
    b: &Brep,
    id: FaceId,
    request: super::Request<'_>,
    moved: Option<&Surface>,
    cap: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(face) = b.face(id) else {
        return Ok(None);
    };
    let Some((p, n)) = crate::thin::outward_plane(face) else {
        return Ok(None);
    };
    let d = match (request, moved) {
        (super::Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(n).length() <= 64. * f64::EPSILON =>
        {
            flat::travel(t.frame().origin(), p, n)
        }
        _ => return Ok(None),
    };
    if !d.is_finite() || (d == 0. && cap.is_none()) {
        return Ok(None);
    }
    // Both the clearance test and the section must use the same
    // plane. A tiny tilt about a distant origin can change the cut.
    if let Some(target) = moved
        && !super::parallel_target(b, face.surface(), target, n * d)
    {
        return Ok(None);
    }
    // The plane asked for, as it will be stored.
    let translated;
    let target = if let super::Request::Supports([(_, target)]) = request {
        target
    } else {
        translated = face
            .surface()
            .transformed(&scx_num::math::Affine::translation(n * d))
            .map_err(|_| super::topology(&[id]))?
            .0;
        &translated
    };
    let Surface::Plane(plane) = target else {
        return Ok(None);
    };
    // The outward side of a target, seen from the plane it replaces.
    let side = |t: &scx_surface::Plane, n| {
        let z = t.frame().z().as_vec();
        (t.frame().origin(), if z.dot(n) > 0. { z } else { -z })
    };
    let behind = plane.frame().z().as_vec().dot(n) > 0.;
    let to = side(plane, n);
    let moving = match cap {
        Some((end, Surface::Plane(t))) => {
            let Some((_, m)) = b.face(*end).and_then(crate::thin::outward_plane) else {
                return Ok(None);
            };
            Some((*end, side(t, m)))
        }
        Some(_) => return Ok(None),
        None => None,
    };
    let mut budget = cx.budget();
    let event = scan(cx, &mut budget, |tick| {
        flat::event(b, id, (p, n), to, d, moving, tick)
    })?;
    if cap.is_some()
        && !matches!(
            event,
            Some(flat::Event::Shorten | flat::Event::Gone(_) | flat::Event::Slide(_))
        )
    {
        return Ok(None);
    }
    // A flat that goes out across the wall runs its flanks on past their
    // trims, where a net has nothing to give. Where both are proved to be the
    // one cylinder of their rim, the edit is that cylinder's for the whole
    // stroke. An end runs along the rulings, which a net holds exactly, so it
    // keeps its nets unless a chord goes.
    let event = if matches!(event, Some(flat::Event::Net)) {
        if let Some((stock, changes, c)) = flat::net::stock(b, id, cx, &mut budget)?
            && (flat::along(n, c.frame().z().as_vec())
                || scan(cx, &mut budget, |tick| {
                    flat::event(&stock, id, (p, n), to, d, None, tick)
                })?
                .is_some())
        {
            let made = cx.metered(&mut budget, |cx| {
                super::construct(&stock, &[id], request, None, cx)
            })?;
            let mut made = Done::<Moved>::new(stock, changes, Report::empty(0)).then(made);
            made.report = Report {
                work: budget.used(),
                ..made.report
            };
            return Ok(Some(made));
        }
        None
    } else {
        event
    };
    let event = if let Some(flat::Event::Leaves(wall, left)) = event {
        if let Some(draft) = flat::ring::rejoin(b, id, wall, (p, n), cx, &mut budget)? {
            let (body, changes) = draft.finish(cx.doc).map_err(|_| super::topology(&[id]))?;
            let mut made = Done::new(body, changes, Report::empty(0));
            if let Some(left) = left {
                made = without(made, id, left, cx)?;
            }
            cx.metered(&mut budget, |cx| {
                crate::join::gate_moved(&mut made.body, cx)
            })?;
            made.report = Report {
                work: budget.used(),
                ..made.report
            };
            return Ok(Some(made));
        }
        // A ring's local deletion has no closure for one neighbour, so a seam
        // that does not join there leaves the edit to replacement.
        let ring = b
            .face(wall)
            .is_none_or(|f| matches!(f.surface(), Surface::Torus(_)));
        (!ring).then_some(flat::Event::Gone(left))
    } else {
        event
    };
    if let Some(flat::Event::PastFlat(side)) = event {
        let plane = b
            .face(side)
            .ok_or_else(|| super::topology(&[id]))?
            .surface();
        let fixed = [(side, plane.clone())];
        return cx.metered(&mut budget, |cx| {
            with_cap(
                b,
                side,
                super::Request::Supports(&fixed),
                Some(plane),
                Some(&(id, target.clone())),
                cx,
            )
        });
    }
    if let Some((end, cap)) = cap
        && let Some(flat::Event::Slide(by)) = event
    {
        // Both chords stand after this step, so it is a local edit. The
        // flat's own move then finds the cap where it stays.
        let mut with = vec![(*end, cap.clone())];
        if by < 0. {
            let slid = face
                .surface()
                .transformed(&scx_num::math::Affine::translation(n * by))
                .map_err(|_| super::topology(&[id]))?;
            with.push((id, slid.0));
        }
        let first = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::replace_faces(b, &with, cx)
                    .map(Done::kind)
                    .map_err(|e| match e {
                        scx_local::LocalError::Stopped => OffsetError::Stopped,
                        other => OffsetError::Local(other),
                    })
            },
            |done| Some(&done.report),
        )?;
        let kept = first.changes.faces.kept(id);
        let [flat] = kept.as_slice() else {
            return Err(super::topology(&[id, *end]));
        };
        let ask = [(*flat, target.clone())];
        let last = cx
            .metered(&mut budget, |cx| {
                recess(
                    &first.body,
                    *flat,
                    super::Request::Supports(&ask),
                    Some(target),
                    cx,
                )
            })?
            .ok_or_else(|| super::topology(&[id, *end]))?;
        let mut made = first.then(last);
        made.report = Report {
            work: budget.used(),
            ..made.report
        };
        return Ok(Some(made));
    }
    // Even a sub-zone final stroke can reach the last support.
    // Only a proved disappearance can bypass the small-move guard.
    if cap.is_none()
        && d.abs() <= b.resolution().zone().mm()
        && !(d > 0. && matches!(event, Some(flat::Event::Gone(_))))
    {
        return Ok(None);
    }
    if event.is_none() {
        if d > 0. {
            let result = cx.metered(&mut budget, |cx| {
                super::return_bevel::restore(b, id, p, n, d, request, cx)
            })?;
            return Ok(result.map(|mut made| {
                made.report = Report {
                    work: budget.used(),
                    ..made.report
                };
                made
            }));
        }
        let Some(cut) = scan(cx, &mut budget, |tick| crosses(b, face, p, n, d, to, tick))? else {
            return Ok(None);
        };
        if let Cut::Windows(count) = cut {
            // Only isolated inner loops meet the cut, clear of every seam and pole. Keep all
            // other faces in place. The route is chosen here: a refusal of it is final.
            let mut made = super::window::local(b, &[id], request, true, cx, &mut budget)?;
            if made.body.face(id).map(|f| f.loops().len()) != Some(count + 1) {
                return Err(super::topology(&[id]));
            }
            cx.metered(&mut budget, |cx| {
                crate::join::gate_moved(&mut made.body, cx)
            })?;
            made.report = Report {
                work: budget.used(),
                ..made.report
            };
            return Ok(Some(made));
        }
    }
    let isolated = matches!(event, Some(flat::Event::Isolated));
    let lift = match &event {
        Some(flat::Event::Lift(end) | flat::Event::Clear(end, ..)) => Some(*end),
        _ => None,
    };
    let remove = lift.unwrap_or(id);
    let stock = if lift.is_some()
        || (isolated && d > 0.)
        || matches!(event, Some(flat::Event::Shorten | flat::Event::Gone(_)))
    {
        // Rejoin the wall before cutting. The original plane would
        // truncate the new section on the outward stroke.
        let mut healed = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::delete_picks_alone(b, &[remove], cx)
                    .map(Done::kind)
                    .map_err(|e| match e {
                        scx_local::LocalError::Stopped => OffsetError::Stopped,
                        other => OffsetError::Local(other),
                    })
            },
            |v| Some(&v.report),
        )?;
        if let Some((end, target)) = cap {
            let kept = healed.changes.faces.kept(*end);
            let [e] = kept.as_slice() else {
                return Err(super::topology(&[id, *end]));
            };
            let shifted = shift_kept(&healed.body, (*e, target.clone()), cx, &mut budget)?;
            healed = healed.then(shifted);
        }
        if let Some(flat::Event::Gone(left)) = event {
            if let Some(left) = left {
                healed = without(healed, id, left, cx)?;
            }
            cx.metered(&mut budget, |cx| {
                crate::join::gate_moved(&mut healed.body, cx)
            })?;
            healed.report = Report {
                work: budget.used(),
                ..healed.report
            };
            return Ok(Some(healed));
        }
        healed
    } else {
        Done::new(
            b.clone(),
            scx_brep::Changes::default(),
            Report::empty(budget.used()),
        )
    };
    // Lifting the fixed support reunites the chord on the axial
    // side. Move the picked support there and trim it back to
    // the original fixed surface.
    if remove != id {
        let kept = stock.changes.faces.kept(id);
        let [picked] = kept.as_slice() else {
            return Err(super::topology(&[id]));
        };
        // An end that goes altogether needs to travel no further than
        // clear of the other plane.
        let (target, left, goes) = match event {
            Some(flat::Event::Clear(_, clear, left)) => (clear, left, true),
            _ => (target.clone(), None, false),
        };
        let moved = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::replace_faces(&stock.body, &[(*picked, target.clone())], cx)
                    .map(Done::kind)
                    .map_err(|e| match e {
                        scx_local::LocalError::Stopped => OffsetError::Stopped,
                        other => OffsetError::Local(other),
                    })
            },
            |v| Some(&v.report),
        )?;
        let cap = b.face(remove).ok_or_else(|| super::topology(&[id]))?;
        let stock = stock.then(moved);
        let back = cap.shell(FaceSide::Back).region().is_solid();
        if !goes {
            return station::recut(stock, remove, cap.surface(), back, None, cx, budget);
        }
        let made = section(stock, remove, cap.surface(), back, None, cx, budget)?;
        // The section only looks for the fixed plane it cuts at.
        if made
            .as_ref()
            .is_some_and(|m| !m.changes.faces.kept(id).is_empty())
        {
            return Err(super::topology(&[id]));
        }
        return match (made, left) {
            (Some(made), Some(left)) => without(made, id, left, cx).map(Some),
            (made, _) => Ok(made),
        };
    }
    if matches!(event, Some(flat::Event::Lift(_))) {
        return station::recut(stock, id, target, behind, Some(request), cx, budget);
    }
    section(
        stock,
        id,
        target,
        behind,
        Some((
            request,
            if isolated {
                Stock::Isolated(b)
            } else if event.is_none() {
                Stock::Restricted(b)
            } else {
                Stock::Rebuilt
            },
        )),
        cx,
        budget,
    )
}

/// `healed` with the segment under the resolution that the moved flat
/// `id` would still cut, recorded on the body and named in the report.
fn without(
    mut healed: Done<Moved>,
    id: FaceId,
    left: Removed,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // perf: only here, one edit that touches no entity.
    let mut draft = healed.body.edit();
    draft.note_removed(left);
    healed.body = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?
        .0;
    healed.report.warnings.push(Warning {
        entity: Entity::Face(id),
        kind: WarningKind::FeatureRemoved { how: left.how },
    });
    healed.report.warnings.sort();
    Ok(healed)
}

fn edge_height(
    e: scx_brep::Edge<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<f64> {
    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    // A plane cuts the conical lip in a hyperbola. Bound height in
    // the cut direction before boxing, even on rotated stock.
    if let scx_curve::Curve::Hyperbola(h) = curve {
        let frame = h.frame();
        let x = frame.x().as_vec().dot(n) * h.semi_x().mm();
        let y = frame.y().as_vec().dot(n) * h.semi_y().mm() * h.sense().sign();
        let height = |t: f64| (h.point(t) - p).dot(n);
        let (a, b) = (height(interval.min()), height(interval.max()));
        if !a.is_finite() || !b.is_finite() || !x.is_finite() || !y.is_finite() {
            return None;
        }
        let mut hi = a.max(b);
        // The derivative of x cosh(t) + y sinh(t) has at most one
        // zero. It gives a maximum only for x < -|y|.
        if x < -y.abs() {
            let t = 0.5 * (scx_num::fmath::ln(y - x) - scx_num::fmath::ln(-x - y));
            if !t.is_finite() {
                return None;
            }
            if t > interval.min() && t < interval.max() {
                let h = height(t);
                if !h.is_finite() {
                    return None;
                }
                hi = hi.max(h);
            }
        }
        return hi.is_finite().then_some(hi);
    }
    scx_curve::circle_gap::distance_range(curve, *interval, p, n)
        .map(|(_, hi)| hi)
        .or_else(|| Some(heights(e, p, n)?[1]))
        .filter(|h| h.is_finite())
}

/// Heights over the plane through `p` with normal `n` that `e` stays between.
/// The box of a net's curve in the axes of space is far higher than the curve
/// where that normal leans in them, so its own height is enclosed. The box is
/// left where that cannot be.
fn heights(
    e: scx_brep::Edge<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<[f64; 2]> {
    if let scx_brep::EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(net),
        interval,
    } = e.shape()
        && let Some(own) = net_heights(net, *interval, p, n)
    {
        return Some(own);
    }
    Some(e.curve_box()?.span_along(p, n))
}

/// Heights over the plane through `p` with normal `n` that `net` stays between
/// over `interval`. The stored points, weighted, are put on the height first,
/// each rounded outward, and only then cut to the interval: they may stand any
/// distance from the piece of the curve asked for, and round by their own size.
/// None where a weight may be 0 or less.
fn net_heights(
    net: &scx_nurbs::NurbsCurve<3>,
    interval: scx_num::extent1d::Extent1d,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<[f64; 2]> {
    use scx_num::interval::Ivl;
    // As many as an edge's box is made of.
    const PARTS: u32 = 8;
    let (p, n) = ([p.x, p.y, p.z], [n.x, n.y, n.z].map(Ivl::from));
    let zero = Ivl::from(0.);
    let up = |own: &[f64; 3], w: Ivl| {
        own.iter()
            .zip(&p)
            .zip(&n)
            .fold(zero, |sum, ((&q, &p), &n)| {
                sum + (Ivl::from(q) - w * Ivl::from(p)) * n
            })
    };
    let points: Vec<[Ivl; 4]> = match net.weights().zip(net.weighted_points()) {
        Some((weights, own)) => (own.iter().zip(weights))
            .map(|(q, &w)| [up(q, Ivl::from(w)), zero, zero, Ivl::from(w)])
            .collect(),
        None => (net.points().iter())
            .map(|q| [up(q, Ivl::from(1.)), zero, zero, Ivl::from(1.)])
            .collect(),
    };
    let (from, to) = (interval.min(), interval.max());
    let mut cuts: Vec<f64> = (0..PARTS)
        .map(|k| from + (to - from) * f64::from(k) / f64::from(PARTS))
        .chain([to])
        .chain(net.knots().iter().copied().filter(|&k| from < k && k < to))
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut out: Option<Ivl> = None;
    for cut in cuts.windows(2) {
        let &[a, b] = cut else { return None };
        for [h, _, _, w] in
            scx_nurbs::piece_bounds::enclosed_piece(net.knot_vector(), &points, a, b)?
        {
            if w.lo.is_nan() || w.lo <= 0. {
                return None;
            }
            let h = h / w;
            out = Some(out.map_or(h, |o| o.hull(h)));
        }
    }
    let out = out?;
    (out.lo.is_finite() && out.hi.is_finite()).then_some([out.lo, out.hi])
}

/// The greatest height of `e` over the plane through `p` with normal `n`; a collapsed edge is
/// its pole.
pub(super) fn edge_top(
    e: scx_brep::Edge<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<f64> {
    match e.shape() {
        scx_brep::EdgeShape::Collapsed => Some((e.start().point() - p).dot(n)),
        scx_brep::EdgeShape::Curve { .. } => edge_height(e, p, n),
    }
}

/// Whether `q`, a point of the sphere `s` of face `f`, lies inside the face; `None` when that
/// is not proved.
pub(super) fn holds(
    f: scx_brep::Face<'_>,
    s: &scx_surface::Sphere,
    q: scx_num::vector3d::Point3,
    zone: f64,
) -> Option<bool> {
    settled(f.contains_uv(s.invert(q, None).foot().at), f, q, zone)
}

/// [`holds`], given what the trim says of `q`. The face's own seam and poles bound its chart
/// and not the face, so a point on them reads as near the boundary or as nothing at all. It is
/// inside when one of them, as far as it is kept, is nearer to `q` than any edge the face
/// shares with another: the great arc from `q` to that point of the face never leaves the ball
/// about `q` of that radius, so it crosses no such edge.
fn settled(
    read: Option<scx_brep::UvSide>,
    f: scx_brep::Face<'_>,
    q: scx_num::vector3d::Point3,
    zone: f64,
) -> Option<bool> {
    match read {
        Some(scx_brep::UvSide::Inside) => return Some(true),
        Some(scx_brep::UvSide::Outside) => return Some(false),
        Some(scx_brep::UvSide::Near) | None => {}
    }
    // The face lies on both sides of its own seam. An edge with one use is a free border.
    let own = |e: scx_brep::Edge<'_>| {
        e.fins().all(|w| w.face == f.id())
            && (matches!(e.shape(), scx_brep::EdgeShape::Collapsed) || e.fins().count() == 2)
    };
    let mut reach = f64::INFINITY;
    for u in f.uses() {
        let e = u.edge();
        if !own(e) {
            continue;
        }
        for v in [e.start(), e.end()] {
            reach = reach.min((v.point() - q).length());
        }
        if let scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            interval,
        } = e.shape()
            && let scx_num::invert::Inversion::Inside(foot) = c.invert(q, Some(interval))
        {
            reach = reach.min(foot.distance);
        }
    }
    if !reach.is_finite() {
        return None;
    }
    let reach = reach + zone;
    let clear = f
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|&e| !own(e))
        .all(|e| {
            if let scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = e.shape()
            {
                let d = q - c.frame().origin();
                let z = d.dot(c.frame().z().as_vec());
                let across = (d - c.frame().z().as_vec() * z).length() - c.radius().mm();
                return scx_num::fmath::hypot(z, across) > reach;
            }
            e.curve_box().is_some_and(|bx| !bx.contains_point(q, reach))
        });
    clear.then_some(true)
}

enum Cut {
    Section,
    Windows(usize),
}

/// Reserve a traversal of the trim before a B-rep query can
/// populate boundary caches. A face with many surviving loops
/// still pays for their uses when only one opening is edited.
pub(super) fn charge_trim(
    face: scx_brep::Face<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    for lp in face.loops() {
        tick()?;
        for _ in 0..lp.len() {
            tick()?;
        }
    }
    Some(())
}

/// A cap already passing through a side opening. Each curved return
/// joins the cap to a parallel floor between two straight walls. An
/// extension of the *old* cap edge need not exist on that return,
/// especially near a tangency or after reaching the floor. Section
/// the stock instead, but only when the rest is clear of the stroke.
fn side_opening(
    b: &Brep,
    face: scx_brep::Face<'_>,
    (p, n): OutwardPlane,
    target: OutwardPlane,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Cut> {
    if b.lumps().take(2).count() != 1 || face.loops().len() != 1 {
        return None;
    }
    let zone = b.resolution().zone().mm();
    let mut walls = BTreeSet::new();
    let mut returns = BTreeSet::new();
    let mut floors = BTreeSet::new();
    for u in face.uses() {
        tick()?;
        let w = u.edge().fins().find(|f| f.face != face.id())?.face;
        match b.face(w)?.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(n).length() == 0. => (),
            Surface::Plane(t) if t.frame().z().as_vec().dot(n) == 0. => (),
            Surface::Nurbs(_) => {
                returns.insert(w);
                continue;
            }
            _ => return None,
        }
        walls.insert(w);
    }
    if returns.is_empty() {
        return None;
    }
    for &w in &returns {
        tick()?;
        let patch = b.face(w)?;
        if patch.loops().len() != 1 {
            return None;
        }
        let mut sides = BTreeSet::new();
        let mut floor = None;
        for u in patch.uses() {
            tick()?;
            let other = u.edge().fins().find(|f| f.face != w)?.face;
            if walls.contains(&other) {
                sides.insert(other);
            } else if other != face.id() {
                let (q, m) = crate::thin::outward_plane(b.face(other)?)?;
                if m.cross(n).length() != 0.
                    || m.dot(n) <= 0.
                    || (q - p).dot(n) >= -zone
                    || floor.replace(other).is_some_and(|id| id != other)
                {
                    return None;
                }
            }
        }
        if sides.len() != 2 {
            return None;
        }
        floors.insert(floor?);
    }
    for f in b.faces() {
        tick()?;
        if f.id() == face.id() || walls.contains(&f.id()) || returns.contains(&f.id()) {
            continue;
        }
        if floors.contains(&f.id()) && !behind_all(f, &[target], zone, tick)? {
            for u in f.uses() {
                tick()?;
                let other = u.edge().fins().find(|fin| fin.face != f.id())?.face;
                if !walls.contains(&other) && !returns.contains(&other) {
                    return None;
                }
            }
        } else if !behind_all(f, &[target], zone, tick)? {
            return None;
        }
    }
    Some(Cut::Section)
}

fn crosses(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    d: f64,
    target: OutwardPlane,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Cut> {
    let zone = b.resolution().zone().mm();
    let mut pockets = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let round = |f: scx_brep::Face<'_>| {
        let sign = match f.surface() {
            Surface::Sphere(s) => s.sense().sign(),
            Surface::Cylinder(s) => s.sense().sign(),
            Surface::Cone(s) => s.sense().sign(),
            _ => return false,
        };
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    for u in face.uses() {
        tick()?;
        let w = u.edge().fins().find(|f| f.face != face.id())?.face;
        let g = b.face(w)?;
        if matches!(g.surface(), Surface::Nurbs(_) | Surface::Cylinder(_)) {
            return side_opening(b, face, (p, n), target, tick);
        }
        if matches!(g.surface(), Surface::Sphere(_) | Surface::Cone(_)) {
            if !round(g) {
                return None;
            }
            pockets.insert(w);
            continue;
        }
        // A split of the picked plane is a separate patch. A
        // section through both would move an unselected face.
        let (_, wall) = crate::thin::outward_plane(b.face(w)?)?;
        if wall.cross(n).length() <= 64. * f64::EPSILON {
            return None;
        }
        walls.insert(w);
    }

    for &w in &walls {
        tick()?;
        for u in b.face(w)?.uses() {
            tick()?;
            let scx_brep::EdgeShape::Curve {
                curve: curve @ (scx_curve::Curve::Circle(_) | scx_curve::Curve::Ellipse(_)),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if lo >= d - zone || hi <= d + zone {
                continue;
            }
            let f = b.face(u.edge().fins().find(|f| f.face != w)?.face)?;
            if !round(f) {
                return None;
            }
            pockets.insert(f.id());
        }
    }
    // A tolerance-level mouth left at first contact can open again
    // without replacing the plane. Every old inner loop must be a
    // window onto a distinct sphere, away from its equator.
    let mut near = BTreeSet::new();
    let mut isolated = pockets.len() + 1 == face.loops().len();
    if isolated {
        'rims: for lp in face.loops().skip(1) {
            tick()?;
            let mut wall = None;
            for u in lp.uses() {
                tick()?;
                for fin in u.edge().fins() {
                    tick()?;
                    if fin.face != face.id()
                        && wall.replace(fin.face).is_some_and(|id| id != fin.face)
                    {
                        isolated = false;
                        break 'rims;
                    }
                }
            }
            let Some((id, Surface::Sphere(s))) =
                wall.and_then(|id| Some((id, b.face(id)?.surface())))
            else {
                isolated = false;
                break;
            };
            let h = (p - s.frame().origin()).dot(n);
            isolated = pockets.contains(&id)
                && near.insert(id)
                && h >= s.radius().mm() - zone
                && h + d > zone;
            if !isolated {
                break;
            }
        }
    }
    // A round cavity can first meet the plane in its interior, with no
    // old rim to follow. Test the support point on the *trimmed* sphere
    // and its projection on the selected face, not just their boxes.
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    charge_trim(face, tick)?;
    let bounds = face.bounding_box()?;
    let swept = bounds.union(scx_num::extent3d::Extent3d::from_corners(
        bounds.min() + n * d,
        bounds.max() + n * d,
    )?);
    // At planning time the face tree may not exist yet. Inspect
    // supports one at a time rather than building an index and a
    // list of all hits before a small allowance can stop the scan.
    for f in b.faces() {
        tick()?;
        let Surface::Sphere(s) = f.surface() else {
            continue;
        };
        if pockets.contains(&f.id()) || !round(f) {
            continue;
        }
        let pole = s.frame().origin() + n * s.radius().mm();
        let h = (pole - p).dot(n);
        if !(h < -zone && h > d + zone && swept.contains_point(pole, zone)) {
            continue;
        }
        charge_trim(f, tick)?;
        let held = holds(f, s, pole, zone);
        if held == Some(false) {
            continue;
        }
        charge_trim(face, tick)?;
        if face.contains_uv(plane.invert(pole, None).foot().at) == Some(scx_brep::UvSide::Inside) {
            pockets.insert(f.id());
            // The section finds out for itself whether the ball is there. A window needs it proved.
            isolated &= held.is_some();
        }
    }
    // Keep an ordinary bevel on its own local path unless the
    // section also encounters the curved recess behind it.
    let mut curved = false;
    for &id in &pockets {
        tick()?;
        if b.face(id)
            .is_some_and(|f| !matches!(f.surface(), Surface::Cone(_)))
        {
            curved = true;
            break;
        }
    }
    if !curved || b.lumps().take(2).count() != 1 {
        return None;
    }
    // Linear height on a plane peaks on its boundary. The interior
    // of an inward-facing round wall cannot support the solid.
    for f in b.faces() {
        tick()?;
        if pockets.contains(&f.id()) {
            // An edge between two inward round walls has no planar
            // neighbour to check it. Bound that ridge here instead.
            for u in f.uses() {
                tick()?;
                // A window stands clear of every edge but its old rim. One that takes in a
                // seam or a pole cuts that edge, as the section does.
                if isolated && !u.edge().fins().any(|fin| fin.face == face.id()) {
                    isolated = edge_top(u.edge(), p, n).is_some_and(|h| h < d - zone);
                }
                if u.edge()
                    .fins()
                    .any(|fin| fin.face != f.id() && pockets.contains(&fin.face))
                    && edge_height(u.edge(), p, n)? > zone
                {
                    return None;
                }
            }
            continue;
        }
        let local = f.id() == face.id() || walls.contains(&f.id());
        if !local {
            charge_trim(f, tick)?;
            if f.bounding_box()
                .is_some_and(|bx| bx.span_along(p, n)[1] < d - zone)
            {
                continue;
            }
        }
        // A trimmed cone is ruled. Even if its world box reaches
        // into the sweep, height along each generator is linear.
        if !matches!(f.surface(), Surface::Plane(_) | Surface::Cone(_)) {
            return None;
        }
        for u in f.uses() {
            tick()?;
            let hi = edge_height(u.edge(), p, n)?;
            if hi > zone || (!local && hi >= d - zone) {
                return None;
            }
        }
    }
    if isolated {
        // The edit in place takes the windows off and makes them again. A recess that hangs on
        // the rest of the body by nothing else (a buried one) would be a shell of its own in
        // between: that is the section's work.
        let mut left = pockets.clone();
        let mut seen = BTreeSet::from([face.id()]);
        let mut next = vec![face.id()];
        while !left.is_empty()
            && let Some(at) = next.pop()
        {
            for u in b.face(at)?.uses() {
                tick()?;
                for fin in u.edge().fins() {
                    let window =
                        at == face.id() && pockets.contains(&fin.face) || fin.face == face.id();
                    if !window && seen.insert(fin.face) {
                        left.remove(&fin.face);
                        next.push(fin.face);
                    }
                }
            }
        }
        isolated = left.is_empty();
    }
    Some(if isolated {
        Cut::Windows(pockets.len())
    } else {
        Cut::Section
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::{Point3, Vec3},
    };

    /// Finding a face again after the first of two steps ends at the entry a stop comes on, and at
    /// the one a grant ends on.
    #[test]
    fn a_stop_ends_the_reading_of_a_step_s_records_where_it_comes() {
        use scx_num::budget::{Budget, Stop};
        let doc = Document::default();
        let body = scx_make::block(
            &Frame::WORLD,
            [Length::from_mm(10.); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let id = body.faces().next().unwrap().id();
        let mut changes = scx_brep::Changes::default();
        changes.faces.removed = (100..140).map(FaceId::from_raw).collect();
        let done = Done::<Moved>::new(body, changes, Report::empty(0));
        let read = |grant: u64, stopped: bool| {
            let stop = Stop::new();
            if stopped {
                stop.set();
            }
            let settings = scx_brep::op::Settings::new();
            let mut scratch = scx_brep::op::Scratch::new();
            let trace = scx_brep::op::NoTrace;
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let mut budget = Budget::new(grant);
            let out = kept_alone(&done, id, &mut cx, &mut budget);
            (out, budget.used())
        };
        let (out, used) = read(40, false);
        assert!(matches!(out, Ok(Some(f)) if f == id));
        assert_eq!(used, 40);
        for grant in 0..40 {
            let (out, _) = read(grant, false);
            assert!(matches!(out, Err(OffsetError::Exhausted)), "{grant}");
        }
        let (out, used) = read(40, true);
        assert!(matches!(out, Err(OffsetError::Stopped)));
        assert_eq!(used, 0);
    }

    /// A bar about z of radius 10 between z = -10 and 10, behind every plane of `cuts`: its
    /// normal's angle about z and over the horizontal, in degrees, and how far out it stands
    /// at the top.
    fn cut_bar(cuts: &[[f64; 3]], cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(0., 0., -10.), Vec3::Z, Vec3::X).unwrap();
        let mut b = scx_make::cylinder(&at, mm(10.), mm(20.), cx).unwrap().body;
        for &[turn, up, out] in cuts {
            let (s, c) = scx_num::fmath::sin_cos(turn.to_radians());
            let (high, flat) = scx_num::fmath::sin_cos(up.to_radians());
            let n = Vec3::new(c * flat, s * flat, high);
            let x = Vec3::new(-s, c, 0.);
            let corner = Point3::new(c * out, s * out, 10.) - x * 40. - n.cross(x) * 40.;
            let tool = Frame::new(corner, n, x).unwrap();
            let tool = scx_make::block(&tool, [80., 80., 40.].map(mm), cx).unwrap();
            b = scx_boolean::boolean(&b, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    }

    fn top(b: &Brep) -> FaceId {
        let up = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(_, n)| (n - Vec3::Z).length() < 1e-12)
        };
        b.faces().find(up).unwrap().id()
    }

    /// Every chord is read against every cut. Each pair is paid for before it is read, whether
    /// none comes near or only the last one does.
    #[test]
    fn each_chord_pays_for_each_cut_it_is_read_against() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        // Flats and sloping cuts by turns, each its own way in; an arc is left.
        let cuts: Vec<_> = (0..12_u32)
            .map(|i| {
                let i = f64::from(i);
                let up = if i % 2. == 0. { 0. } else { 20. };
                [i * 25., up, 9.8 + 0.007 * i]
            })
            .collect();
        let b = cut_bar(&cuts, cx);
        let id = top(&b);
        // The strokes that bring a chord's end onto a cut, by the order the pairs are read in.
        let mut chords = Vec::new();
        let mut slopes = Vec::new();
        for u in b.face(id).unwrap().uses() {
            let e = u.edge();
            let f = e.fins().find(|f| f.face != id).unwrap().face;
            let Some((q, m)) = b.face(f).unwrap().outward_flat() else {
                continue;
            };
            if m.z.abs() < 1e-9 {
                chords.push([e.start().point(), e.end().point()]);
            } else {
                slopes.push((q, m));
            }
        }
        let pairs = u32::try_from(chords.len() * slopes.len()).unwrap();
        assert_eq!(pairs, 36);
        let (q, m) = *slopes.last().unwrap();
        // Just under the resolution off it, where the new corner is not the old one.
        let last = chords
            .last()
            .unwrap()
            .map(|v| ((q - v).dot(m) + 9.9e-6) / m.z);
        let hit = last[0].min(last[1]);
        for (d, near) in [(1e-3, false), (hit, true)] {
            let run = |grant: u32| {
                let mut asked = 0;
                let out = clipped_end(&b, id, d, None, &mut || {
                    asked += 1;
                    (asked <= grant).then_some(())
                });
                (out, asked)
            };
            let (out, all) = run(u32::MAX);
            assert_eq!(out.is_some(), near, "{d}: {out:?}");
            assert!(all >= pairs + 25, "{d}: {all}");
            // The scan ends where the grant does, or a stop is seen, and answers nothing.
            for grant in 0..all {
                assert_eq!(run(grant), (None, grant + 1), "{d}");
            }
        }
    }

    /// The same planes, written about points far along them, put the ends as near to the cut.
    #[test]
    fn where_a_plane_is_written_from_does_not_move_a_chord() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = cut_bar(&[[0., 70., 3.], [90., 0., 8.]], cx);
        let id = top(&b);
        let far = Vec3::Y * 1_073_741_824.;
        let about = |s: &Surface| {
            let Surface::Plane(p) = s else { panic!() };
            let f = p.frame();
            let f = Frame::new(f.origin() + far, f.z().as_vec(), f.x().as_vec()).unwrap();
            Surface::Plane(scx_surface::Plane::new(f))
        };
        let slope = b
            .faces()
            .find(|f| {
                f.outward_flat()
                    .is_some_and(|(_, n)| n.x > 0.1 && n.z > 0.1)
            })
            .unwrap()
            .id();
        let mut edit = b.edit();
        let face = edit.face_mut(slope).unwrap();
        face.surface = about(&face.surface);
        edit.write_pcurves_fitting(
            slope,
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        let (moved, _) = edit.finish(&doc).unwrap();
        let (s, c) = scx_num::fmath::sin_cos(20_f64.to_radians());
        // The flat's chord ends at x = -6 and 6; the cut crosses the top at x = 3.
        let mut seen = BTreeSet::new();
        for corner in [-3. * s / c, 9. * s / c] {
            for over in [-2e-3, -2e-5, -1.2e-5, -8e-6, 8e-6, 1.2e-5, 2e-5, 2e-3] {
                let d = corner + over / c;
                let up = scx_num::math::Affine::translation(Vec3::Z * d);
                let to = b.face(id).unwrap().surface().transformed(&up).unwrap().0;
                let read =
                    |b: &Brep, to: Option<&Surface>| clipped_end(b, id, d, to, &mut || Some(()));
                let want = read(&b, None);
                let near = !matches!(want, None | Some(Clipped::Cut));
                assert_eq!(near, over.abs() < 1e-5, "{d}: {want:?}");
                seen.insert(format!("{want:?}"));
                for body in [&b, &moved] {
                    for to in [None, Some(&to), Some(&about(&to))] {
                        assert_eq!(read(body, to), want, "{over} from {corner}");
                    }
                }
            }
        }
        assert!(seen.len() > 2, "{seen:?}");
    }

    #[test]
    fn an_inward_section_must_match_the_clearance_plane() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = scx_make::block(&Frame::WORLD, [Length::from_mm(10.); 3], cx)
            .unwrap()
            .body;
        let centre = Point3::new(5., 5., 10.);
        let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::sphere(&frame, Length::from_mm(2.), cx)
            .unwrap()
            .body;
        let body = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let id = body
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.z > 0.99))
            .unwrap()
            .id();
        // The inward and outward scans both honour a stop before the
        // first constructor, even if they would decline this face.
        // The outward scan takes a single loop. The top has two.
        let wall = body
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.x > 0.99))
            .unwrap()
            .id();
        for (id, d) in [(id, -0.5), (wall, 0.5)] {
            let ask = super::super::Request::Motion(Motion::Offset(Length::from_mm(d)));
            let mut low = PlainCx::with_budget(1);
            assert!(matches!(
                recess(&body, id, ask, None, &mut low.cx(&doc)),
                Err(OffsetError::Exhausted)
            ));
            assert_eq!(low.charged(), 2);
            let mut stopped = PlainCx::new();
            let cx = &mut stopped.cx(&doc);
            cx.stop.set();
            assert!(matches!(
                recess(&body, id, ask, None, cx),
                Err(OffsetError::Stopped)
            ));
            assert_eq!(stopped.charged(), 0);
        }
        for tilt in [0., 1e-14] {
            let frame = Frame::new(
                centre - Vec3::Z * 0.5 - Vec3::X * if tilt > 0. { 1e14 } else { 2. },
                Vec3::Z + Vec3::X * tilt,
                Vec3::Y,
            )
            .unwrap();
            let target = Surface::Plane(scx_surface::Plane::new(frame));
            let with = [(id, target.clone())];
            let out = recess(
                &body,
                id,
                super::super::Request::Supports(&with),
                Some(&target),
                cx,
            )
            .unwrap();
            assert_eq!(out.is_some(), tilt == 0.);
        }
    }

    /// The upper cap of a ball of 5, cut off at z = 3: it keeps its pole and its seam down to the
    /// rim. A trim that cannot tell leaves only the edges to go by. The seam and the pole show the
    /// points on and beside them to be inside, and say nothing of the ball below the rim.
    #[test]
    fn an_undecided_point_is_inside_only_beside_the_seam_the_face_keeps() {
        use scx_brep::{EdgeShape, UvSide};

        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let ball = scx_make::sphere(&Frame::WORLD, Length::from_mm(5.), cx)
            .unwrap()
            .body;
        let under = Frame::new(Point3::new(-10., -10., -10.), Vec3::Z, Vec3::X).unwrap();
        let under = scx_make::block(&under, [20., 20., 13.].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let cap = scx_boolean::boolean(&ball, &under, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let f = cap
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let seam = f
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { .. }) && e.fins().all(|w| w.face == f.id())
            })
            .unwrap();
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            interval,
        } = seam.shape()
        else {
            panic!("the seam is a meridian")
        };
        let middle = c.point(0.5 * (interval.min() + interval.max()));
        assert!(middle.z > 3.5 && middle.z < 4.9);
        let zone = cap.resolution().zone().mm();
        let pole = Point3::new(0., 0., 5.);
        for read in [None, Some(UvSide::Near)] {
            let at = |q| settled(read, f, q, zone);
            assert_eq!(at(middle), Some(true));
            assert_eq!(at(pole), Some(true));
            // Below the rim, on the meridian the seam ran along and on the one across from it.
            let (x, y) = (middle.x, middle.y);
            let out = 4. / scx_num::fmath::hypot(x, y);
            for (k, z) in [(out, -3.), (-out, -3.), (0., -5.)] {
                assert_eq!(at(Point3::new(x * k, y * k, z)), None);
            }
            // On the rim, at the seam's own end.
            assert_eq!(at(Point3::new(x * out, y * out, 3.)), None);
        }
        // What the trim proves stands.
        for (read, inside) in [(UvSide::Inside, true), (UvSide::Outside, false)] {
            assert_eq!(settled(Some(read), f, middle, zone), Some(inside));
        }
    }

    /// Control points far from the piece asked for round by their size, not by the piece's: the
    /// heights hold the curve all the same (t2 1310M). Two quadratics with points 2^44 out, cut to
    /// 8 at the middle. The first is 2^-16.5 over its plane all along; the second touches its
    /// plane at the middle. A rim of a turned bar is held closely.
    #[test]
    fn the_heights_of_a_net_hold_it_where_its_points_are_far() {
        use scx_num::extent1d::Extent1d;
        let far = f64::from(1 << 22) * f64::from(1 << 22);
        let half = std::f64::consts::FRAC_1_SQRT_2;
        for (b, z, truth) in [
            (0., 1. / 65536., 1. / 65536. * half),
            (1. / 2048., 1. / 4096., 0.),
        ] {
            let knots = scx_nurbs::KnotVector::new(2, vec![0., 0., 0., far, far, far]).unwrap();
            let points = vec![[-far, 0., -far], [0., 1., b], [far, 0., far]];
            let net = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let over = Extent1d::new(0.5 * far - 4., 0.5 * far + 4.).unwrap();
            for side in [1., -1.] {
                let n = Vec3::new(half, 0., -half) * side;
                let [lo, hi] = net_heights(&net, over, Point3::new(0., 0., z), n).unwrap();
                let truth = truth * side;
                assert!(lo <= truth && truth <= hi, "{lo} {truth} {hi}");
            }
        }
        let z = Vec3::new(1., 2., 3.);
        let at = Frame::new(Point3::new(30., -20., 10.), z, Vec3::X).unwrap();
        let rim = scx_curve::Circle::new(at, Length::from_mm(11.), Sense::Forward).unwrap();
        let over = Extent1d::new(0.3, 5.).unwrap();
        let net = scx_curve::Curve::Circle(rim).nurbs_over(over).unwrap();
        let [lo, hi] = net_heights(&net, over, at.origin(), at.z().as_vec()).unwrap();
        assert!(lo <= 0. && hi >= 0. && hi - lo < 1e-11, "{lo} {hi}");
    }
}
