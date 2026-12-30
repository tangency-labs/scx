// Written for solidcorex. Apache-2.0.
//! Flux along a surface's own axis (#825). In that frame the field for a volume
//! moment is x^a y^b z^(c+1) / (c+1) along z. A wall parallel to z and a floor
//! at z = 0 contribute exactly zero. In world coordinates a tilted floor and a
//! narrow band can each contribute more than the entire volume by many orders
//! of magnitude. Put zero height on the floor, even when the cone was built
//! from its apex. Turn the moments only after integrating the local field.

use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceSide, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::cert::Recorded;
use scx_num::frame::{AXIS_TOLERANCE, Frame};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Sphere, Surface};

use crate::body::volume_sign;
use crate::closure;
use crate::face::{FaceIntegral, debt};
use crate::integrand::{MONOMIALS, Set};
use crate::kronrod::MAX_COMPONENTS;
use crate::moved::{off_rigid, times, turned};
use crate::rounding::gamma;
use crate::spec::Sym3;

/// The one face carrying the flux, in its own chart. All other faces still
/// contribute to the surface integrals.
pub(crate) struct Axial {
    pub(crate) id: FaceId,
    pub(crate) frame: Frame,
    /// Height in the original frame at which the field vanishes.
    pub(crate) level: f64,
    /// How far the stored floor can stand from the zero of the field.
    floor_error: f64,
    /// The highest any point of the body stands from the zero of the field, where a use of it
    /// records a gap; zero for a body with none. What a face's strips can carry of the volume is
    /// their area times this.
    stands: f64,
    surface: Surface,
    size: f64,
    /// The farthest two points of the body can be apart, by the ball or by its box.
    reach: f64,
}

impl Axial {
    /// The patch, if the body is measured so. `step` is asked before each face and each use read,
    /// whatever the answer: a unit of work, and where to stop.
    pub(crate) fn of<E>(
        body: &Brep,
        mut step: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let mut found = None;
        for f in body.faces() {
            step()?;
            let frame = match f.surface() {
                Surface::Cone(c) => *c.frame(),
                Surface::Sphere(s) => *s.frame(),
                _ => continue,
            };
            found = Some((f, frame));
            break;
        }
        let Some((f, frame)) = found else {
            return Ok(None);
        };
        let axis = *frame.z();
        let sphere = matches!(f.surface(), Surface::Sphere(_));

        let shells = |g: Face<'_>| {
            let a = g.shell(FaceSide::Front).id();
            let b = g.shell(FaceSide::Back).id();
            (a.min(b), a.max(b))
        };
        let pair = shells(f);
        let mut wall = false;
        let mut floor = None;
        for g in body.faces() {
            step()?;
            if volume_sign(g) == 0.0 || shells(g) != pair {
                return Ok(None);
            }
            if g.id() == f.id() {
                continue;
            }
            match g.surface() {
                Surface::Plane(p) => {
                    let n = *p.frame().z();
                    if sphere && n.dot(axis).abs() <= AXIS_TOLERANCE {
                        wall = true;
                    } else if n != axis && n != -axis {
                        return Ok(None);
                    } else {
                        let at = p.frame().origin();
                        // Only one level can have zero flux. Keep the sphere's
                        // equator and leave distinct caps to the general integral.
                        if (sphere && at != frame.origin())
                            || floor.is_some_and(|(_, prev)| prev != at)
                        {
                            return Ok(None);
                        }
                        floor = Some((g.id(), at));
                    }
                }
                Surface::Cylinder(c) if !sphere => {
                    let n = *c.frame().z();
                    if n != axis && n != -axis {
                        return Ok(None);
                    }
                    wall = true;
                }
                _ => return Ok(None),
            }
        }
        if !wall {
            return Ok(None);
        }
        // A gap recorded on a use or its edge leaves a strip between the faces, no wider than the
        // gap and as long as the edge. In this frame no more flows through it than its area times
        // the height it stands at. Inspect each use once, including its edge.
        let mut strips = 0.0_f64;
        let mut charted = false;
        let offset = floor.filter(|&(_, at)| at != frame.origin());
        let mut rim = None;
        for g in body.faces() {
            for u in g.uses() {
                step()?;
                let of = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
                let gap = of(u.bound()) + of(u.edge().accuracy());
                if gap > 0.0 {
                    let Some(length) = length(u.edge()) else {
                        return Ok(None);
                    };
                    strips += strip_area(gap, length);
                }
                if let Some((cap, _)) = offset
                    && g.id() == f.id()
                    && rim.is_none()
                {
                    let mut fins = u.edge().fins();
                    if fins.len() == 2 && fins.any(|fin| fin.face == cap) {
                        rim = Some(u.start_uv().y);
                    }
                }
                charted |= g.id() == f.id()
                    && matches!(
                        u.geom(),
                        UseGeom::Pcurve {
                            curve: Curve2::OnChart(_),
                            ..
                        }
                    );
            }
        }
        if sphere && !charted {
            return Ok(None);
        }
        let floor = match (offset, rim) {
            (Some((_, at)), Some(v)) => Some((at, v)),
            (Some(_), None) => return Ok(None),
            (None, _) => None,
        };
        let Some(mut own) = Self::patch(body, f, frame, floor) else {
            return Ok(None);
        };
        if strips > 0.0 {
            let Some(height) = own.height(f) else {
                return Ok(None);
            };
            own.stands = height;
            // Read in the world a flux rounds by the size of the coordinates times the box's
            // sides. Where the strips can carry more than that, as beside an ordinary body, the
            // usual closure along them is the closer reading, and is taken instead.
            if strips * height > in_world(body) {
                return Ok(None);
            }
        }
        Ok(Some(own))
    }

    /// No point of the body stands farther from the floor along the axis: the walls run between
    /// the floor and the patch's trims.
    fn height(&self, f: Face<'_>) -> Option<f64> {
        Some(match &self.surface {
            Surface::Cone(c) => {
                let v = f.uv_box()?.y_interval();
                let at = |v: f64| (v * c.sense().sign() - self.level).abs();
                at(v.min()).max(at(v.max())) + self.floor_error
            }
            _ => self.size,
        })
    }

    /// The shared rim gives the floor's height h in the cone chart. Moving the
    /// local cone back by h keeps the trims unchanged. Since the cylinder walls
    /// project to zero, the cap and cone have opposite signed projected areas.
    /// The cone's integral of (z - h) therefore includes the cap's share of
    /// the volume without subtracting two large integrals. Higher moments use
    /// the same zero height and move back with the reference.
    fn patch(body: &Brep, f: Face<'_>, frame: Frame, floor: Option<(Point3, f64)>) -> Option<Self> {
        let sides = body.bounding_box()?;
        let mut reach = (sides.max() - sides.min()).length();
        let (surface, size, level) = match f.surface() {
            Surface::Cone(c) => {
                let h = floor.map_or(0.0, |(_, v)| v * c.sense().sign());
                let at = Frame::WORLD.offset(-h)?;
                let local = Cone::new(at, c.radius(), c.half_angle(), c.sense()).ok()?;
                // The radius at the frame origin can be zero or arbitrarily
                // far from the radii of the band we actually integrate.
                (Surface::Cone(local), f.bounding_box()?.max_length(), h)
            }
            Surface::Sphere(c) => {
                let local = Sphere::new(Frame::WORLD, c.radius(), c.sense()).ok()?;
                let diameter = 2.0 * c.radius().mm();
                reach = reach.min(diameter);
                (Surface::Sphere(local), diameter, 0.0)
            }
            _ => return None,
        };
        let zero = if level == 0.0 {
            frame
        } else {
            frame.offset(level)?
        };
        let floor_error = floor.map_or(0.0, |(at, _)| {
            // Residual height, including the subtraction and dot product,
            // and the product and sum that located zero in world coordinates.
            let gap = at - zero.origin();
            gap.dot(*frame.z()).abs()
                + gamma(6) * gap.length()
                + gamma(2) * (frame.origin().to_vec().length() + level.abs())
        });
        (size > 0.0 && size.is_finite() && floor_error.is_finite()).then(|| Self {
            id: f.id(),
            frame: zero,
            level,
            floor_error,
            stands: 0.0,
            surface,
            size,
            reach,
        })
    }

    pub(crate) fn native(&self, face: Face<'_>) -> Option<(&Surface, f64)> {
        (face.id() == self.id).then_some((&self.surface, self.size))
    }

    /// Whether `face` is the patch and a use of the body records a gap: the patch's trims alone
    /// then say nothing of how its edges stand, and its area is read in the world as well
    /// ([`Self::close`]).
    pub(crate) fn open(&self, face: Face<'_>) -> bool {
        self.stands > 0.0 && face.id() == self.id
    }

    /// Takes from `world`, the patch's area read in the world and closed onto its edges, all that
    /// is of the area and its edges. After [`Self::restore`], which takes the strips' share of the
    /// volume from them.
    pub(crate) fn close(set: Set, world: &FaceIntegral, r: &mut FaceIntegral) {
        r.gaps_proved &= world.gaps_proved;
        if set.area_terms() > 0 {
            (r.value[0], r.error[0]) = (world.value[0], world.error[0]);
            r.edges = world.edges;
            r.area_owed = world.area_owed;
        }
        r.owed = debt(r.owed, world.owed);
    }

    /// `strips` is the area of the strips between `face`'s trims and its edges, each as wide as its
    /// gap is recorded or was seen.
    ///
    /// Keep a passive wall's area terms. On the active face restore the
    /// integrals in world axes. Gives the way from `about` to the point they are
    /// then about, for the usual shift.
    pub(crate) fn restore(
        &self,
        face: Face<'_>,
        set: Set,
        about: Point3,
        strips: f64,
        r: &mut FaceIntegral,
    ) -> Vec3 {
        let active = face.id() == self.id;
        let start = set.volume_start();
        if active && self.floor_error > 0.0 {
            // Before discarding the constant flux, use it for the cap's
            // projected area. The cylinder walls project to zero. Charging
            // the entire disc would include the empty bore.
            let area = match set {
                Set::Volume => r.value[0].abs() + r.error[0],
                Set::Full => r.value[4].abs() + r.error[4],
                Set::Area => 0.0,
            };
            let d = self.floor_error;
            let reach = self.reach + d;
            for (e, k) in r.error.iter_mut().zip(set.powers()).skip(start) {
                if k > 0 {
                    *e += (1..k).fold(d * area, |a, _| a * reach);
                }
            }
        }
        for (i, (v, e)) in r.value.iter_mut().zip(&mut r.error).enumerate().skip(start) {
            // The terms with z exponent zero sum to zero over the closed
            // boundary. Shifting a single open patch would reintroduce them.
            let constant = match set {
                Set::Full => MONOMIALS.get(i - start).is_some_and(|p| p[2] == 0),
                _ => i == start,
            };
            if !active || constant {
                *v = 0.0;
                *e = 0.0;
            }
        }
        if self.stands > 0.0 && strips > 0.0 {
            // No more passes through a strip than its area times the height it stands at, each
            // further degree of a moment at most `reach` more. A patch's area moments lack its
            // strips too; a passive face's are closed as ever.
            for (i, (e, k)) in r.error.iter_mut().zip(set.powers()).enumerate() {
                if i >= start && k > 0 {
                    *e += (1..k).fold(strips * self.stands, |a, _| a * self.reach);
                } else if i < start && active {
                    *e += (0..k).fold(strips, |a, _| a * self.reach);
                }
            }
        }
        if !active {
            // A plane nominally parallel to the field can be off square
            // by the rounding of its axes. Bound its residual flux by its
            // projected area times the reach, with one more reach per
            // degree. The body reaches the height of the chart origin, so no height is
            // over its reach. A level floor uses the chart origin itself.
            if let Surface::Plane(p) = face.surface() {
                let n = *p.frame().z();
                let z = *self.frame.z();
                if n != z && n != -z {
                    let d = self.reach;
                    let area = if set == Set::Full {
                        r.value[0].abs() + r.error[0]
                    } else {
                        d * d
                    };
                    let projected = (n.dot(z).abs() + gamma(16)) * area;
                    let powers = set.powers();
                    for (e, k) in r.error.iter_mut().zip(powers).skip(start) {
                        if k > 0 {
                            *e += (0..k).fold(projected, |x, _| x * d);
                        }
                    }
                }
            }
            return r.reference - about;
        }
        let from = self.frame.origin() - about;
        let at = r.reference - Point3::ORIGIN;
        let axes = [*self.frame.x(), *self.frame.y(), *self.frame.z()];
        let extra = 2.0 * off_rigid(axes) + gamma(24);
        if set == Set::Volume {
            r.error[1] += extra * r.value[1].abs();
            // The volume's own shift is of a closed boundary's constant term, zero here.
            return from;
        }
        let [x, y, z] = axes;
        let to = from + x * at.x + y * at.y + z * at.z;
        let rows = [
            Vec3::new(x.x, y.x, z.x),
            Vec3::new(x.y, y.y, z.y),
            Vec3::new(x.z, y.z, z.z),
        ];
        for (e, v) in r.error.iter_mut().zip(r.value) {
            *e += extra * (v.abs() + *e);
        }
        turn(rows, &mut r.value);
        turn(rows.map(|v| v.map(f64::abs)), &mut r.error);
        // The two ways may cancel: what their sum rounds is a move of the reference.
        let d = gamma(8) * (from.length() + at.length()) + self.floor_error;
        if self.floor_error > 0.0 || at != Vec3::new(0.0, 0.0, 0.0) {
            lever(d, r);
        }
        to
    }
}

/// The area of a strip no wider than `gap` along an edge `length` long, its two ends, where the
/// trims need not meet, included.
pub(crate) fn strip_area(gap: f64, length: f64) -> f64 {
    gap * (length + 4.0 * gap)
}

/// The length of a line, circle or ellipse arc, rounded up; `None` for any other edge.
fn length(edge: Edge<'_>) -> Option<f64> {
    match edge.shape() {
        EdgeShape::Collapsed => Some(0.0),
        EdgeShape::Curve { curve, interval } => {
            let (a, b) = (interval.min(), interval.max());
            matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
                .then(|| closure::speed_of(curve, a, b) * (b - a) * (1.0 + gamma(8)))
        }
    }
}

/// The rounding of a flux read in world coordinates, at least: one of the farthest coordinate
/// times the area of the box's largest side.
fn in_world(body: &Brep) -> f64 {
    body.bounding_box().map_or(0.0, |b| {
        let side = b.max_length();
        let far = b.max().to_vec().max_dimension();
        f64::EPSILON * far.max(b.min().to_vec().max_dimension()).max(side) * side * side
    })
}

/// What a reference off by `d` along each axis adds to the errors: `d` times the moment a degree
/// lower, with the field's power of `z`.
fn lever(d: f64, r: &mut FaceIntegral) {
    let (v, e) = (&r.value, &r.error);
    let volume = v[7].abs() + e[7];
    let first = (v[10].abs() + e[10])
        .max(v[12].abs() + e[12])
        .max(v[13].abs() + e[13]);
    let area = d * (v[0].abs() + e[0]);
    let second = 3.0 * d * (2.0 * first + d * volume);
    for (i, e) in r.error.iter_mut().enumerate() {
        *e += match i {
            1..=3 => area,
            10 | 12 | 13 => 2.0 * d * volume,
            16.. => second,
            _ => 0.0,
        };
    }
}

/// Area moment, volume moment and second moment in the order of
/// `integrand::MONOMIALS`. Divide out the field's power of z before
/// the turn, and put it back for the binomial shift.
fn turn(rows: [Vec3; 3], v: &mut [f64; MAX_COMPONENTS]) {
    let a = times(rows, Vec3::new(v[1], v[2], v[3]));
    (v[1], v[2], v[3]) = (a.x, a.y, a.z);
    let f = times(rows, Vec3::new(v[10], v[12], v[13] / 2.0));
    (v[10], v[12], v[13]) = (f.x, f.y, 2.0 * f.z);
    let s = Sym3 {
        xx: v[16],
        xy: v[18],
        zx: v[19] / 2.0,
        yy: v[21],
        yz: v[22] / 2.0,
        zz: v[23] / 3.0,
    };
    let t = turned(rows, s);
    (v[16], v[18], v[19]) = (t.xx, t.xy, 2.0 * t.zx);
    (v[21], v[22], v[23]) = (t.yy, 2.0 * t.yz, 3.0 * t.zz);
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

    use std::sync::Arc;

    use scx_brep::op::Scratch;
    use scx_brep::{Brep, Document};
    use scx_curve::Circle;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Basis;
    use scx_num::units::{Accuracy, Length};
    use scx_testkit::bodies::made::bored_cone;

    use super::*;
    use crate::error::MassError;
    use crate::{MassSpec, RelAccuracy, mass, volume};

    /// A bored cone on its floor, its rims cut into `cuts` more pieces each, with a gap recorded on the
    /// last edge where `gap` says.
    fn body(cuts: u32, gap: bool) -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let whole = bored_cone(&Frame::WORLD, mm(5.0), mm(2.0), mm(4.0), &doc).unwrap();
        let mut d = whole.clone().into_draft();
        let rims: Vec<_> = whole
            .edges()
            .filter(|e| e.start().id() == e.end().id())
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { interval, .. } => Some((e.id(), *interval)),
                EdgeShape::Collapsed => None,
            })
            .collect();
        assert_eq!(rims.len(), 3);
        let mut last = rims[2].0;
        for (id, over) in rims {
            for i in (1..=cuts).rev() {
                let k = f64::from(i) / f64::from(cuts + 1);
                last = d
                    .split_edge(id, over.min() + k * (over.max() - over.min()))
                    .unwrap()
                    .1;
            }
        }
        if gap {
            d.edge_mut(last).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(1e-3)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        d.finish_unoriented(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// Read the very same face once about each rim. Its flux changes by the
    /// difference in height times the projected area, even on a warm memo.
    #[test]
    fn the_flux_zero_is_part_of_the_face_key() {
        let b = body(0, false);
        let f = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap();
        let read = |scratch: &mut Scratch, h| {
            let floor = Some((Point3::new(0.0, 0.0, h), h));
            let axial = Axial::patch(&b, f, Frame::WORLD, floor).unwrap();
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut meter = crate::kronrod::Meter::new(&mut budget, &stop);
            crate::memo::integrate_on(f, Set::Volume, 1e-9, scratch, &mut meter, axial.native(f))
                .unwrap()
        };
        let mut warm = Scratch::new();
        let base = read(&mut warm, 0.0);
        let top = read(&mut warm, 4.0);
        assert_eq!(top.value, read(&mut Scratch::new(), 4.0).value);
        let change = 4.0 * core::f64::consts::PI * (25.0 - 4.0);
        assert!((base.value[1] - top.value[1] - change).abs() <= base.error[1] + top.error[1]);
    }

    /// A cone's rim standing `4e-10` off its surface, near the origin, where the body is read in the
    /// world, and ten kilometres up its axis, where its flux is read about the floor. Both say how far
    /// the edges are off, as [`crate::area`] does, and close the area onto them. The strip beside the
    /// rim counts at the gap that is there, though its record says less.
    #[test]
    fn a_rim_off_the_cone_is_told_wherever_the_flux_is_read() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let acc = RelAccuracy::new(1e-8).unwrap();
        let read = |z: f64, off: f64, record: f64| {
            let frame = Frame::WORLD.offset(z).unwrap();
            let whole = bored_cone(&frame, mm(5.0), mm(2.0), mm(4.0), &doc).unwrap();
            let b = if off == 0.0 {
                whole
            } else {
                let mut d = whole.clone().into_draft();
                let rim = whole
                    .edges()
                    .find_map(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            interval,
                        } if c.radius().mm() == 5.0 => Some((e.id(), *c, *interval)),
                        _ => None,
                    })
                    .unwrap();
                let (id, c, interval) = rim;
                let wider = Circle::new(*c.frame(), mm(5.0 + off), c.sense()).unwrap();
                let edge = d.edge_mut(id).unwrap();
                edge.shape = EdgeShape::Curve {
                    curve: Curve::Circle(wider),
                    interval,
                };
                edge.accuracy = Some(Arc::new(Recorded {
                    acc: Accuracy::new(mm(record)).unwrap(),
                    basis: Basis::Measured,
                }));
                d.finish(&doc).map_err(|u| u.cause).unwrap().0
            };
            let own = Axial::of(&b, || Ok::<(), ()>(())).unwrap();
            assert_eq!(own.is_some(), off == 0.0 || z > 0.0, "{z}, {off}");
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut budget = Budget::unlimited();
            let a = crate::area(&b, acc, &mut scratch, &mut budget, &stop).unwrap();
            let v = volume(&b, acc, &mut scratch, &mut budget, &stop).unwrap();
            let m = mass(&b, &MassSpec::new(acc), &mut scratch, &mut budget, &stop).unwrap();
            assert_eq!(m.area_edges, a.edges, "{z}, {off}");
            assert!((m.area - a.value).abs() <= f64::EPSILON * a.value * 8.0);
            assert_eq!(m.gaps_proved, a.gaps_proved, "{z}, {off}");
            let exact = core::f64::consts::PI * 36.0;
            for (got, error) in [(v.value, v.error), (m.volume, m.error.volume)] {
                // the body itself is that much larger, as its rim or its cone is meant
                let either = off * core::f64::consts::TAU * 5.0 * 4.0;
                assert!(
                    (got - exact).abs() <= error + either,
                    "{z}, {off}: {got} ± {error}"
                );
            }
            (m, v.error)
        };
        // off along the cone's normal by 0.8 of it, along the whole rim; the floor holds the rim
        let expect = 0.8 * 4e-10 * core::f64::consts::TAU * 5.0;
        for z in [0.0, 1e7] {
            let (plain, _) = read(z, 0.0, 0.0);
            assert_eq!((plain.area_edges, plain.gaps_proved), (0.0, true));
            for record in [5e-10, 1e-10] {
                let (m, v) = read(z, 4e-10, record);
                let edges = m.area_edges;
                assert!((edges - expect).abs() <= 1e-3 * expect, "{z}: {edges:e}");
                if z > 0.0 {
                    // at least the rim's strip times the way up to the top
                    assert!(m.error.volume >= 4.0 * expect && v >= 4.0 * expect);
                }
            }
        }
    }

    /// Every record read is a step, on a body turned down at its last edge as on one taken, and the
    /// walk ends where a step fails.
    #[test]
    fn the_walk_is_charged_and_stops() {
        let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap());
        for (cuts, gap) in [(0, false), (2000, false), (2000, true)] {
            let b = body(cuts, gap);
            let uses = b.faces().map(|f| f.uses().count()).sum::<usize>();
            assert!(uses > 3 * usize::try_from(cuts).unwrap());
            let mut steps = 0;
            let own = Axial::of(&b, || {
                steps += 1;
                Ok::<(), ()>(())
            });
            assert_eq!(own.unwrap().is_some(), !gap);
            // the gap is on two uses, late in the walk
            let least = if gap {
                uses / 4
            } else {
                uses + b.faces().len()
            };
            assert!(
                steps >= least && steps <= uses + 2 * b.faces().len(),
                "{steps} of {uses}"
            );

            // the last grant that falls short, by the walk's own steps
            let mut left = steps - 1;
            let short = Axial::of(&b, || {
                left = left.checked_sub(1).ok_or(())?;
                Ok::<(), ()>(())
            });
            assert!(short.is_err());

            // through the measures: the walk alone spends a short grant, and a stop is seen in it
            let grant = u64::try_from(steps - 1).unwrap();
            for full in [true, false] {
                let ask = |budget: &mut Budget, stop: &Stop| {
                    let mut scratch = Scratch::new();
                    if full {
                        mass(&b, &spec, &mut scratch, budget, stop).map(|_| ())
                    } else {
                        volume(&b, spec.accuracy, &mut scratch, budget, stop).map(|_| ())
                    }
                };
                let mut budget = Budget::new(grant);
                let e = ask(&mut budget, &Stop::new()).unwrap_err();
                assert!(
                    matches!(e, MassError::Exhausted { limit } if limit == grant),
                    "{e:?}"
                );
                let stop = Stop::new();
                stop.set();
                let mut budget = Budget::new(1 << 30);
                assert!(matches!(ask(&mut budget, &stop), Err(MassError::Cancelled)));
                assert_eq!(budget.used(), 0);
            }
        }
    }
}
