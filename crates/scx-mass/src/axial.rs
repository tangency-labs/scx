// Written for solidcorex. Apache-2.0.
//! Flux along a surface's own axis (#825). In that frame the field for a volume
//! moment is x^a y^b z^(c+1) / (c+1) along z. A wall parallel to z and a floor
//! at z = 0 contribute exactly zero. In world coordinates a tilted floor and a
//! narrow band can each contribute more than the entire volume by many orders
//! of magnitude. Turn the moments only after integrating the local field.

use scx_brep::{Brep, Face, FaceId, FaceSide, UseGeom};
use scx_curve::Curve2;
use scx_num::frame::{AXIS_TOLERANCE, Frame};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Sphere, Surface};

use crate::body::volume_sign;
use crate::face::FaceIntegral;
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
            if matches!(f.surface(), Surface::Cone(_) | Surface::Sphere(_)) {
                found = Some(f);
                break;
            }
        }
        let Some((f, own)) = found.and_then(|f| Some((f, Self::patch(body, f)?))) else {
            return Ok(None);
        };
        let axis = *own.frame.z();
        let frame = own.frame;
        let sphere = matches!(own.surface, Surface::Sphere(_));

        let shells = |g: Face<'_>| {
            let a = g.shell(FaceSide::Front).id();
            let b = g.shell(FaceSide::Back).id();
            (a.min(b), a.max(b))
        };
        let pair = shells(f);
        let mut wall = false;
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
                    } else if p.frame().origin() != frame.origin() || (n != axis && n != -axis) {
                        return Ok(None);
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
        // Preserve the usual strip and corner closure wherever any use
        // or edge records a gap. Inspect each use once, including its edge.
        let mut charted = false;
        for g in body.faces() {
            for u in g.uses() {
                step()?;
                if u.bound().is_some() || u.edge().accuracy().is_some() {
                    return Ok(None);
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
        Ok((charted || !sphere).then_some(own))
    }

    /// The face `f` in its own frame.
    fn patch(body: &Brep, f: Face<'_>) -> Option<Self> {
        let (frame, surface, size) = match f.surface() {
            Surface::Cone(c) => {
                let local = Cone::new(Frame::WORLD, c.radius(), c.half_angle(), c.sense()).ok()?;
                (*c.frame(), Surface::Cone(local), 2.0 * c.radius().mm())
            }
            Surface::Sphere(c) => {
                let local = Sphere::new(Frame::WORLD, c.radius(), c.sense()).ok()?;
                (*c.frame(), Surface::Sphere(local), 2.0 * c.radius().mm())
            }
            _ => return None,
        };
        let sides = body.bounding_box()?;
        (size > 0.0 && size.is_finite()).then(|| Self {
            id: f.id(),
            frame,
            surface,
            size,
            reach: size.min((sides.max() - sides.min()).length()),
        })
    }

    pub(crate) fn native(&self, face: Face<'_>) -> Option<(&Surface, f64)> {
        (face.id() == self.id).then_some((&self.surface, self.size))
    }

    /// Keep a passive wall's area terms. On the active face restore the
    /// integrals in world axes. Gives the way from `about` to the point they are
    /// then about, for the usual shift.
    pub(crate) fn restore(
        &self,
        face: Face<'_>,
        set: Set,
        about: Point3,
        r: &mut FaceIntegral,
    ) -> Vec3 {
        let active = face.id() == self.id;
        let start = set.volume_start();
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
        let d = gamma(8) * (from.length() + at.length());
        if at != Vec3::new(0.0, 0.0, 0.0) {
            lever(d, r);
        }
        to
    }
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
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_brep::op::Scratch;
    use scx_brep::{Brep, Document, EdgeShape};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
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
