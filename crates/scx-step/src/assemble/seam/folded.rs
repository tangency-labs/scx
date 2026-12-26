// Written for solidcorex. Apache-2.0.
//! A shell folded back on itself: two of its faces on one side of an edge, on one surface that is
//! closed all round (rows PF8246, PF9043).
//!
//! A loop on a ball, a ring or a spindle torus's apple bounds the regions on both its sides, and a
//! face that is the rest of it round a patch reads as the patch where nothing settles its side.
//! The two then lie on each other and enclose nothing. No proof of a volume tells that apart from
//! a very thin solid; the edge they share does.

use std::collections::BTreeMap;

use scx_brep::EdgeId;
use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::Boundary;
use scx_surface::{Sphere, Surface, Torus};

use super::apple::Spindle;
use super::beside::one_surface;
use super::outside::same_sphere;
use super::side_line;
use super::sphere_run::outwards;
use crate::assemble::{Assembler, BuildError, FaceIn, Result};

/// How far two rings, two balls or a pole's ends may differ and still be one, over the size of the
/// surface there: the rounding of the last digits a writer and a change of units leave.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The rounding ([`ROUNDING`]) on a surface `size` across, and never as much as the resolution. Where
/// the surface lies takes no part: far from the origin a real gap is no wider for it, and may bound a
/// sound layer thinner than the last digits there add up to. Nor does the file's allowance. Numbers
/// rounded coarser than this are not known to be one, and the file goes on as if they were two.
pub(super) fn rounding(size: f64) -> f64 {
    (ROUNDING * size).min(Resolution::DEFAULT.zone().mm())
}

/// Whether `a` and `b` are the same torus as numbers: the same centre, axis (either way along it) and
/// radii, wherever their meridians start. All they differ by together is held to the rounding of the
/// smaller tube, so nothing large in either pays for a gap elsewhere.
fn same_torus(a: &Torus, b: &Torus) -> bool {
    let tube = a.minor().mm().min(b.minor().mm());
    let [s, o] = [a, b].map(|t| Surface::Torus(*t));
    one_surface(&s, &o, rounding(tube))
}

/// Whether `surface`, neither a sphere nor a torus, is known to be closed all round: it repeats both
/// ways, or it is a spline that repeats one way with a pole at either end of the other. An end is a
/// pole here where its control points lie within the rounding of the surface's width half way between
/// the two ([`rounding`], [`scx_nurbs_surface::NurbsSurface::iso_reach`]), never by samples. It need
/// not be one point as numbers: a writer's apple may end in rings of a rounding's radius.
/// The poles the seams are built to ([`super::poles`]) are held to a reach that grows with the distance
/// from the origin, where the rim of an open wall may pass for one. All such have two sides, so an edge
/// on one has a side in every face on it; a spline joined to itself with a twist has not, and repeats
/// neither way.
///
/// A surface of revolution that ends is not known to be: far from the origin its points have lost how
/// far off the axis they lie, and a small opening there measures as none.
fn closed(surface: &Surface) -> bool {
    use ParamDomain::{Bounded, Periodic};
    let domain = surface.domain();
    let (round, along, sides) = match (domain.u, domain.v) {
        (Periodic { .. }, Periodic { .. }) => return true,
        (u @ Periodic { .. }, Bounded(v)) => (u, v, [Boundary::VMin, Boundary::VMax]),
        (Bounded(u), v @ Periodic { .. }) => (v, u, [Boundary::UMin, Boundary::UMax]),
        _ => return false,
    };
    let (Periodic { period, base, .. }, Surface::Nurbs(n)) = (round, surface) else {
        return false;
    };
    // Two points of the line round the surface half way along, half a period from each other.
    let [a, b] = [base, base + 0.5 * period].map(|turn| {
        surface.point(match domain.u {
            Periodic { .. } => Point2::new(turn, along.mid()),
            _ => Point2::new(along.mid(), turn),
        })
    });
    let reach = rounding(a.distance(b));
    sides.into_iter().all(|side| {
        let (uv, range) = side_line(n, side);
        n.point(uv, [Approach::Above; 2])
            .and_then(|p| n.iso_reach(side.along(), uv, range, p, reach))
            .is_ok_and(|held| held == Some(true))
    })
}

/// Whether `a` and `b` are the same ball as numbers: their centres and radii together within the
/// rounding of the smaller radius.
fn same_ball(a: &Sphere, b: &Sphere) -> bool {
    same_sphere(a, b, rounding(a.radius().mm().min(b.radius().mm())))
}

/// Whether faces `f` and `g` look the same way out of the one closed surface they are on: one ball
/// ([`same_ball`]), one ring ([`same_torus`]), one part of one spindle torus (`spindles`, closed
/// however far out its spline has been rounded), or the very same surface of another kind
/// ([`closed`]).
/// `None` where they are not known to be on one.
fn look_alike(f: &FaceIn, g: &FaceIn, spindles: [Option<&Spindle>; 2]) -> Option<bool> {
    match (&f.surface, &g.surface) {
        (Surface::Sphere(s), Surface::Sphere(o)) => {
            same_ball(s, o).then(|| outwards(f, s) == outwards(g, o))
        }
        (Surface::Torus(s), Surface::Torus(o)) => {
            same_torus(s, o).then(|| (f.natural == g.natural) == (s.sense() == o.sense()))
        }
        (a, b) => {
            let one = match spindles {
                [Some(s), Some(o)] => s.is(o, rounding(s.minor.mm().min(o.minor.mm()))),
                _ => a == b && closed(a),
            };
            one.then_some(f.natural == g.natural)
        }
    }
}

impl Assembler<'_> {
    /// No two faces of one shell lie on one side of an edge they alone share, both on one closed
    /// surface: the shell is folded back on itself there and has no inside.
    ///
    /// # Errors
    ///
    /// [`BuildError::Folded`] for the first two that do.
    pub(in crate::assemble) fn unfolded(&self) -> Result<()> {
        let round = |f: &FaceIn| {
            let d = f.surface.domain();
            d.u.period().is_some() || d.v.period().is_some()
        };
        if !self.faces.iter().any(round) {
            return Ok(());
        }
        let mut uses: BTreeMap<EdgeId, Vec<(usize, Sense)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, way) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push((fi, way));
            }
        }
        for u in uses.values() {
            let [(f, a), (g, b)] = u[..] else { continue };
            let (Some(f), Some(g)) = (self.faces.get(f), self.faces.get(g)) else {
                continue;
            };
            if f.entity == g.entity || f.shell != g.shell {
                continue;
            }
            // Both about the surface's one normal: the same way there is the same side.
            if look_alike(f, g, [f, g].map(|x| self.spindles.get(&x.entity))) == Some(a == b) {
                return Err(BuildError::Folded {
                    face: f.entity,
                    beside: g.entity,
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
    use std::sync::Arc;

    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Procedural, Revolution};

    use super::*;

    /// Where a number's last digit is 2^-23, more than any rounding of a small surface.
    const FAR: f64 = 960_000_000.0;

    /// The open cylinder of radius 0.25 and height 10 from height `z`, a rational quadratic spline.
    fn wall(z: f64) -> Surface {
        let ring = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (k, (x, y)) in ring.into_iter().enumerate() {
            for h in [z, z + 10.0] {
                points.push([0.25 * x, 0.25 * y, h]);
                weights.push(if k % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 });
            }
        }
        let round = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let n = NurbsSurface::new(
            KnotVector::new(2, round).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, points).unwrap(),
            Some(Net::new(9, 2, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(n.with_period(ParamAxis::U).unwrap()))
    }

    /// An arc of radius 5 about `at`, turned round the line through it along z. It stops `short` of
    /// that line at both ends: two openings `10 sin(short)` wide.
    fn open_ball(at: Point3, short: f64) -> Surface {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::new(at, Vec3::new(0.0, 1.0, 0.0), x).unwrap();
        let arc = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let t = FRAC_PI_2 - short;
        let range = Extent1d::new(-t, t).unwrap();
        let r = Revolution::new(&Curve::Circle(arc), range, at, z).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    }

    /// Rims are no poles, however far from the origin the surface stands: an open wall's, and those of a
    /// ball with an opening of 4e-5 or 6e-8 mm at either end. Moved along its axis those keep their width;
    /// moved across it their points round onto the axis, and they measure as nothing.
    #[test]
    fn an_open_surface_is_not_closed_wherever_it_stands() {
        for z in [0.0, FAR] {
            assert!(!closed(&wall(z)), "{z}");
        }
        let high = 549_755_813_888.0;
        for (h, short) in [(0.0, 4e-6), (high, 4e-6), (FAR, 6e-9)] {
            for at in [Point3::new(0.0, 0.0, h), Point3::new(h, 0.0, 0.0)] {
                assert!(!closed(&open_ball(at, short)), "{at:?}");
            }
        }
    }

    /// Neither a large radius nor a large coordinate, alike in both or not, pays for a gap in another
    /// number: each here is well under 64 roundings of it, and more than the resolution.
    #[test]
    fn nothing_large_in_two_rings_or_balls_pays_for_a_gap_between_them() {
        let gap = 108.0 / 8_388_608.0;
        let frame = |at: Vec3, lean: f64| {
            let z = Vec3::new(lean, 0.0, (1.0 - lean * lean).sqrt());
            Frame::new(Point3::ORIGIN + at, z, Vec3::Y).unwrap()
        };
        let torus = |at: Vec3, lean: f64, major: f64, minor: f64| {
            let [major, minor] = [major, minor].map(Length::from_mm);
            Torus::new(frame(at, lean), major, minor, Sense::Forward).unwrap()
        };
        let ball = |at: Vec3, r: f64| {
            Sphere::new(frame(at, 0.0), Length::from_mm(r), Sense::Forward).unwrap()
        };
        let up = Vec3::new(0.0, 0.0, gap);
        for at in [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(FAR, 0.0, 0.0),
            Vec3::new(0.0, 0.0, FAR),
        ] {
            let ring = torus(at, 0.0, 12.0, 2.0);
            assert!(same_torus(&ring, &ring), "{at:?}");
            for other in [
                torus(at + up, 0.0, 12.0, 2.0),
                torus(at, 0.0, 12.0 + gap, 2.0),
                torus(at, 0.0, 12.0, 2.0 + gap),
                torus(at, gap / 14.0, 12.0, 2.0),
            ] {
                assert!(!same_torus(&ring, &other), "{at:?}: {other:?}");
            }
            let one = ball(at, 5.0);
            assert!(same_ball(&one, &one), "{at:?}");
            assert!(!same_ball(&one, &ball(at + up, 5.0)), "{at:?}");
            assert!(!same_ball(&one, &ball(at, 5.0 + gap)), "{at:?}");
        }
        let (origin, wide) = (Vec3::new(0.0, 0.0, 0.0), torus(up, 0.0, FAR, 2.0));
        assert!(!same_torus(&torus(origin, 0.0, FAR, 2.0), &wide));
        assert!(!same_ball(&ball(origin, FAR), &ball(up, FAR)));
    }
}
