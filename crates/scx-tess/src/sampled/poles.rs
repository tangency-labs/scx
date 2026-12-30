// Written for solidcorex. Apache-2.0.
//! Directional limits for the angular sampler at topological poles.
//!
//! A collapsed side may still have a small spread within the model's resolution.
//! Its residual partial is not a tangent: normalising its cross can turn a
//! smooth meridian through a right angle. An untrimmed continuation beyond
//! that side may also keep the *support's* entire iso-line from collapsing.

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

pub(crate) struct Pole {
    net: NurbsSurface<3>,
    along: ParamAxis,
    at: f64,
    reach: f64,
}

pub(crate) fn of(face: Face<'_>, reach: f64) -> Vec<Pole> {
    let Surface::Nurbs(net) = face.surface() else {
        return Vec::new();
    };
    face.uses()
        .filter_map(|u| {
            if !matches!(u.edge().shape(), EdgeShape::Collapsed) {
                return None;
            }
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let (a, b) = match curve {
                Curve2::Line(l) if l.direction().x == 0. || l.direction().y == 0. => {
                    (l.point(interval.min()), l.point(interval.max()))
                }
                Curve2::Nurbs(n)
                    if n.degree() == 1 && n.domain() == *interval && n.weights().is_none() =>
                {
                    let [a, b] = n.points() else { return None };
                    (Point2::from(*a), Point2::from(*b))
                }
                _ => return None,
            };
            Pole::on_side(net, a, b, reach)
        })
        .collect()
}

impl Pole {
    fn on_side(net: &NurbsSurface<3>, a: Point2, b: Point2, reach: f64) -> Option<Self> {
        let d = net.domain();
        let (mut lo, mut hi) = (d.min(), d.max());
        let (along, at, start, end) = if a.y == b.y && [lo.y, hi.y].contains(&a.y) {
            lo.x = a.x.min(b.x);
            hi.x = a.x.max(b.x);
            (ParamAxis::U, a.y, lo.x, hi.x)
        } else if a.x == b.x && [lo.x, hi.x].contains(&a.x) {
            lo.y = a.y.min(b.y);
            hi.y = a.y.max(b.y);
            (ParamAxis::V, a.x, lo.y, hi.y)
        } else {
            return None;
        };
        // At full multiplicity a restriction selects complete pieces.
        // Certify the actual trim on the original net, too.
        let k = net.knot_vector(along);
        if start >= end
            || [start, end].iter().any(|&t| k.multiplicity(t) < k.degree())
            || !net
                .collapsed(along, a.to_array(), reach, Some([start, end]))
                .ok()?
        {
            return None;
        }
        let cut = net.restrict(&Extent2d::from_corners(lo, hi)?).ok()?;
        cut.collapsed(along, a.to_array(), reach, None)
            .ok()?
            .then_some(Self {
                net: cut,
                along,
                at,
                reach,
            })
    }

    fn direction(&self, uv: Point2, axis: ParamAxis) -> Option<[f64; 2]> {
        // Only a meridian arriving at the collapsed boundary reads its limit.
        if self.along == axis {
            return None;
        }
        let d = self.net.domain();
        let (lo, hi) = (d.min(), d.max());
        match self.along {
            ParamAxis::U if uv.y == self.at && (lo.x..=hi.x).contains(&uv.x) => {
                Some([0., if self.at == lo.y { 1. } else { -1. }])
            }
            ParamAxis::V if uv.x == self.at && (lo.y..=hi.y).contains(&uv.y) => {
                Some([if self.at == lo.x { 1. } else { -1. }, 0.])
            }
            _ => None,
        }
    }
}

pub(super) fn limit(poles: &[Pole], uv: Point2, axis: ParamAxis) -> Option<(Vec3, f64)> {
    let mut matched = poles
        .iter()
        .filter_map(|p| Some((p, p.direction(uv, axis)?)));
    let (p, dir) = matched.next()?;
    if matched.next().is_some() {
        return None;
    }
    let n = p.net.pole_normal(uv.to_array(), dir, p.reach).ok()?;
    // The error is a chord on the unit sphere: the arc is at most twice
    // its length. Debit the angle by this bound, never raise its threshold.
    (n.order > 0 && n.error <= 1.).then_some((Vec3::from(n.normal), 2. * n.error))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::sampled::{Lines, Reads};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;

    // A fan ends in a topological pole at v=1 for 0 <= u <= 1.
    // The continuation to u=2 is regular, so the support has no pole.
    fn fan(spread: f64, rise: f64) -> NurbsSurface<3> {
        NurbsSurface::new(
            KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap(),
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            Net::new(
                3,
                3,
                vec![
                    [0., 0., 0.],
                    [0., 0.25, rise],
                    [0., 1., 0.],
                    [1., 0., 0.],
                    [0.5, 0.25, rise],
                    [0., 1., spread],
                    [2., 0., 0.],
                    [2., 0.25, rise],
                    [2., 1., 0.],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap()
    }

    #[test]
    fn only_a_proved_collapsed_span_uses_the_limit() {
        let (a, b) = (Point2::new(0., 1.), Point2::new(1., 1.));
        let reach = 1e-6;
        let net = fan(1e-8, 0.);
        let poles = [Pole::on_side(&net, b, a, reach).unwrap()];
        let at = Point2::new(0.5, 1.);
        let (n, e) = limit(&poles, at, ParamAxis::V).unwrap();
        assert!(n.z > 0.99999 && e < 1e-5);
        assert!(limit(&poles, at, ParamAxis::U).is_none());
        assert!(limit(&poles, Point2::new(1.25, 1.), ParamAxis::V).is_none());
        assert!(limit(&poles, Point2::new(0.5, 0.99), ParamAxis::V).is_none());
        assert!(Pole::on_side(&fan(1e-4, 0.), a, b, reach).is_none());
        assert!(Pole::on_side(&net, a, Point2::new(2., 1.), reach).is_none());
        assert!(Pole::on_side(&net, a, Point2::new(1., 0.), reach).is_none());
        assert!(Pole::on_side(&net, a, at, reach).is_none());
    }

    #[test]
    fn turning_a_meridian_uses_the_limit_and_keeps_real_turns() {
        let lines = Lines {
            chord: 0.2,
            longest: f64::INFINITY,
            angle: Some(0.1),
            floor: 0.,
        };
        for rise in [0., 0.2] {
            let net = fan(5e-7, rise);
            let poles =
                [Pole::on_side(&net, Point2::new(0., 1.), Point2::new(1., 1.), 1e-6).unwrap()];
            let s = Surface::Nurbs(Arc::new(net));
            let mut plain = Reads::new(&s, ParamAxis::V, (0., 0.9));
            assert!(!plain.fine(0., 1., &lines));
            let mut reads = Reads::new(&s, ParamAxis::V, (0., 0.9)).with_poles(&poles);
            assert_eq!(reads.fine(0., 1., &lines), rise == 0.);
        }
    }
}
