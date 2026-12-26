// Written for solidcorex. Apache-2.0.
//! A new net that is a flat chart, and goes on as one (row `PF8857`).
//!
//! A new surface is taken over the domain it is given (research 80 `OF3n`): a proof over that
//! domain says nothing of the net past it, where a short last span that leaves the plane by less
//! than the zone may run off it by many. One net is known past its domain: the bilinear one of
//! four points, `a + s b + t c + s t d` with `s` and `t` 0 to 1 over the domain. It stands off the
//! plane of `a`, `b` and `c` by at most `|s t d|`, wherever `s` and `t` are, so it is continued
//! where that is within the accuracy over all of the box it is grown to. A plane written as a net,
//! moved or not, is one, with `d` a rounding.

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The least sine of the angle between a chart's two sides: thinner, its plane is not read.
const LEAST_SINE: f64 = 1e-3;

/// A bilinear net of four points (module docs).
pub(super) struct Chart {
    domain: Extent2d,
    /// The side along `u`, the one along `v`, and what the far corner stands off their sum.
    sides: [Vec3; 2],
    twist: f64,
}

impl Chart {
    /// `net` as a chart: degree 1 and one span each way, its two sides at an angle, no weights, or
    /// equal ones whose products with the points are exact: the surface is made of the stored
    /// products over the weight, and only then are those the points read here
    /// ([`NurbsSurface::as_polynomial`] at a distance of 0). `None` for any other.
    pub(super) fn of(net: &NurbsSurface<3>) -> Option<Self> {
        let one = |axis: ParamAxis| net.degree(axis) == 1;
        if !(one(ParamAxis::U) && one(ParamAxis::V) && net.points().points().len() == 4) {
            return None;
        }
        let (net, apart) = net.as_polynomial()?;
        if apart != 0.0 {
            return None;
        }
        let points = net.points();
        let [a, along_v, along_u, far] =
            [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(i, j)| points.get(i, j).map(|p| Vec3::from(*p)));
        let (a, along_v, along_u, far) = (a?, along_v?, along_u?, far?);
        let (b, c) = (along_u - a, along_v - a);
        // the rounding of the difference is part of it
        let size = [a, along_v, along_u, far].map(Vec3::length);
        let rounding = 8.0 * f64::EPSILON * size.iter().sum::<f64>();
        let twist = (far - along_u - c).length() + rounding;
        let square = b.cross(c).length() > LEAST_SINE * b.length() * c.length();
        square.then(|| Self {
            domain: net.domain(),
            sides: [b, c],
            twist,
        })
    }

    /// Whether the net over `to` is within `within` of its plane, and regular.
    pub(super) fn holds(&self, to: Extent2d, within: f64) -> bool {
        // the farthest share of the domain's length from its start
        let far = |d: Extent1d, to: Extent1d| {
            let share = |x: f64| ((x - d.min()) / d.length()).abs();
            share(to.min()).max(share(to.max()))
        };
        let s = far(self.domain.x_interval(), to.x_interval());
        let t = far(self.domain.y_interval(), to.y_interval());
        let [b, c] = self.sides;
        // how far the sides' cross product moves from where they start
        let turned = self.twist * (b.length() * s + c.length() * t + s * t * self.twist);
        s * t * self.twist <= within && turned < 0.5 * b.cross(c).length()
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Surface;

    use super::*;

    /// The net with the rows of `(x, z)` in `rows` at y 0 and 1.
    fn sheet(knots: KnotVector, rows: &[(f64, f64)]) -> NurbsSurface<3> {
        let points: Vec<_> = (rows.iter())
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(knots, v, Net::new(rows.len(), 2, points).unwrap(), None).unwrap()
    }

    /// t2 1295J: flat to 1e-6 over its domain, its last span a hundredth long and turning up there.
    /// Continued by 0.1 it stands ten zones off the plane: no chart, so it is taken as given.
    #[test]
    fn a_net_flat_only_over_its_domain_is_no_chart() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.99, 1.0, 1.0, 1.0]).unwrap();
        let rows = [(0.0, 0.0), (0.495, 0.0), (0.995, 0.0), (1.0, 1e-6)];
        let net = sheet(knots, &rows);
        let s = Surface::Nurbs(Arc::new(net.clone()));
        let (grown, to) = scx_surface::extend_by_margin(&s, net.domain(), 0.1);
        assert!(to.x_max() >= 1.09);
        let up = grown.point(Point2::new(1.09, 0.5)).z;
        assert!((up - 1e-4).abs() < 1e-6, "{up}");
        assert!(Chart::of(&net).is_none());
    }

    /// A sheet of four points, one a millionth off the others' plane, holds as far as that stays in
    /// the zone: `s t` of 1.5 by 1, not of 11 by 11. A flat one holds at both.
    #[test]
    fn a_chart_holds_as_far_as_its_twist_stays_in_the_accuracy() {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let near = Extent2d::from_bounds(0.0, 0.0, 1.5, 1.0).unwrap();
        let wide = Extent2d::from_bounds(-10.0, -10.0, 11.0, 11.0).unwrap();
        for (up, both) in [(1e-6, false), (0.0, true)] {
            let points = vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, up],
            ];
            let net =
                NurbsSurface::new(line(), line(), Net::new(2, 2, points).unwrap(), None).unwrap();
            let chart = Chart::of(&net).unwrap();
            assert!(chart.holds(near, 1e-5), "{up}");
            assert_eq!(chart.holds(wide, 1e-5), both, "{up}");
        }
    }

    /// t2 1297D: four points in a plane, all of weight `2^-1057`. The products of the small heights
    /// underflow, to 0, 0, 0 and the least number, so the surface as stored is `h u v`: within the
    /// zone on its domain, three of it off the plane a domain's length past it. No chart, though its
    /// points are flat. The same points with no weights, or with a common one of 1 or a half, whose
    /// products are exact, are one and go on.
    #[test]
    fn a_weighted_net_is_a_chart_only_where_its_products_are_exact() {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let h = 1.0 / 131_072.0;
        let points = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.375 * h],
            [1.0, 0.0, 0.375 * h],
            [1.0, 1.0, 0.75 * h],
        ];
        let net = |weight: Option<f64>| {
            let weights = weight.map(|w| Net::new(2, 2, vec![w; 4]).unwrap());
            let points = Net::new(2, 2, points.to_vec()).unwrap();
            NurbsSurface::new(line(), line(), points, weights).unwrap()
        };
        let tiny = net(Some(f64::from_bits(1 << 17)));
        let s = Surface::Nurbs(Arc::new(tiny.clone()));
        let (grown, to) = scx_surface::extend_by_margin(&s, tiny.domain(), 1.0);
        assert!(to.x_max() >= 2.0 && to.y_max() >= 2.0, "{to:?}");
        let up = grown.point(Point2::new(2.0, 2.0)).z;
        assert!((up - 4.0 * h).abs() < 1e-12, "{up}");
        assert!(Chart::of(&tiny).is_none());
        for weight in [None, Some(1.0), Some(0.5)] {
            let chart = Chart::of(&net(weight)).unwrap();
            assert!(chart.holds(to, 1e-5), "{weight:?}");
        }
    }
}
