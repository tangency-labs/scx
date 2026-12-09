// Written for solidcorex. Apache-2.0.
//! A Bézier patch's certified squared distance from an axis ([`scx_nurbs::radial`], PF1846).

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::radial::radial_sq_range;

use crate::bezier::Patch;

impl Patch {
    /// An interval holding `((S - o) . x)^2 + ((S - o) . y)^2` for every point `S` of the
    /// patch: with `x`, `y` a unit basis across an axis through `o` (taken as given), the
    /// squared distance from that axis ([`radial_sq_range`] of the homogeneous points, each
    /// widened by its error bound). Exact to rounding on a rational arc about the axis.
    ///
    /// `None` where a weight is not provably positive or a value is not finite.
    #[must_use]
    pub fn radial_sq_range(&self, o: Point3, x: Vec3, y: Vec3) -> Option<Ivl> {
        let net: Vec<[Ivl; 4]> = self
            .net
            .iter()
            .map(|&([hx, hy, hz, hw], [ex, ey, ez, ew])| {
                let c = |v: f64, err: f64| Ivl::from(v) + Ivl::new(-err, err);
                [c(hx, ex), c(hy, ey), c(hz, ez), c(hw, ew)]
            })
            .collect();
        radial_sq_range(&net, self.degrees, [o.x, o.y, o.z].map(Ivl::from), x, y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bezier::patches;
    use crate::{Net, NurbsSurface};
    use scx_nurbs::{Approach, KnotVector};

    fn quarter_cylinder(r: f64, turn: f64) -> NurbsSurface<3> {
        // a quarter arc about z from angle `turn` - 45 to `turn` + 45 degrees, swept 0..1 in z
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let rot = |px: f64, py: f64| [c * px - s * py, s * px + c * py];
        let arc = [rot(r * h, -r * h), rot(r * 2.0 * h, 0.0), rot(r * h, r * h)];
        let ws = [1.0, h, 1.0];
        let mut pts = Vec::new();
        let mut wts = Vec::new();
        for (k, a) in arc.iter().enumerate() {
            for z in [0.0, 1.0] {
                pts.push([a[0], a[1], z]);
                wts.push(ws[k]);
            }
        }
        let net = Net::new(3, 2, pts).unwrap_or_else(|e| panic!("{e}"));
        let w = Net::new(3, 2, wts).unwrap_or_else(|e| panic!("{e}"));
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
                .unwrap_or_else(|e| panic!("{e}")),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}")),
            net,
            Some(w),
        )
        .unwrap_or_else(|e| panic!("{e}"))
    }

    /// A rational quarter arc's patch is its radius to rounding, about the axis it turns
    /// about, wherever the arc lies; the control points' apex is at `r sqrt 2`.
    #[test]
    fn a_rational_arc_is_its_radius() {
        for turn in [0.0, 0.3, 2.0] {
            let n = quarter_cylinder(0.8, turn);
            let ps = patches(&n);
            assert_eq!(ps.len(), 1);
            let r = ps[0]
                .radial_sq_range(Point3::new(0.0, 0.0, 5.0), Vec3::X, Vec3::Y)
                .unwrap_or_else(|| panic!("range"));
            assert!(r.lo <= 0.64 && 0.64 <= r.hi, "{r:?}");
            assert!(r.hi - r.lo < 1e-13, "{r:?}");
        }
    }

    /// About an axis off the arc's own, the range holds every sampled point's squared
    /// distance and is no wider than the control points' reach.
    #[test]
    fn off_axis_range_holds_samples() {
        let n = quarter_cylinder(1.5, 0.7);
        let ps = patches(&n);
        let o = Point3::new(0.4, -0.3, 0.0);
        let (x, y) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(-0.8, 0.6, 0.0));
        let r = ps[0]
            .radial_sq_range(o, x, y)
            .unwrap_or_else(|| panic!("range"));
        let d2 = |s: Point3| {
            let v = s - o;
            v.dot(x) * v.dot(x) + v.dot(y) * v.dot(y)
        };
        let mut far = 0.0_f64;
        for (h, _) in &ps[0].net {
            far = far.max(d2(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])));
        }
        assert!(r.hi <= far * (1.0 + 1e-12), "{r:?} past the hull's {far}");
        for i in 0..=40 {
            for j in 0..=4 {
                let s = n
                    .point(
                        [f64::from(i) / 40.0, f64::from(j) / 4.0],
                        [Approach::Above, Approach::Above],
                    )
                    .unwrap_or_else(|e| panic!("{e}"));
                let v = d2(Point3::new(s[0], s[1], s[2]));
                assert!(r.lo - 1e-12 <= v && v <= r.hi + 1e-12, "{v} outside {r:?}");
            }
        }
    }
}
