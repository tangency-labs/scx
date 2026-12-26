// Written for solidcorex. Apache-2.0.
//! One surface a piece of another's (row `PF2462`): a surface continued past its own patch (a
//! traced wall extended with `C0` joins along one direction and linearly along the other) is
//! the patch again over the patch's domain. The larger net restricted to the smaller's domain
//! ([`NurbsSurface::restrict`], Boehm insertion at each cut) has, where its knots are then the
//! smaller's bit for bit, the smaller's basis functions, so at every parameter of that domain
//! the two surfaces are combinations with the same coefficients of corresponding control
//! points: with the same weights (or none), they lie within the largest distance between
//! those apart. The restriction's own rounding is the insertion bound
//! ([`crate::pole_factor::insertion_gap`]: every coefficient an affine combination of the
//! source's, rounded, over at most the degree's insertions per cut), carried in the gap.

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;

use crate::pole_factor::insertion_gap;
use crate::{NurbsSurface, ParamAxis};

impl NurbsSurface<3> {
    /// Where one of `self` and `other` is the other restricted to its domain (module docs):
    /// that domain, over which both share their parameters, and a bound on how far apart the
    /// two surfaces lie at any parameter of it, certified (the largest distance between
    /// corresponding control points of the smaller and the larger restricted, rounding
    /// included, plus the restriction's insertion bound). `None` where neither domain holds
    /// the other, either is periodic, the restricted knots are not the smaller's, or the
    /// weights differ.
    #[must_use]
    pub fn slice_gap(&self, other: &Self) -> Option<(Extent2d, f64)> {
        let axes = [ParamAxis::U, ParamAxis::V];
        if axes
            .iter()
            .any(|&a| self.period(a).is_some() || other.period(a).is_some())
        {
            return None;
        }
        let within = |a: &Self, b: &Self| {
            let (x, y) = (a.domain(), b.domain());
            x.x_min() >= y.x_min()
                && x.x_max() <= y.x_max()
                && x.y_min() >= y.y_min()
                && x.y_max() <= y.y_max()
        };
        let (small, big) = if within(self, other) {
            (self, other)
        } else if within(other, self) {
            (other, self)
        } else {
            return None;
        };
        let domain = small.domain();
        // At most the degree's insertions at each end of the smaller domain inside the larger.
        let mut insertions = 0;
        for a in axes {
            let (lo, hi) = small.knot_vector(a).ends();
            let (blo, bhi) = big.knot_vector(a).ends();
            let cuts = usize::from(blo < lo) + usize::from(hi < bhi);
            insertions += cuts * big.degree(a);
        }
        let cut = big.restrict(&domain).ok()?;
        if axes
            .iter()
            .any(|&a| cut.degree(a) != small.degree(a) || cut.knots(a) != small.knots(a))
        {
            return None;
        }
        let (sp, cp) = (small.points(), cut.points());
        if (sp.nrows(), sp.ncols()) != (cp.nrows(), cp.ncols())
            || small.weights().map(crate::net::Net::points)
                != cut.weights().map(crate::net::Net::points)
        {
            return None;
        }
        let apart = sp
            .points()
            .iter()
            .zip(cp.points())
            .map(|(a, b)| {
                let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
                (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
            })
            .fold(0.0_f64, f64::max);
        let w_least = big
            .weights()
            .map_or(Some(1.0), |w| w.points().iter().copied().reduce(f64::min))?;
        if w_least.is_nan() || w_least <= 0.0 {
            return None;
        }
        let rounding = if insertions == 0 {
            0.0
        } else {
            insertion_gap(big, insertions)? / w_least
        };
        let gap = (apart * (1.0 + gamma(8)) + rounding) * (1.0 + gamma(2));
        gap.is_finite().then_some((domain, gap))
    }

    /// A bound on how far `other` lies from this surface at any parameter of `region`, certified:
    /// the restrictions' distance ([`Self::distance`]) and their insertion bounds (the
    /// [module](self)). Either is read past its end as its end piece, as evaluation reads it, that
    /// continuation's own rounding in the bound ([`Self::extended_within`]). Two windows of one
    /// surface on one uv are rounding apart up to either's next knot (row `PF7670`: the pieces of a
    /// split round, each written as a net over its own box and a little more, which can end past
    /// a quarter's end, where the uv has another pace).
    ///
    /// `None` where either is periodic, a continuation has a weight that is not positive, or there
    /// is no bound.
    #[must_use]
    pub fn apart_over(&self, other: &Self, region: Extent2d) -> Option<f64> {
        let axes = [ParamAxis::U, ParamAxis::V];
        if axes
            .iter()
            .any(|&a| self.period(a).is_some() || other.period(a).is_some())
        {
            return None;
        }
        // At most the degree's insertions at each end of the box, both ways, into each.
        let read = |s: &Self| {
            let (s, past) = s.extended_within(region).ok()?;
            let insertions: usize = axes.iter().map(|&a| 2 * s.degree(a)).sum();
            let least = s
                .weights()
                .map_or(Some(1.0), |w| w.points().iter().copied().reduce(f64::min))?;
            let rounding = (least > 0.0).then_some(insertion_gap(&s, insertions)? / least)?;
            Some((s.restrict(&region).ok()?, past? + rounding))
        };
        let ((a, off), (b, more)) = (read(self)?, read(other)?);
        let gap = (a.distance(&b).ok()? + off + more) * (1.0 + gamma(4));
        gap.is_finite().then_some(gap)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use scx_num::extent2d::Extent2d;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;

    use crate::{Net, NurbsSurface};

    /// A cubic by linear patch over `u` in `[0, 1]`, `v` in `[0, 3]`.
    fn patch() -> NurbsSurface<3> {
        let pts = vec![
            [10.0, 0.8, 0.0],
            [10.0, 0.8, 3.0],
            [7.0, 3.0, 0.0],
            [7.0, 3.0, 3.0],
            [3.0, 6.0, 0.0],
            [3.0, 6.0, 3.0],
            [0.0, 6.0, 0.0],
            [0.0, 6.0, 3.0],
        ];
        NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
            Net::new(4, 2, pts).unwrap(),
            None,
        )
        .unwrap()
    }

    /// The patch with a cubic piece joined at each end of `u` (`C0` joins, knots of
    /// multiplicity 3 at 0 and 1), its own points kept in the middle.
    fn continued(shift: f64) -> NurbsSurface<3> {
        let p = patch();
        let mut pts = Vec::new();
        for k in 0..3 {
            let x = 13.0 + 1.0 * f64::from(3 - k);
            pts.push([x, -1.0, 0.0]);
            pts.push([x, -1.0, 3.0]);
        }
        for (n, q) in p.points().points().iter().enumerate() {
            let mut q = *q;
            if n == 4 {
                q[0] += shift;
            }
            pts.push(q);
        }
        for k in 0..3 {
            let x = -1.0 - f64::from(k);
            pts.push([x, 6.0, 0.0]);
            pts.push([x, 6.0, 3.0]);
        }
        NurbsSurface::new(
            KnotVector::new(
                3,
                vec![
                    -2.0, -2.0, -2.0, -2.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 3.0,
                ],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
            Net::new(10, 2, pts).unwrap(),
            None,
        )
        .unwrap()
    }

    /// The patch is the continued surface's middle span, either way round: the same points at
    /// every parameter of it.
    #[test]
    fn a_patch_continued_with_c0_joins_is_a_slice_of_its_continuation() {
        let (p, c) = (patch(), continued(0.0));
        let (d, gap) = p.slice_gap(&c).unwrap();
        assert_eq!(d, p.domain());
        assert!(gap < 1e-12, "{gap}");
        assert_eq!(c.slice_gap(&p), Some((d, gap)));
        let side = [scx_nurbs::Approach::Above; 2];
        for &(u, v) in &[(0.0, 0.0), (0.3, 1.0), (0.77, 2.5), (1.0, 3.0)] {
            let (a, b) = (
                p.point([u, v], side).unwrap(),
                c.point([u, v], side).unwrap(),
            );
            let d = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
            assert!(d < 1e-12, "{u} {v}: {d}");
        }
    }

    /// Two windows of one rational quarter round, a gap or an overlap between them: each run on
    /// over the other is it to rounding, a little past the other's own end too; one moved by 1e-7
    /// is that far off.
    #[test]
    fn two_windows_of_one_round_run_on_over_each_other() {
        let w = 0.5_f64.sqrt();
        let round = |off: f64| {
            let line = [[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]];
            let pts = line
                .iter()
                .flat_map(|[x, y]| [[*x, y + off, 0.0], [*x, y + off, 30.0]])
                .collect();
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 30.0, 30.0]).unwrap(),
                Net::new(3, 2, pts).unwrap(),
                Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
            )
            .unwrap()
        };
        let over = |u: [f64; 2]| Extent2d::from_bounds(u[0], 0.0, u[1], 30.0).unwrap();
        let window = |s: &NurbsSurface<3>, u: [f64; 2]| s.restrict(&over(u)).unwrap();
        for (one, other) in [([0.0, 0.4], [0.38, 1.0]), ([0.0, 0.2], [0.7, 1.0])] {
            for (one, other) in [(one, other), (other, one)] {
                let on = window(&round(0.0), one);
                let there = window(&round(0.0), other);
                let whole = on.extended(on.domain().union(there.domain())).unwrap();
                let past = over([other[0] - 0.01, other[1] + 0.01]);
                for region in [there.domain(), past] {
                    let gap = whole.apart_over(&there, region).unwrap();
                    // past the end the continuation's own bound is in it: some 3e-11
                    assert!(gap < 1e-10, "{one:?} {other:?}: {gap}");
                    let moved = window(&round(1e-7), other);
                    let gap = whole.apart_over(&moved, region).unwrap();
                    assert!((0.9e-7..1.2e-7).contains(&gap), "{one:?} {other:?}: {gap}");
                }
            }
        }
    }

    /// What a net does past its own end is compared too: one that turns away at its last knot is
    /// the other up to there and not past it.
    #[test]
    fn a_net_is_compared_past_its_last_knot() {
        let strip = |knots: Vec<f64>, z: &[f64]| {
            let points = z
                .iter()
                .enumerate()
                .flat_map(|(i, z)| {
                    let x = f64::from(u8::try_from(i).unwrap());
                    [[x, 0.0, *z], [x, 1.0, *z]]
                })
                .collect();
            NurbsSurface::new(
                KnotVector::new(1, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(z.len(), 2, points).unwrap(),
                None,
            )
            .unwrap()
        };
        let long = strip(vec![0.0, 0.0, 1.0, 2.0, 2.0], &[0.0, 0.0, 1.0]);
        let short = strip(vec![0.0, 0.0, 1.0, 1.0], &[0.0, 0.0]);
        let to = |u: f64| Extent2d::from_bounds(0.0, 0.0, u, 1.0).unwrap();
        assert!(long.apart_over(&short, to(1.0)).unwrap() < 1e-13);
        let past = long.apart_over(&short, to(1.25)).unwrap();
        assert!((past - 0.25).abs() < 1e-12, "{past}");
    }

    /// An affine image is the exact one's within its bound: a net far out, where the products with
    /// its weights round, has one of rounding's size and above zero.
    #[test]
    fn an_affine_image_states_its_own_rounding() {
        let w = 0.7;
        let far = 1.0e6 + 0.1;
        let points = vec![
            [far, 0.1, 0.0],
            [far, 0.1, 1.0],
            [far + 0.3, 0.7, 0.0],
            [far + 0.3, 0.7, 1.0],
        ];
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(
            line(),
            line(),
            Net::new(2, 2, points).unwrap(),
            Some(Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap()),
        )
        .unwrap();
        let by = |k: f64| {
            scx_num::math::Affine::from_axes(
                Vec3::X * k,
                Vec3::Y,
                Vec3::Z,
                Point3::new(0.3, 0.0, 0.0),
            )
        };
        let (_, off) = net.transformed_within(&by(1.7)).unwrap();
        assert!((1e-11..1e-7).contains(&off.unwrap()), "{off:?}");
    }

    /// A moved control point is the bound; a continuation joined smoothly (knot multiplicity
    /// below the degree: cut back, other control points) is far from the patch, and so read.
    #[test]
    fn a_moved_point_bounds_the_gap_and_other_knots_are_no_slice() {
        let (p, c) = (patch(), continued(1e-7));
        let (_, gap) = p.slice_gap(&c).unwrap();
        assert!((0.999e-7..1.001e-7).contains(&gap), "{gap}");
        let smooth = NurbsSurface::new(
            KnotVector::new(
                3,
                vec![
                    -2.0, -2.0, -2.0, -2.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 3.0,
                ],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
            Net::new(9, 2, c.points().points()[2..].to_vec()).unwrap(),
            None,
        )
        .unwrap();
        let (_, far) = p.slice_gap(&smooth).unwrap();
        assert!(far > 0.1, "{far}");
    }

    /// The patch continued linearly along `v` too (degree 1, no knot at the patch's ends): the
    /// restriction cuts there, and the gap is the cut's rounding only, far below a nanometre.
    #[test]
    fn a_patch_continued_along_both_directions_is_its_continuation_cut_back() {
        let (p, c) = (patch(), continued(0.0));
        let rows: Vec<[f64; 3]> = c
            .points()
            .rows()
            .flat_map(|r| {
                let (a, b) = (r[0], r[1]);
                // the line through the row's two points, from v = -9 to v = 12
                let at = |v: f64| [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * v / 3.0);
                [at(-9.0), at(12.0)]
            })
            .collect();
        let wide = NurbsSurface::new(
            c.knot_vector(crate::ParamAxis::U).clone(),
            KnotVector::new(1, vec![-9.0, -9.0, 12.0, 12.0]).unwrap(),
            Net::new(10, 2, rows).unwrap(),
            None,
        )
        .unwrap();
        let (d, gap) = p.slice_gap(&wide).unwrap();
        assert_eq!(d, p.domain());
        assert!(gap < 1e-12, "{gap}");
        let side = [scx_nurbs::Approach::Above; 2];
        for &(u, v) in &[(0.2, 0.5), (0.9, 2.9)] {
            let (a, b) = (
                p.point([u, v], side).unwrap(),
                wide.point([u, v], side).unwrap(),
            );
            let d = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
            assert!(d <= gap.max(1e-12), "{u} {v}: {d}");
        }
    }
}
