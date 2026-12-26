// Written for solidcorex. Apache-2.0.
//! Two walls that lean in and meet along the line of their shared seam alone, one either side
//! of it (row PF8168: the left half of one tapered oval's wall against the right half of the
//! other's). Each wall is ruled from an arc at `z = 0` to a smaller one above. Both arcs start
//! on the line `x = 0`, `y = 15 - z / 10`, along `x`, so the walls have one tangent plane all
//! along it, and one lies in `x >= 0`, the other in `x <= 0`: they meet on the line and nowhere
//! else, over the height of the lower.
//!
//! Every point of the line is a critical point of the pair. The general survey halved along
//! all of it before it refused the pair, and only then were the sides asked, which answer it.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::intersect_crossing_under;

/// The wall `high` up whose arcs run from the line to `(across, 5)`, scaled in towards the
/// top.
fn wall(across: f64, high: f64) -> (Surface, Extent2d) {
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let arc = |z: f64| {
        let (y, k) = (15.0 - 0.1 * z, 1.0 - 0.01 * z);
        [[0.0, y, z], [0.6 * across * k, y, z], [across * k, 5.0, z]]
    };
    let (low, top) = (arc(0.0), arc(high));
    let pts: Vec<[f64; 3]> = low.into_iter().zip(top).flat_map(|(p, q)| [p, q]).collect();
    let net = Net::new(3, 2, pts).unwrap();
    let n = NurbsSurface::new(knots(2), knots(1), net, None).unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// Under Sample the pair is one curve, the line from `z = 0` to the lower wall's top, in both
/// orders, without the survey's work, and says what proof it owes.
#[test]
fn walls_either_side_of_a_shared_seam_line_meet_along_it() {
    let mm = Length::from_mm;
    let (tall, low) = (wall(20.0, 20.0), wall(-10.0, 10.0));
    for [p, q] in [[&tall, &low], [&low, &tall]] {
        let mut budget = Budget::unlimited();
        let got = intersect_crossing_under(
            &p.0,
            &p.1,
            &q.0,
            &q.1,
            [Accuracy::new(mm(1e-6)).unwrap(); 2],
            [mm(0.0); 2],
            &[],
            Resolution::new(mm(1e-5)).unwrap(),
            mm(1e-3),
            true,
            Proofs::Sample,
            super::super::SideReach::Half,
            &mut budget,
            &Stop::new(),
        );
        let mut mark = None;
        let (t, owed) = got.unwrap().settle_with(|m| mark = Some(m.site().owed()));
        // The march's sampled arm ran, and the curve is owed as one found from the sides; that no
        // line leaves the touch and comes back is read at stations of it (row PF8220).
        assert_eq!(mark, Some(Owed::MarchCert));
        assert_eq!(t.debts().collect::<Vec<_>>(), vec![Owed::LineBesideTouch]);
        assert_eq!(owed, Some(Owed::BoundaryCurve));
        let [b] = &t.branches[..] else {
            panic!("{} curves", t.branches.len());
        };
        let (lo, hi) = b.curve.knot_vector().ends();
        let mut zs = Vec::new();
        for i in 0..=32 {
            let at = lo + (hi - lo) * f64::from(i) / 32.0;
            let [x, y, z] = b.curve.point(at, Approach::Above).unwrap();
            assert!(
                x.abs() <= 1e-5 && (y - 15.0 + 0.1 * z).abs() <= 1e-5,
                "{x} {y} {z}"
            );
            zs.push(z);
        }
        zs.sort_by(f64::total_cmp);
        assert!(
            zs[0].abs() <= 1e-5 && (zs[32] - 10.0).abs() <= 1e-5,
            "{zs:?}"
        );
        assert!(t.touches.is_empty() && t.coincident.is_empty());
        // 1,881 units; 7,434 where the survey is asked first.
        assert!(budget.used() < 3_700, "{} units", budget.used());
    }
}
