// Written for solidcorex. Apache-2.0.
//! Row PF8528: a net cut near the origin from controls that lie far out. The cut rounds at the size
//! of the controls it is made from, not of those it leaves.

use scx_num::eft::fma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net as Grid, NurbsSurface};
use scx_surface::Surface;

use super::super::net::Net;

/// Two controls along u, `far` and `-9 far` out along x, the second of weight `w`: `w x` is
/// `far (1 - (1 + 9 w) u)` and the weight `1 + (w - 1) u`, both exactly.
fn wall(far: f64, w: f64) -> Surface {
    let row = |x: f64| [[x, 0.0, 0.0], [x, 0.0, 10.0]];
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = Grid::new(2, 2, [row(far), row(-9.0 * far)].concat()).unwrap();
    let weights = (w != 1.0).then(|| Grid::new(2, 2, vec![1.0, 1.0, w, w]).unwrap());
    Surface::from(NurbsSurface::new(line(), line(), points, weights).unwrap())
}

/// The stated bounds cover how far the cut net's own ends stand from the surface's points there,
/// known exactly, however little of the net the piece is. Sized by the piece's own points the
/// coefficients' bound fell short from controls 2^10 out on and the point's from 2^20: 1.5e-13
/// stated and 5.7e-8 off, for 2^30 and a piece 2^-34 wide.
#[test]
fn a_net_cut_from_far_controls_counts_their_rounding() {
    for w in [1.0, 2.0] {
        for k in [10, 20, 30, 40] {
            let far = fmath::powi(2.0, k);
            let turn = 1.0 + 9.0 * w;
            for near in [9, 15, 25, k + 5] {
                let half = fmath::powi(2.0, -near);
                let ends = [1.0 / turn - half, 1.0 / turn + half];
                let uv = Extent2d::from_bounds(ends[0], 0.0, ends[1], 1.0).unwrap();
                let net = Net::of(&wall(far, w), &uv).unwrap();
                let (h, c) = (net.h[0].coefficients(), net.w.coefficients());
                let what = format!("weight {w}, 2^{k} out, 2^-{near} each way");
                for (u, i) in ends.into_iter().zip([0, 2]) {
                    // exact: the product has 58 bits at most, and its leading ones cancel
                    let own = far * fma(-turn, u, 1.0);
                    let weight = 1.0 + (w - 1.0) * u;
                    let part = (h[i] - own).abs();
                    let off = (h[i] / c[i] - own / weight).abs();
                    assert!(part <= net.err[0], "{what}: {part:e} {:e}", net.err[0]);
                    assert!(off <= net.delta, "{what}: {off:e} {:e}", net.delta);
                }
                // and no more than a few roundings of the controls
                let most = 16.0 * f64::EPSILON * far;
                assert!(net.delta <= most, "{what}: {:e} {most:e}", net.delta);
            }
        }
    }
}
