// Written for solidcorex. Apache-2.0.
//! An arc that ends where two rings touch just past a seam of one of them (#4242, row PF13531). A disc of 15 has a
//! round of 0.5 on its rim, a bore of 5 at 9.4 from its axis one of 0.5 on its own. The top circles of the two rounds
//! cross at `(14.274, +-2.547)`, where the rounds touch the top plane and so each other, and the rounds' common
//! curve ends there. With the bore's seam `8e-5` mm from that point the curve crosses it inside the reach at which
//! the march takes the touch for met, and the span went straight to it: the trim's control points ran from
//! `0.999997` to `0.0000024`, the whole way round the ring, and the pair was refused or the trim kept.

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, Torus};

use super::super::march::Rule;
use super::super::{Traced, within_by};
use super::mm;

/// The round of tube 0.5 about `(x, 0)` under `z = 0`, its seam at the angle `seam`.
fn round(x: f64, major: f64, seam: f64) -> Surface {
    let (s, c) = fmath::sin_cos(seam);
    let at = Frame::new(
        Point3::new(x, 0.0, -0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    Surface::Torus(Torus::new(at, mm(major), mm(0.5), Sense::Forward).unwrap())
}

/// What is wrong with a trim of `t`, if one is: a span as long as half a turn, or a point 5e-5 off its curve.
fn astray(t: &Traced, surfaces: [&Surface; 2]) -> Option<String> {
    if t.branches.is_empty() {
        return Some("no curve".into());
    }
    for b in &t.branches {
        for (p, s) in b.pcurves.iter().zip(surfaces) {
            let scx_curve::Curve2::Nurbs(n) = p else {
                return Some(format!("{p:?}"));
            };
            if let Some(w) = (n.points().windows(2)).find(|w| (w[0][0] - w[1][0]).abs() >= 0.5) {
                return Some(format!("round the ring: {w:?}"));
            }
            for span in b.curve.knots().windows(2).filter(|w| w[0] < w[1]) {
                for i in 0..=8 {
                    let at = span[0] + (span[1] - span[0]) * f64::from(i) / 8.0;
                    let at = at.min(span[1]);
                    let [x, y, z] = b.curve.point(at, Approach::Below).unwrap();
                    let off = s.point(p.point(at)).distance(Point3::new(x, y, z));
                    if off > 5e-5 {
                        return Some(format!("{off:e} off at {at}"));
                    }
                }
            }
        }
    }
    None
}

#[test]
fn an_arc_that_meets_a_touch_past_a_seam_is_cut_at_the_seam() {
    let x = 14.274_468_085_106_383;
    let y = f64::sqrt(14.5 * 14.5 - x * x);
    let [u, v] = [fmath::atan2(y, x), fmath::atan2(y, x - 9.4)];
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap();
    let be = Extent2d::from_bounds(0.0, 0.25, 1.0, 0.5).unwrap();
    // In turns: the bore's seam comes to 8e-5 mm from the touch at 2.4e-6. Nearer than about the resolution (2.8e-7)
    // the march says at some places that it cannot tell, and did before.
    let near = [-2.4e-6, 0.0, 1e-6, 2.1e-6, 6e-6];
    let (mut wrong, mut refused) = (Vec::new(), Vec::new());
    for p in near {
        for q in near {
            let (disc, bore) = (round(0.0, 14.5, u + TAU * p), round(9.4, 5.5, v + TAU * q));
            for (one, two) in [((&disc, &ae), (&bore, &be)), ((&bore, &be), (&disc, &ae))] {
                let (acc, res) = ([Accuracy::ZERO; 2], Resolution::new(mm(1e-5)).unwrap());
                for (how, rule) in [
                    ("sampled", Rule::SAMPLED.under(Proofs::Sample)),
                    ("proved", Rule::CERTIFIED),
                ] {
                    let label = format!("seams {p:e} {q:e} turns past the touch, {how}");
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let (pair, over) = ([one.0, two.0], [one.1, two.1]);
                    let got = within_by(pair, over, acc, (res, mm(5e-6)), rule, &mut budget, &stop);
                    match got {
                        Ok(t) => {
                            let bad = astray(&t, pair);
                            wrong.extend(bad.map(|e| format!("{label}: {e}")));
                        }
                        Err(e) => refused.push(format!("{label}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty() && refused.is_empty(),
        "wrong {wrong:#?}\nrefused {refused:#?}"
    );
}
