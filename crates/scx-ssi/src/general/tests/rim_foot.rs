// Written for solidcorex. Apache-2.0.
//! Row PF7015: a branch over a planar NURBS patch claims no nearer the intersection than it
//! is where it runs beside the patch's rim. The patches are skewed, thin and far out, so that
//! a point past the rim has an offset nearly square to both partials.

use scx_curve::Curve;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::analytic::Contact;

/// The planar patch `(x0 + long (u + v), lean long v, 0)` on the unit square.
fn skewed(x0: f64, long: f64, lean: f64) -> Surface {
    let at = |u: f64, v: f64| [x0 + long * (u + v), lean * long * v, 0.0];
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
    let net = Net::new(2, 2, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// A bent wall square to `z = 0` along the line from `(x, y0)` to `(x + slant, y1)`, bowed
/// `bow` along x at its middle: `v` runs over heights -1 to 1.
fn wall(x: f64, slant: f64, y0: f64, y1: f64, bow: f64) -> Surface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let row = [
        [x, y0],
        [x + 0.5 * slant + bow, 0.5 * (y0 + y1)],
        [x + slant, y1],
    ];
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], -1.0], [p[0], p[1], 1.0]])
        .collect();
    let net = Net::new(3, 2, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
}

/// How far `p` is from the skewed patch: of the parallelogram in `z = 0`, by its four sides.
fn off_patch(p: Point3, x0: f64, long: f64, lean: f64) -> f64 {
    let v = p.y / (lean * long);
    let u = (p.x - x0) / long - v;
    if (0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v) {
        return p.z.abs();
    }
    let at = |u: f64, v: f64| Point3::new(x0 + long * (u + v), lean * long * v, 0.0);
    let c = [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)];
    (0..4)
        .map(|k| {
            let (a, d) = (c[k], c[(k + 1) % 4] - c[k]);
            let t = ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            (p - (a + d * t)).length()
        })
        .fold(f64::INFINITY, f64::min)
}

/// Walls standing on the patch at a corner, each reaching a little past the patch's thin
/// width: every branch lies within what it claims of the patch (201 places along each). Read
/// by the partials' directions alone, five of these ran 1e-6 off it under claims of 4e-7 to
/// 8.2e-7 to the intersection. The wall holds the patch's normal, so each is a crossing, in
/// either order of the two, and none reads as a contact. The work is bounded too: a clip point's foot searched with no
/// start took 1.3 million pieces at a lean of 1e-5, where these take under 14000.
#[test]
fn a_branch_past_a_skewed_patch_s_rim_claims_no_nearer_than_it_is() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let far_corner = |lean, reach, slant, bow| (1000.0, 1000.0, lean, reach, slant, bow);
    let cases = [0.0, 1000.0].into_iter().flat_map(|x0| {
        [
            far_corner(1e-7, 1e-6, 0.0, 0.1),
            far_corner(1e-7, 1e-6, 0.3, 1e-4),
            far_corner(1e-6, 1e-6, 0.0, 0.1),
            far_corner(1e-6, 1e-6, 0.3, 1e-4),
            far_corner(1e-5, 1e-6, 0.3, 1e-4),
            far_corner(0.5, 1e-2, 0.3, 1e-4),
        ]
        .map(|(long, at, lean, reach, slant, bow)| (x0, long, at, lean, reach, slant, bow))
    });
    for (x0, long, at, lean, reach, slant, bow) in cases {
        let tag = format!("x0 {x0} long {long} lean {lean:e} slant {slant}");
        let s = skewed(x0, long, lean);
        let w = wall(x0 + at, slant, -reach, lean * long + reach, bow);
        for swapped in [false, true] {
            let tag = format!("{tag} swapped {swapped}");
            let (a, b) = if swapped { (&w, &s) } else { (&s, &w) };
            let (mut budget, stop) = (Budget::new(50_000), Stop::new());
            let t = intersect(
                a,
                &whole,
                b,
                &whole,
                [Accuracy::ZERO; 2],
                Resolution::default(),
                Length::from_mm(1e-6),
                &mut budget,
                &stop,
            )
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!((t.branches.len(), t.touches.len()), (1, 0), "{tag}");
            let br = &t.branches[0];
            assert_eq!(br.contact(), Contact::Transversal, "{tag}");
            let (d, c) = (br.curve.domain(), Curve::Nurbs(br.curve.clone()));
            let far = (0..=200)
                .map(|k| c.point(d.min() + d.length() * f64::from(k) / 200.0))
                .map(|p| off_patch(p, x0, long, lean))
                .fold(0.0, f64::max);
            let claim = br.certificate.curve.to_surfaces().mm();
            let rounding = 64.0 * f64::EPSILON * (x0 + 2.0 * long);
            assert!(
                far <= claim + rounding,
                "{tag}: {far:e} off, claims {claim:e}"
            );
        }
    }
}
