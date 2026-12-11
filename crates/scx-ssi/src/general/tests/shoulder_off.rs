// Written for solidcorex. Apache-2.0.
//! A trough resting on a cylinder along an interior grid line of the trough's net (row PF2850,
//! review F1): `z = r + c x^2 + d x^3` over `x, y` in `[-1, 1]` on the cylinder of radius `r`
//! about the `y` axis, tangent along `x = 0`. The cubic term keeps the whole net from being one
//! valley square, so the squares beside `x = 0` meet the line on an edge: those on one side
//! hold its floors, those on the other are their shoulders, a band of `x` about `2e-4` wide.
//! The cylinder's face is trimmed to the shoulders' side, its rim inside that band: the
//! valley pieces then hold shoulders and no floor, each shoulder proved off the face
//! (`FieldRules::shoulder_apart`) or keeping the floors.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use super::super::{Traced, intersect};
use super::rims::res;
use super::{frame, mm};
use crate::SsiError;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

const R: f64 = 1e3;

/// The trough `z = R + c x^2 + d x^3`: cubic in `x` (its Bézier controls by blossoming),
/// linear in `y`.
fn trough(c: f64, d: f64) -> (Surface, Extent2d) {
    let z = [R + c - d, R - c / 3.0 + d, R - c / 3.0 - d, R + c + d];
    let xs = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
    let points = (0..8)
        .map(|k| [xs[k / 2], [-1.0, 1.0][k % 2], z[k / 2]])
        .collect();
    let ku = KnotVector::new(3, vec![-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap(),
    )
}

/// The cylinder's face from the arc length `from` to `to` about the top line `x = 0`, the
/// arc length growing towards `+x`.
fn ask(t: &(Surface, Extent2d), from: f64, to: f64) -> [Result<Traced, SsiError>; 2] {
    let cyl = Surface::Cylinder(
        Cylinder::new(
            frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            mm(R),
            Sense::Forward,
        )
        .unwrap(),
    );
    let fe = Extent2d::from_bounds(from, -2.0, to, 2.0).unwrap();
    let (w, stop) = (res().approx(), Stop::new());
    let mut b = Budget::unlimited();
    [
        intersect(&t.0, &t.1, &cyl, &fe, ACC, res(), w, &mut b, &stop),
        intersect(&cyl, &fe, &t.0, &t.1, ACC, res(), w, &mut b, &stop),
    ]
}

/// Over the whole contact the pair is one tangent curve. With the face's rim `1e-4` or
/// `2e-5` to the shoulders' side of the line (inside their band), the line lies off the face
/// and the shoulders are proved off it: nothing, in both orders and with the cubic term
/// either way. Trimmed as far to the floors' side, the floors stay, and the line is off
/// the face again.
#[test]
fn a_trough_s_shoulders_beside_a_trimmed_cylinder_are_proved_off_it() {
    for (c, d) in [(1e-3, 5e-4), (1e-3, -5e-4), (1e-2, 5e-3), (1e-2, -5e-3)] {
        let t = trough(c, d);
        for r in ask(&t, -1.5 * R, 1.5 * R) {
            let r = r.unwrap_or_else(|e| panic!("{c} {d}: {e:?}"));
            assert_eq!(r.branches.len(), 1, "{c} {d}: {r:?}");
        }
        for x0 in [2e-5_f64, 1e-4] {
            let a0 = fmath::asin(x0 / R) * R;
            for (from, to) in [(a0, 1.5 * R), (-1.5 * R, -a0)] {
                for r in ask(&t, from, to) {
                    let r = r.unwrap_or_else(|e| panic!("{c} {d} {x0} {from}: {e:?}"));
                    assert!(
                        r.branches.is_empty() && r.touches.is_empty() && r.nodes.is_empty(),
                        "{c} {d} {x0} {from}: {r:?}"
                    );
                }
            }
        }
    }
}
