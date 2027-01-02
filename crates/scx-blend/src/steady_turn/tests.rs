// Written for solidcorex. Apache-2.0.
//! The part the tests of row `PF13048` stand on: an upright outline whose corner is cut by a flat
//! with a narrow face after it.

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

pub(crate) const HIGH: f64 = 10.0;
/// The picked corners: the first beside the narrow face, the other across the flat between them.
pub(crate) const FIRST: [f64; 2] = [1.1, 0.9];
pub(crate) const OTHER: [f64; 2] = [0.0, 3.5];
/// The corner between the narrow face and the wall after it, which nobody picks.
pub(crate) const FAR: [f64; 2] = [2.3, 0.3];

/// The part whose wall after [`FAR`] runs to `(3.5, -0.3 + d)`, `d` running from the first of `ds` at
/// the foot to the second at the top: at 0 the wall goes straight on from the narrow face, above it
/// turns away, and below it turns out.
pub(crate) fn part(ds: [f64; 2]) -> Brep {
    let doc = Document::default();
    let section = |z: f64, d: f64| {
        let y = -0.3 + d;
        let points = [
            [3.5, y],
            [25.0, y],
            [25.0, 25.0],
            [0.0, 25.0],
            OTHER,
            FIRST,
            FAR,
        ];
        let sides = (0..points.len()).map(|i| {
            let [a, b] =
                [points[i], points[(i + 1) % points.len()]].map(|p| Point2::new(p[0], p[1]));
            Segment::line(a, b)
        });
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Section::new(at, sides.collect())
    };
    let mut own = PlainCx::new();
    loft(
        &[section(0.0, ds[0]), section(HIGH, ds[1])],
        &Loft::new(LoftRules::for_new_loft()),
        &mut own.cx(&doc),
    )
    .unwrap()
    .body
}

/// The upright edge of `body` at `p`.
pub(crate) fn upright(body: &Brep, p: [f64; 2]) -> EdgeId {
    let on = |q: Point3| scx_num::fmath::hypot(q.x - p[0], q.y - p[1]) < 1e-9;
    body.edges()
        .find(|e| on(e.start().point()) && on(e.end().point()))
        .unwrap()
        .id()
}

/// `body` with its straight edge `e` written as the same line of degree one through `poles` poles.
#[allow(clippy::cast_precision_loss)] // a few thousand poles
pub(crate) fn as_spline(body: &Brep, e: EdgeId, poles: usize) -> Brep {
    let doc = Document::default();
    let old = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = old.shape() else {
        panic!("no curve")
    };
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let at: Vec<f64> = (0..poles).map(|k| k as f64 / (poles - 1) as f64).collect();
    let points = at.iter().map(|&t| {
        let p = a + (b - a) * t;
        [p.x, p.y, p.z]
    });
    let mut knots = vec![0.0];
    knots.extend(&at);
    knots.push(1.0);
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.collect(), None).unwrap();
    let mut draft = body.edit();
    draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(line)),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    for f in old.fins() {
        draft
            .write_pcurves_fitting(
                f.face,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}
