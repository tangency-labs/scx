// Written for solidcorex. Apache-2.0.
//! A boundary surface held G1 between two extruded splines, stitched to them and thickened.
//!
//! Since a boundary surface runs by the lengths of its curves (#2841) the middle of its joint with a
//! wall is no longer a point its tangents are fitted through. Thicken read a joint's normals at its ends
//! and its middle, to 1e-8: it took the joint for a bend and refused it.
//!
//! The volumes are integrals over the sheet, made here from its points and normals alone.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{EndOrder, PatchSide, Span, extrude_sheet};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Segment};
use scx_stitch::{Want, stitch};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};
use std::sync::Arc;

type Poles = [[f64; 2]; 4];

fn doc() -> Document {
    Document::default()
}

fn wall(c: &Poles, frame: Frame, h: f64) -> Brep {
    let [a, b, c, d] = c.map(|[x, y]| Point2::new(x, y));
    let run = Polycurve::new(vec![Segment::cubic(a, b, c, d)], doc().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    extrude_sheet(&run, &frame, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn mid(c: &Poles) -> [f64; 2] {
    [0, 1].map(|k| (c[0][k] + 3.0 * c[1][k] + 3.0 * c[2][k] + c[3][k]) / 8.0)
}

fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(at) < 1e-6,
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn held(body: &Brep, at: Point3) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge: edge_at(body, at),
        },
        order: EndOrder::G1,
        strength: None,
    }
}

fn rail(c: &Poles, z: f64) -> BoundaryCurve {
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsCurve::new(kv, c.map(|[x, y]| [x, y, z]).to_vec(), None).unwrap();
    let side = PatchSide::new(Curve::Nurbs(Arc::new(n)), Extent1d::new(0.0, 1.0).unwrap());
    BoundaryCurve {
        source: CurveSource::Side(side),
        order: EndOrder::G0,
        strength: None,
    }
}

/// What the faces' points sweep along their normals over the heights from 0 to `t`: the sum of
/// `cross(S_u + h n_u, S_v + h n_v) . n` on `n` by `n` cells of each face, exact in `h`.
fn swept(body: &Brep, t: f64, n: usize) -> f64 {
    let mut sum = 0.0;
    for f in body.faces() {
        let s = f.surface();
        let b = f.uv_box().unwrap();
        let (du, dv) = (
            (b.x_max() - b.x_min()) / n as f64,
            (b.y_max() - b.y_min()) / n as f64,
        );
        let at = |i: usize, j: usize| {
            let uv = Point2::new(b.x_min() + du * i as f64, b.y_min() + dv * j as f64);
            let side = [
                if i == n {
                    Approach::Below
                } else {
                    Approach::Above
                },
                if j == n {
                    Approach::Below
                } else {
                    Approach::Above
                },
            ];
            (s.point(uv), s.normal(uv, side).unwrap().as_vec())
        };
        let rows: Vec<Vec<(Point3, Vec3)>> = (0..=n)
            .map(|i| (0..=n).map(|j| at(i, j)).collect())
            .collect();
        for i in 0..n {
            for j in 0..n {
                let q = [
                    &rows[i][j],
                    &rows[i + 1][j],
                    &rows[i + 1][j + 1],
                    &rows[i][j + 1],
                ];
                let up = (q[0].1 + q[1].1 + q[2].1 + q[3].1)
                    .normalized()
                    .unwrap()
                    .as_vec();
                let cell = |h: f64| {
                    let c = q.map(|(p, n)| *p + *n * h);
                    (c[2] - c[0]).cross(c[3] - c[1]).dot(up) / 2.0
                };
                sum += (cell(0.0) + 4.0 * cell(t / 2.0) + cell(t)) * t / 6.0;
            }
        }
    }
    sum.abs()
}

/// Every edge has two faces, and each of its ends is at its vertex: how far off the worst is, over
/// what the edge and the vertex allow.
fn sealed(b: &Brep) -> f64 {
    let mut worst = 0.0_f64;
    for e in b.edges() {
        assert_eq!(e.uses().count(), 2, "{:?}", e.id());
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("collapsed")
        };
        let room = e.accuracy().map_or(0.0, |a| a.acc.length().mm()).max(1e-5);
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            worst = worst.max(v.point().distance(curve.point(t)) / room);
        }
    }
    worst
}

fn own(k: f64, mirrored: bool, flat: bool) -> [Brep; 3] {
    let m = if mirrored { -1.0 } else { 1.0 };
    let by = |c: Poles, x: f64| c.map(|[a, b]| [a * k * x, b * k]);
    let a = if flat {
        by(
            [
                [-8.0, 9.0],
                [-28.0 / 3.0, 6.0],
                [-32.0 / 3.0, 3.0],
                [-12.0, 0.0],
            ],
            1.0,
        )
    } else {
        by([[-8.0, 9.0], [-5.0, 6.0], [-9.0, 3.5], [-12.0, 0.0]], 1.0)
    };
    let b = by([[5.0, 9.0], [3.5, 6.0], [6.0, 3.5], [9.0, 0.0]], m);
    let top = by([[0.0, -8.0], [2.5, -8.0], [5.0, -4.5], [5.0, 0.0]], m);
    let foot = by([[0.0, -12.0], [4.5, -12.0], [9.0, -5.5], [9.0, 0.0]], m);
    let fa = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let fb = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let wa = if flat {
        let run = vec![Segment::line(
            Point2::new(a[0][0], a[0][1]),
            Point2::new(a[3][0], a[3][1]),
        )];
        let run = Polycurve::new(run, doc().resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(-8.0 * k * m));
        extrude_sheet(&run, &fa, span, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    } else {
        wall(&a, fa, -8.0 * k * m)
    };
    let wb = wall(&b, fb, -8.0 * k);
    let [[ay, az], [bx, bz]] = [mid(&a), mid(&b)];
    let u = [
        held(&wa, Point3::new(0.0, ay, az)),
        held(&wb, Point3::new(bx, 0.0, bz)),
    ];
    let v = [rail(&top, 9.0 * k), rail(&foot, 0.0)];
    let made = boundary_surface(&u, &v, &mut PlainCx::new().cx(&doc())).unwrap();
    [wb, made.body, wa]
}

/// The sheets wall A, patch, wall B stitched into one.
fn whole(k: f64, mirrored: bool, flat: bool) -> Brep {
    let [wb, mid, wa] = own(k, mirrored, flat);
    let body = stitch(
        &[&wb, &mid, &wa],
        Want::Sheets,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .done
    .body;
    assert_eq!(body.faces().len(), 3);
    body
}

/// `sheet` thickened by each of `by`: three faces a side, and a wall on each of the eight rims. The
/// volume is the integral of [`swept`] to what the one new side may be off: a net within 5e-6 of the
/// offset, over the sheet's area (`swept` of a hair's height).
fn thickens(sheet: &Brep, by: &[f64], proofs: Proofs) {
    let area = swept(sheet, 1e-3, 200) / 1e-3;
    for &t in by {
        let how = if t > 0.0 {
            Thicken::Out(Length::from_mm(t))
        } else {
            Thicken::In(Length::from_mm(-t))
        };
        let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
        let (doc, mut scratch) = (doc(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = thicken(sheet, how, Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{t} {proofs:?}: {e:?}"))
            .body;
        let count = [
            made.faces().len(),
            made.edges().len(),
            made.vertices().len(),
        ];
        assert_eq!(count, [14, 28, 16], "{t} {proofs:?}");
        let ends = sealed(&made);
        assert!(
            ends <= 1.0,
            "{t} {proofs:?}: an end {ends} of what is allowed off"
        );
        // the cells' error falls with their width's square
        let (wide, fine) = (swept(sheet, t, 200), swept(sheet, t, 400));
        let want = fine + (fine - wide) / 3.0;
        let v = volume(
            &made,
            RelAccuracy::new(1e-8).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want).abs() < 5e-6 * area,
            "{t} {proofs:?}: {v}, not {want}"
        );
        let full = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{t} {proofs:?}: {:?}", full.list);
    }
}

/// The patch is tangent to its walls at the points its fit runs through and a hair off between them:
/// up to 1.4e-5 on sizes like these, so the offsets part by about the resolution at a thickness of 1.
#[test]
fn a_smooth_patch_between_two_walls_thickens() {
    thickens(
        &whole(1.0, false, false),
        &[1.0, -1.0, 0.5, 2.0],
        Proofs::Prove,
    );
}

#[test]
fn a_smooth_patch_mirrored_and_larger_thickens() {
    thickens(
        &whole(1.5, true, false),
        &[1.0, -1.0, 0.5, 2.0],
        Proofs::Prove,
    );
}

/// Without -1 here and 2 on the larger one: refused under Sample, `SheetWhy::Crease`, as the sampled
/// pcurve of the joint's line states more than its edge allows.
#[test]
fn a_smooth_patch_between_two_walls_thickens_under_sample() {
    thickens(&whole(1.0, false, false), &[1.0, 0.5, 2.0], Proofs::Sample);
    thickens(&whole(1.5, true, false), &[1.0, -1.0, 0.5], Proofs::Sample);
}

/// One wall drawn as a line.
#[test]
fn a_smooth_patch_beside_a_flat_wall_thickens() {
    let sheet = whole(1.0, false, true);
    thickens(&sheet, &[1.0, -1.0], Proofs::Prove);
    thickens(&sheet, &[1.0, -1.0, 2.0], Proofs::Sample);
}
