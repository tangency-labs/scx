// Written for solidcorex. Apache-2.0.
//! A chamfer's face and the same face as another writer has it, a plain net with a
//! parametrisation of its own (row `PF7584`): each proved within `1e-5` of the other at the cost of
//! two nets, and a net moved by twice that found off.
//!
//! The solids: a rectangle 60 x 44 leaning out 4 degrees over 9 mm, its four uprights rounded to
//! 7 and the loop at `z = 0` chamfered; and a plate 12 thick with a hole of radius 5 leaning 20
//! degrees, its top rim chamfered, whose face closes on itself.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, Proofs};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_surface::{SheetGap, Surface, WholeCell, sheet_surface_gap};

use crate::sc::{block, cut, cylinder, frame, mm, rect};
use crate::sc_taper_spline_pick::with_proofs;

const ALLOWED: f64 = 1e-5;

/// Three points of an edge's curve.
fn on(e: &Edge<'_>) -> [Point3; 3] {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a collapsed edge");
    };
    [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t))
}

fn edges(b: &Brep, of: impl Fn([Point3; 3]) -> bool) -> Vec<EdgeId> {
    b.edges().filter(|e| of(on(e))).map(Edge::id).collect()
}

/// The flat face at height `z`.
fn flat(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.uses().all(|x| {
                let e = b.edge(x.record().edge).unwrap();
                on(&e).iter().all(|p| (p.z - z).abs() < 1e-9)
            })
        })
        .expect("a flat face")
        .id()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section, cx: &mut Cx<'_>) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    blend_with(b, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body
}

/// The leaning block, its loop at `z = 0` chamfered `first` on that face and `second` up the
/// sides.
fn leaning(proofs: Proofs, first: f64, second: f64) -> Brep {
    with_proofs(proofs, |cx| {
        let outline = rect([-30.0, -22.0], [30.0, 22.0]);
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = scx_make::Span::new(mm(0.0), mm(9.0));
        let lean = scx_taper::Taper::new(-(4.0_f64.to_radians()), Corner::Extend);
        let block = scx_taper::extrude(&region, &f, span, lean, cx)
            .unwrap()
            .body;
        let ups = edges(&block, |[a, _, b]| (a.z - b.z).abs() > 1.0);
        assert_eq!(ups.len(), 4);
        let rounded = blended(&block, ups, Size::Radius(mm(7.0)), Section::Circle, cx);
        let foot = edges(&rounded, |p| p.iter().all(|p| p.z.abs() < 1e-9));
        assert_eq!(foot.len(), 8);
        chamfered(&rounded, foot, flat(&rounded, 0.0), (first, second), cx)
    })
}

/// The plate with the leaning hole, its rim at `z = 12` chamfered.
fn drilled(proofs: Proofs, first: f64, second: f64) -> Brep {
    let (s, c) = fmath::sin_cos(20.0_f64.to_radians());
    let hole = cylinder([0.0, -12.0 * s, 6.0 - 12.0 * c], [0.0, s, c], 5.0, 24.0);
    let plate = cut(&block([-20.0, -20.0, 0.0], [40.0, 40.0, 12.0]), &hole);
    let rim = edges(&plate, |p| {
        p.iter()
            .all(|p| (p.z - 12.0).abs() < 1e-6 && p.x.abs() < 10.0 && p.y.abs() < 10.0)
    });
    assert!(!rim.is_empty());
    let top = plate
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses()
                    .all(|x| on(&plate.edge(x.record().edge).unwrap())[1].z > 11.9)
        })
        .expect("the top")
        .id();
    with_proofs(proofs, |cx| {
        chamfered(&plate, rim, top, (first, second), cx)
    })
}

fn chamfered(
    b: &Brep,
    edges: Vec<EdgeId>,
    along: FaceId,
    (first, second): (f64, f64),
    cx: &mut Cx<'_>,
) -> Brep {
    let size = Chamfer::Distances {
        first: mm(first),
        second: mm(second),
        along,
    };
    blended(b, edges, Size::Chamfer(size), Section::Chord, cx)
}

/// The blend's face whose middle is `at`'s, and its box.
fn blend_face(b: &Brep, at: impl Fn(Point3) -> bool) -> (Surface, Extent2d) {
    b.faces()
        .find_map(|f| {
            let Surface::Procedural(p) = f.surface() else {
                return None;
            };
            let d = p.net().domain();
            let q = f.surface().point(d.min() + (d.max() - d.min()) / 2.0);
            at(q).then(|| (f.surface().clone(), f.uv_extent().unwrap()))
        })
        .expect("a procedural chamfer face")
}

/// The blend face round the upright at `x > 0`, `y < 0`.
fn corner_face(b: &Brep) -> (Surface, Extent2d) {
    blend_face(b, |q| q.x > 20.0 && q.y < -12.0)
}

/// A rail's point at `u` and its derivative along `u`.
fn rail(s: &Surface, u: f64, v: f64) -> (Point3, Vec3) {
    let j = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
    (Point3::ORIGIN + j.point(), j.get(1, 0).unwrap())
}

fn net(u: KnotVector, points: &[[Point3; 2]], weights: Option<Vec<f64>>) -> Surface {
    let n = points.len();
    let points = points.iter().flatten().map(|p| [p.x, p.y, p.z]).collect();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            u,
            v,
            Net::new(n, 2, points).unwrap(),
            weights.map(|w| Net::new(n, 2, w).unwrap()),
        )
        .unwrap(),
    ))
}

/// Conic arcs along each rail of [`in_conics`]. The rails held along the leaning walls are no
/// conics: two arcs miss them by up to 2.8e-5.
const ARCS: usize = 8;

/// The chord face `s` as [`ARCS`] conic arcs along each rail that keep the rails'
/// ends, their directions there and the conics' shoulders: another parametrisation than the
/// blend's, on the same surface to about a millionth.
fn in_conics(s: &Surface, over: Extent2d) -> Surface {
    let (lo, hi) = (over.min(), over.max());
    let us: Vec<f64> = (0..=ARCS)
        .map(|k| lo.x + (hi.x - lo.x) * (k as f64 / ARCS as f64))
        .collect();
    let mut rows = vec![[Point3::ORIGIN; 2]; 2 * ARCS + 1];
    let mut weights = vec![1.0; 2 * rows.len()];
    for (j, v) in [lo.y, hi.y].into_iter().enumerate() {
        for k in 0..ARCS {
            let ((a, ta), (b, tb)) = (rail(s, us[k], v), rail(s, us[k + 1], v));
            // where the two tangents pass nearest each other
            let (d, n) = (b - a, ta.cross(tb));
            let nn = n.length_squared();
            let c = (a + ta * (d.cross(tb).dot(n) / nn))
                + ((b + tb * (d.cross(ta).dot(n) / nn)) - (a + ta * (d.cross(tb).dot(n) / nn)))
                    / 2.0;
            // the rail's point abreast of the middle of the chord, toward `c`
            let mid = a + d / 2.0;
            let up = c - mid;
            let across = d - up * (d.dot(up) / up.length_squared());
            let (mut x, mut y) = (us[k], us[k + 1]);
            for _ in 0..60 {
                let m = 0.5 * (x + y);
                if (rail(s, m, v).0 - mid).dot(across) < 0.0 {
                    x = m;
                } else {
                    y = m;
                }
            }
            let rise = (rail(s, x, v).0 - mid).dot(up) / up.length_squared();
            rows[2 * k][j] = a;
            rows[2 * k + 1][j] = c;
            rows[2 * k + 2][j] = b;
            weights[2 * (2 * k + 1) + j] = rise / (1.0 - rise);
        }
    }
    let mut knots = vec![0.0; 3];
    for k in 1..ARCS {
        knots.extend([k as f64; 2]);
    }
    knots.extend([ARCS as f64; 3]);
    let u = KnotVector::new(2, knots).unwrap();
    net(u, &rows, Some(weights))
}

/// The closed chord face `s` as `n` cubics along each rail, from `start` of the way round it.
fn in_cubics(s: &Surface, over: Extent2d, start: f64, n: u32) -> Surface {
    let (lo, hi) = (over.min(), over.max());
    let turn = hi.x - lo.x;
    let step = turn / f64::from(n);
    let at = |k: u32, v: f64| {
        let x = (start + f64::from(k % n) / f64::from(n)).fract();
        rail(s, lo.x + turn * x, v)
    };
    let mut rows = Vec::new();
    for k in 0..n {
        let ends = [lo.y, hi.y].map(|v| (at(k, v), at(k + 1, v)));
        if k == 0 {
            rows.push(ends.map(|((a, _), _)| a));
        }
        rows.push(ends.map(|((a, t), _)| a + t * (step / 3.0)));
        rows.push(ends.map(|(_, (b, t))| b - t * (step / 3.0)));
        rows.push(ends.map(|(_, (b, _))| b));
    }
    let mut knots = vec![0.0; 4];
    for k in 1..n {
        knots.extend([f64::from(k); 3]);
    }
    knots.extend([f64::from(n); 4]);
    net(KnotVector::new(3, knots).unwrap(), &rows, None)
}

/// `s` moved by `d`.
fn moved(s: &Surface, d: Vec3) -> Surface {
    let Surface::Nurbs(n) = s else {
        panic!("not a net");
    };
    let p = n.points();
    let points: Vec<[f64; 3]> = p
        .points()
        .iter()
        .map(|p| [p[0] + d.x, p[1] + d.y, p[2] + d.z])
        .collect();
    let axis = scx_nurbs_surface::ParamAxis::U;
    let across = scx_nurbs_surface::ParamAxis::V;
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            n.knot_vector(axis).clone(),
            n.knot_vector(across).clone(),
            Net::new(p.nrows(), p.ncols(), points).unwrap(),
            n.weights().cloned(),
        )
        .unwrap(),
    ))
}

fn box_of(s: &Surface) -> Extent2d {
    let Surface::Nurbs(n) = s else {
        panic!("not a net");
    };
    n.domain()
}

/// Each of the blend's face and `other` within [`ALLOWED`] of the other, each at no more than
/// `most` units; `other` moved by twice that found off both ways.
fn lie_on_each_other(what: &str, (blend, over): &(Surface, Extent2d), other: &Surface, most: u64) {
    let ask = |from: &Surface, over: Extent2d, to: &Surface| {
        let mut budget = Budget::new(1 << 17);
        let stop = Stop::new();
        let g = sheet_surface_gap(from, over, &mut WholeCell, to, ALLOWED, &mut budget, &stop);
        (g, budget.used())
    };
    let mid = over.min() + (over.max() - over.min()) / 2.0;
    let normal = blend.normal(mid, [Approach::Above; 2]).unwrap().as_vec();
    let off = moved(other, normal * (2.0 * ALLOWED));
    for (name, near, far) in [
        (
            "from the blend",
            ask(blend, *over, other),
            ask(blend, *over, &off),
        ),
        (
            "to the blend",
            ask(other, box_of(other), blend),
            ask(&off, box_of(&off), blend),
        ),
    ] {
        assert!(
            matches!(near.0, Ok(SheetGap::Within { bound }) if bound <= ALLOWED),
            "{what} {name}: {near:?}"
        );
        assert!(near.1 <= most, "{what} {name}: {} units", near.1);
        assert!(
            matches!(far.0, Ok(SheetGap::Exceeds { lower, .. })
                if lower > ALLOWED && lower < 3.0 * ALLOWED),
            "{what} {name}, moved: {far:?}"
        );
        assert!(far.1 <= most, "{what} {name}, moved: {} units", far.1);
    }
}

/// Under Prove the blend's own net is far finer than under Sample.
#[test]
fn a_chamfer_round_a_leaning_corner_and_its_written_net_lie_on_each_other() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let face = corner_face(&leaning(proofs, 2.0, 2.0));
        let other = in_conics(&face.0, face.1);
        lie_on_each_other(&format!("{proofs:?}"), &face, &other, 8000);
    }
}

#[test]
fn a_chamfer_of_two_distances_and_its_written_net_lie_on_each_other() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let face = corner_face(&leaning(proofs, 2.5, 1.2));
        let other = in_conics(&face.0, face.1);
        lie_on_each_other(&format!("{proofs:?}"), &face, &other, 8000);
    }
}

/// The rim's face closes on itself, though its domain is bounded; the written net's seam is a
/// third of the way round from the blend's.
#[test]
fn a_chamfer_round_a_leaning_hole_and_its_net_from_another_seam_lie_on_each_other() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let face = blend_face(&drilled(proofs, 1.5, 0.8), |_| true);
        let other = in_cubics(&face.0, face.1, 1.0 / 3.0, 96);
        lie_on_each_other(&format!("{proofs:?}"), &face, &other, 20_000);
    }
}
