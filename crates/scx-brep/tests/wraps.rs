// Written for solidcorex. Apache-2.0.
//! A rod's wall whose two sides at the seam part between their ends, so that it covers a stretch
//! beside the seam twice, at `Draft::finish`: refused where the stretch is over the resolution,
//! however the two images are written, and accepted under it (row PF14082).
//!
//! The wall is 64 round and 40 high. One image of the seam stands `a t^3 (1 - t)` out of the wall's
//! turn at the height `40 t`, at most `27/256 a`, and the edge runs midway between the two. The
//! resolution is 1e-5: 0.00012 gives 1.27e-5 twice and 0.00008 gives 0.84e-5.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, FinishCause, GeometryCause,
    LoopRecord, RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

const H: f64 = 40.0;
/// The radius of a wall 64 round.
const R: f64 = 64.0 / TAU;
const AROUND: f64 = TAU * R;

/// How the seam's two images are written.
#[derive(Clone, Copy, Debug)]
struct Written {
    /// The part of the seam's parameters 0 to 1 the images' knots span: past it their polynomial
    /// runs on.
    knots: [f64; 2],
    /// Whether the height falls off as `t (1 - t)^3` instead, the widest place low on the wall.
    low: bool,
    /// Whether the image at the turn's end stands out, not the one at its start.
    end: bool,
    /// The whole turns the wall's box starts at.
    turns: f64,
}

/// The controls of a quartic over `over` that has the controls `c` over 0 to 1.
fn over(c: [f64; 5], over: [f64; 2]) -> [f64; 5] {
    let [a, b] = over;
    core::array::from_fn(|i| {
        let mut c = c.to_vec();
        for step in 0..4 {
            let t = if step < i { b } else { a };
            c = c.windows(2).map(|w| w[0] * (1.0 - t) + w[1] * t).collect();
        }
        c[0]
    })
}

fn clamped(degree: usize, [a, b]: [f64; 2]) -> KnotVector {
    let knots = [vec![a; degree + 1], vec![b; degree + 1]].concat();
    KnotVector::new(degree, knots).unwrap()
}

/// What `finish` says to the rod whose images part by `a t^3 (1 - t)`.
fn rod(a: f64, w: Written) -> Result<(), FinishCause> {
    let doc = Document::default();
    let mut d = Draft::new();
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let mm = Length::from_mm;
    let ends = [0.0, H].map(|z| {
        d.add_vertex(VertexRecord::new(Point3::new(R, 0.0, z)))
            .unwrap()
    });
    let level = |z, up| Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::X).unwrap();
    // The Bernstein form of `t^3 (1 - t)` is a quarter at its fourth control alone.
    let mut out = [0.0; 5];
    out[if w.low { 1 } else { 3 }] = if w.end { a / 4.0 } else { -a / 4.0 };
    let up: [f64; 5] = core::array::from_fn(|i| H * i as f64 / 4.0);

    let mut edge = |curve, to, ends| {
        let interval = Extent1d::new(0.0, to).unwrap();
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let circle = |z| Curve::Circle(Circle::new(level(z, Vec3::Z), mm(R), f).unwrap());
    let foot = edge(circle(0.0), TAU, [ends[0]; 2]);
    let head = edge(circle(H), TAU, [ends[1]; 2]);
    let points = (0..5).map(|i| [R, out[i] / 2.0, up[i]]).collect();
    let midway = NurbsCurve::new(clamped(4, [0.0, 1.0]), points, None).unwrap();
    let seam = edge(Curve::Nurbs(Arc::new(midway)), 1.0, ends);

    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let on = |e, sense, knots: KnotVector, points: Vec<[f64; 2]>, to: f64| {
        let curve = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let interval = Extent1d::new(0.0, to).unwrap();
        let mut u = EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval });
        u.bound = Some(Arc::new(Recorded::measured(mm(9.9e-6)).unwrap()));
        u
    };
    let from = w.turns * AROUND;
    let to = from + AROUND;
    let side = |sense, at: f64, stands_out: bool| {
        let (u, v) = (over(out, w.knots), over(up, w.knots));
        let points = (0..5)
            .map(|i| [if stands_out { at + u[i] } else { at }, v[i]])
            .collect();
        on(seam, sense, clamped(4, w.knots), points, 1.0)
    };
    let rim = |e, sense, z| {
        let points = vec![[from, z], [to, z]];
        on(e, sense, clamped(1, [0.0, TAU]), points, TAU)
    };
    let around = vec![
        rim(foot, f, 0.0),
        side(f, to, w.end),
        rim(head, r, H),
        side(r, from, !w.end),
    ];
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(R), f).unwrap());
    let shells = [outer, inner];
    d.add_face(FaceRecord::new(wall, shells, vec![LoopRecord::new(around)]))
        .unwrap();
    for (z, up, e, sense) in [(0.0, -Vec3::Z, foot, r), (H, Vec3::Z, head, f)] {
        let plane = Surface::Plane(Plane::new(level(z, up)));
        let loops = d.exact_loops(&plane, &[vec![(e, sense)]], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, shells, loops)).unwrap();
    }
    d.finish(&doc).map(|_| ()).map_err(|u| u.cause)
}

/// The stretch's two answers, for one way of writing the images.
fn told_apart(w: Written) {
    for a in [0.0, 0.000_08] {
        assert_eq!(rod(a, w), Ok(()), "{a} {w:?}");
    }
    for a in [0.000_12, 0.000_15] {
        let said = rod(a, w);
        assert!(
            matches!(
                said,
                Err(FinishCause::Geometry(GeometryCause::FaceWraps {
                    direction: 0,
                    ..
                }))
            ),
            "{a} {w:?}: {said:?}"
        );
    }
}

/// The images' controls differ by 2e-14 at most where the knots end at 1/2048, and the images by
/// 1.58e-5 further on.
#[test]
fn a_wall_covered_twice_past_its_images_knots_is_refused() {
    let g = 1.0 / 2048.0;
    for end in [false, true] {
        for (knots, low) in [
            ([0.0, g], false),
            ([1.0 - g, 1.0], true),
            ([0.0, 1.0], false),
            ([0.0, 1.0], true),
        ] {
            told_apart(Written {
                knots,
                low,
                end,
                // The image that stands out runs beside nought, where a control can hold 2e-14.
                turns: if end { -1.0 } else { 0.0 },
            });
        }
    }
}

/// Far round, where a place rounds by 1e-6, the two images are still told from each other.
#[test]
fn a_wall_covered_twice_many_turns_round_is_refused() {
    for end in [false, true] {
        for turns in [3.0, -67_108_864.0, 67_108_864.0] {
            told_apart(Written {
                knots: [0.0, 1.0],
                low: false,
                end,
                turns,
            });
        }
    }
}
