// Written for solidcorex. Apache-2.0.
//! PF1649: the writer's coedge pcurves against truth. Every pcurve written is evaluated in the
//! model's own terms (its kind's formula, then the face's carrier by STEP's chart formula,
//! independent of the kernel's uv) at five parameters of its edge, and must land on the body's
//! edge curve at the same parameter. Bodies whose uses are all exact write every coedge's
//! pcurve; a procedural face's are left out (never fitted); a model read with or without its
//! pcurves gives the same body.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_cadir::{Gaps, Model, Pcurve, Sense, SurfaceCarrier, Written, read, write};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_step::Note;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.0),
    )
    .unwrap()
}

/// The model of `w` (its provenance is read by the tests that ask for it).
fn model(w: &Written) -> Model {
    w.clone().into_parts().0
}

fn written(b: &Brep) -> Written {
    run(|cx| write(b, cx)).unwrap()
}

type V = [f64; 3];

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn unit(a: V) -> V {
    mul(a, 1.0 / (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt())
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The model pcurve at `t`, by its kind's formula.
fn pcurve_at(p: &Pcurve, t: f64) -> [f64; 2] {
    let conic = |c: [f64; 2], x: [f64; 2], a: f64, b: f64, s: Sense| {
        let n = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let (xx, xy) = (x[0] / n, x[1] / n);
        let b = if s == Sense::Forward { b } else { -b };
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        [
            c[0] + a * ct * xx - b * st * xy,
            c[1] + a * ct * xy + b * st * xx,
        ]
    };
    match p {
        Pcurve::Line { origin, direction } => {
            [origin[0] + t * direction[0], origin[1] + t * direction[1]]
        }
        Pcurve::Circle {
            centre,
            x,
            radius,
            sense,
        } => conic(*centre, *x, *radius, *radius, *sense),
        Pcurve::Ellipse {
            centre,
            x,
            major,
            minor,
            sense,
        } => conic(*centre, *x, *major, *minor, *sense),
        Pcurve::Nurbs(n) => {
            let kv = KnotVector::new(n.degree as usize, n.knots.clone()).unwrap();
            let c = NurbsCurve::new(kv, n.points.clone(), n.weights.clone()).unwrap();
            c.point(t, Approach::Above).unwrap()
        }
        Pcurve::NurbsWeighted(_) => panic!("the writer writes none"),
    }
}

/// The carrier at STEP's chart point `q`, by STEP's formulas; `None` for a NURBS carrier.
fn step_at(s: &SurfaceCarrier, q: [f64; 2]) -> Option<V> {
    let axes = |f: &scx_cadir::Frame| {
        let z = unit(f.axis);
        let x = unit(f.x);
        (f.origin, x, cross(z, x), z)
    };
    let (u, v) = (q[0], q[1]);
    Some(match s {
        SurfaceCarrier::Plane { frame } => {
            let (o, x, y, _) = axes(frame);
            add(o, add(mul(x, u), mul(y, v)))
        }
        SurfaceCarrier::Cylinder { frame, radius } => {
            let (o, x, y, z) = axes(frame);
            let d = add(mul(x, fmath::cos(u)), mul(y, fmath::sin(u)));
            add(o, add(mul(d, *radius), mul(z, v)))
        }
        SurfaceCarrier::Cone {
            frame,
            radius,
            half_angle,
        } => {
            let (o, x, y, z) = axes(frame);
            let d = add(mul(x, fmath::cos(u)), mul(y, fmath::sin(u)));
            add(
                o,
                add(mul(d, radius + v * fmath::tan(*half_angle)), mul(z, v)),
            )
        }
        SurfaceCarrier::Sphere { frame, radius } => {
            let (o, x, y, z) = axes(frame);
            let d = add(mul(x, fmath::cos(u)), mul(y, fmath::sin(u)));
            add(
                o,
                add(
                    mul(d, radius * fmath::cos(v)),
                    mul(z, radius * fmath::sin(v)),
                ),
            )
        }
        SurfaceCarrier::Torus {
            frame,
            major,
            minor,
        } => {
            let (o, x, y, z) = axes(frame);
            let d = add(mul(x, fmath::cos(u)), mul(y, fmath::sin(u)));
            add(
                o,
                add(
                    mul(d, major + minor * fmath::cos(v)),
                    mul(z, minor * fmath::sin(v)),
                ),
            )
        }
        _ => return None,
    })
}

/// Checks every written pcurve against the body's edge curve; returns (with, without).
fn check(b: &Brep, w: &Written) -> (usize, usize) {
    let m = &model(w);
    let (mut with, mut without) = (0, 0);
    for c in &m.coedges {
        let Some(p) = &c.pcurve else {
            without += 1;
            continue;
        };
        with += 1;
        let lp = m.loops.iter().find(|l| l.id == c.owner_loop).unwrap();
        let face = m.faces.iter().find(|f| f.id == lp.face).unwrap();
        let surf = m.surfaces.iter().find(|s| s.id == face.surface).unwrap();
        let (eid, _) = w.edges.iter().find(|(_, i)| *i == c.edge).unwrap();
        let EdgeShape::Curve { curve, interval } = b.edge(*eid).unwrap().geometry().shape.clone()
        else {
            panic!("collapsed edge with a coedge")
        };
        let (fid, _) = w.faces.iter().find(|(_, i)| *i == face.id).unwrap();
        for i in 0..=4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4.0;
            let q = pcurve_at(p, t);
            let on = step_at(&surf.carrier, q).unwrap_or_else(|| {
                // A NURBS carrier is the face's net as written, in the same knots.
                let s = b
                    .face(*fid)
                    .unwrap()
                    .surface()
                    .point(Point2::new(q[0], q[1]));
                [s.x, s.y, s.z]
            });
            let e = curve.point(t);
            let (dx, dy, dz) = (on[0] - e.x, on[1] - e.y, on[2] - e.z);
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            assert!(
                d <= 1e-9,
                "{} on {} at t {t}: {d} ({p:?} on {:?})",
                c.id,
                face.id,
                surf.carrier
            );
        }
    }
    (with, without)
}

/// The same body read from the model with its pcurves and with them all removed.
fn reads_the_same(m: &Model) {
    let mut bare = m.clone();
    for c in &mut bare.coedges {
        c.pcurve = None;
    }
    let shape = |m: &Model| {
        let r = run(|cx| read(m, Gaps::AsWritten, cx)).unwrap();
        r.bodies
            .iter()
            .flat_map(|b| &b.outcome.as_ref().unwrap().regions)
            .map(|g| {
                assert!(g.refused.is_empty(), "{:?}", g.refused);
                let b = &g.outcome.as_ref().unwrap().body;
                (b.vertices().count(), b.edges().count(), b.faces().len())
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(shape(m), shape(&bare));
}

fn all_written(b: &Brep, what: &str) {
    let w = written(b);
    let (with, without) = check(b, &w);
    assert!(with > 0, "{what}: no pcurve written");
    assert_eq!(
        without,
        0,
        "{what}: {without} of {} left out",
        with + without
    );
    reads_the_same(&model(&w));
}

#[test]
fn a_block_writes_every_coedge_pcurve_on_its_planes() {
    let doc = Document::default();
    let b = scx_make::block(
        &at([1.0, 2.0, 3.0]),
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    all_written(&b, "block");
}

#[test]
fn quadric_solids_write_their_pcurves_in_steps_chart() {
    let doc = Document::default();
    let cx = || PlainCx::new();
    let cyl = scx_make::cylinder(&tilted(), mm(2.0), mm(5.0), &mut cx().cx(&doc))
        .unwrap()
        .body;
    all_written(&cyl, "cylinder");
    let sph = scx_make::sphere(&tilted(), mm(3.0), &mut cx().cx(&doc))
        .unwrap()
        .body;
    all_written(&sph, "sphere");
    let tor = scx_make::torus(&tilted(), mm(4.0), mm(1.0), &mut cx().cx(&doc))
        .unwrap()
        .body;
    all_written(&tor, "torus");
    // Widening and narrowing along the frame's z: the narrowing one is written about the
    // turned axis, its angle and height negated.
    for radii in [[3.0, 1.0], [1.0, 3.0]] {
        let cone = scx_make::cone(
            &tilted(),
            [mm(radii[0]), mm(radii[1])],
            mm(4.0),
            &mut cx().cx(&doc),
        )
        .unwrap()
        .body;
        all_written(&cone, "cone");
    }
}

#[test]
fn a_hole_through_a_block_writes_circles_on_the_planes() {
    let doc = Document::default();
    let block = scx_make::block(&at([0.0; 3]), [mm(6.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let pin = scx_make::cylinder(
        &at([3.0, 3.0, -1.0]),
        mm(1.5),
        mm(8.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = run(|cx| boolean(&block, &pin, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let w = written(&b);
    let (with, without) = check(&b, &w);
    assert!(
        model(&w)
            .coedges
            .iter()
            .any(|c| matches!(c.pcurve, Some(Pcurve::Circle { .. }))),
        "no circle pcurve"
    );
    assert_eq!(without, 0, "{without} of {} left out", with + without);
    reads_the_same(&model(&w));
}

/// The biquadratic NURBS ball (as scx-make's closed-solid tests build it).
fn nurbs_ball(r: f64) -> NurbsSurface<3> {
    let h = FRAC_1_SQRT_2;
    let circle = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], h),
        ([-1.0, 0.0], 1.0),
        ([-1.0, -1.0], h),
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
    ];
    let meridian = [
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (c, w) in circle {
        for (m, v) in meridian {
            points.push([r * m[0] * c[0], r * m[0] * c[1], r * m[1]]);
            weights.push(w * v);
        }
    }
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 5, points).unwrap(),
        Some(Net::new(9, 5, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn a_nurbs_face_writes_its_pcurves_in_its_knots() {
    let b = scx_make::nurbs_solid(
        nurbs_ball(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let w = written(&b);
    let (with, _) = check(&b, &w);
    assert!(with > 0, "no pcurve written on the NURBS face");
    reads_the_same(&model(&w));
}

/// The bilinear saddle `(u, v, u v)` over the unit square, one sheet face, its side at `u = 1`
/// a quadratic spline whose parameter is not the surface's (as scx-step's uneven-side test):
/// the exact writer has no closed form there and the reader fits it. `pcurve` is that side's
/// pcurve as the model gives it.
fn saddle(pcurve: Option<Pcurve>) -> Model {
    use scx_cadir::{
        Body, BodyKind, Boundary, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face, FaceLoops,
        LengthUnit, Loop, NurbsCurve, NurbsSurface, Region, Shell, Surface, Vertex,
    };
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0],
    ];
    let s = |x: &str| x.to_owned();
    let line = |a: [f64; 3], b: [f64; 3]| CurveCarrier::Line {
        origin: a,
        direction: [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
    };
    let mut curves = vec![
        Curve {
            id: s("c0"),
            carrier: line(p[0], p[1]),
        },
        Curve {
            id: s("c1"),
            carrier: CurveCarrier::Nurbs(NurbsCurve {
                degree: 2,
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                points: vec![p[1], [1.0, 0.1, 0.1], p[2]],
                weights: None,
                periodic: false,
            }),
        },
    ];
    curves.push(Curve {
        id: s("c2"),
        carrier: line(p[2], p[3]),
    });
    curves.push(Curve {
        id: s("c3"),
        carrier: line(p[3], p[0]),
    });
    let edges = (0..4)
        .map(|i| Edge {
            id: format!("e{i}"),
            carrier: EdgeCarrier::Curve(format!("c{i}")),
            start: format!("v{i}"),
            end: format!("v{}", (i + 1) % 4),
            tolerance: None,
        })
        .collect();
    let coedges = (0..4)
        .map(|i| Coedge {
            id: format!("ce{i}"),
            owner_loop: s("l"),
            edge: format!("e{i}"),
            sense: Sense::Forward,
            pcurve: if i == 1 { pcurve.clone() } else { None },
        })
        .collect();
    Model {
        units: LengthUnit::Millimetre,
        tolerance: None,
        description: Vec::new(),
        bodies: vec![Body {
            id: s("b"),
            name: None,
            kind: BodyKind::Sheet,
            regions: vec![s("r")],
            placement: None,
        }],
        regions: vec![Region {
            id: s("r"),
            body: s("b"),
            shells: vec![s("sh")],
        }],
        shells: vec![Shell {
            id: s("sh"),
            region: s("r"),
            faces: vec![s("f")],
            wire_edges: vec![],
            free_vertices: vec![],
        }],
        faces: vec![Face {
            id: s("f"),
            shell: s("sh"),
            surface: s("s"),
            sense: Sense::Forward,
            loops: FaceLoops::Classified {
                outer: s("l"),
                inner: vec![],
            },
            tolerance: None,
        }],
        loops: vec![Loop {
            id: s("l"),
            face: s("f"),
            boundary: Boundary::Ring((0..4).map(|i| format!("ce{i}")).collect()),
        }],
        coedges,
        edges,
        vertices: (0..4)
            .map(|i| Vertex {
                id: format!("v{i}"),
                point: p[i],
                tolerance: None,
            })
            .collect(),
        curves,
        sources: vec![],
        surfaces: vec![Surface {
            id: s("s"),
            carrier: SurfaceCarrier::Nurbs(NurbsSurface {
                u_degree: 1,
                v_degree: 1,
                u_knots: vec![0.0, 0.0, 1.0, 1.0],
                v_knots: vec![0.0, 0.0, 1.0, 1.0],
                points: vec![vec![p[0], p[3]], vec![p[1], p[2]]],
                weights: None,
                u_periodic: false,
                v_periodic: false,
            }),
        }],
    }
}

/// A model pcurve is taken as given where the exact writer has no closed form (PF1577 ruling
/// A): the saddle's uneven side is fitted without one, and with its exact pcurve
/// (`(1, y(t))`, the side's own quadratic in `y`) it is taken as given, not fitted; the
/// sheet is the same.
#[test]
fn a_given_pcurve_is_taken_where_the_reader_would_fit() {
    fn loaded(m: &Model) -> (scx_cadir::Read, usize) {
        let r = run(|cx| read(m, Gaps::AsWritten, cx)).unwrap();
        let fitted = {
            let l = r.bodies[0].outcome.as_ref().unwrap().regions[0]
                .outcome
                .as_ref()
                .unwrap();
            l.notes
                .iter()
                .filter(|n| matches!(n, Note::Fitted { .. }))
                .count()
        };
        (r, fitted)
    }
    let (_, without) = loaded(&saddle(None));
    assert_eq!(without, 1, "the uneven side is not fitted");
    let exact = Pcurve::Nurbs(scx_cadir::NurbsPcurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: vec![[1.0, 0.0], [1.0, 0.1], [1.0, 1.0]],
        weights: None,
    });
    let (r, with) = loaded(&saddle(Some(exact)));
    assert_eq!(with, 0, "the given pcurve is fitted again");
    let body = &r.bodies[0].outcome.as_ref().unwrap().regions[0]
        .outcome
        .as_ref()
        .unwrap()
        .body;
    assert_eq!(body.faces().len(), 1);
    let taken = body
        .faces()
        .flat_map(|f| f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()))
        .any(|u| {
            matches!(u.geom(), scx_brep::UseGeom::Pcurve {
                curve: scx_curve::Curve2::Nurbs(n), ..
            } if n.points() == [[1.0, 0.0], [1.0, 0.1], [1.0, 1.0]])
        });
    assert!(taken, "the given pcurve is not on the use");
    reads_the_same(&saddle(None));
}

/// The saddle's uneven side with its pcurve's middle point moved by 0.00005 along the side: the trim
/// then lies up to `0.000025 sqrt 2`, 0.0000354, off the edge's curve. An edge that states 0.00008 of
/// its own keeps it, its gap recorded as it is. So does one that states 0.00003: the face allows the
/// resolution, 0.00001, past what the edge states. One that states nothing, 0.00002 or 0.000025 is
/// refused with that gap, whatever the model states for the whole.
#[test]
fn a_given_trim_is_held_to_what_its_own_edge_states() {
    let off = 5e-5;
    let gap = off / 2.0 * core::f64::consts::SQRT_2;
    let side = Pcurve::Nurbs(scx_cadir::NurbsPcurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: vec![[1.0, 0.0], [1.0, 0.1 + off], [1.0, 1.0]],
        weights: None,
    });
    for whole in [None, Some(2e-5)] {
        for (own, kept) in [
            (None, false),
            (Some(2e-5), false),
            // the trim's gap lies past 0.00003 and within it and the resolution together
            (Some(3e-5), true),
            (Some(2.5e-5), false),
            (Some(8e-5), true),
            // no tolerance at all
            (Some(-1.0), false),
            (Some(f64::NAN), false),
        ] {
            let what = format!("{whole:?} {own:?}");
            let mut m = saddle(Some(side.clone()));
            m.tolerance = whole;
            m.edges[1].tolerance = own;
            let r = run(|cx| read(&m, Gaps::AsWritten, cx)).unwrap();
            let out = &r.bodies[0].outcome.as_ref().unwrap().regions[0].outcome;
            if !kept {
                let why = format!("{:?}", out.as_ref().unwrap_err());
                assert!(why.contains("PastReach"), "{what}: {why}");
                continue;
            }
            let l = out.as_ref().unwrap();
            assert!(l.findings.is_clean(), "{what}: {:?}", l.findings);
            let said = (l.body.faces())
                .flat_map(|f| f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()))
                .filter_map(|u| u.bound().map(|b| b.acc.length().mm()))
                .fold(0.0, f64::max);
            assert!(said >= gap && said < 1.05 * gap, "{what}: {said} {gap}");
            assert!(l.raised.is_empty(), "{what}: {:?}", l.raised);
        }
    }
}

/// An eighth of a ball of radius 5 about `c` as one sheet face on a net whose `u = 0` side is the
/// ball's top point. Its three sides are quarter circles; no edge is written for the point. A side from
/// the top is an arc of the net's own parameter with its trim given, or (`plain`, by the net's `v = 0`
/// and `v = 1` side) a circle by its angle, whose trim has no closed form and is fitted: a quarter from
/// the angle `from` on, which starts at the top or (`home`) ends there.
fn ball_corner(c: V, plain: [bool; 2], (from, home): (f64, bool), back: bool) -> Model {
    use scx_cadir::{
        Body, BodyKind, Boundary, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face, FaceLoops,
        Frame, LengthUnit, Loop, NurbsCurve, NurbsSurface, Region, Shell, Surface, Vertex,
    };
    let (r, h) = (5.0, FRAC_1_SQRT_2);
    let s = |x: &str| x.to_owned();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let ways = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let at = |g: f64, [x, y]: [f64; 2], z: f64| add(c, [r * g * x, r * g * y, r * z]);
    let arc = |points: Vec<V>| {
        CurveCarrier::Nurbs(NurbsCurve {
            degree: 2,
            knots: knots.clone(),
            points,
            weights: Some(vec![1.0, h, 1.0]),
            periodic: false,
        })
    };
    // the circle about `c` through `a` at the angle `t` and through `b` a quarter on
    let circle = |a: V, b: V, t: f64| {
        let x = add(mul(a, fmath::cos(t)), mul(b, -fmath::sin(t)));
        let y = add(mul(a, fmath::sin(t)), mul(b, fmath::cos(t)));
        CurveCarrier::Circle {
            frame: Frame {
                origin: c,
                axis: cross(x, y),
                x,
            },
            radius: r,
        }
    };
    let (up, quarter) = ([0.0, 0.0, 1.0], core::f64::consts::FRAC_PI_2);
    let mut m = Model {
        units: LengthUnit::Millimetre,
        tolerance: None,
        description: Vec::new(),
        bodies: vec![Body {
            id: s("b"),
            name: None,
            kind: BodyKind::Sheet,
            regions: vec![s("r")],
            placement: None,
        }],
        regions: vec![Region {
            id: s("r"),
            body: s("b"),
            shells: vec![s("sh")],
        }],
        shells: vec![Shell {
            id: s("sh"),
            region: s("r"),
            faces: vec![s("f")],
            wire_edges: vec![],
            free_vertices: vec![],
        }],
        faces: vec![Face {
            id: s("f"),
            shell: s("sh"),
            surface: s("s"),
            sense: if back {
                Sense::Reversed
            } else {
                Sense::Forward
            },
            loops: FaceLoops::Classified {
                outer: s("l"),
                inner: vec![],
            },
            tolerance: None,
        }],
        loops: vec![],
        coedges: vec![],
        edges: vec![],
        vertices: [
            ("top", [0.0; 2], 1.0),
            ("a", ways[0], 0.0),
            ("b", ways[2], 0.0),
        ]
        .map(|(id, way, z)| Vertex {
            id: s(id),
            point: at(1.0, way, z),
            tolerance: None,
        })
        .to_vec(),
        curves: vec![],
        sources: vec![],
        surfaces: vec![Surface {
            id: s("s"),
            carrier: SurfaceCarrier::Nurbs(NurbsSurface {
                u_degree: 2,
                v_degree: 2,
                u_knots: knots.clone(),
                v_knots: knots.clone(),
                points: [(0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
                    .map(|(g, z)| ways.map(|w| at(g, w, z)).to_vec())
                    .to_vec(),
                weights: Some(
                    [1.0, h, 1.0]
                        .map(|a| [1.0, h, 1.0].map(|b| a * b).to_vec())
                        .to_vec(),
                ),
                u_periodic: false,
                v_periodic: false,
            }),
        }],
    };
    let out = |[x, y]: [f64; 2]| [x, y, 0.0];
    let side = |way: [f64; 2], plain: bool| match (plain, home) {
        (true, false) => circle(up, out(way), from),
        (true, true) => circle(out(way), up, from),
        (false, _) => arc(vec![
            at(0.0, way, 1.0),
            at(1.0, way, 1.0),
            at(1.0, way, 0.0),
        ]),
    };
    // the loop leaves the top along v = 0, runs the rim and comes back along v = 1
    for (id, far, way, v, plain) in [
        ("down", "a", ways[0], 0.0, plain[0]),
        ("rim", "b", ways[2], f64::NAN, true),
        ("home", "b", ways[2], 1.0, plain[1]),
    ] {
        let rim = id == "rim";
        let to_top = plain && home && !rim;
        let (start, end) = match (rim, to_top) {
            (true, _) => ("a", "b"),
            (false, true) => (far, "top"),
            (false, false) => ("top", far),
        };
        let carrier = if rim {
            circle(out(ways[0]), out(ways[2]), 0.0)
        } else {
            side(way, plain)
        };
        m.curves.push(Curve {
            id: format!("{id}_"),
            carrier,
        });
        m.edges.push(Edge {
            id: s(id),
            carrier: EdgeCarrier::Bounded {
                curve: format!("{id}_"),
                interval: match (rim, plain) {
                    (true, _) => [0.0, quarter],
                    (false, true) => [from, from + quarter],
                    (false, false) => [0.0, 1.0],
                },
            },
            start: s(start),
            end: s(end),
            tolerance: None,
        });
        // whether the loop, run forward, runs the edge forward
        let with = (id != "home") != to_top;
        m.coedges.push(Coedge {
            id: format!("c_{id}"),
            owner_loop: s("l"),
            edge: s(id),
            sense: if with == back {
                Sense::Reversed
            } else {
                Sense::Forward
            },
            pcurve: (!plain).then(|| {
                Pcurve::Nurbs(scx_cadir::NurbsPcurve {
                    degree: 1,
                    knots: vec![0.0, 0.0, 1.0, 1.0],
                    points: vec![[0.0, v], [1.0, v]],
                    weights: None,
                })
            }),
        });
    }
    let mut ring: Vec<String> = m.coedges.iter().map(|c| c.id.clone()).collect();
    if back {
        ring.reverse();
    }
    m.loops.push(Loop {
        id: s("l"),
        face: s("f"),
        boundary: Boundary::Ring(ring),
    });
    m
}

/// The corner of a round box edge, a net with one side drawn together in a point that the loop has no edge
/// for: it reads whichever of the two sides that meet there has its trim fitted, before the point or after
/// it, either way round and wherever it stands, the point's side run along from the one to the other.
/// A side written as the piece of its circle from 180 to 270 degrees, which ends at the point, was
/// refused (`PoleEdgeOffPole`): its fitted trim ends a rounding beside the net.
#[test]
fn a_ball_corner_reads_whichever_side_at_its_point_is_fitted() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let mut wrong = Vec::new();
    for c in [[0.0; 3], [5.0, 95.0, 55.0], [-7.3, 0.4, 1201.7]] {
        for plain in [[false, false], [false, true], [true, false], [true, true]] {
            for from in [0.0, 1.1, PI, 3.0 * FRAC_PI_2] {
                for (home, back) in [(false, false), (false, true), (true, false), (true, true)] {
                    let m = ball_corner(c, plain, (from, home), back);
                    if let Err(e) = corner_reads(&m) {
                        wrong.push(format!("{c:?} {plain:?} {from} {home} {back}: {e}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// That a [`ball_corner`] reads clean, and its point's side is run from `v = 1` to `v = 0` or back.
fn corner_reads(m: &Model) -> Result<(), String> {
    let r = run(|cx| read(m, Gaps::AsWritten, cx)).unwrap();
    let g = &r.bodies[0].outcome.as_ref().unwrap().regions[0];
    let l = g.outcome.as_ref().map_err(|e| format!("{e:?}"))?;
    let full = run(|cx| scx_check::check(&l.body, cx, scx_check::Scope::Full)).unwrap();
    if !l.findings.is_clean() || !full.is_clean() {
        return Err(format!("{:?} {full:?}", l.findings));
    }
    let along = (l.body.faces())
        .flat_map(|f| f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()))
        .filter_map(|u| match u.geom() {
            scx_brep::UseGeom::Pcurve { curve, interval } => {
                Some([interval.min(), interval.max()].map(|t| curve.point(t)))
            }
            scx_brep::UseGeom::Point(_) => None,
        })
        .filter(|e| e.iter().all(|p| p.x.abs() < 1e-5))
        .map(|[p, q]| (p.y - q.y).abs())
        .collect::<Vec<_>>();
    if matches!(along[..], [d] if (d - 1.0).abs() < 1e-5) {
        Ok(())
    } else {
        Err(format!("the point's side is run by {along:?}"))
    }
}

/// A pcurve the reader cannot hold is refused by name, where it takes the face's pcurves.
#[test]
fn a_pcurve_that_is_not_a_curve_is_refused() {
    let doc = Document::default();
    let b = scx_make::block(&at([0.0; 3]), [mm(1.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mut m = written(&b).into_parts().0;
    m.coedges[0].pcurve = Some(Pcurve::Line {
        origin: [0.0, f64::NAN],
        direction: [1.0, 0.0],
    });
    let r = run(|cx| read(&m, Gaps::AsWritten, cx)).unwrap();
    let refused: Vec<_> = r
        .bodies
        .iter()
        .flat_map(|b| &b.outcome.as_ref().unwrap().regions)
        .flat_map(|g| g.refused.iter())
        .collect();
    assert!(format!("{refused:?}").contains("Pcurve"), "{refused:?}");
}

/// A procedural face's pcurves are left out: never fitted on write.
#[test]
fn a_procedural_faces_pcurves_are_left_out() {
    let b = screw_body();
    let w = written(&b);
    assert!(!w.approximations.is_empty());
    check(&b, &w);
    let m = model(&w);
    for a in &w.approximations {
        let (_, fid) = w.faces.iter().find(|(f, _)| *f == a.face).unwrap();
        let loops: Vec<_> = m.loops.iter().filter(|l| l.face == *fid).collect();
        for c in &m.coedges {
            if loops.iter().any(|l| l.id == c.owner_loop) {
                assert!(c.pcurve.is_none(), "{} on a net", c.id);
            }
        }
    }
    reads_the_same(&m);
}

/// A two-turn screw of a square section about z (its walls procedural, written as nets; its
/// inner wall a cylinder of reversed sense).
fn screw_body() -> Brep {
    let doc = Document::default();
    let seg = |a: [f64; 2], b: [f64; 2]| {
        scx_planar::Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
    };
    let region = scx_planar::Region::new(
        vec![
            seg([5.0, 0.0], [6.0, 0.0]),
            seg([6.0, 0.0], [6.0, 1.0]),
            seg([6.0, 1.0], [5.0, 1.0]),
            seg([5.0, 1.0], [5.0, 0.0]),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let screw = scx_make::Screw {
        pitch: 2.0,
        turns: 2.0,
        law: vec![scx_make::LawPoint {
            turn: 0.0,
            offset: 0.0,
        }],
    };
    scx_make::screw(
        &region,
        &at([0.0; 3]),
        scx_make::ScrewAxis::of(&at([0.0; 3])),
        &screw,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}
