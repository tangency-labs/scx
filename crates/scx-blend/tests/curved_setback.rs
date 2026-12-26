// Written for solidcorex. Apache-2.0.
//! Setbacks beside curved faces (#2343; the pin's `issue_2343_curved_setback.rs`), against
//! closed forms.
//!
//! **The D prism** (the pin's `d_prism_case`): a disc of radius 10 less `x > 4`, 10 high; its
//! top corner `V = (4, √84, 10)`, where the top, the flat and the convex cylinder meet, with
//! the top's chord, the upright and the top's arc rounded 2, 2.5 and 3. Every round's least is
//! under a quarter of its radius past 1.25 r, so the setbacks are the pin's `1.5 r`: 3, 3.75
//! and 4.5. Each round's ball at its setback is in closed form: the chord's between two planes,
//! the upright's `2.5` from the flat and `7.5` from the axis, the arc's on the circle of radius
//! 7 at height 7, `4.5` along the arc of radius 10 from `V`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Corner, CrossingMiss, CurvedFace, EdgeSetback, FillMade, HoleError,
    LeastSetback, PlanError, SectionForm, SetBack, SetbackError, Size, SpringForm, SpringWhy,
    TraceError, least_setback, plan, setback_fill, setback_hole, setbacks,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The disc of radius 10 about `(o, o)` less `x > o + 4`, from `z = o` up 10.
fn d_prism(o: f64) -> Brep {
    let c = with_cx(|cx| scx_make::cylinder(&up(p(o, o, o)), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let cut = with_cx(|cx| {
        scx_make::block(
            &up(p(o + 4.0, o - 50.0, o - 50.0)),
            [mm(50.0), mm(100.0), mm(100.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&c, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(e: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// The D prism about `o`, its corner's rounds (the chord, the upright, the arc) and their
/// asks, planned.
struct Prism {
    o: f64,
    body: Brep,
    edges: [EdgeId; 3],
    asks: Vec<BlendAsk>,
    plan: scx_blend::Plan,
}

const SQRT84: f64 = 9.165_151_389_911_68;

impl Prism {
    fn new(o: f64) -> Self {
        let body = d_prism(o);
        let edges = [
            p(o + 4.0, o, o + 10.0),
            p(o + 4.0, o + SQRT84, o + 5.0),
            p(o - 10.0, o, o + 10.0),
        ]
        .map(|q| edge_at(&body, q));
        let asks: Vec<BlendAsk> = edges
            .iter()
            .zip([2.0, 2.5, 3.0])
            .map(|(&e, r)| ask(e, r))
            .collect();
        let plan = plan(
            &body,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        Self {
            o,
            body,
            edges,
            asks,
            plan,
        }
    }

    /// The corner at `V`.
    fn corner(&self) -> &Corner {
        let v = p(self.o + 4.0, self.o + SQRT84, self.o + 10.0);
        self.plan
            .corners()
            .iter()
            .find(|c| {
                self.body
                    .vertex(c.vertex())
                    .is_some_and(|x| (x.point() - v).length() < 1e-6)
            })
            .expect("the corner at V")
    }

    fn opts(&self, asked: &[(usize, f64)]) -> BlendOptions {
        BlendOptions {
            setbacks: asked
                .iter()
                .map(|&(i, d)| SetBack {
                    edge: self.edges[i],
                    vertex: Some(self.corner().vertex()),
                    distance: mm(d),
                })
                .collect(),
            ..BlendOptions::default()
        }
    }
}

fn near(a: Point3, b: Point3, tol: f64, what: &str) {
    assert!((a - b).length() <= tol, "{what}: {a:?} != {b:?}");
}

/// The setbacks at the D prism's corner are the pin's 3, 3.75 and 4.5, their rail ends the
/// balls' feet in closed form, at the origin and far from it (the pin's
/// `d_prism_corner_far_from_the_origin_is_a_setback`: the crossings are solved to the
/// rounding of the corner's coordinates).
#[test]
fn d_prism_setbacks_are_one_and_a_half_radii_with_their_feet() {
    for o in [0.0, 1.0e3, -4.0e3, 1.0e4] {
        let prism = Prism::new(o);
        let sets = setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(sets.len(), 3);
        let tol = 1e-9 * (1.0 + o.abs());
        for (i, want) in [3.0, 3.75, 4.5].into_iter().enumerate() {
            let s = sets.iter().find(|s| s.edge == prism.edges[i]).unwrap();
            assert!(
                (s.chosen.mm() - want).abs() <= 1e-9 * want,
                "at {o}, edge {i}: {}",
                s.chosen.mm()
            );
            assert!(s.least.mm() < s.chosen.mm() && s.least.mm() > 0.0);
            let feet: Vec<Point3> = match i {
                // the chord: at y = √84 - 3, its ball at (2, y, 8)
                0 => {
                    let y = SQRT84 - 3.0;
                    vec![p(2.0, y, 10.0), p(4.0, y, 8.0)]
                }
                // the upright: at z = 10 - 3.75, its ball at (1.5, √54, z)
                1 => {
                    let (y, z) = (54.0_f64.sqrt(), 6.25);
                    vec![p(4.0, y, z), p(2.0, y * 4.0 / 3.0, z)]
                }
                // the arc: 4.5 along the circle of radius 10 from V, its ball on radius 7 at 7
                _ => {
                    let t = fmath::atan2(SQRT84, 4.0) + 0.45;
                    let (c, s) = (fmath::cos(t), fmath::sin(t));
                    vec![p(7.0 * c, 7.0 * s, 10.0), p(10.0 * c, 10.0 * s, 7.0)]
                }
            };
            for f in feet {
                let f = p(f.x + o, f.y + o, f.z + o);
                assert!(
                    s.section.iter().any(|&x| (x - f).length() <= tol),
                    "at {o}, edge {i}: {:?} against {f:?}",
                    s.section
                );
            }
        }
    }
}

/// An asked setback is held within the edge's room measured along the edge (the pin's
/// `d_prism_corner_room_is_measured_along_its_edges`): the top arc's room is its arc length
/// `R (2π - 2 acos(a / R))`, 39.65, not its chord 18.33, so 30 along it is taken and 40 is
/// refused naming the arc less the far corner's claim and the room margin (1000 of the
/// edge's tolerances, 0.01 here); under the least is refused naming the least. The chord and
/// the arc mitre at their far end `V' = (4, -√84, 10)`, the upright there sharp, and that
/// mitre cuts both rounds (the pin's rail reach, #13647): on the top the chord's rail `x = 2`
/// meets the arc's `ρ = 7` at `(2, -√45)`, so the chord's round is cut `√84 - √45` from `V'`
/// and the arc's `10 (atan(√45 / 2) - atan(√84 / 4))` along the arc from it. The upright's
/// far end is no corner and claims nothing.
#[test]
fn d_prism_room_is_measured_along_the_edges() {
    let prism = Prism::new(0.0);
    let at = |asked: &[(usize, f64)]| {
        setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &prism.opts(asked),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let arc = 10.0 * (2.0 * PI - 2.0 * fmath::acos(0.4));
    let sets = at(&[(2, 30.0)]).unwrap();
    let s = sets.iter().find(|s| s.edge == prism.edges[2]).unwrap();
    assert!((s.chosen.mm() - 30.0).abs() <= 1e-12);
    // 30 along the arc from V, the ball's foot on the top
    let t = fmath::atan2(SQRT84, 4.0) + 3.0;
    let foot = p(7.0 * fmath::cos(t), 7.0 * fmath::sin(t), 10.0);
    assert!(s.section.iter().any(|&x| (x - foot).length() <= 1e-9));
    let Err(SetbackError::TooLong { edge, largest }) = at(&[(2, 40.0)]) else {
        panic!("40 along the arc taken")
    };
    assert_eq!(edge, prism.edges[2]);
    let margin = |largest: f64, length: f64| length - largest;
    let sqrt45 = 45.0_f64.sqrt();
    let arc_cut = 10.0 * (fmath::atan2(sqrt45, 2.0) - fmath::atan2(SQRT84, 4.0));
    let m = margin(largest.mm(), arc - arc_cut);
    assert!(m > 0.0 && m <= 0.011, "{}", largest.mm());
    for (i, length) in [(0, 2.0 * SQRT84 - (SQRT84 - sqrt45)), (1, 10.0)] {
        let Err(SetbackError::TooLong { largest, .. }) = at(&[(i, length + 0.1)]) else {
            panic!("past edge {i}'s length taken")
        };
        let m = margin(largest.mm(), length);
        assert!(m > 0.0 && m <= 0.011, "{}", largest.mm());
    }
    let Err(SetbackError::TooShort { edge, least }) = at(&[(1, 0.5)]) else {
        panic!("0.5 along the upright taken")
    };
    assert_eq!(edge, prism.edges[1]);
    assert!(least.mm() > 0.5 && least.mm() < 3.75);
}

/// The D prism's hole: each section the arc of its ball, the springs on the top and the flat
/// parabolas, the one on the cylinder on it to 1e-12 of its radius, each tangent to its rails
/// at their ends (the upright's rail on the cylinder runs up it, the arc's round it).
#[test]
fn d_prism_hole_has_its_spring_on_the_cylinder() {
    let prism = Prism::new(0.0);
    let hole = setback_hole(
        &prism.body,
        &prism.plan,
        &prism.asks,
        prism.corner(),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(hole.sections.len(), 3);
    for s in &hole.sections {
        let SectionForm::Arc { centre, radius } = s.form else {
            panic!("a section not an arc")
        };
        for e in s.ends {
            assert!(((e - centre).length() - radius.mm()).abs() <= 1e-9);
            assert!((e - centre).dot(s.along).abs() <= 1e-9);
        }
    }
    let curved: Vec<_> = hole
        .springs
        .iter()
        .filter(|s| matches!(s.form, SpringForm::Curved { .. }))
        .collect();
    assert_eq!(curved.len(), 1);
    assert_eq!(
        hole.springs
            .iter()
            .filter(|s| matches!(s.form, SpringForm::Parabola { .. }))
            .count(),
        2
    );
    let s = curved[0];
    let SpringForm::Curved {
        face: CurvedFace::Round { radius, slope, .. },
    } = s.form
    else {
        panic!("not on the cylinder")
    };
    assert!((radius - 10.0).abs() <= 1e-12 && slope == 0.0);
    let Curve::Nurbs(c) = &s.curve else {
        panic!("not a NURBS spring")
    };
    for i in 0..=64 {
        let x = c.point(f64::from(i) / 64.0, Approach::Above).unwrap();
        let rho = fmath::hypot(x[0], x[1]);
        assert!((rho - 10.0).abs() <= 1e-12 * 10.0, "{rho} at {i}");
    }
    let pts = c.points();
    let leave = Vec3::from_array(pts[1]) - Vec3::from_array(pts[0]);
    let n = pts.len() - 1;
    let reach = Vec3::from_array(pts[n]) - Vec3::from_array(pts[n - 1]);
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b).abs());
    // each end's rail: up the cylinder (the upright's), or round it (the arc's)
    for (end, d) in [(s.ends[0], leave), (s.ends[1], reach)] {
        let horizontal = Vec3::new(-end.y, end.x, 0.0);
        let rail = if (end.z - 7.0).abs() <= 1e-9 {
            horizontal
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        assert!(angle(d, rail) <= 1e-10, "{}", angle(d, rail));
    }
    near(
        s.base,
        Point3::from_array(c.point(0.5, Approach::Above).unwrap()),
        1e-12,
        "base",
    );
}

/// The D prism's hole filled by the curved graph fill (the pin's `graph_g1_curved`): its
/// springs on the faces, its patches certified to bend one way, inside every face, at the
/// origin and far from it (the fill's frame is about the corner, so its rounding is of the
/// corner's size). G1 to its rounds, its faces and itself by construction.
#[test]
fn d_prism_fill_is_the_certified_curved_graph_fill() {
    for o in [0.0, 1.0e3] {
        let prism = Prism::new(o);
        let fill = setback_fill(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(fill.is_g1());
        let FillMade::Graph(g) = &fill.made else {
            panic!("not the graph fill at {o}")
        };
        // three setback patches and three interior parts, the height of degree 3 or more
        assert_eq!(g.faces.len(), 6, "{o}");
        assert!((3..=9).contains(&g.degree), "{o}: {}", g.degree);
        assert_eq!(fill.faces().len(), 6);
    }
}

/// The blend pass builds the whole D prism (#2343, row `PF1128`), as the pin does: the
/// curved corner at `V` (it was refused before as not certified, `CurvedFillWhy::Bent`), and
/// the mitre of the chord's and the arc's rounds at the top's other end `(4, -√84, 10)`,
/// beside the cylinder, which the march now takes between ends on one turn of the arc's
/// torus. The arc's rails, circles, end at their own feet of the corner's sections. The solid
/// is the pin's: 13 faces, 30 edges, 19 vertices, its volume the pin's (2256.112366400959 at
/// 08ddd4cd09, `brep_volume` at 1e-12) but for the corner's edge on the cylinder, whose heights
/// are measured from its ends' middle, 6.625 up, not from the cylinder's origin (row `PF6565`):
/// 0.012873 more. The pin's formula moves this body 0.0019 for each mm its origin is moved
/// (2256.110450 from 1 below, 2256.099477 from 6.625 below), and the fill is of degree 5 under
/// both. The pin itself, its cylinder's origin put 6.625 up, gives 2256.125239638 (54472e42f5).
/// A second run is bit-equal.
#[test]
fn d_prism_blend_pass_builds_the_whole_prism() {
    let prism = Prism::new(0.0);
    let run = || {
        with_cx(|cx| {
            let out = scx_blend::blend(&prism.body, &prism.asks, cx)
                .unwrap()
                .done
                .body;
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            out
        })
    };
    let out = run();
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (13, 30, 19)
    );
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 2_256.844_397_821).abs() <= 1e-6, "{v}");
    assert_eq!(format!("{out:?}"), format!("{:?}", run()));
}

/// Asserts that the two faces along each of the corner fill's edges have one normal there, to
/// `1e-7` degrees, at 65 points each, its ends among them, and that each point lies on both
/// faces to `1e-9`; and says how many edges were read.
fn smooth_fill(b: &Brep) -> usize {
    let mut count = 0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        let fill = |f: &_| {
            matches!(
                b.face(*f).unwrap().surface(),
                scx_surface::Surface::Nurbs(_)
            )
        };
        if !faces.iter().any(fill) {
            continue;
        }
        count += 1;
        for i in 0..=64 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
            let q = curve.point(t);
            let normals: Vec<Vec3> = faces
                .iter()
                .map(|&f| {
                    let mut budget = Budget::unlimited();
                    let at = scx_bodyq::face_uv(b, f, q, &mut budget, &Stop::new()).unwrap();
                    assert!(at.gap.mm() <= 1e-9, "{q:?} is {} off a face", at.gap.mm());
                    scx_bodyq::outward_normal(b, f, at.uv).unwrap().unwrap()
                })
                .collect();
            let [m, n] = normals[..] else {
                panic!("an edge of {} faces", normals.len())
            };
            let turn = fmath::atan2(m.cross(n).length(), m.dot(n)).to_degrees();
            assert!(turn <= 1e-7, "{turn} degrees at {q:?}");
        }
    }
    count
}

/// How the disc's cylinder is described: the height its origin lies at (its own axis' way, up
/// or down), the angle its seam lies at, and the frame the whole body stands in.
#[derive(Debug, Clone, Copy)]
struct Drawn {
    from: f64,
    down: bool,
    seam: f64,
    leaning: bool,
}

/// The disc of radius 10, z 0 to 10, less `x > 4`, its cylinder drawn as `how` says, with its
/// three edges at `(4, sqrt 84, 10)` rounded 1 and set back 3; and where the body's own
/// coordinates lie in space.
fn drawn_corner(how: Drawn) -> (Brep, impl Fn(Point3) -> Point3) {
    let third = 1.0 / 3.0;
    let (at, x, y, z) = if how.leaning {
        (
            p(30.0, -20.0, 5.0),
            Vec3::new(2.0, 1.0, -2.0) * third,
            Vec3::new(-2.0, 2.0, -1.0) * third,
            Vec3::new(1.0, 2.0, 2.0) * third,
        )
    } else {
        (
            p(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
    };
    let to = move |q: Point3| at + x * q.x + y * q.y + z * q.z;
    let (sin, cos) = fmath::sin_cos(how.seam.to_radians());
    let seam = x * cos + y * sin;
    let (origin, axis, length) = if how.down {
        (10.0 - how.from, -z, 10.0 - how.from)
    } else {
        (how.from, z, 10.0 - how.from)
    };
    let tall = with_cx(|cx| {
        let frame = Frame::new(to(p(0.0, 0.0, origin)), axis, seam).unwrap();
        scx_make::cylinder(&frame, mm(10.0), mm(length), cx)
    })
    .unwrap()
    .body;
    let away = |body: &Brep, corner: Point3, size: [f64; 3]| {
        let frame = Frame::new(to(corner), z, x).unwrap();
        let tool = with_cx(|cx| scx_make::block(&frame, size.map(mm), cx))
            .unwrap()
            .body;
        with_cx(|cx| boolean(body, &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let spare = -how.from;
    let disc = if how.from < 0.0 {
        let low = if how.down { 10.0 } else { -spare - 5.0 };
        away(&tall, p(-50.0, -50.0, low), [100.0, 100.0, spare + 5.0])
    } else {
        tall
    };
    let body = away(&disc, p(4.0, -50.0, -50.0), [50.0, 100.0, 100.0]);
    let edges = [p(4.0, 0.0, 10.0), p(4.0, SQRT84, 5.0), p(-10.0, 0.0, 10.0)]
        .map(|q| edge_at(&body, to(q)));
    let vertex = vertex_at(&body, to(p(4.0, SQRT84, 10.0)));
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(vertex),
                distance: mm(3.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let out = with_cx(|cx| scx_blend::blend_with(&body, &edges.map(|e| ask(e, 1.0)), &opts, cx))
        .unwrap_or_else(|e| panic!("{how:?}: {e:?}"))
        .done
        .body;
    (out, to)
}

/// Row `PF6565`: one solid's set-back corner is one body however its cylinder was drawn. The
/// disc of radius 10 less `x > 4`, its cylinder drawn from 0, 1, 10, 100 and 1000 below and cut
/// off at the bottom, downwards (and from 100 above the top), with its seam elsewhere, and
/// leaning, its origin 1000 away. The fill meets every face beside it, the cylinder along both
/// halves of the corner's edge there, with one normal ([`smooth_fill`]). The corner's edge on the cylinder passes through the quarter
/// points of its law, evaluated apart from the kernel; the fill's patches are of one degree and
/// the volumes one. The pin's follow the origin (docs/12 `cylinder-spring-follows-its-origin`):
/// 2335.398225, 2335.530575, 2335.479820 and 2335.308554 from 0, 10, 100 and 1000 below. The
/// volume, in every pose, is the pin's (54472e42f5) with its cylinder's origin put at the middle of
/// that edge's heights (z 8), where its formula is this law: 2335.399114857.
#[test]
fn a_set_back_corner_does_not_follow_its_cylinder_s_origin() {
    let plain = Drawn {
        from: 0.0,
        down: false,
        seam: 0.0,
        leaning: false,
    };
    let from = |from: f64| Drawn { from, ..plain };
    let down = |from: f64| Drawn {
        from,
        down: true,
        ..plain
    };
    let seam = |seam: f64| Drawn { seam, ..plain };
    let measured = |b: &Brep| {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let mut said = Vec::new();
    for how in [
        plain,
        from(-1.0),
        from(-10.0),
        from(-100.0),
        from(-1000.0),
        down(0.0),
        down(-100.0),
        seam(180.0),
        seam(84.0),
        Drawn {
            leaning: true,
            ..plain
        },
        Drawn {
            leaning: true,
            ..from(-1000.0)
        },
    ] {
        let (out, to) = drawn_corner(how);
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "{how:?}: {report:?}");
        assert_eq!(smooth_fill(&out), 18, "{how:?}");
        for q in [
            p(2.098_207_240_885, 9.777_398_752_956, 8.839_099_428_228),
            p(2.790_488_059_147, 9.602_769_204_337, 8.435_715_790_239),
            p(3.198_700_486_381, 9.474_614_250_640, 7.838_729_100_111),
        ] {
            let e = scx_bodyq::closest_to_point(
                &out,
                &[],
                &out.edges().map(scx_brep::Edge::id).collect::<Vec<_>>(),
                to(q),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            assert!(e.distance.mm() <= 1e-9, "{how:?}: no edge at {q:?}: {e:?}");
        }
        let mut degrees: Vec<[usize; 2]> = out
            .faces()
            .filter_map(|f| match f.surface() {
                scx_surface::Surface::Nurbs(n) => {
                    Some([ParamAxis::U, ParamAxis::V].map(|a| n.degree(a)))
                }
                _ => None,
            })
            .collect();
        degrees.sort_unstable();
        said.push((how, degrees, measured(&out)));
    }
    for (how, degrees, v) in &said {
        assert_eq!(degrees, &said[0].1, "{how:?}: {said:?}");
        assert!((v - 2_335.333_532_257).abs() <= 1e-8, "{how:?}: {said:?}");
    }
}

/// The least setback at the D prism's corner is the largest of the leasts [`setbacks`]
/// gives there, at the origin and far from it (`curved_least`'s route).
#[test]
fn d_prism_least_setback_is_its_rounds_largest_least() {
    for o in [0.0, 1.0e3] {
        let prism = Prism::new(o);
        let sets = setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let want = sets.iter().map(|s| s.least.mm()).fold(0.0, f64::max);
        let got = least_setback(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(
            got.owed, None,
            "at {o}: the quadrics' closed form owes nothing"
        );
        let got = got.length.mm();
        assert!(want > 0.0 && got == want, "at {o}: {got} != {want}");
    }
}

/// The disc of radius 10 about the origin less `x > cut`, from `z = 0` up 10.
fn cut_disc(cut: f64) -> Brep {
    let c = with_cx(|cx| scx_make::cylinder(&up(p(0.0, 0.0, 0.0)), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let block = with_cx(|cx| {
        scx_make::block(
            &up(p(cut, -50.0, -50.0)),
            [mm(50.0), mm(100.0), mm(100.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&c, &block, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The lens prism: the discs of radius 10 about `(-6, 0)` and `(6, 0)` in common, from
/// `z = 0` up 10; its top corner `(0, 8, 10)`, where the top and the two convex cylinders meet.
fn lens_prism() -> Brep {
    let disc = |x: f64| {
        with_cx(|cx| scx_make::cylinder(&up(p(x, 0.0, 0.0)), mm(10.0), mm(10.0), cx))
            .unwrap()
            .body
    };
    with_cx(|cx| boolean(&disc(-6.0), &disc(6.0), BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

fn vertex_at(body: &Brep, q: Point3) -> scx_brep::VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .map(scx_brep::Vertex::id)
        .expect("a vertex at q")
}

fn least_at(body: &Brep, q: Point3, r: f64) -> f64 {
    with_cx(|cx| scx_blend::vertex_least_setback(body, vertex_at(body, q), mm(r), cx))
        .unwrap()
        .length
        .mm()
}

/// The pin app's `fillet_least_setback` (#28329: solidcore's `RailsCross` refusal of a set-back
/// round, so beside curved faces its `curved_least`) at three prism corners where a plane and
/// two cylinders, or the top and a convex cylinder and a flat, meet, rounds of one radius `r`
/// along all three edges, against closed forms. One ball touches the three faces there (the
/// rails' crossings on every face are its feet), its centre `c`; each round's least is how far
/// along its edge the plane square to it holds `c`: `r` down the upright, along a straight
/// edge the run to `c`'s foot, along an arc of radius 10 that arc's length to `c`'s angle.
/// The pin's answers (pin-probed at ba1011fe0d) agree to 1e-11.
#[test]
fn least_setback_beside_cylinders_is_the_three_face_ball_s() {
    let arc = |from: f64, to: f64| 10.0 * (to - from).abs();
    // the D prism (disc less x > 4), top and bottom corners: c = (4 - r, rho, 10 - r) with
    // rho^2 + (4 - r)^2 = (10 - r)^2; the upright's r is the largest
    let d = d_prism(0.0);
    for (r, pin) in [(0.5_f64, 0.5), (1.0, 1.0), (2.0, 2.0), (3.0, 3.0)] {
        let (x, y) = (
            4.0 - r,
            ((10.0 - r) * (10.0 - r) - (4.0 - r) * (4.0 - r)).sqrt(),
        );
        let want = r
            .max(SQRT84 - y)
            .max(arc(fmath::atan2(SQRT84, 4.0), fmath::atan2(y, x)));
        assert!((want - r).abs() < 1e-12, "{r}: {want}");
        for q in [p(4.0, SQRT84, 10.0), p(4.0, -SQRT84, 0.0)] {
            let got = least_at(&d, q, r);
            assert!((got - pin).abs() <= 1e-11 * pin, "D {r} at {q:?}: {got}");
        }
    }
    // the lens (two discs in common), its top corner (0, 8, 10): c = (0, y, 10 - r) with
    // 36 + y^2 = (10 - r)^2, each top arc's foot at c's angle about its own axis
    let lens = lens_prism();
    for (r, pin) in [
        (0.5_f64, 0.5),
        (1.0, 1.0),
        (2.0, 2.045_609_701_881_964),
        (3.0, 3.861_956_920_444_663_8),
    ] {
        let y = ((10.0 - r) * (10.0 - r) - 36.0).sqrt();
        let want = r.max(arc(fmath::atan2(8.0, 6.0), fmath::atan2(y, 6.0)));
        let got = least_at(&lens, p(0.0, 8.0, 10.0), r);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "lens {r}: {got} != {want}"
        );
        assert!(
            (got - pin).abs() <= 1e-11 * pin,
            "lens {r}: {got} != pin {pin}"
        );
    }
}

/// The acute D prism (disc less x > -4): its corner (-4, sqrt 84, 10) is acute on the top,
/// and the ball touching its three faces lies at c = (-4 - r, y, 10 - r), y^2 + (4 + r)^2 =
/// (10 - r)^2, ahead of the corner along the arc: the arc's least is the largest. At r = 3,
/// y = 0, the ball's foot is the arc's middle (11.5928, half the arc) and the
/// chord's run is sqrt 84. The pin (ba1011fe0d) agrees at r 0.5, 1, 2 and 2.5 to 1e-11; as
/// the foot nears the arc's middle its Newton along the arc misses it
/// (`docs/12-solidcore-bugs.md`, `curved-least-arc-foot-missed`): at r 2.9 it answers the
/// whole arc (23.185590), at 2.99 and 3 the chord's run (8.636001, 9.165148).
#[test]
fn least_setback_at_an_acute_cylinder_corner_reaches_along_the_arc() {
    let d = cut_disc(-4.0);
    for (r, pin) in [
        (0.5_f64, Some(0.819_525_485_658_344_5)),
        (1.0, Some(1.775_141_241_487_861_8)),
        (2.0, Some(4.365_452_329_139_929)),
        (2.5, Some(6.369_646_589_213_556)),
        (2.9, None),
        (2.99, None),
        (3.0, None),
    ] {
        let (x, y) = (
            -4.0 - r,
            ((10.0 - r) * (10.0 - r) - (4.0 + r) * (4.0 + r))
                .max(0.0)
                .sqrt(),
        );
        let arc = 10.0 * (fmath::atan2(y, x) - fmath::atan2(SQRT84, -4.0));
        let want = r.max(SQRT84 - y).max(arc);
        assert!((want - arc).abs() < 1e-12, "{r}: the arc's is the largest");
        let got = least_at(&d, p(-4.0, SQRT84, 10.0), r);
        // at r 3, y is a double root of the ball's equations: their residual is y^2 / 14,
        // so the crossing's Newton, stopped at 1e-13 of the corner's size, leaves y about
        // 4e-6 and the foot 6e-6 short of the arc's middle
        let within = if y == 0.0 { 1e-5 } else { 1e-9 * want };
        assert!((got - want).abs() <= within, "{r}: {got} != {want}");
        if let Some(pin) = pin {
            assert!((got - pin).abs() <= 1e-11 * pin, "{r}: {got} != pin {pin}");
        }
    }
}

/// Row `PF6519`: the ball's foot more than 67 degrees round the top arc, where Newton from the
/// corner leaves the arc, and more than 90, where it runs away from the foot. The disc of
/// radius 10 less `x > cut`, rounds of `r` on the corner's three edges: the ball touching the
/// top, the flat and the cylinder has its centre at `(cut - r, y, 10 - r)`,
/// `y^2 + (cut - r)^2 = (10 - r)^2`, and its foot lies `10` times the angle from the corner to
/// `(cut - r, y)` along the arc, the largest of the three leasts. Before the row the whole arc
/// or nothing was read at 79 and 90 degrees (the pin's `curved_least` clamps the same step).
#[test]
fn a_ball_far_round_its_arc_is_measured_there() {
    for (cut, r) in [(-1.0_f64, 4.49_f64), (1.0, 5.49)] {
        let (x, y) = (cut - r, ((10.0 - cut) * (10.0 + cut - 2.0 * r)).sqrt());
        let run = (100.0 - cut * cut).sqrt();
        let want = 10.0 * (fmath::atan2(y, x) - fmath::atan2(run, cut));
        assert!(
            want > 13.0 && want > run - y,
            "cut {cut}: the arc's is the largest"
        );
        let got = least_at(&cut_disc(cut), p(cut, run, 10.0), r);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "cut {cut}: {got} != {want}"
        );
    }
}

/// `body`'s NURBS twin ([`scx_bodyq::nurbs_twin`]), each image then degree-elevated once in
/// `u` where `refine`: the same surfaces in other nets, so a route that read a net's control
/// points rather than its geometry would answer differently. (A knot inserted as well, or the
/// block's elevated twin, the plan's rail trace refuses `KnotLine` before any corner is
/// reached: a separate row.)
pub(crate) fn refined_twin(body: &Brep, refine: bool) -> Brep {
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::Surface;
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    if !refine {
        return twin;
    }
    let ids: Vec<_> = twin.faces().map(scx_brep::Face::id).collect();
    let mut draft = twin.edit();
    for id in ids {
        let Some(rec) = draft.face_mut(id) else {
            continue;
        };
        let Surface::Nurbs(n) = &rec.surface else {
            continue;
        };
        let m = n.elevate(ParamAxis::U, 1).unwrap();
        rec.surface = Surface::Nurbs(std::sync::Arc::new(m));
    }
    let doc = Document::with_resolution(twin.resolution());
    draft.finish(&doc).unwrap().0
}

/// Row `PF6266` (slice 1): the D prism's corner on its NURBS twin (the cylinder an exact
/// rational image, genuinely curved) and on a refined copy of that twin, its least solved
/// on the nets themselves, is the quadrics' (`curved_least`, the pin's closed-form route,
/// checked against the setbacks above), at the origin and far from it: the station is found
/// to `1e-3` of the resolution in a bracket as wide, so to `2e-3` of it.
#[test]
fn d_prism_least_on_its_nurbs_twins_is_the_quadrics() {
    for o in [0.0, 1.0e3] {
        let prism = Prism::new(o);
        let least = |body: &Brep, label: &str| {
            let plan = plan(
                body,
                &prism.asks,
                Document::default().resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{label} at {o}: {e:?}"));
            let v = p(o + 4.0, o + SQRT84, o + 10.0);
            let corner = plan
                .corners()
                .iter()
                .find(|c| {
                    body.vertex(c.vertex())
                        .is_some_and(|x| (x.point() - v).length() < 1e-6)
                })
                .unwrap();
            least_setback(
                body,
                &plan,
                &prism.asks,
                corner,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{label} at {o}: {e:?}"))
        };
        let want = least(&prism.body, "quadrics");
        assert_eq!(
            want.owed, None,
            "at {o}: the quadrics' closed form owes nothing"
        );
        let want = want.length.mm();
        let tol = Document::default().resolution().approx().mm();
        for refine in [false, true] {
            let got = least(
                &refined_twin(&prism.body, refine),
                if refine { "refined" } else { "twin" },
            );
            // solved on the nets: a sampled crossing, reported as such (t2 review 1221zzSC)
            assert_eq!(
                got.owed,
                Some(Owed::CrossingNewton),
                "at {o}, refined {refine}"
            );
            let got = got.length.mm();
            assert!(
                want > 0.0 && (got - want).abs() <= 2e-3 * tol,
                "at {o}, refined {refine}: {got} on the nets, {want} on the quadrics"
            );
        }
    }
}

/// Row `PF6266` (slice 2): the D prism's setbacks on its NURBS twin and on a refined copy,
/// solved on the nets themselves (the least, the far end's claim, the default within the
/// room, and the ball's feet in the plane square to the edge), are the quadrics'
/// (`d_prism_setbacks_are_one_and_a_half_radii_with_their_feet`): the leasts to `2e-3` of
/// the resolution (a station's Newton and bracket), the chosen setbacks (each its default)
/// alike, and the feet to `2e-3` of it more (the station along the edge, then Newton to
/// `1e-13` of the corner's size). An asked setback is held to the same room: 30 along the
/// arc is taken, 40 refused naming the same largest. The hole there refuses its springs on
/// the cylinder's net, which holds no flat edge (`SpringWhy::FlatOffFace`): refused by name.
#[test]
fn d_prism_setbacks_on_its_nurbs_twins_are_the_quadrics() {
    let tol = Document::default().resolution().approx().mm();
    for o in [0.0, 1.0e3] {
        let prism = Prism::new(o);
        let want = setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let too_long = |plan: &scx_blend::Plan, body: &Brep| {
            let corner = corner_at(plan, body, prism.corner().vertex());
            setbacks(
                body,
                plan,
                &prism.asks,
                corner,
                &prism.opts(&[(2, 40.0)]),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let Err(SetbackError::TooLong { largest, .. }) = too_long(&prism.plan, &prism.body) else {
            panic!("at {o}: 40 along the arc is not refused on the quadrics");
        };
        for refine in [false, true] {
            let label = format!("at {o}, refined {refine}");
            let body = refined_twin(&prism.body, refine);
            let plan = plan(
                &body,
                &prism.asks,
                Document::default().resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            let corner = corner_at(&plan, &body, prism.corner().vertex());
            let got = setbacks(
                &body,
                &plan,
                &prism.asks,
                corner,
                &BlendOptions::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_eq!(got.len(), want.len(), "{label}");
            for w in &want {
                let g = got.iter().find(|g| g.edge == w.edge).unwrap();
                for (what, a, b) in [
                    ("least", g.least.mm(), w.least.mm()),
                    ("default", g.default.mm(), w.default.mm()),
                    ("chosen", g.chosen.mm(), w.chosen.mm()),
                ] {
                    assert!(
                        (a - b).abs() <= 2e-3 * tol,
                        "{label}, edge {:?}: {what} {a} on the nets, {b} on the quadrics",
                        w.edge
                    );
                }
                assert_eq!(g.faces, w.faces, "{label}");
                assert_eq!(
                    (w.owed, g.owed),
                    (None, Some(Owed::CrossingNewton)),
                    "{label}"
                );
                for (a, b) in g.section.iter().zip(&w.section) {
                    assert!(
                        (*a - *b).length() <= 4e-3 * tol + 1e-9 * (1.0 + o.abs()),
                        "{label}, edge {:?}: foot {a:?} on the nets, {b:?} on the quadrics",
                        w.edge
                    );
                }
            }
            let arc = prism.opts(&[(2, 30.0)]);
            let taken = setbacks(
                &body,
                &plan,
                &prism.asks,
                corner,
                &arc,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert!(
                taken
                    .iter()
                    .any(|s| s.edge == prism.edges[2] && (s.chosen.mm() - 30.0).abs() < 1e-12),
                "{label}: 30 along the arc"
            );
            match too_long(&plan, &body) {
                Err(SetbackError::TooLong { largest: l, .. }) => assert!(
                    (l.mm() - largest.mm()).abs() <= 4e-3 * tol,
                    "{label}: room {} on the nets, {} on the quadrics",
                    l.mm(),
                    largest.mm()
                ),
                other => panic!("{label}: 40 along the arc gave {other:?}"),
            }
            match setback_hole(
                &body,
                &plan,
                &prism.asks,
                corner,
                &BlendOptions::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            ) {
                Err(HoleError::Spring {
                    why: SpringWhy::FlatOffFace,
                    ..
                }) => {}
                other => panic!("{label}: the hole gave {other:?}"),
            }
        }
    }
}

/// The disc of radius 10, 10 high, less the half-space past the plane through `(4, 0, 0)`
/// leaning `deg` degrees off upright (`x = 4 - z tan deg`), and its corner where the top, the
/// slanted flat and the cylinder meet.
fn slanted(deg: f64) -> (Brep, Point3) {
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let along = Vec3::new(cos, 0.0, sin);
    let lean = Vec3::new(-sin, 0.0, cos);
    let disc = with_cx(|cx| scx_make::cylinder(&up(p(0.0, 0.0, 0.0)), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let from = p(4.0, -50.0, 0.0) - lean * 50.0;
    let cut = with_cx(|cx| {
        scx_make::block(
            &Frame::new(from, lean, along).unwrap(),
            [mm(50.0), mm(100.0), mm(100.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&disc, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let flat_x = 4.0 - 10.0 * sin / cos;
    let top = p(flat_x, (100.0 - flat_x * flat_x).sqrt(), 10.0);
    (body, top)
}

/// The three edges at `top` of [`slanted`]'s body: the ellipse down the cylinder, the top's arc
/// and the top's chord (on the flat's line at the top).
fn slanted_edges(body: &Brep, top: Point3) -> [EdgeId; 3] {
    let v = vertex_at(body, top);
    let mut found = [None; 3];
    for e in body.edges().filter(|e| e.ends().contains(&v)) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let mid = curve.point(0.5 * (interval.min() + interval.max()));
        let which = if mid.z < 10.0 - 1e-6 {
            0
        } else if (mid.x - top.x).abs() > 1e-6 {
            1
        } else {
            2
        };
        found[which] = Some(e.id());
    }
    found.map(Option::unwrap)
}

/// The feet, on the flat and on the cylinder, of the ball of radius 1 rolling along the ellipse
/// of [`slanted`]'s body, its centre in the plane square to the ellipse `d` along it from the
/// top: read apart from the kernel. The centre lies 1 inside the flat and 9 from the axis, at
/// the height where that plane holds it (bisection), and the ellipse's length is Simpson's.
fn ellipse_feet(deg: f64, d: f64) -> [Point3; 2] {
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let t = sin / cos;
    let on = |z: f64| {
        let x = 4.0 - z * t;
        let y = (100.0 - x * x).sqrt();
        (p(x, y, z), Vec3::new(t, -x * t / y, -1.0))
    };
    let half = |f: &dyn Fn(f64) -> bool, (mut lo, mut hi): (f64, f64)| {
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if f(m) { lo = m } else { hi = m }
        }
        0.5 * (lo + hi)
    };
    let length = |z: f64| {
        let h = (10.0 - z) / 400.0;
        let at = |i: i32| on(z + h * f64::from(i)).1.length();
        let inner = |from: i32| (from..400).step_by(2).map(at).sum::<f64>();
        h / 3.0 * (at(0) + at(400) + 4.0 * inner(1) + 2.0 * inner(2))
    };
    let (e, down) = on(half(&|z| length(z) > d, (0.0, 10.0)));
    let centre = |z: f64| {
        let x = 4.0 - z * t - 1.0 / cos;
        p(x, (81.0 - x * x).sqrt(), z)
    };
    let c = centre(half(&|z| (centre(z) - e).dot(down) > 0.0, (0.0, 10.0)));
    [c + Vec3::new(cos, 0.0, sin), p(c.x / 0.9, c.y / 0.9, c.z)]
}

/// Row `PF6529` (it was refused, `CrossingMiss::Oblique`, t2 review zzPR): along the ellipse the
/// flat's normal has a part about the cylinder's axis, so the path of the ball at the setback
/// leans off the edge's tangent. Its feet are still the ball's whose centre the plane square to
/// the edge holds ([`ellipse_feet`]), read here with the top's chord left sharp, on the faces
/// themselves.
#[test]
fn a_slanted_flat_s_round_ends_at_its_ball_s_feet() {
    let (body, top) = slanted(20.0);
    let [ellipse, arc, _] = slanted_edges(&body, top);
    let asks = [ask(ellipse, 1.0), ask(arc, 1.0)];
    let plan = plan(
        &body,
        &asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = corner_at(&plan, &body, vertex_at(&body, top));
    let sets = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let set = sets.iter().find(|s| s.edge == ellipse).unwrap();
    for want in ellipse_feet(20.0, set.chosen.mm()) {
        let off = set.section.map(|q| (q - want).length());
        assert!(off[0].min(off[1]) <= 1e-7, "{want:?}: {:?}", set.section);
    }
}

/// Row `PF6529`: the three edges at the slanted disc's top corner rounded 1 with a setback of 3
/// asked there, over the flat's lean, where every lean but none was refused. At each the hole's
/// section on the ellipse is the ball's circle of contact ([`ellipse_feet`]'s feet, in the plane
/// square to the ball's path), the fill is tangent all round, and the solid checks clean. The
/// filled corner has no closed form. Its volume is held to the pin's (54472e42f5) with the
/// cylinder's frame origin put at the middle height of the corner's edge on the cylinder, where
/// the pin's formula for that edge is the law here (row `PF6565`): that height is the mean of 9,
/// the rim round's foot, and [`ellipse_feet`]'s. The pin's own answer follows the origin, and
/// from the disc's bottom it is the second figure, which scx does not match on purpose (docs/12
/// `cylinder-spring-follows-its-origin`).
#[test]
fn a_slanted_corner_set_back_is_filled_at_every_lean() {
    let run = |deg: f64| {
        let (body, top) = slanted(deg);
        let edges = slanted_edges(&body, top);
        let v = vertex_at(&body, top);
        let asks = edges.map(|e| ask(e, 1.0));
        let opts = BlendOptions {
            setbacks: edges
                .iter()
                .map(|&edge| SetBack {
                    edge,
                    vertex: Some(v),
                    distance: mm(3.0),
                })
                .collect(),
            ..BlendOptions::default()
        };
        let plan = plan(
            &body,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let fill = setback_fill(
            &body,
            &plan,
            &asks,
            corner_at(&plan, &body, v),
            &opts,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("lean {deg}: {e:?}"));
        assert!(fill.is_g1(), "lean {deg}");
        let section = fill.hole.sections.iter().find(|s| s.edge == edges[0]);
        let section = section.unwrap();
        let (centre, square) = section.plane();
        for want in ellipse_feet(deg, 3.0) {
            let off = section.ends.map(|q| (q - want).length());
            assert!(off[0].min(off[1]) <= 1e-7, "lean {deg}: {want:?}");
            assert!((want - centre).dot(square).abs() <= 1e-7, "lean {deg}");
        }
        with_cx(|cx| {
            let out = scx_blend::blend_with(&body, &asks, &opts, cx)
                .unwrap_or_else(|e| panic!("lean {deg}: {e:?}"))
                .done
                .body;
            let report = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "lean {deg}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            volume(
                &out,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
    };
    // the lean, the middle height, the volume (degree 9, row PF8801), and the pin's from the
    // middle, its fill of the least degree certified
    for (deg, middle, want, pin) in [
        (30.0, 7.946_622_528, 1_780.353_195_747, 1_780.434_578_930),
        (20.0, 7.940_708_989, 1_990.257_131_568, 1_990.323_202_733),
        (5.0, 7.974_237_189, 2_254.936_139_450, 2_254.997_379_745),
        (0.01, 7.999_938_649, 2_335.175_275_311, 2_335.240_845_719),
        (0.0, 8.0, 2_335.333_532_257, 2_335.399_114_857),
    ] {
        let foot = ellipse_feet(deg, 3.0)[1].z;
        assert!(
            (0.5 * (9.0 + foot) - middle).abs() <= 1e-8,
            "lean {deg}: {foot}"
        );
        let v = run(deg);
        assert!(
            (v - want).abs() <= 1e-7,
            "lean {deg}: {v}, not {want}; the pin {pin}"
        );
    }
}

/// Row PF9100: on the body's NURBS twin the two side rails end as far apart as on its planes and
/// cylinder: at 0.00116 and 0.0012 degrees 2.02e-5 and 2.09e-5, past the four tolerances within
/// which they are one point, so the short edge between them stays; at 0.0011, 1.92e-5, they are
/// one vertex. The nets' bounds, up to 4.8e-6 under Prove, were added to that reach whole: the
/// ends were one vertex halfway, off both rounds' sides by more than the resolution, and refused
/// (`blend_finish`; `blend_rib` under Prove, there to 0.0014).
#[test]
fn a_net_twin_of_a_flat_that_hardly_leans_keeps_the_short_edge_too() {
    for (deg, counts) in [
        (0.0011, [6, 10, 6]),
        (0.00116, [6, 12, 8]),
        (0.0012, [6, 12, 8]),
        (0.0014, [6, 12, 8]),
        (-0.0012, [6, 12, 8]),
    ] {
        let (body, top) = slanted(deg);
        let [_, arc, chord] = slanted_edges(&body, top);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new().with_proofs(proofs);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let label = format!("lean {deg}, {proofs:?}");
            let asks = [ask(arc, 1.0), ask(chord, 1.0)];
            let out = scx_blend::blend_with(&twin, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{label}: {e:?}"))
                .done
                .body;
            let report = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
            assert!(report.list.is_empty(), "{label}: {report:?}");
            let made = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(made, counts, "{label}");
            let v = volume(
                &out,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .value;
            // a sampled round stands within the tolerance, 5e-6, of the ball's: over the two
            // rounds, about 65 mm2, 3.3e-4 at most
            let allowed = match proofs {
                Proofs::Prove => 1e-7,
                _ => 3.3e-4,
            };
            let truth = two_rounds_volume(deg);
            assert!((v - truth).abs() <= allowed, "{label}: {v}, truth {truth}");
        }
    }
}

/// The volume of [`slanted`]'s body with its top's arc and chord rounded 1, without the kernel:
/// at height `z` the disc of radius `10 - w` less what is past `x = c`, `w` the arc's round's
/// depth from the cylinder and `c` the chord's round, or the flat below it. The rounds' heights
/// are taken by angle, where both are smooth; Simpson's rule.
fn two_rounds_volume(deg: f64) -> f64 {
    let lean = deg.to_radians();
    let (sin, cos) = fmath::sin_cos(lean);
    let t = sin / cos;
    let axis = 4.0 - 9.0 * t - 1.0 / cos;
    let area = |z: f64, h: f64| {
        let round = (1.0 - h * h).max(0.0).sqrt();
        let r = if h <= 0.0 { 10.0 } else { 9.0 + round };
        let c = if h <= sin { 4.0 - z * t } else { axis + round };
        r * r * (PI - fmath::acos(c / r)) + c * (r * r - c * c).sqrt()
    };
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let h = (b - a) / 1000.0;
        let inner = |from: i32| {
            (from..1000)
                .step_by(2)
                .map(|i| f(a + h * f64::from(i)))
                .sum::<f64>()
        };
        h / 3.0 * (f(a) + f(b) + 4.0 * inner(1) + 2.0 * inner(2))
    };
    let turned = |a: f64| {
        let (s, c) = fmath::sin_cos(a);
        area(9.0 + s, s) * c
    };
    simpson(&|z| area(z, -1.0), 0.0, 9.0 + sin.min(0.0))
        + simpson(&turned, lean.min(0.0), lean.max(0.0))
        + simpson(&turned, lean.max(0.0), FRAC_PI_2)
}

/// Row `PF8620`: the top's arc and chord of [`slanted`]'s disc rounded 1, over the flat's lean.
/// Where the flat leans, the two rounds reach the sharp edge beside them apart (at 0.01 degrees
/// 1.7e-4 mm), and the side face's cut from the one end to the other leaves that edge by far
/// less than the zone. The edge ends where the deeper round's rail reaches it however thin the
/// cut is: read by distance, the cut's other end was as near, and the face did not close.
#[test]
fn two_rounds_beside_a_flat_that_hardly_leans_end_apart() {
    for deg in [
        0.0012, -0.0012, -0.002, 0.003, 0.01, 0.03, 0.1, 1.0, -0.01, -0.1, -1.0,
    ] {
        let (body, top) = slanted(deg);
        let [_, arc, chord] = slanted_edges(&body, top);
        with_cx(|cx| {
            let asks = [ask(arc, 1.0), ask(chord, 1.0)];
            let out = scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("lean {deg}: {e:?}"))
                .done
                .body;
            let report = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "lean {deg}: {report:?}");
            assert!(report.list.is_empty(), "lean {deg}: {report:?}");
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(counts, [6, 12, 8], "lean {deg}");
            let v = volume(
                &out,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let truth = two_rounds_volume(deg);
            assert!((v - truth).abs() <= 1e-7, "lean {deg}: {v}, truth {truth}");
        });
    }
}

/// The corner of `plan` at `vertex` of `body`.
fn corner_at<'a>(plan: &'a scx_blend::Plan, body: &Brep, vertex: scx_brep::VertexId) -> &'a Corner {
    plan.corners()
        .iter()
        .find(|c| c.vertex() == vertex && body.vertex(vertex).is_some())
        .expect("the corner")
}

/// The chord and the arc of the top rounded `r` and the third edge left sharp at the corner
/// `at` of `body`, a disc of radius 10 less a flat: the least setback there, solved on the
/// faces (a sharp edge beside a quadric), and the setbacks.
#[allow(clippy::type_complexity)]
fn beside_a_sharp_edge(
    body: &Brep,
    r: f64,
    at: Point3,
) -> (
    Result<LeastSetback, SetbackError>,
    Result<Vec<EdgeSetback>, SetbackError>,
) {
    let asks = [p(at.x, 0.0, at.z), p(-10.0, 0.0, at.z)].map(|q| ask(edge_at(body, q), r));
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let tol = Document::default().resolution().approx();
    let plan = plan(body, &asks, tol, &mut budget, &stop).unwrap();
    let corner = corner_at(&plan, body, vertex_at(body, at));
    let least = least_setback(body, &plan, &asks, corner, &mut budget, &stop);
    let opts = BlendOptions::default();
    let sets = setbacks(body, &plan, &asks, corner, &opts, &mut budget, &stop);
    (least, sets)
}

/// Asserts both of [`beside_a_sharp_edge`]'s answers refuse for `why`.
fn refused_for(body: &Brep, r: f64, at: Point3, why: CrossingMiss) {
    let (least, sets) = beside_a_sharp_edge(body, r, at);
    for got in [least.map(|_| ()), sets.map(|_| ())] {
        assert!(
            matches!(got, Err(SetbackError::NoCrossing { why: w, .. }) if w == why),
            "{got:?} is not {why:?}"
        );
    }
}

/// Row `PF6266` (t2 review 1221zzTK): a crossing in a hole of its face is refused. The D prism,
/// its chord and arc rounded 2 and its upright left sharp: the rails on the top cross at
/// `(2, √60)`, both balls below there, so the chord's least is `√84 - √60` and the arc's `10`
/// times the angle between that point and `V` about the axis, the larger. A bore of radius 0.3
/// through the top there leaves the crossing on the top's plane and off its face.
#[test]
fn a_crossing_in_a_hole_of_its_face_is_refused() {
    let tol = Document::default().resolution().approx().mm();
    let whole = d_prism(0.0);
    let v = p(4.0, SQRT84, 10.0);
    let y = 60.0_f64.sqrt();
    let (least, sets) = beside_a_sharp_edge(&whole, 2.0, v);
    let least = least.unwrap();
    assert_eq!(least.owed, Some(Owed::CrossingNewton));
    let want = 10.0 * (fmath::atan2(y, 2.0) - fmath::atan2(SQRT84, 4.0));
    assert!(want > SQRT84 - y);
    assert!(
        (least.length.mm() - want).abs() <= 2e-3 * tol,
        "{} is not {want}",
        least.length.mm()
    );
    assert_eq!(sets.unwrap().len(), 2);
    let bore = with_cx(|cx| scx_make::cylinder(&up(p(2.0, y, -1.0)), mm(0.3), mm(12.0), cx))
        .unwrap()
        .body;
    let bored = with_cx(|cx| boolean(&whole, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    refused_for(&bored, 2.0, v, CrossingMiss::OffFace);
}

/// Row `PF6266` (t2 review 1221zzTK): where a round's least is taken, its ball's contact with
/// its other face is held to that face, trimmed. The corner of
/// [`a_crossing_in_a_hole_of_its_face_is_refused`]: the chord's ball at its least, about
/// `(2, √60, 8)`, touches the top at the crossing and the flat at `(4, √60, 8)`. A blind bore of
/// radius 0.3 into the flat there leaves the crossing on the top's face and that contact off
/// the flat's.
#[test]
fn a_far_contact_in_a_hole_where_the_least_is_taken_is_refused() {
    let y = 60.0_f64.sqrt();
    let into = Frame::new(
        p(3.5, y, 8.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let bore = with_cx(|cx| scx_make::cylinder(&into, mm(0.3), mm(2.0), cx))
        .unwrap()
        .body;
    let bored = with_cx(|cx| boolean(&d_prism(0.0), &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    refused_for(&bored, 2.0, p(4.0, SQRT84, 10.0), CrossingMiss::OffFace);
}

/// Row `PF6266` (t2 review 1221zzTK): a rail that meets a sharp edge's curve past the edge's
/// end is refused. On the slanted disc with the chord and the arc rounded and the ellipse left
/// sharp, the chord's rail on the flat runs `r / tan 55°` below the top (the material's angle
/// there is 110 degrees). With the ellipse divided about 1.06 below the top, the edge at the
/// corner ends there while both its faces run on: a round of 2, whose rail is 1.4 down, is
/// refused, and one of 0.5, 0.35 down, has the undivided body's least.
///
/// That least is in closed form: both balls are at the chord's rail's crossing with the arc's
/// on the top, `(x, √((10 - r)² - x²))` with `x` the rail's (`r` under the top and `r` in from
/// the flat), and the chord's round, the longer, clears there. At the ellipse, the chord's
/// ball touches the top's plane outside the disc for `r = 2` (`10.02` from the axis): the
/// nearer crossing's far contact, which is not held to its face.
#[test]
fn a_rail_past_the_end_of_a_sharp_edge_is_refused() {
    let tol = Document::default().resolution().approx().mm();
    let (whole, top) = slanted(20.0);
    let least = |body: &Brep, r: f64| beside_a_sharp_edge(body, r, top).0.unwrap().length.mm();
    let (sin, cos) = fmath::sin_cos(20_f64.to_radians());
    let closed = |r: f64| {
        let x = 4.0 - (10.0 - r) * sin / cos - r / cos;
        let y = ((10.0 - r) * (10.0 - r) - x * x).sqrt();
        let arc = 10.0 * (fmath::atan2(y, x) - fmath::atan2(top.y, top.x));
        assert!(top.y - y > arc, "the chord's round clears last");
        top.y - y
    };
    let got = least(&whole, 2.0);
    assert!(
        (got - closed(2.0)).abs() <= 2e-3 * tol,
        "{got} is not {}",
        closed(2.0)
    );
    // the edge at the corner that runs down to the foot
    let v = vertex_at(&whole, top);
    let ellipse = whole
        .edges()
        .find(|e| {
            let foot = |w| whole.vertex(w).is_some_and(|w| w.point().z.abs() < 1e-6);
            e.ends().contains(&v) && e.ends().into_iter().any(foot)
        })
        .unwrap()
        .id();
    let EdgeShape::Curve { curve, interval } = whole.edge(ellipse).unwrap().shape() else {
        panic!("the ellipse has a curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let down = if curve.point(lo).z > curve.point(hi).z {
        0.1
    } else {
        0.9
    };
    let mut draft = whole.edit();
    draft.split_edge(ellipse, lo + (hi - lo) * down).unwrap();
    let divided = draft.finish(&Document::default()).unwrap().0;
    refused_for(&divided, 2.0, top, CrossingMiss::OffEdge);
    for body in [&whole, &divided] {
        let got = least(body, 0.5);
        assert!(
            (got - closed(0.5)).abs() <= 2e-3 * tol,
            "{got} is not {}",
            closed(0.5)
        );
    }
}

/// Row `PF6266` (t2 review 1221zzTK): the setback queries far from the origin, **not the whole
/// public path**: [`plan()`] itself refuses this body 1e9 off (`TraceError::Stalled`, asserted
/// here), so no blend is built there, and the queries are given the plan made at the origin,
/// the moved body keeping its edges' and faces' ids. The crossing with the known least of
/// [`a_crossing_in_a_hole_of_its_face_is_refused`] and its section feet, at the origin and
/// moved `1e9` (1,000 km) along each axis, where the body's coordinates are held to about `1.2e-7`: the
/// solve works from the corner, so the answers move by the coordinates' own rounding alone
/// (six of it: each foot reads two faces and an edge). The rounds' feet are the balls' in
/// closed form: the chord's ball at its setback `3` (`1.5 r`) is at `(2, √84 - 3, 8)`.
#[test]
fn the_setback_queries_a_thousand_kilometres_off_are_those_at_the_origin() {
    let tol = Document::default().resolution().approx().mm();
    let y = 60.0_f64.sqrt();
    let want = 10.0 * (fmath::atan2(y, 2.0) - fmath::atan2(SQRT84, 4.0));
    for o in [0.0, 1.0e9] {
        let held = 6.0 * f64::EPSILON * o;
        let here = d_prism(0.0);
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let asks = [p(4.0, 0.0, 10.0), p(-10.0, 0.0, 10.0)].map(|q| ask(edge_at(&here, q), 2.0));
        let res = Document::default().resolution().approx();
        let planned = plan(&here, &asks, res, &mut budget, &stop).unwrap();
        let mut draft = here.edit();
        let doc = Document::default();
        let shift = Affine::translation(Vec3::new(o, o, o));
        draft.transform(&shift, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        // the public path stops here at 1e9: when it no longer does, plan the moved body
        match plan(&body, &asks, res, &mut budget, &stop) {
            Ok(_) => assert!(
                o == 0.0,
                "the plan is made at {o}: plan the moved body here"
            ),
            Err(PlanError::Trace {
                cause: TraceError::Stalled { .. },
                ..
            }) if o > 0.0 => {}
            Err(e) => panic!("at {o}: {e:?}"),
        }
        let v = p(o + 4.0, o + SQRT84, o + 10.0);
        let corner = planned
            .corners()
            .iter()
            .find(|c| {
                body.vertex(c.vertex())
                    .is_some_and(|x| (x.point() - v).length() < tol)
            })
            .unwrap_or_else(|| panic!("at {o}: no corner"));
        let least = least_setback(&body, &planned, &asks, corner, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("at {o}: {e:?}"));
        assert!(
            (least.length.mm() - want).abs() <= 2e-3 * tol + held,
            "at {o}: {} is not {want}",
            least.length.mm()
        );
        let opts = BlendOptions::default();
        let sets = setbacks(&body, &planned, &asks, corner, &opts, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("at {o}: {e:?}"));
        let chord = &sets[0];
        assert!((chord.chosen.mm() - 3.0).abs() <= 1e-9, "at {o}");
        for want in [
            p(o + 2.0, o + SQRT84 - 3.0, o + 10.0),
            p(o + 4.0, o + SQRT84 - 3.0, o + 8.0),
        ] {
            assert!(
                chord
                    .section
                    .iter()
                    .any(|x| (*x - want).length() <= 4e-3 * tol + held),
                "at {o}: {:?} has not {want:?}",
                chord.section
            );
        }
    }
}

/// Every edge of `body` with all of 11 points along it `on`.
fn edges_on(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let all = |e: &EdgeShape| match e {
        EdgeShape::Curve { curve, interval } => (0..=10)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 10.0)
            .all(|t| on(curve.point(t))),
        EdgeShape::Collapsed => false,
    };
    body.edges()
        .filter(|e| all(e.shape()))
        .map(scx_brep::Edge::id)
        .collect()
}

/// `rounds` (edges and their radius) of `body` blended in one pass: a solid the Full check
/// finds nothing on, of `faces` faces.
fn blended_whole(body: &Brep, rounds: &[(Vec<EdgeId>, f64)], faces: usize) -> f64 {
    let asks: Vec<BlendAsk> = rounds
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| {
        let out = scx_blend::blend(body, &asks, cx)
            .unwrap_or_else(|e| panic!("{e}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        assert!(report.list.is_empty(), "{:?}", report.list);
        let v = volume(
            &out,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        println!("volume {v}, {} faces", out.faces().count());
        assert_eq!(out.faces().count(), faces);
        v
    })
}

/// The pin's `cone_frustum_corner_is_a_setback_beside_the_cone`: a cone's frustum (radius 10,
/// narrowing at 30 degrees to z 6) less `x < 0`; the top's diameter, the generators and every
/// piece of the top's arc rounded 1.25, 1.5 and 2. The pin rounds one generator only.
/// The flat, the cone, the top and the bottom, 4 rounds and 6 patches at each corner: 20.
#[test]
fn a_cone_frustum_s_corner_is_set_back_beside_the_cone() {
    let tan = fmath::tan(30f64.to_radians());
    let (rt, rm) = (10.0 - 6.0 * tan, 10.0 - 3.0 * tan);
    let cone = with_cx(|cx| scx_make::cone(&up(p(0.0, 0.0, 0.0)), [mm(10.0), mm(rt)], mm(6.0), cx))
        .unwrap()
        .body;
    let cut = with_cx(|cx| {
        scx_make::block(
            &up(p(-20.0, -20.0, -1.0)),
            [mm(20.0), mm(40.0), mm(10.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&cone, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let arc = edges_on(&b, |q| {
        (q.z - 6.0).abs() <= 1e-7 && (fmath::hypot(q.x, q.y) - rt).abs() <= 1e-7
    });
    assert!(!arc.is_empty());
    let rounds = [
        (vec![edge_at(&b, p(0.0, 0.0, 6.0))], 1.25),
        (
            vec![edge_at(&b, p(0.0, rm, 3.0)), edge_at(&b, p(0.0, -rm, 3.0))],
            1.5,
        ),
        (arc, 2.0),
    ];
    blended_whole(&b, &rounds, 20);
}
