// Written for solidcorex. Apache-2.0.
//! A blended edge written as a NURBS line whose first or last control point is repeated: its
//! first derivative is zero at that end, so the blend's spine has no speed there (row `PF1211`).
//! The pin builds the chamfer and the round on such an edge exactly as on the plain line: a
//! 10 mm cube's edge chamfered 1 takes off 5, rounded 1 takes off `10 (1 - pi/4)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The cube's side.
const SIDE: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cube `[0, SIDE]^3`.
fn cube() -> Brep {
    let doc = Document::default();
    let o = Point3::new(0.0, 0.0, 0.0);
    let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let p = [[0.0, 0.0], [SIDE, 0.0], [SIDE, SIDE], [0.0, SIDE]].map(|[x, y]| Point2::new(x, y));
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(SIDE)), &doc)
        .unwrap()
        .body
}

/// The edge from `a` to `b` (either way round).
fn edge_at(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    let mut found = body.edges().filter(|e| {
        let [s, t] = [e.start().point(), e.end().point()];
        (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
    });
    let e = found.next().expect("an edge there");
    assert!(found.next().is_none());
    e.id()
}

/// Which end of the edge has no speed.
#[derive(Clone, Copy, Debug)]
enum Still {
    Start,
    End,
}

/// `body` with the edge `g` written as a NURBS line of degree 2 over `12.9..38.7` whose two
/// control points at the `still` end coincide: the curve stays on its line, but its first
/// derivative is zero there (the pin's probe).
fn cusped(body: &Brep, g: EdgeId, still: Still) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    let e = body.edges().find(|e| e.id() == g).unwrap();
    let [p, q] = [e.start().point(), e.end().point()];
    let points = match still {
        Still::Start => [p, p, q],
        Still::End => [p, q, q],
    };
    let knots = KnotVector::new(2, vec![12.9, 12.9, 12.9, 38.7, 38.7, 38.7]).unwrap();
    let points = points.map(|p| [p.x, p.y, p.z]).to_vec();
    let line = NurbsCurve::new(knots, points, None).unwrap();
    let (at, side) = match still {
        Still::Start => (line.domain().min(), Approach::Above),
        Still::End => (line.domain().max(), Approach::Below),
    };
    let [_, d1] = line.derivs::<2>(at, side).unwrap();
    assert!(d1.iter().all(|x| *x == 0.0), "{d1:?}");
    draft.edge_mut(g).unwrap().shape = EdgeShape::Curve {
        interval: line.domain(),
        curve: Curve::Nurbs(Arc::new(line)),
    };
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` blended along `g` by `size` and `section` passes the whole check and takes off
/// `takes` to 1e-9 of the cube.
fn takes(body: &Brep, g: EdgeId, size: Size, section: Section, takes: f64, what: &str) {
    let ask = BlendAsk {
        edges: vec![g],
        size,
        section,
    };
    with(|cx| {
        let out = blend(body, &[ask], cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let (got, want) = (vol(&out), SIDE * SIDE * SIDE - takes);
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
    });
}

/// The cube's bottom front edge written with no speed at either end is chamfered 1 and rounded
/// 1 as the plain line is: the pin removes 5.0 and 2.1460183660256.
#[test]
fn an_edge_with_no_speed_at_an_end_blends_as_its_line() {
    let plain = cube();
    let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(SIDE, 0.0, 0.0)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let round = SIDE * (1.0 - std::f64::consts::FRAC_PI_4);
    assert!((round - 2.146_018_366_025_6).abs() < 1e-12);
    for still in [Still::Start, Still::End] {
        let b = cusped(&plain, g, still);
        let g = edge_at(&b, ends[0], ends[1]);
        let chamfer = Size::Chamfer(Chamfer::Equal(mm(1.0)));
        takes(
            &b,
            g,
            chamfer,
            Section::Chord,
            5.0,
            &format!("chamfer {still:?}"),
        );
        let radius = Size::Radius(mm(1.0));
        takes(
            &b,
            g,
            radius,
            Section::Circle,
            round,
            &format!("round {still:?}"),
        );
    }
}

/// The radius of [`pie`]'s arc.
const ARC: f64 = 10.0;

/// The quarter of the disc of radius [`ARC`] about the z axis in `x, y >= 0`, extruded
/// `SIDE` high.
fn pie() -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let o = q(0.0, 0.0);
    let region = Region::new(
        vec![
            Segment::line(o, q(ARC, 0.0)),
            Segment::arc(o, q(ARC, 0.0), q(0.0, ARC), scx_num::frame::Sense::Forward),
            Segment::line(q(0.0, ARC), o),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(SIDE)), &doc)
        .unwrap()
        .body
}

/// `body` with its arc edge `g` (a quarter circle about the z axis) written as the rational
/// quartic `t -> arc(t^2)` from its start: the same points, but no speed at `still`.
fn still_arc(body: &Brep, g: EdgeId, still: Still) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    let e = body.edges().find(|e| e.id() == g).unwrap();
    let [p, q] = [e.start().point(), e.end().point()];
    // the quadratic arc's homogeneous points from the still end, its power basis, then
    // `t = s^2`'s Bernstein points (b1 = b0: no speed at s = 0)
    let (a, c) = match still {
        Still::Start => (p, q),
        Still::End => (q, p),
    };
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let mid = Point3::new(a.x + c.x, a.y + c.y, a.z);
    let h = [
        [a.x, a.y, a.z, 1.0],
        [mid.x * w, mid.y * w, mid.z * w, w],
        [c.x, c.y, c.z, 1.0],
    ];
    let lin = |f: [f64; 3]| -> [f64; 4] {
        core::array::from_fn(|i| f[0] * h[0][i] + f[1] * h[1][i] + f[2] * h[2][i])
    };
    let (pa, pb, pc) = (
        lin([1.0, 0.0, 0.0]),
        lin([-2.0, 2.0, 0.0]),
        lin([1.0, -2.0, 1.0]),
    );
    let b = |k: [f64; 3]| -> [f64; 4] {
        core::array::from_fn(|i| k[0] * pa[i] + k[1] * pb[i] + k[2] * pc[i])
    };
    let mut hw = [
        b([1.0, 0.0, 0.0]),
        b([1.0, 0.0, 0.0]),
        b([1.0, 1.0 / 6.0, 0.0]),
        b([1.0, 0.5, 0.0]),
        b([1.0, 1.0, 1.0]),
    ];
    if matches!(still, Still::End) {
        hw.reverse();
    }
    let points = hw
        .iter()
        .map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]])
        .collect();
    let weights = hw.iter().map(|x| x[3]).collect();
    let knots = KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let arc = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    let (at, side) = match still {
        Still::Start => (arc.domain().min(), Approach::Above),
        Still::End => (arc.domain().max(), Approach::Below),
    };
    let [_, d1] = arc.derivs::<2>(at, side).unwrap();
    assert!(d1.iter().all(|x| x.abs() < 1e-12), "{d1:?}");
    for i in 0..=8 {
        let x = arc.point(f64::from(i) / 8.0, Approach::Above).unwrap();
        assert!(
            ((x[0] * x[0] + x[1] * x[1]).sqrt() - ARC).abs() < 1e-12,
            "{i}"
        );
    }
    draft.edge_mut(g).unwrap().shape = EdgeShape::Curve {
        interval: arc.domain(),
        curve: Curve::Nurbs(Arc::new(arc)),
    };
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The pie's top arc edge written with no speed at either end (row `PF1246`) is rounded 1 as
/// the plain arc is: the round takes off the corner's `1 - pi/4` swept a quarter turn about
/// the axis at its centroid's radius `ARC - 1 + (1/6) / (1 - pi/4)` (Pappus).
#[test]
fn a_curved_edge_with_no_speed_at_an_end_rounds_as_its_arc() {
    let plain = pie();
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let corner = 1.0 - std::f64::consts::FRAC_PI_4;
    let round = corner * std::f64::consts::FRAC_PI_2 * (ARC - 1.0 + (1.0 / 6.0) / corner);
    let quarter = std::f64::consts::FRAC_PI_4 * ARC * ARC * SIDE;
    let radius = Size::Radius(mm(1.0));
    let pv = vol(&plain);
    assert!((pv - quarter).abs() < 1e-9 * quarter, "{pv}");
    // the plain arc's round is the truth
    takes_from(
        &plain,
        quarter,
        g,
        radius.clone(),
        Section::Circle,
        round,
        "plain",
    );
    for still in [Still::Start, Still::End] {
        let b = still_arc(&plain, g, still);
        let g = edge_at(&b, ends[0], ends[1]);
        takes_from(
            &b,
            quarter,
            g,
            radius.clone(),
            Section::Circle,
            round,
            &format!("round {still:?}"),
        );
    }
}

/// As [`takes`], from a body of volume `whole`.
fn takes_from(
    body: &Brep,
    whole: f64,
    g: EdgeId,
    size: Size,
    section: Section,
    takes: f64,
    what: &str,
) {
    let ask = BlendAsk {
        edges: vec![g],
        size,
        section,
    };
    with(|cx| {
        let out = blend(body, &[ask], cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let (got, want) = (vol(&out), whole - takes);
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    });
}
