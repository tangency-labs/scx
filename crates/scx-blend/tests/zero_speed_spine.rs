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

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, Size, blend};
use scx_brep::op::{Cx, LawUnmapped, NoTrace, Scratch, Settings, WarningKind};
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
use scx_surface::blend::{LawRound, Measure, Section};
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

/// `body` with its edge `g` rounded by cross sections, the radius running 1 to 2 from `from`:
/// what the blend warns of a law read in the parameter, and the volume.
fn one_to_two(body: &Brep, g: EdgeId, from: Point3) -> (Vec<LawUnmapped>, f64) {
    let from = (body.vertices())
        .find(|v| (v.point() - from).length() < 1e-9)
        .unwrap()
        .id();
    let radii = [mm(1.0), mm(2.0)];
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, from).unwrap();
    let ask = BlendAsk {
        edges: vec![g],
        size: Size::law(law),
        section: Section::Circle,
    };
    let done = with(|cx| blend(body, &[ask], cx)).unwrap().done;
    let whys = done.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::LawByParameter { why } => Some(why),
        _ => None,
    });
    (whys.collect(), vol(&done.body))
}

/// A radius running 1 to 2 along the same edge standing still at an end runs evenly along its
/// length (row PF5833): the edge is known as its line first, so nothing is warned of. The round
/// takes off `(1 - pi / 4)` times the integral of the radius squared, 70 / 3; by the edge's own
/// parameter, `x = 10 t^2`, it would be 85 / 3.
#[test]
fn a_changing_round_of_an_edge_with_no_speed_at_an_end_runs_as_on_its_line() {
    let plain = cube();
    let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(SIDE, 0.0, 0.0)];
    let g = edge_at(&plain, ends[0], ends[1]);
    for still in [Still::Start, Still::End] {
        let b = cusped(&plain, g, still);
        let (warned, v) = one_to_two(&b, edge_at(&b, ends[0], ends[1]), ends[0]);
        assert_eq!(warned, [], "{still:?}");
        let want = SIDE * SIDE * SIDE - (1.0 - std::f64::consts::FRAC_PI_4) * 70.0 / 3.0;
        assert!((v - want).abs() < 1e-9 * want, "{still:?}: {v} for {want}");
    }
}

/// The pie's top arc edge standing still at its start has no map of its length (row PF5833):
/// a changing radius reads its law in the edge's parameter there, as before, and the blend
/// says so. The plain arc, whose parameter runs with its length, is warned of nothing.
#[test]
fn a_law_read_in_the_parameter_is_warned_of() {
    let plain = pie();
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let (warned, even) = one_to_two(&plain, g, ends[0]);
    assert_eq!(warned, []);
    let b = still_arc(&plain, g, Still::Start);
    let (warned, v) = one_to_two(&b, edge_at(&b, ends[0], ends[1]), ends[0]);
    assert_eq!(warned, [LawUnmapped::NoSpeed], "{v} beside {even}");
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

/// Row `PF9545`: the same at sizes where the last station before the still end, and the foot at the
/// end on its face's boundary, fall otherwise by rounding. Of 160 sizes from 0.03 to 4.8, 95 of the
/// 320 rounds were refused as running out and 2 stalled beside the end. The volume as above:
/// `(1 - pi/4) r^2` swept a quarter turn at its centroid's radius `ARC - r + (r/6) / (1 - pi/4)`.
#[test]
fn a_still_ended_arc_rounds_at_every_size() {
    let plain = pie();
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let corner = 1.0 - std::f64::consts::FRAC_PI_4;
    let quarter = std::f64::consts::FRAC_PI_4 * ARC * ARC * SIDE;
    for still in [Still::Start, Still::End] {
        let b = still_arc(&plain, g, still);
        let g = edge_at(&b, ends[0], ends[1]);
        for r in [0.3, 3.0, 3.21, 3.48, 3.66, 3.81, 3.96, 4.17, 4.35, 4.8] {
            let round = corner * r * r * std::f64::consts::FRAC_PI_2 * (ARC - r + r / 6.0 / corner);
            takes_from(
                &b,
                quarter,
                g,
                Size::Radius(mm(r)),
                Section::Circle,
                round,
                &format!("{r} {still:?}"),
            );
        }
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

/// The part [`SIDE`] high between the axes and the parabola `(8 - 8 q^2, 10 q - 5 q^2)`, from (8, 0)
/// square to the one to (0, 5) square to the other, held by `q = a s + (1 - a) s^2`: a quartic
/// whose speed is zero at `s = a / (2 a - 2)`, off its ends.
fn parabola_part(a: f64) -> Brep {
    let k = 1.0 - a;
    let (q1, q2) = ([0.0, a, k, 0.0, 0.0], [0.0, 0.0, a * a, 2.0 * a * k, k * k]);
    // powers of s to Bernstein values: b_i = sum_j C(i, j) / C(4, j) c_j
    let choose = [
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0, 0.0],
        [1.0, 2.0, 1.0, 0.0, 0.0],
        [1.0, 3.0, 3.0, 1.0, 0.0],
        [1.0, 4.0, 6.0, 4.0, 1.0],
    ];
    let q = Point2::new;
    let side = choose.map(|row| {
        let at = |c: [f64; 5]| -> f64 { (0..5).map(|j| c[j] * row[j] / choose[4][j]).sum() };
        q(8.0 - 8.0 * at(q2), 10.0 * at(q1) - 5.0 * at(q2))
    });
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::bezier(&side).unwrap(),
            Segment::line(q(0.0, 5.0), q(0.0, 0.0)),
            Segment::line(q(0.0, 0.0), q(8.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(SIDE));
    with(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body
}

/// Row PF7462: an edge whose curve stops and turns back a little past its end, within the reach
/// the round runs on by, is rounded as the same edge held evenly. Held by `a` 0.4 it stops 0.7 mm
/// before its start, 1.1 mm past its end by `a` 1.6; by `a` 0.8 nowhere near. The search for
/// where the edge bends as tightly as the round then halved toward the stop for its whole
/// budget (over 13 minutes).
///
/// The round of radius 1 takes `1 - pi/4` off each section square to the edge, whose strip along
/// an edge of curvature `k` is `d - k d^2 / 2` a length at the depth where it is `d` wide:
/// `(1 - pi/4) L - (5/3 - pi/2) / 2 W` in all, `L` the parabola's length (the integral of
/// `sqrt(356 q^2 - 200 q + 100)`) and `W = pi / 2` its turn. The part's base is `100 / 3`.
#[test]
fn an_edge_that_stops_past_its_end_rounds_as_the_same_edge_held_evenly() {
    use scx_brep::op::Proofs;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
    let (a, b, c) = (356.0_f64, -200.0_f64, 100.0_f64);
    let disc = 4.0 * a * c - b * b;
    let part = |q: f64| {
        let s = 2.0 * a * q + b;
        s / (4.0 * a) * (a * q * q + b * q + c).sqrt()
            + disc / (8.0 * a * a.sqrt()) * scx_num::fmath::asinh(s / disc.sqrt())
    };
    let length = part(1.0) - part(0.0);
    let takes = (1.0 - FRAC_PI_4) * length - (5.0 / 3.0 - FRAC_PI_2) / 2.0 * FRAC_PI_2;
    let want = 100.0 / 3.0 * SIDE - takes;
    for held in [0.8, 0.4, 1.6] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = parabola_part(held);
            let ends = [Point3::new(8.0, 0.0, SIDE), Point3::new(0.0, 5.0, SIDE)];
            let ask = BlendAsk {
                edges: vec![edge_at(&body, ends[0], ends[1])],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend(&body, &[ask], cx)
                .unwrap_or_else(|e| panic!("{held} {proofs:?}: {e:?}"))
                .done
                .body;
            let got = vol(&out);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "{held} {proofs:?}: {got} for {want}"
            );
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{held} {proofs:?}: {report:?}");
        }
    }
}
