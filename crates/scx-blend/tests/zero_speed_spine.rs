// Written for solidcorex. Apache-2.0.
//! A blended edge written as a NURBS line whose first or last control point is repeated: its
//! first derivative is zero at that end, so the blend's spine has no speed there (row `PF1211`).
//! The pin builds the chamfer and the round on such an edge exactly as on the plain line: a
//! 10 mm cube's edge chamfered 1 takes off 5, rounded 1 takes off `10 (1 - pi/4)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, InsertError, Size, blend};
use scx_brep::op::{Cx, LawUnmapped, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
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
    changing(body, g, from, [1.0, 2.0]).unwrap()
}

/// As [`one_to_two`] for a radius running `radii[0]` to `radii[1]`, or the refusal.
fn changing(
    body: &Brep,
    g: EdgeId,
    from: Point3,
    radii: [f64; 2],
) -> Result<(Vec<LawUnmapped>, f64), InsertError> {
    let from = (body.vertices())
        .find(|v| (v.point() - from).length() < 1e-8)
        .unwrap()
        .id();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &radii.map(mm),
        from,
    );
    let ask = BlendAsk {
        edges: vec![g],
        size: Size::law(law.unwrap()),
        section: Section::Circle,
    };
    let done = with(|cx| blend(body, &[ask], cx))?.done;
    let whys = done.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::LawByParameter { why } => Some(why),
        _ => None,
    });
    Ok((whys.collect(), vol(&done.body)))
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

/// A radius running 1 to 2 along the pie's top arc edge standing still at an end runs evenly
/// along its length, as along the plain arc: the edge is known as its arc first (row PF9133),
/// so nothing is warned of (by its own parameter it was, row PF5833).
#[test]
fn a_changing_round_of_an_arc_with_no_speed_at_an_end_runs_as_on_the_arc() {
    let plain = pie();
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let (warned, want) = one_to_two(&plain, g, ends[0]);
    assert_eq!(warned, []);
    for still in [Still::Start, Still::End] {
        let b = still_arc(&plain, g, still);
        let (warned, v) = one_to_two(&b, edge_at(&b, ends[0], ends[1]), ends[0]);
        assert_eq!(warned, [], "{still:?}");
        assert!((v - want).abs() < 1e-9 * want, "{still:?}: {v} for {want}");
    }
}

/// An edge 3e-9 off the arc run by `(u^2 + u^3) / 2` is no arc and no square of a parameter: it
/// keeps its own, has no map of its length (row PF5833), and the blend says its law was read in it.
#[test]
fn a_law_read_in_the_parameter_is_warned_of() {
    let plain = pie();
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let b = near_arc(&plain, g, Still::Start, 1e-9);
    let (warned, v) = one_to_two(&b, g, ends[0]);
    assert_eq!(warned, [LawUnmapped::NoSpeed], "{v}");
}

/// The pie with its top a net and its top arc run by `(u^2 + u^3) / 2` from an end: with that end
/// 1e-9 past the net its changing round is refused (by its own parameter it was built, and warned
/// of); with the end on the net it is the plain arc's. The Full check says the same of both
/// bodies: the edge's end poles are equal.
#[test]
fn an_arc_past_the_end_of_a_net_is_refused_and_on_it_is_built() {
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let plain = pie();
    let g = edge_at(&plain, ends[0], ends[1]);
    let (_, want) = changing(&plain, g, ends[0], [0.5, 1.0]).unwrap();
    let top = (plain.faces())
        .find(|f| f.uses().all(|u| u.edge().start().point().z > SIDE - 1e-9))
        .unwrap()
        .id();
    let net = crate::plan::as_nurbs(&plain, top);
    let found = |b: &Brep| {
        let list = with(|cx| scx_check::check(b, cx, Scope::Full).unwrap()).list;
        assert_eq!(list.len(), 1, "{list:?}");
        assert!(format!("{list:?}").contains("test: EndPoles"), "{list:?}");
    };
    let past = mixed_arc(&net, g, Still::End, -1e-9);
    found(&past);
    let got = changing(&past, g, ends[0], [0.5, 1.0]);
    assert!(matches!(got, Err(InsertError::Plan(_))), "{got:?}");
    let on = mixed_arc(&net, g, Still::End, 0.0);
    found(&on);
    let (warned, v) = changing(&on, g, ends[0], [0.5, 1.0]).unwrap();
    assert_eq!(warned, [], "{v}");
    assert!((v - want).abs() < 1e-6 * want, "{v} for {want}");
}

/// The pie's top arc run by `(u^2 + u^3) / 2` from an end 1e-12 past its vertex, and 1e-12 short of
/// it, rounded by more than half its radius (a spindle torus's band): the round ends 1e-13 rad past
/// a quarter turn, at its start or at its end, and has no span that long, whose tangent the Full
/// check read as a crease of the patch. The volume is the plain arc's.
#[test]
fn a_round_a_hair_past_a_quarter_turn_has_no_crease() {
    use scx_brep::op::Proofs;
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    let plain = pie();
    let g = edge_at(&plain, ends[0], ends[1]);
    for r in [8.0, 9.5] {
        let want = vol(&rounded(&plain, g, r, Proofs::Prove).unwrap());
        for (off, proofs) in [
            (1e-12, Proofs::Prove),
            (1e-12, Proofs::Sample),
            (-1e-12, Proofs::Prove),
            (-1e-12, Proofs::Sample),
        ] {
            let b = mixed_arc(&plain, g, Still::Start, off);
            let done = rounded(&b, g, r, proofs).unwrap();
            let report = with(|cx| scx_check::check(&done, cx, Scope::Full).unwrap());
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{r} {off:e} {proofs:?}: {:?} {:?}",
                report.list,
                report.undecided
            );
            let v = vol(&done);
            assert!(
                (v - want).abs() < 1e-9 * want,
                "{r} {off:e}: {v} for {want}"
            );
        }
    }
}

/// The radius of [`pie`]'s arc.
const ARC: f64 = 10.0;

/// The quarter of the disc of radius [`ARC`] about the z axis in `x, y >= 0`, extruded
/// `SIDE` high.
fn pie() -> Brep {
    wedge(0.0)
}

/// [`pie`] with its end faces running from the arc's ends to `(c, c)`: they lean out for
/// `c < 0`, and in for `c > 0`.
fn wedge(c: f64) -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let (o, tip) = (q(0.0, 0.0), q(c, c));
    let region = Region::new(
        vec![
            Segment::line(tip, q(ARC, 0.0)),
            Segment::arc(o, q(ARC, 0.0), q(0.0, ARC), Sense::Forward),
            Segment::line(q(0.0, ARC), tip),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(SIDE)), &doc)
        .unwrap()
        .body
}

/// How an edge with no speed at an end is run, `u` the share of its parameter from there.
#[derive(Clone, Copy, Debug)]
enum Pace {
    /// By `u^2`.
    Square,
    /// By `(u^2 + u^3) / 2`.
    Mixed,
}

/// `body` with its arc edge `g` (a quarter circle about the z axis) written as the rational
/// quartic `t -> arc(t^2)` from its start: the same points, but no speed at `still`.
fn still_arc(body: &Brep, g: EdgeId, still: Still) -> Brep {
    paced_arc(body, g, still, 0.0)
}

/// `body` with its arc edge `g` (a quarter circle about the z axis) written as `arc(u^2)` from
/// its end `still`, which stands `off` along the circle inside the quarter (past its end
/// for `off < 0`).
fn paced_arc(body: &Brep, g: EdgeId, still: Still, off: f64) -> Brep {
    let e = body.edges().find(|e| e.id() == g).unwrap();
    let [p, q] = [e.start().point(), e.end().point()];
    let (a, c) = match still {
        Still::Start => (p, q),
        Still::End => (q, p),
    };
    // the arc's homogeneous points from the still end, a turn `off / ARC` on towards the other
    let half = 0.5 * (std::f64::consts::FRAC_PI_2 - off / ARC);
    let at = |turn: f64| {
        [
            turn.cos() * a.x + turn.sin() * c.x,
            turn.cos() * a.y + turn.sin() * c.y,
        ]
    };
    let (w, [x0, y0], [x1, y1]) = (half.cos(), at(off / ARC), at(off / ARC + half));
    let h = [
        [x0, y0, a.z, 1.0],
        [x1, y1, a.z * w, w],
        [c.x, c.y, c.z, 1.0],
    ];
    let body = paced(body, g, still, Pace::Square, h);
    let e = body.edges().find(|e| e.id() == g).unwrap();
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        panic!("no curve")
    };
    for i in 0..=8 {
        let x = curve.point(f64::from(i) / 8.0);
        assert!((x.x.hypot(x.y) - ARC).abs() < 1e-12, "{i}");
    }
    body
}

/// `body` with its arc edge `g` written as an arc of an ellipse 3e-9 off it at most, run by
/// `(u^2 + u^3) / 2` from its end `still`, which stands `off` from the vertex on along the edge.
fn near_arc(body: &Brep, g: EdgeId, still: Still, off: f64) -> Brep {
    let w = std::f64::consts::FRAC_1_SQRT_2 * (1.0 + 1e-9);
    let far = [ARC, off];
    let mid = [ARC * w, (ARC + off) * w];
    let [a, b, c] = match still {
        Still::Start => [far, mid, [0.0, ARC]],
        Still::End => [[off, ARC], [mid[1], mid[0]], [ARC, 0.0]],
    };
    let h = [
        [a[0], a[1], SIDE, 1.0],
        [b[0], b[1], SIDE * w, w],
        [c[0], c[1], SIDE, 1.0],
    ];
    paced(body, g, still, Pace::Mixed, h)
}

/// `body` with its edge `g` run by `(u^2 + u^3) / 2` along [`ARC`]'s circle from its end `still`,
/// that end `off` up the circle from the edge's.
fn mixed_arc(body: &Brep, g: EdgeId, still: Still, off: f64) -> Brep {
    let a = off / ARC;
    let half = 0.5 * (std::f64::consts::FRAC_PI_2 - a);
    let w = half.cos();
    let h = [
        [ARC * a.cos(), ARC * a.sin(), 1.0],
        [ARC * (a + half).cos(), ARC * (a + half).sin(), w],
        [0.0, ARC, 1.0],
    ];
    let h = h.map(|[x, y, w]| match still {
        Still::Start => [x, y, SIDE * w, w],
        Still::End => [y, x, SIDE * w, w],
    });
    paced(body, g, still, Pace::Mixed, h)
}

/// `body` with its edge `g` written as `Q(pace(u))` from its end `still`, `Q` the conic of
/// homogeneous points `h` from there.
fn paced(body: &Brep, g: EdgeId, still: Still, pace: Pace, h: [[f64; 4]; 3]) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    // its powers of `s`, then of `u`
    let lin = |f: [f64; 3]| -> [f64; 4] {
        core::array::from_fn(|i| f[0] * h[0][i] + f[1] * h[1][i] + f[2] * h[2][i])
    };
    let (pa, pb, pc) = (
        lin([1.0, 0.0, 0.0]),
        lin([-2.0, 2.0, 0.0]),
        lin([1.0, -2.0, 1.0]),
    );
    let by = |f: f64, p: [f64; 4]| p.map(|x| f * x);
    let powers = match pace {
        Pace::Square => vec![pa, [0.0; 4], pb, [0.0; 4], pc],
        Pace::Mixed => vec![
            pa,
            [0.0; 4],
            by(0.5, pb),
            by(0.5, pb),
            by(0.25, pc),
            by(0.5, pc),
            by(0.25, pc),
        ],
    };
    // Bernstein points: b_i = sum_k C(i, k) / C(n, k) c_k (b_1 = b_0: no speed at u = 0)
    let n = powers.len() - 1;
    let choose = |n: usize, k: usize| scx_nurbs::bezier::binomial(n, k).unwrap();
    let mut hw: Vec<[f64; 4]> = (0..=n)
        .map(|i| {
            core::array::from_fn(|x| {
                (0..=i)
                    .map(|k| choose(i, k) / choose(n, k) * powers[k][x])
                    .sum()
            })
        })
        .collect();
    if matches!(still, Still::End) {
        hw.reverse();
    }
    let points = hw
        .iter()
        .map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]])
        .collect();
    let weights = hw.iter().map(|x| x[3]).collect();
    let knots = KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).unwrap();
    let arc = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    let (at, side) = match still {
        Still::Start => (arc.domain().min(), Approach::Above),
        Still::End => (arc.domain().max(), Approach::Below),
    };
    let [_, d1] = arc.derivs::<2>(at, side).unwrap();
    assert!(d1.iter().all(|x| x.abs() < 1e-12), "{d1:?}");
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

/// What a round (`Section::Circle`) or an equal chamfer of `d` along [`wedge`]'s top arc edge
/// takes off, outside the kernel: the section's height over the floor, swept about the axis
/// between the two end faces. The line of an end face stands `m` from the axis, its foot at the
/// angle `phi`, and meets the circle of radius `rho` at `phi -+ acos(m / rho)`, 0 at the arc.
fn wedge_takes(c: f64, d: f64, section: Section) -> f64 {
    let l = (ARC - c).hypot(c);
    let (m, phi) = (ARC * c.abs() / l, ((ARC - c) * c.signum()).atan2(c.abs()));
    let first = |rho: f64| {
        if c == 0.0 {
            0.0
        } else {
            phi - c.signum() * (m / rho).acos()
        }
    };
    // by the angle along the round's section, where both integrands are smooth: Simpson's rule
    let n = 400;
    let step = std::f64::consts::FRAC_PI_2 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let (sin, cos) = (f64::from(i) * step).sin_cos();
            let height = match section {
                Section::Circle => d * (1.0 - cos),
                _ => d * sin,
            };
            let rho = ARC - d + d * sin;
            let sweep = std::f64::consts::FRAC_PI_2 - 2.0 * first(rho);
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * height * rho * sweep * d * cos
        })
        .sum();
    sum * step / 3.0
}

/// The two flat faces of a [`wedge`] standing beside its arc.
fn end_faces(body: &Brep) -> Vec<scx_brep::FaceId> {
    let sides: Vec<_> = body
        .faces()
        .filter(|f| {
            let on = |top: bool| {
                f.uses()
                    .any(|u| (u.edge().start().point().z > 0.5 * SIDE) == top)
            };
            matches!(f.surface(), scx_surface::Surface::Plane(_)) && on(true) && on(false)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 2);
    sides
}

/// Rounds and chamfers along the top arc edge of a [`wedge`] standing still at an end build,
/// Full-clean and to the truth: the end a rounding inside or outside the end face or on it (row
/// PF9133: whether it built was that rounding's sign, and no chamfer built), the end faces square
/// to the edge or leaning out, as planes or as nets (row PF9134: leaning nets kept the wedge of
/// the round past the still end, 0.16% of what it takes off at 0.5 and 1% at 3, and leaning
/// planes were refused).
#[test]
fn an_arc_with_no_speed_at_an_end_blends_to_end_faces_square_and_leaning() {
    use scx_brep::op::Proofs;
    let ends = [Point3::new(ARC, 0.0, SIDE), Point3::new(0.0, ARC, SIDE)];
    for (c, nets, offs) in [
        (0.0, false, [0.0, 1e-15, -1e-15].as_slice()),
        (-3.0, false, &[0.0, -1e-9]),
        (-3.0, true, &[0.0, -1e-9]),
    ] {
        let mut plain = wedge(c);
        if nets {
            for f in end_faces(&plain) {
                plain = crate::plan::as_nurbs(&plain, f);
            }
        }
        let whole = vol(&plain);
        let g = edge_at(&plain, ends[0], ends[1]);
        for (still, &off) in [Still::Start, Still::End]
            .into_iter()
            .flat_map(|s| offs.iter().map(move |o| (s, o)))
        {
            let b = paced_arc(&plain, g, still, off);
            let g = edge_at(&b, ends[0], ends[1]);
            for (d, size, section) in [
                (0.5, Size::Radius(mm(0.5)), Section::Circle),
                (3.0, Size::Radius(mm(3.0)), Section::Circle),
                (1.0, Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{c} {nets} {still:?} {off:e} {d} {section:?} {proofs:?}");
                    let ask = BlendAsk {
                        edges: vec![g],
                        size: size.clone(),
                        section,
                    };
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let out = blend(&b, &[ask], cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .done
                        .body;
                    let (took, want) = (whole - vol(&out), wedge_takes(c, d, section));
                    assert!(
                        (took - want).abs() < 1e-6 * want,
                        "{what}: {took} for {want}"
                    );
                    let full = scx_check::check(&out, cx, Scope::Full).unwrap();
                    assert!(
                        full.class == Class::Solid
                            && full.list.is_empty()
                            && full.undecided.is_empty(),
                        "{what}: {full:?}"
                    );
                }
            }
        }
    }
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

/// The homogeneous points of the quarter of the ellipse of half axes 8 and 5 at the height
/// `SIDE`.
const ELLIPSE: [[f64; 4]; 3] = {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    [
        [8.0, 0.0, SIDE, 1.0],
        [8.0 * w, 5.0 * w, SIDE * w, w],
        [0.0, 5.0, SIDE, 1.0],
    ]
};

/// The part [`SIDE`] high between that ellipse and the lines from its ends to `(c, c)`, the
/// lines' faces nets, and its top edge on the ellipse.
fn ellipse_wedge(c: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let q = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(q(c, c), q(8.0, 0.0)),
            Segment::ellipse(
                q(0.0, 0.0),
                Vec2::new(8.0, 0.0),
                0.625,
                [q(8.0, 0.0), q(0.0, 5.0)],
                Sense::Forward,
            ),
            Segment::line(q(0.0, 5.0), q(c, c)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(SIDE));
    let mut body = with(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    for f in end_faces(&body) {
        body = crate::plan::as_nurbs(&body, f);
    }
    let g = edge_at(
        &body,
        Point3::new(8.0, 0.0, SIDE),
        Point3::new(0.0, 5.0, SIDE),
    );
    (body, g)
}

/// `body` with `g` rounded `r` under `proofs`.
fn rounded(
    body: &Brep,
    g: EdgeId,
    r: f64,
    proofs: scx_brep::op::Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![g],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], cx).map(|x| x.done.body)
}

/// An ellipse run by the square of the way from an end is rounded as the ellipse is, to end
/// faces square to it and leaning out (rows PF9133, PF9134).
#[test]
fn an_ellipse_run_by_a_square_rounds_as_the_ellipse() {
    use scx_brep::op::Proofs;
    for c in [0.0, -3.0] {
        let (plain, g) = ellipse_wedge(c);
        let whole = vol(&plain);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let want = whole - vol(&rounded(&plain, g, 1.0, proofs).unwrap());
            for still in [Still::Start, Still::End] {
                let mut h = ELLIPSE;
                if matches!(still, Still::End) {
                    h.reverse();
                }
                let b = paced(&plain, g, still, Pace::Square, h);
                let out = rounded(&b, g, 1.0, proofs)
                    .unwrap_or_else(|e| panic!("{c} {still:?} {proofs:?}: {e:?}"));
                let took = whole - vol(&out);
                assert!(
                    (took - want).abs() < 1e-6 * want,
                    "{c} {still:?} {proofs:?}: {took} for {want}"
                );
                let class = with(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
                assert_eq!(class, Class::Solid);
            }
        }
    }
}

/// An edge 3e-9 off the arc run by `(u^2 + u^3) / 2` keeps its own parameter, and its round cannot
/// run on past the end without speed: where the end face, a net, leans out past the round's last
/// section it is not capped at the vertex with a fin of the part left standing (row PF9134). The
/// whole rim's round is taken (`past_opening::rim_past_edge`), or it is refused.
#[test]
fn a_round_not_run_on_past_its_end_leaves_no_fin_at_a_leaning_end_face() {
    use scx_brep::op::Proofs;
    let mut plain = wedge(-3.0);
    let whole = vol(&plain);
    for f in end_faces(&plain) {
        plain = crate::plan::as_nurbs(&plain, f);
    }
    let g = edge_at(
        &plain,
        Point3::new(ARC, 0.0, SIDE),
        Point3::new(0.0, ARC, SIDE),
    );
    for still in [Still::Start, Still::End] {
        let b = near_arc(&plain, g, still, 0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r in [0.5, 1.0, 3.0] {
                let out = rounded(&b, g, r, proofs)
                    .unwrap_or_else(|e| panic!("{still:?} {proofs:?} {r}: {e:?}"));
                let report = with(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
                assert_eq!(report.class, Class::Solid, "{still:?} {r}: {report:?}");
                let (took, want) = (whole - vol(&out), wedge_takes(-3.0, r, Section::Circle));
                assert!(
                    (took - want).abs() < 1e-6,
                    "{still:?} {proofs:?} {r}: {took} for {want}"
                );
            }
        }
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
