// Written for solidcorex. Apache-2.0.
//! The shared finishing step driven directly, as `scx-cadir`'s reader drives it (86 §9 Q7, CD1):
//! a box fed vertex by vertex, edge by edge and face by face with no file. The truths are closed
//! forms: the box `[0,2]×[0,3]×[0,4]` has 8 vertices, 12 edges, 6 faces and volume 24; fed with
//! every face's normal pointing in, parity agrees and the certified volume sign turns the whole
//! shell (one `TurnedShell`), and the volume is still +24; the import check finds nothing.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Finding, Findings, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_step::assemble::{Assembled, Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
use scx_step::{BuildError, Note, ShellRole, SolidOrSheet, Uncertainty};
use scx_surface::{Plane, Surface};

fn run<R>(f: impl FnOnce(&Document, &mut Cx<'_>) -> R) -> R {
    run_under(Proofs::Prove, f)
}

fn run_under<R>(proofs: Proofs, f: impl FnOnce(&Document, &mut Cx<'_>) -> R) -> R {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&doc, &mut cx)
}

fn corner(i: usize) -> Point3 {
    Point3::new(
        if i & 1 == 0 { 0.0 } else { 2.0 },
        if i & 2 == 0 { 0.0 } else { 3.0 },
        if i & 4 == 0 { 0.0 } else { 4.0 },
    )
}

/// Each face's corners, counter-clockwise about its outward normal.
const FACES: [[usize; 4]; 6] = [
    [0, 2, 3, 1],
    [4, 5, 7, 6],
    [0, 1, 5, 4],
    [2, 6, 7, 3],
    [0, 4, 6, 2],
    [1, 3, 7, 5],
];

/// The box fed to the assembler, every face's normal outward or (with `inward`) inward.
fn assemble_box(inward: bool) -> (Brep, Assembled, f64, bool) {
    run(|doc, cx| box_in(doc, cx, inward))
}

/// [`assemble_box`] in `cx`, under its proofs.
fn box_in(doc: &Document, cx: &mut Cx<'_>, inward: bool) -> (Brep, Assembled, f64, bool) {
    let shells = vec![ShellSpec {
        entity: 100,
        role: ShellRole::Outer,
        reversed: false,
    }];
    let mut asm = Assembler::new(
        doc,
        SolidOrSheet::Solid,
        Uncertainty::Absent,
        scx_step::ProvedTo::Document,
        shells,
        None,
    )
    .under(cx.settings.proofs);
    let mut budget = cx.budget();
    let mut edges: BTreeMap<(usize, usize), (EdgeId, Sense)> = BTreeMap::new();
    for (f, quad) in FACES.iter().enumerate() {
        let [a, b, c, _] = quad.map(corner);
        let out = (b - a).cross(c - b);
        let mut uses = Vec::new();
        for k in 0..4 {
            let (p, q) = (quad[k], quad[(k + 1) % 4]);
            let (lo, hi) = (p.min(q), p.max(q));
            let edge = match edges.get(&(lo, hi)) {
                Some(&e) => e,
                None => {
                    let start = asm.add_vertex(lo as u64, corner(lo)).unwrap();
                    let end = asm.add_vertex(hi as u64, corner(hi)).unwrap();
                    let line = Line::new(corner(lo), corner(hi) - corner(lo)).unwrap();
                    let key = 10 + 10 * lo as u64 + hi as u64;
                    let spec = EdgeSpec {
                        entity: key,
                        curve_entity: 1000 + key,
                        curve: Curve::Line(line),
                        start,
                        end,
                        same_sense: true,
                    };
                    let e = asm.add_edge(spec, &mut budget, cx.stop).unwrap();
                    edges.insert((lo, hi), e);
                    e
                }
            };
            let s = if p == lo { edge.1 } else { edge.1.reversed() };
            uses.push((edge.0, s));
        }
        if inward {
            uses = uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect();
        }
        let frame = Frame::new(a, out, b - a).unwrap();
        asm.add_face(FaceSpec {
            entity: 200 + f as u64,
            shell: 0,
            surface: Surface::Plane(Plane::new(frame)),
            natural: !inward,
            bounds: vec![BoundSpec {
                uses,
                outer: true,
                pcurves: Vec::new(),
            }],
            points: Vec::new(),
        });
    }
    let (body, parts) = asm.finish(cx).unwrap();
    let findings = scx_check::check(&body, cx, Scope::Import).unwrap();
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let v = mass(&body, &spec, cx.scratch, &mut cx.budget(), cx.stop)
        .unwrap()
        .volume;
    (body, parts, v, findings.is_clean())
}

/// [`Assembler::under`] Sample on a solid with no spline face: written outward it keeps its sides on
/// the estimate of its volume, written inward it is turned as under Prove. Either way the context
/// owes the sign's proof, and [`scx_brep::op::settle`] warns of it; under Prove nothing is owed.
#[test]
fn a_box_assembled_under_sample_owes_the_sign_of_its_shell() {
    for (proofs, owed) in [(Proofs::Prove, 0), (Proofs::Sample, 1)] {
        for inward in [false, true] {
            run_under(proofs, |doc, cx| {
                let mark = cx.scratch.owed_mark();
                let (mut body, parts, volume, clean) = box_in(doc, cx, inward);
                assert!(clean && (volume - 24.0).abs() < 1e-9, "{proofs:?} {volume}");
                let turned = vec![Note::TurnedShell { shell: 100 }];
                assert_eq!(parts.notes, if inward { turned } else { vec![] });
                let warned = scx_brep::op::settle(&mut body, cx.scratch, mark);
                let kind = WarningKind::Decided {
                    owed: Owed::SolidFacesOut,
                };
                let of_sign = warned.iter().filter(|w| w.kind == kind).count();
                assert_eq!(of_sign, owed, "{proofs:?}, inward {inward}: {warned:?}");
            });
        }
    }
}

#[test]
fn box_fed_outward_is_the_box() {
    let (body, parts, volume, clean) = assemble_box(false);
    assert!(clean);
    assert_eq!(
        (
            body.vertices().count(),
            body.edges().count(),
            body.faces().count()
        ),
        (8, 12, 6)
    );
    assert_eq!(
        (parts.vertices.len(), parts.edges.len(), parts.faces.len()),
        (8, 12, 6)
    );
    assert!((volume - 24.0).abs() < 1e-9, "{volume}");
    assert!(parts.raised.is_empty());
    assert!(parts.notes.is_empty(), "{:?}", parts.notes);
}

#[test]
fn box_fed_inward_is_turned_whole() {
    let (body, parts, volume, clean) = assemble_box(true);
    assert!(clean);
    assert_eq!(body.faces().count(), 6);
    assert!((volume - 24.0).abs() < 1e-9, "{volume}");
    assert_eq!(parts.notes, vec![Note::TurnedShell { shell: 100 }]);
}

#[test]
fn face_keys_come_back_in_order() {
    let (_, parts, _, _) = assemble_box(false);
    let keys: Vec<u64> = parts.faces.iter().map(|&(k, _)| k).collect();
    assert_eq!(keys, (200..206).collect::<Vec<_>>());
}

/// An edge with one vertex on a closed B-spline runs round it the way its `same_sense` says
/// (pin #25106: the pin read every such edge as along the curve, so a rim written against its
/// spline lost its solid). The curve is the closed degree-1 square through `(0,0,0)`, `(1,0,0)`,
/// `(1,1,0)`, `(0,1,0)`; the vertex is at its closing point.
#[test]
fn a_closed_edge_on_a_spline_keeps_its_sense() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    for same_sense in [true, false] {
        run(|doc, cx| {
            let mut asm = Assembler::new(
                doc,
                SolidOrSheet::Sheet,
                Uncertainty::Absent,
                scx_step::ProvedTo::Document,
                Vec::new(),
                None,
            );
            let mut budget = cx.budget();
            let v = asm.add_vertex(1, Point3::ORIGIN).unwrap();
            let spec = EdgeSpec {
                entity: 10,
                curve_entity: 11,
                curve: curve.clone(),
                start: v,
                end: v,
                same_sense,
            };
            let (_, sense) = asm.add_edge(spec, &mut budget, cx.stop).unwrap();
            let want = if same_sense {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            assert_eq!(sense, want);
        });
    }
}

/// The pin's `a_closed_edge_on_a_spline_that_runs_on_past_a_full_turn_is_the_turn_between_its_passes`
/// (#17808): five quarter turns of the rational quadratic circle of radius 2 from (2, 0), a
/// turn whose seam moved written as a spline that runs on past it, pass (0, 2) at 1 and at 5:
/// a closed edge with its vertex there is the turn between, its middle at (0, -2); with its
/// vertex at (2, 0), passed at 0 and 4, its middle is (-2, 0). Three quarters pass (0, 2)
/// once and nine quarters three times: no loop there is the edge, and it is refused as an
/// edge of no length, as on main.
#[test]
fn a_closed_edge_on_a_spline_that_runs_on_past_a_full_turn_is_the_turn_between_its_passes() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_step::BuildError;
    let quarters = |n: usize| {
        let corners = [
            [2.0, 0.0],
            [2.0, 2.0],
            [0.0, 2.0],
            [-2.0, 2.0],
            [-2.0, 0.0],
            [-2.0, -2.0],
            [0.0, -2.0],
            [2.0, -2.0],
        ];
        let points: Vec<[f64; 3]> = (0..=2 * n)
            .map(|i| corners[i % 8])
            .map(|[x, y]| [x, y, 0.0])
            .collect();
        let weights = (0..points.len())
            .map(|i| {
                if i % 2 == 0 {
                    1.0
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                }
            })
            .collect();
        let mut knots = vec![0.0; 3];
        for k in 1..n {
            knots.extend([k as f64; 2]);
        }
        knots.extend([n as f64; 3]);
        let kv = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(kv, points, Some(weights)).unwrap(),
        ))
    };
    let edge = |curve: Curve, at: Point3| {
        run(|doc, cx| {
            let mut asm = Assembler::new(
                doc,
                SolidOrSheet::Sheet,
                Uncertainty::Absent,
                scx_step::ProvedTo::Document,
                Vec::new(),
                None,
            );
            let mut budget = cx.budget();
            let v = asm.add_vertex(1, at).unwrap();
            let spec = EdgeSpec {
                entity: 10,
                curve_entity: 11,
                curve,
                start: v,
                end: v,
                same_sense: true,
            };
            asm.add_edge(spec, &mut budget, cx.stop)
                .map(|(e, sense)| (asm.edge_points(e)[0], sense))
        })
    };
    for (at, middle) in [
        (Point3::new(0.0, 2.0, 0.0), Point3::new(0.0, -2.0, 0.0)),
        (Point3::new(2.0, 0.0, 0.0), Point3::new(-2.0, 0.0, 0.0)),
    ] {
        let (got, sense) = edge(quarters(5), at).unwrap();
        assert!(got.distance(middle) < 1e-9, "{got:?} for {middle:?}");
        assert_eq!(sense, Sense::Forward);
    }
    for n in [3, 9] {
        let refused = edge(quarters(n), Point3::new(0.0, 2.0, 0.0));
        assert!(
            matches!(refused, Err(BuildError::Degenerate { edge: 10 })),
            "{n} quarters: {refused:?}"
        );
    }
}

/// The pin's `a_thin_ring_with_one_long_outer_arc_is_not_turned_over` (#24696): a flat C-shaped
/// ring thinner than the sag of the chords that sample its long outer arc: arcs of radius 8.7187
/// and 8.6866 over 323 degrees, the outer one edge and the inner one four. A polygon of the loop
/// runs the other way round; the loop as written runs counter-clockwise about the plane's
/// normal, so the face keeps its side. scx decides the side on the exact pcurves (the face
/// record's certified boundary), never on chords.
#[test]
fn a_thin_ring_with_one_long_outer_arc_is_not_turned_over() {
    use scx_curve::Circle;
    use scx_num::units::Length;
    let (inner, outer) = (8.6866, 8.7187);
    let (from, to) = (108.4_f64.to_radians(), 431.6_f64.to_radians());
    let at =
        |r: f64, a: f64| Point3::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a), 0.0);
    let z = Frame::new(
        Point3::ORIGIN,
        Point3::new(0.0, 0.0, 1.0) - Point3::ORIGIN,
        Point3::new(1.0, 0.0, 0.0) - Point3::ORIGIN,
    )
    .unwrap();
    let circle =
        |r: f64| Curve::Circle(Circle::new(z, Length::from_mm(r), Sense::Forward).unwrap());
    run(|doc, cx| {
        let shells = vec![ShellSpec {
            entity: 300,
            role: ShellRole::Outer,
            reversed: false,
        }];
        let mut asm = Assembler::new(
            doc,
            SolidOrSheet::Sheet,
            Uncertainty::Absent,
            scx_step::ProvedTo::Document,
            shells,
            None,
        );
        let mut budget = cx.budget();
        let o0 = asm.add_vertex(1, at(outer, from)).unwrap();
        let o1 = asm.add_vertex(2, at(outer, to)).unwrap();
        let angles: Vec<f64> = (0..=4)
            .map(|k| from + (to - from) * f64::from(k) / 4.0)
            .collect();
        let on_inner: Vec<_> = (0..=4)
            .map(|k| asm.add_vertex(10 + k as u64, at(inner, angles[k])).unwrap())
            .collect();
        let mut add = |asm: &mut Assembler<'_>, key: u64, curve: Curve, start, end| {
            let spec = EdgeSpec {
                entity: key,
                curve_entity: 100 + key,
                curve,
                start,
                end,
                same_sense: true,
            };
            asm.add_edge(spec, &mut budget, cx.stop).unwrap()
        };
        let line = |a: Point3, b: Point3| Curve::Line(Line::new(a, b - a).unwrap());
        let mut uses = vec![add(&mut asm, 1, circle(outer), o0, o1)];
        uses.push(add(
            &mut asm,
            2,
            line(at(outer, to), at(inner, to)),
            o1,
            on_inner[4],
        ));
        for k in (0..4).rev() {
            let (e, s) = add(
                &mut asm,
                3 + k as u64,
                circle(inner),
                on_inner[k],
                on_inner[k + 1],
            );
            uses.push((e, s.reversed()));
        }
        uses.push(add(
            &mut asm,
            7,
            line(at(inner, from), at(outer, from)),
            on_inner[0],
            o0,
        ));
        asm.add_face(FaceSpec {
            entity: 200,
            shell: 0,
            surface: Surface::Plane(Plane::new(z)),
            natural: true,
            bounds: vec![BoundSpec {
                uses,
                outer: true,
                pcurves: Vec::new(),
            }],
            points: Vec::new(),
        });
        let (body, parts) = asm.finish(cx).unwrap();
        assert_eq!(body.faces().count(), 1);
        assert!(
            !parts
                .notes
                .iter()
                .any(|n| matches!(n, Note::TurnedFace { .. })),
            "the face keeps its side: {:?}",
            parts.notes
        );
    });
}

/// The saddle `z = 3 x y / 100` over `[0,10]×[0,10]`, a bilinear patch as a spline.
fn saddle() -> Surface {
    let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 3.0],
    ];
    let net = Net::new(2, 2, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(ends(), ends(), net, None).unwrap(),
    ))
}

/// [`saddle`] with a short rise at its side y = 0: `h` high for 0.004 mm at x = 3.17739, and down to
/// the saddle again within 0.002 on either side.
fn saddle_with_a_rise(h: f64) -> Surface {
    let b = 0.317_739;
    let at = [0.0, b - 4e-4, b - 2e-4, b + 2e-4, b + 4e-4, 1.0];
    let knots = core::iter::once(0.0).chain(at).chain([1.0]).collect();
    let mut points = Vec::new();
    for (i, t) in at.into_iter().enumerate() {
        let rise = if i == 2 || i == 3 { h } else { 0.0 };
        points.extend([[10.0 * t, 0.0, rise], [10.0 * t, 10.0, 3.0 * t]]);
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(6, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// The sheet on [`saddle`] whose side along x bows upward, `off` mm from the patch at its middle.
fn bowed_saddle(off: f64, proofs: Proofs) -> Result<(Brep, Assembled, Findings), BuildError> {
    // At (5, 0) the patch's normal is (0, -0.15, 1) by its length; a quadratic's middle is half its
    // middle control point's height.
    let rise = 2.0 * off * (1.0_f64 + 0.15 * 0.15).sqrt();
    sheet_on(saddle(), rise, proofs)
}

/// The sheet of one face on `surface`, assembled and checked under `proofs` in a source stating
/// 0.01 mm. Its sides are [`saddle`]'s straight sides, but for the one along x: a quadratic whose
/// middle control point is `rise` high.
fn sheet_on(
    surface: Surface,
    rise: f64,
    proofs: Proofs,
) -> Result<(Brep, Assembled, Findings), BuildError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let shell = ShellSpec {
        entity: 1,
        role: ShellRole::Sheet,
        reversed: false,
    };
    let mut asm = Assembler::new(
        &doc,
        SolidOrSheet::Sheet,
        Uncertainty::Stated(0.01),
        scx_step::ProvedTo::Document,
        vec![shell],
        None,
    )
    .under(proofs);
    let p = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 3.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let mut budget = cx.budget();
    let mut uses = Vec::new();
    for k in 0..4 {
        let (a, b) = (p[k], p[(k + 1) % 4]);
        let curve = if k == 0 {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0, 0.0], [5.0, 0.0, rise], [10.0, 0.0, 0.0]];
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        } else {
            Curve::Line(Line::new(a, b - a).unwrap())
        };
        let start = asm.add_vertex(k as u64, a).unwrap();
        let end = asm.add_vertex((k as u64 + 1) % 4, b).unwrap();
        let spec = EdgeSpec {
            entity: 10 + k as u64,
            curve_entity: 20 + k as u64,
            curve,
            start,
            end,
            same_sense: true,
        };
        uses.push(asm.add_edge(spec, &mut budget, cx.stop).unwrap());
    }
    asm.add_face(FaceSpec {
        entity: 30,
        shell: 0,
        surface,
        natural: true,
        bounds: vec![BoundSpec {
            uses,
            outer: true,
            pcurves: Vec::new(),
        }],
        points: Vec::new(),
    });
    assert!(asm.has_spline_face());
    let (body, parts) = asm.finish(&mut cx)?;
    let findings = scx_check::check_proved(&body, &parts.proofs, &mut cx, Scope::Import).unwrap();
    Ok((body, parts, findings))
}

/// How many edges of `b` say their gap from a face was left to the fit.
fn left(b: &Brep) -> usize {
    let owed = scx_brep::op::deferred(b).into_iter();
    owed.filter(|(_, o)| *o == Owed::StepEdgeGap).count()
}

/// The most an edge of `b` records it stands off its faces, in mm.
fn most_recorded(b: &Brep) -> f64 {
    let most = b.edges().filter_map(|e| e.accuracy());
    most.map(|r| r.acc.length().mm()).fold(0.0, f64::max)
}

/// [`Assembler::under`] by a caller of the finishing step. A sheet whose edge lies on its spline
/// face, or within the zone (1e-5) of it, is one body in both modes, its edges' gaps left to the
/// fit under Sample alone, and their records say so. An edge that bows off its face along its whole
/// length, past the zone by a hundredth of it as by a hundred zones, is found under Sample: the
/// assembly is refused or its check tells, and Prove, asked then, records the distance it stands
/// off. A short rise is not always ([`a_short_gap_can_be_missed_under_sample_and_is_owed`]).
#[test]
fn an_edge_that_bows_off_its_spline_face_is_found_under_sample() {
    let zone = Document::default().resolution().zone().mm();
    for off in [0.0, 0.5 * zone, 0.9 * zone] {
        let (p, pp, pf) = bowed_saddle(off, Proofs::Prove).unwrap();
        let (s, sp, sf) = bowed_saddle(off, Proofs::Sample).unwrap();
        assert!(pf.is_clean() && sf.is_clean(), "{off}: {pf:?} {sf:?}");
        assert!(!pp.left_to_fit && sp.left_to_fit, "{off}");
        assert_eq!((left(&p), left(&s)), (0, 4), "{off}");
        let counts = |b: &Brep| [b.faces().len(), b.edges().len(), b.vertices().len()];
        assert_eq!((counts(&p), counts(&s)), ([1, 4, 4], [1, 4, 4]), "{off}");
    }
    for (off, made) in [(1.01, true), (1.2, true), (2.0, false), (100.0, false)] {
        let off = off * zone;
        match bowed_saddle(off, Proofs::Sample) {
            Err(e) => assert!(!made, "{off}: {e:?}"),
            // Made, so only the check tells.
            Ok((_, parts, f)) => {
                assert!(made && parts.left_to_fit, "{off}");
                assert!(
                    matches!(f.list[..], [Finding::EdgeOffFace { .. }]),
                    "{off}: {:?}",
                    f.list
                );
            }
        }
        let (p, _, f) = bowed_saddle(off, Proofs::Prove).unwrap();
        assert!(f.is_clean(), "{off}: {f:?}");
        let most = most_recorded(&p);
        assert!((off..=1.1 * off).contains(&most), "{off}: recorded {most}");
    }
}

/// What [`Assembler::under`] does not promise: a face that rises from its edge by twice the zone
/// along 0.004 mm of it. The fit and the check under Sample both miss it, so the sheet is made and
/// the check's list is empty. Nothing calls it proved: every edge owes its gap and every use its
/// bound. The same body checked under Prove has its edge off the face, and an assembly under Prove
/// records the distance, as the upper end of a bracket half the zone wide.
#[test]
fn a_short_gap_can_be_missed_under_sample_and_is_owed() {
    let zone = Document::default().resolution().zone().mm();
    let high = 2.0 * zone;
    let (missed, parts, f) = sheet_on(saddle_with_a_rise(high), 0.0, Proofs::Sample).unwrap();
    assert!(parts.left_to_fit && f.is_clean() && !f.is_proved(), "{f:?}");
    let bounds = f.unchecked.iter();
    let bounds = bounds.filter(|(_, o)| *o == Owed::PcurveEdgeGap).count();
    assert_eq!((left(&missed), bounds), (4, 4), "{f:?}");
    let proved = run(|_, cx| scx_check::check(&missed, cx, Scope::Import).unwrap());
    let off = |f: &Finding| matches!(f, Finding::EdgeOffFace { .. });
    assert!(proved.list.iter().any(off), "{proved:?}");

    let (p, parts, f) = sheet_on(saddle_with_a_rise(high), 0.0, Proofs::Prove).unwrap();
    assert!(!parts.left_to_fit && f.is_proved(), "{f:?}");
    let most = most_recorded(&p);
    assert!(
        (high..=high + 0.5 * zone).contains(&most),
        "recorded {most}"
    );
}
