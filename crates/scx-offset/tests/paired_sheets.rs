// Written for solidcorex. Apache-2.0.
//! Paired feature edits. Both shapes start from one solid; look up by
//! geometry after opening and check the whole result, including free trims.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice};
use scx_boolean::BooleanOp::{Subtract, Union};
use scx_brep::{
    Brep, Document, EdgeId, FaceId,
    op::{Cx, PlainCx},
};
use scx_local::Motion;
use scx_num::frame::Frame;
use scx_num::{
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_offset::direct;
use scx_surface::blend::Section;

use scx_brep::{EdgeShape, FaceSide};
use scx_surface::Surface;
// Timing is diagnostic only. No test verdict depends on the clock.
use scx_num::fmath;
#[allow(clippy::disallowed_types)]
use std::time::Instant;
type Pt = [f64; 3];

const RIM: Pt = [-30., -13., 10.];
const FRONT_EDGE: Pt = [50., -30., 0.];

const TOP_EDGE: Pt = [50., 0., 10.];
#[derive(Clone, Copy, Debug)]
enum Target {
    Plane(Pt, Pt),
    Bore,
    Line(Pt),
}
#[derive(Clone, Copy, Debug)]
enum Op {
    Move(Pt),
    Rotate,
    Round,
    Bevel,
}
use Op::*;
use Target::*;
type Case = (&'static str, Target, Op);
fn cases(k: usize) -> Vec<Case> {
    let front = Plane([0., -1., 0.], [0., -30., 0.]);
    let top = Plane([0., 0., 1.], [0., 0., 10.]);
    let mut c = vec![
        ("top", top, Move([0., 0., 1.])),
        ("bore", Bore, Move([1., 0., 0.])),
        ("front", front, Move([0., -1., 0.])),
        (
            "right",
            Plane([1., 0., 0.], [50., 0., 0.]),
            Move([1., 0., 0.]),
        ),
        ("tilt_front", front, Rotate),
        ("move_front_edge", Line(FRONT_EDGE), Move([1., 0., 0.])),
        ("move_top_edge", Line(TOP_EDGE), Move([0., 0., 1.])),
        ("round_rim", Line(RIM), Round),
        ("bevel_rim", Line(RIM), Bevel),
        ("round_front", Line(FRONT_EDGE), Round),
        ("bevel_front", Line(FRONT_EDGE), Bevel),
        ("round_top", Line(TOP_EDGE), Round),
        ("bevel_top", Line(TOP_EDGE), Bevel),
    ];
    if k == 1 {
        c.extend([
            (
                "move_boss",
                Plane([0., 0., 1.], [0., 0., 20.]),
                Move([0., 0., 1.]),
            ),
            ("round_boss", Line([0., 0., 10.]), Round),
            ("bevel_boss", Line([0., 0., 10.]), Bevel),
        ]);
    }
    if k == 3 {
        c.retain(|(name, _, _)| !matches!(*name, "round_rim" | "bevel_rim" | "bore"));
    }
    if k >= 2 {
        c.extend([
            (
                "move_pocket_wall",
                Plane([-1., 0., 0.], [10., 0., 7.]),
                Move([1., 0., 0.]),
            ),
            (
                "move_pocket",
                Plane([0., 0., 1.], [0., 0., 4.]),
                Move([0., 0., 1.]),
            ),
            ("round_pocket", Line([10., 0., 4.]), Round),
            ("bevel_pocket", Line([10., 0., 4.]), Bevel),
        ]);
    }
    c
}
fn mid(e: scx_brep::Edge<'_>) -> Point3 {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => e.start().point(),
    }
}
fn samples(b: &Brep) -> Vec<Point3> {
    b.vertices()
        .map(scx_brep::Vertex::point)
        .chain(b.edges().map(mid))
        .collect()
}
fn same(a: &Brep, b: &Brep, opening: bool) -> bool {
    let mut bs = samples(b);
    a.faces().len() == b.faces().len() + usize::from(opening)
        && a.edges().len() == b.edges().len()
        && samples(a).iter().all(|&p| {
            if let Some(i) = bs.iter().position(|&q| (p - q).length() < 1e-6) {
                bs.swap_remove(i);
                true
            } else {
                false
            }
        })
        && bs.is_empty()
}
fn plane(b: &Brep, n: Pt, p: Pt) -> FaceId {
    let n = Vec3::from_array(n);
    b.faces().find(|f|matches!(f.surface(),Surface::Plane(s) if (s.frame().origin()-Point3::from_array(p)).dot(n).abs()<1e-6 && s.frame().z().as_vec().dot(n).abs()>0.999999)).unwrap().id()
}
fn edge(b: &Brep, p: Pt) -> EdgeId {
    b.edges()
        .find(|&e| {
            let c = match e.shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } => c.frame().origin(),
                _ => mid(e),
            };
            (c - Point3::from_array(p)).length() < 1e-6
        })
        .unwrap_or_else(|| panic!("missing {p:?}"))
        .id()
}
fn tags(b: &Brep, f: FaceId) -> Vec<FaceId> {
    b.faces()
        .filter(|v| {
            let Surface::Plane(s) = v.surface() else {
                return false;
            };
            (s.frame().z().as_vec().x.abs() - 0.5_f64.sqrt()).abs() < 1e-6
                && v.uses().any(|u| u.edge().fins().any(|x| x.face == f))
        })
        .map(scx_brep::Face::id)
        .collect()
}
#[allow(clippy::disallowed_types)]
fn run(b: &Brep, (name, target, op): Case, cx: &mut Cx<'_>) -> Result<(Brep, [u128; 4]), String> {
    let mut prep = 0;
    let mut start;
    let out = match op {
        Round | Bevel => {
            let Line(p) = target else { unreachable!() };
            let e = edge(b, p);
            let mut opt = BlendOptions::default();
            let r = matches!(op, Round);
            if r {
                opt.turn = TurnChoice::Mitre;
            }
            let mm = Length::from_mm(1.);
            let ask = BlendAsk {
                edges: vec![e],
                size: if r {
                    Size::Radius(mm)
                } else {
                    Size::Chamfer(Chamfer::Equal(mm))
                },
                section: if r { Section::Circle } else { Section::Chord },
            };
            start = Instant::now();
            scx_blend::blend_with(b, &[ask], &opt, cx)
                .map_err(|e| format!("{e:?}"))?
                .done
                .body
        }
        _ => {
            let f = match target {
                Plane(n, p) => plane(b, n, p),
                Bore => {
                    b.edge(edge(b, RIM))
                        .unwrap()
                        .fins()
                        .find(|x| matches!(b.face(x.face).unwrap().surface(), Surface::Cylinder(_)))
                        .unwrap()
                        .face
                }
                Line(p) => {
                    if name == "move_front_edge" {
                        plane(b, [1., 0., 0.], p)
                    } else {
                        plane(b, [0., 0., 1.], p)
                    }
                }
            };
            let face = b.face(f).unwrap();
            let a = 2_f64.to_radians();
            let m = match op {
                Move(v) => {
                    if let (Plane(n, _), true) = (
                        target,
                        face.shell(FaceSide::Front).id() != face.shell(FaceSide::Back).id(),
                    ) {
                        Motion::Offset(Length::from_mm(
                            Vec3::from_array(v).dot(Vec3::from_array(n)),
                        ))
                    } else {
                        Motion::Translate(Vec3::from_array(v))
                    }
                }
                _ => Motion::TurnThenShift {
                    point: Point3::ORIGIN,
                    axis: Vec3::X.length_and_unit().unwrap().1,
                    angle: a,
                    shift: Vec3::new(0., 30. * (fmath::cos(a) - 1.), 30. * fmath::sin(a)),
                },
            };
            let tags = if matches!(name, "front" | "tilt_front") {
                tags(b, f)
            } else {
                vec![]
            };
            start = Instant::now();
            let made = if tags.is_empty() {
                direct::move_faces(b, &[f], m, cx)
            } else {
                let op = direct::prepare_with_chamfers(b, &[f], &tags, cx)
                    .map_err(|e| format!("{e:?}"))?;
                prep = start.elapsed().as_nanos();
                start = Instant::now();
                op.apply(m, cx)
            }
            .map_err(|e| format!("{e:?}"))?;
            assert!(
                made.changes
                    .faces
                    .kept(f)
                    .iter()
                    .any(|&id| made.body.face(id).is_some())
            );
            if let Line(p) = target
                && let Move(delta) = op
            {
                let old = edge(b, p);
                let next = edge(
                    &made.body,
                    (Point3::from_array(p) + Vec3::from_array(delta)).to_array(),
                );
                assert!(made.changes.edges.kept(old).contains(&next));
            }
            made.body
        }
    };
    let apply = start.elapsed().as_nanos();
    let start = Instant::now();
    let check = scx_check::check(&out, cx, scx_check::Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !check.is_clean() {
        return Err(format!("invalid {check:?}"));
    }
    let full = start.elapsed().as_nanos();
    let start = Instant::now();
    let spec = scx_tess::TessSpec::new(Length::from_mm(0.05), cx.doc.resolution()).unwrap();
    let (mesh, _) = scx_tess::display_mesh(&out, &spec, &mut cx.budget(), cx.stop)
        .map_err(|e| format!("{e:?}"))?;
    assert!(!mesh.triangles().is_empty());
    let mesh = start.elapsed().as_nanos();
    Ok((out, [prep, apply, full, mesh]))
}
fn check_again(b: &Brep, cx: &mut Cx<'_>) {
    let txt = scx_record::write_text(b).unwrap();
    let copy = scx_record::read_text(&txt, cx.doc, scx_record::Limits::default()).unwrap();
    assert!(same(b, &copy, false));
    assert!(
        scx_check::check(&copy, cx, scx_check::Scope::Full)
            .unwrap()
            .is_clean()
    );
}
fn frame(p: Pt) -> Frame {
    Frame::new(Point3::from_array(p), Vec3::Z, Vec3::X).unwrap()
}
fn block(p: Pt, d: Pt, cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(p), d.map(Length::from_mm), cx)
        .unwrap()
        .body
}
fn cylinder(p: Pt, r: f64, h: f64, cx: &mut Cx<'_>) -> Brep {
    scx_make::cylinder(&frame(p), Length::from_mm(r), Length::from_mm(h), cx)
        .unwrap()
        .body
}
fn plate(k: usize, cx: &mut Cx<'_>) -> Brep {
    let mut b = block([-50., -30., -10.], [100., 60., 20.], cx);
    let xs: &[f64] = match k {
        0 | 1 => &[-30., 30.],
        2 => &[-42., -30., -18., 18., 30., 42.],
        _ => &[],
    };
    for (x, y) in xs
        .iter()
        .flat_map(|&x| [-13., 13.].map(|y| (x, y)))
        .chain((k == 4).then_some((-30., -13.)))
    {
        let tool = cylinder([x, y, -16.], 4., 32., cx);
        b = scx_boolean::boolean(&b, &tool, Subtract, cx).unwrap().body;
    }
    if k == 0 {
        return b;
    }
    let (tool, op) = if k == 1 {
        (cylinder([0., 0., 8.], 11., 12., cx), Union)
    } else {
        (block([-10., -15., 4.], [20., 30., 12.], cx), Subtract)
    };
    b = scx_boolean::boolean(&b, &tool, op, cx).unwrap().body;
    let round = k == 1;
    let mut options = BlendOptions::default();
    if round {
        options.turn = TurnChoice::Mitre;
    }
    let ask = BlendAsk {
        edges: vec![edge(&b, [-50., -30., 0.])],
        size: if round {
            Size::Radius(Length::from_mm(3.))
        } else {
            Size::Chamfer(Chamfer::Equal(Length::from_mm(2.)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    scx_blend::blend_with(&b, &[ask], &options, cx)
        .unwrap()
        .done
        .body
}
fn open(b: &Brep, n: Pt, p: Pt, cx: &mut Cx<'_>) -> Brep {
    scx_local::remove_faces(b, &[plane(b, n, p)], cx)
        .unwrap()
        .done
        .body
}
fn matrix(n: usize) {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let mut count = 0;
    for k in 0..5 {
        let solid = plate(k, cx);
        for (label, normal, point) in [
            ("rear", [0., 1., 0.], [0., 30., 0.]),
            ("bottom", [0., 0., 1.], [0., 0., -10.]),
        ] {
            let sheet = open(&solid, normal, point, cx);
            let pair = [&solid, &sheet];
            for b in pair {
                checked(b, cx);
            }
            for c in cases(k) {
                let key = format!("{} {label} {}", k + 1, c.0);
                let mut v: [Vec<[u128; 4]>; 2] = Default::default();
                for i in 0..=n {
                    let mut out = [None, None];
                    for j in [i % 2, 1 - i % 2] {
                        let (b, t) =
                            run(pair[j], c, cx).unwrap_or_else(|e| panic!("{key} side {j}: {e}"));
                        if c.0 == "bore" {
                            check_bores(pair[j], &b);
                        }
                        if i == 0 {
                            check_again(&b, cx);
                        } else {
                            v[j].push(t);
                        }
                        out[j] = Some(b);
                    }
                    assert!(
                        same(out[0].as_ref().unwrap(), out[1].as_ref().unwrap(), true),
                        "{key}"
                    );
                }
                if n != 0 {
                    print!("{key}");
                    for samples in &v {
                        for q in 0..5 {
                            let mut ts: Vec<_> = samples
                                .iter()
                                .map(|row| {
                                    if q == 4 {
                                        row.iter().sum::<u128>()
                                    } else {
                                        row[q]
                                    }
                                })
                                .collect();
                            ts.sort_unstable();
                            for a in [50, 90] {
                                print!(" {:.4}", ts[(a * n).div_ceil(100) - 1] as f64 / 1e6);
                            }
                        }
                    }
                    println!();
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 154);
}
#[test]
fn matching_geometry() {
    matrix(0);
}
#[test]
#[ignore = "release timings: solid then sheet, prepare apply full mesh total, median and p90 in ms"]
fn paired_timings() {
    matrix(20);
}
fn wall(p: Point3, n: Vec3, x: Vec3) -> Surface {
    Surface::Plane(scx_surface::Plane::new(Frame::new(p, n, x).unwrap()))
}
fn checked(b: &Brep, cx: &mut Cx<'_>) {
    assert!(
        scx_check::check(b, cx, scx_check::Scope::Full)
            .unwrap()
            .is_clean()
    );
    check_again(b, cx);
}
#[test]
fn free_planes() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for frame in [
        frame([0.; 3]),
        Frame::new(
            Point3::new(700., -430., 920.),
            Vec3::new(1., 2., 3.),
            Vec3::new(4., -1., 0.),
        )
        .unwrap(),
    ] {
        let (o, x, y, z) = (
            frame.origin(),
            frame.x().as_vec(),
            frame.y().as_vec(),
            frame.z().as_vec(),
        );
        let cube = scx_make::block(
            &Frame::new(o - (x + y + z) * 10., z, x).unwrap(),
            [Length::from_mm(20.); 3],
            cx,
        )
        .unwrap();
        let side = cube.faces.sides[1];
        let [t, b] = [cube.faces.top, cube.faces.bottom];
        for removed in [vec![t], vec![t, b]] {
            let sheet = scx_local::remove_faces(&cube.body, &removed, cx)
                .unwrap()
                .done
                .body;
            let faces = sheet.faces().len();
            let moved =
                direct::replace_faces(&sheet, &[(side, wall(o + x * 12., x, y))], cx).unwrap();
            let shifted =
                direct::move_faces(&sheet, &[side], Motion::Translate(x * 2.), cx).unwrap();
            checked(&moved.body, cx);
            assert!(same(&moved.body, &shifted.body, false));
            for sign in [-1., 1.] {
                let a = sign * 0.1_f64;
                let axis = frame.y();
                for m in [
                    Motion::Rotate {
                        point: o + x * 10.,
                        axis,
                        angle: a,
                    },
                    Motion::TurnThenShift {
                        point: o + x * 10. + z * 10.,
                        axis,
                        angle: a,
                        shift: x * (10. * fmath::tan(a)),
                    },
                ] {
                    let made = direct::move_faces(&sheet, &[side], m, cx).unwrap();
                    checked(&made.body, cx);
                    assert_eq!(made.body.faces().len(), faces);
                    for v in made.body.vertices() {
                        let p = v.point() - o;
                        assert!((p.dot(z).abs() - 10.).abs() < 1e-7);
                        let target = if p.dot(x) < 0. {
                            -10.
                        } else {
                            10. + fmath::tan(a) * p.dot(z)
                        };
                        assert!((p.dot(x) - target).abs() < 1e-7);
                    }
                }
                let supports = cube.faces.sides.map(|id| {
                    let Surface::Plane(p) = sheet.face(id).unwrap().surface() else {
                        unreachable!()
                    };
                    let n = p.frame().z().as_vec();
                    (id, wall(o + n * (10. + sign), n, z))
                });
                let scaled = direct::replace_faces(&sheet, &supports, cx).unwrap();
                checked(&scaled.body, cx);
                for v in scaled.body.vertices() {
                    let p = v.point() - o;
                    for axis in [x, y] {
                        assert!((p.dot(axis).abs() - 10. - sign).abs() < 1e-7);
                    }
                    assert!((p.dot(z).abs() - 10.).abs() < 1e-7);
                }
            }
        }
    }
}
#[test]
fn one_rim_or_the_whole_boundary() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let cube = block([-10.; 3], [20.; 3], cx);
    let g = open(&cube, [0., 0., 1.], [0., 0., 10.], cx);
    let e = edge(&g, [-10., 0., 10.]);
    for sign in [1., -1.] {
        let slope = fmath::tan(0.1_f64 * sign);
        let target = wall(
            Point3::new(-10., 0., 10.),
            Vec3::new(0., -slope, 1.),
            Vec3::X,
        );
        for local in [true, false] {
            let edit = if local {
                scx_local::mate_sheet_edge_local
            } else {
                scx_local::mate_sheet_edge
            };
            let done = edit(&g, e, &target, cx).unwrap();
            checked(&done.body, cx);
            assert_eq!(done.body.faces().len(), 5);
            assert_eq!(done.changes.edges.kept(e), [e]);
            assert!(done.body.edge(e).is_some());
            for p in done.body.vertices().map(scx_brep::Vertex::point) {
                let z = if p.z < 0. {
                    -10.
                } else if local && p.x > 0. {
                    10.
                } else {
                    10. + slope * p.y
                };
                assert!((p.z - z).abs() < 1e-7);
            }
        }
        // The shared vertical line is fixed by its two support planes.
        // Set its length by trimming the free boundary at just one end.
        let rail = edge(&g, [-10., 10., 0.]);
        let target = wall(
            Point3::new(-10., -10., 10.),
            Vec3::new(0., -sign / 20., 1.),
            Vec3::X,
        );
        let edit = scx_local::mate_sheet_edge_local(&g, e, &target, cx).unwrap();
        checked(&edit.body, cx);
        let side = edit.body.edge(rail).unwrap();
        assert!(((side.start().point() - side.end().point()).length() - (20. + sign)).abs() < 1e-7);
        for f in g.faces() {
            assert_eq!(f.surface(), edit.body.face(f.id()).unwrap().surface());
        }
        for v in g.vertices() {
            let p = v.point();
            let q = edit.body.vertex(v.id()).unwrap().point();
            let delta = if p.x < 0. && p.y > 0. && p.z > 0. {
                sign
            } else {
                0.
            };
            assert!((q - p - Vec3::Z * delta).length() < 1e-7);
        }
    }
}
#[test]
fn circular_free_trim() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let base = cylinder([0., 0., -10.], 10., 20., cx);
    let sheet = open(&base, [0., 0., 1.], [0., 0., 10.], cx);
    let single = sheet.single_nonplanar_face().unwrap().id();
    let outside = sheet
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    assert_eq!(single, outside);
    assert_eq!(base.single_nonplanar_face().unwrap().id(), outside);
    for r in [9., 11.] {
        let tool = cylinder([0., 0., -10.], r, 20., cx);
        let target = tool.face(outside).unwrap().surface().clone();
        let d = direct::replace_faces(&sheet, &[(outside, target)], cx).unwrap();
        checked(&d.body, cx);
        assert_eq!(d.body.faces().len(), 2);
        assert_eq!(d.changes.faces.kept(outside), [outside]);
        let mut heights = Vec::new();
        for e in d.body.edges() {
            if let EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = e.shape()
            {
                assert!((c.radius().mm() - r).abs() < 1e-8);
                heights.push(c.frame().origin().z);
                assert_eq!(
                    e.fins().len(),
                    if c.frame().origin().z > 0. { 1 } else { 2 }
                );
            }
        }
        heights.sort_by(f64::total_cmp);
        assert_eq!(heights, [-10., 10.]);
    }
}
fn check_bores(b: &Brep, c: &Brep) {
    for old in b.edges() {
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(a),
            ..
        } = old.shape()
        else {
            continue;
        };
        if (a.radius().mm() - 4.).abs() > 1e-8 {
            continue;
        }
        let mut p = a.frame().origin();
        if (p.x + 30.).abs() < 1e-8 && (p.y + 13.).abs() < 1e-8 {
            p.x += 1.;
        }
        let now = c.edge(edge(c, p.to_array())).unwrap();
        assert_eq!(old.fins().len(), now.fins().len());
        assert!(
            matches!(now.shape(),EdgeShape::Curve{curve:scx_curve::Curve::Circle(k),..} if k.radius()==a.radius())
        );
    }
}
#[test]
fn reverse_and_reedit() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for k in [1, 4] {
        let source = plate(k, cx);
        for (n, p) in [
            ([0., 1., 0.], [0., 30., 0.]),
            ([0., 0., 1.], [0., 0., -10.]),
        ] {
            let sheet = open(&source, n, p, cx);
            let mut draft = sheet.edit();
            draft.reverse_sheet(&doc).unwrap();
            let flipped = draft.finish(&doc).unwrap().0;
            for case in cases(k)
                .into_iter()
                .filter(|c| matches!(c.2, Round | Bevel))
            {
                let (a, _) = run(&source, case, cx).unwrap();
                let (b, _) = run(&flipped, case, cx).unwrap();
                assert!(same(&a, &b, true), "{}", case.0);
                check_again(&b, cx);
            }
            for mut pair in [[source.clone(), sheet], [source.clone(), flipped]] {
                let mut fronts = pair
                    .each_ref()
                    .map(|b| plane(b, [0., -1., 0.], [0., -30., 0.]));
                let mut y = -30.;
                let mut tilt = 0_f64;
                for (step, angle) in [
                    (-1., 0.),
                    (2., 0.),
                    (-1., 0.),
                    (0., 2.),
                    (0., -4.),
                    (0., 2.),
                ] {
                    let a = f64::to_radians(angle);
                    y += step;
                    tilt += a;
                    for (j, b) in pair.iter_mut().enumerate() {
                        let f = fronts[j];
                        let tags = tags(b, f);
                        assert_eq!(tags.len(), usize::from(k == 4));
                        let m = if a != 0. {
                            Motion::TurnThenShift {
                                point: Point3::new(0., -30., 0.),
                                axis: Vec3::X.length_and_unit().unwrap().1,
                                angle: a,
                                shift: Vec3::new(0., 0., 0.),
                            }
                        } else if j == 0 {
                            Motion::Offset(Length::from_mm(-step))
                        } else {
                            Motion::Translate(Vec3::Y * step)
                        };
                        let d = direct::prepare_with_chamfers(b, &[f], &tags, cx)
                            .unwrap()
                            .apply(m, cx)
                            .unwrap();
                        let id = plane(
                            &d.body,
                            [0., -fmath::cos(tilt), -fmath::sin(tilt)],
                            [0., y, 0.],
                        );
                        assert!(d.changes.faces.kept(f).contains(&id));
                        fronts[j] = id;
                        if let Some(&old) = tags.first() {
                            let new = self::tags(&d.body, id);
                            assert_eq!(new.len(), 1);
                            assert!(
                                d.changes.faces.kept(old).contains(&new[0]),
                                "lost bevel {old:?} -> {new:?}"
                            );
                            for u in d.body.face(new[0]).unwrap().uses() {
                                let p = u.edge().start().point();
                                let x = p.x + 50.;
                                let dy = (p.y - y) * fmath::cos(tilt) + p.z * fmath::sin(tilt);
                                assert!((x + dy - 2.).abs() < 1e-6);
                            }
                        } else {
                            assert!(d.body.faces().any(|g|matches!(g.surface(),Surface::Cylinder(c) if (c.radius().mm()-3.).abs()<1e-7)));
                        }
                        checked(&d.body, cx);
                        *b = scx_record::read_text(
                            &scx_record::write_text(&d.body).unwrap(),
                            &doc,
                            scx_record::Limits::default(),
                        )
                        .unwrap();
                    }
                    assert!(same(&pair[0], &pair[1], true));
                }
            }
        }
    }
}

#[test]
fn arc_ends_follow_the_same_chord() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let tube = cylinder([0., 0., -10.], 10., 20., cx);
    let tool = block([0., -20., -20.], [40.; 3], cx);
    let half = scx_boolean::boolean(&tube, &tool, Subtract, cx)
        .unwrap()
        .body;
    let sheet = open(&half, [0., 0., 1.], [0., 0., 10.], cx);
    let flat = plane(&sheet, [1., 0., 0.], [0.; 3]);
    let curved = sheet
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let chord = edge(&sheet, [0., 0., 10.]);
    for sign in [-1., 1.] {
        let cut = wall(
            Point3::new(0., 0., 10. + sign),
            Vec3::new(0., -0.1 * sign, 1.),
            Vec3::X,
        );
        let done = scx_local::mate_sheet_edge_local(&sheet, chord, &cut, cx).unwrap();
        checked(&done.body, cx);
        assert_eq!(
            sheet.face(curved).unwrap().surface(),
            done.body.face(curved).unwrap().surface()
        );
        for v in done.body.edge(chord).unwrap().ends() {
            let p = done.body.vertex(v).unwrap().point();
            assert!((p.z - 10. - sign * (1. + 0.1 * p.y)).abs() < 1e-7);
        }
    }
    for (f, u) in [(flat, Vec3::Z), (curved, Vec3::X), (curved, Vec3::Y)] {
        let p = sheet.face(f).unwrap().bounding_box().unwrap().mid();
        for angle in [-0.1, 0.1] {
            let edit = direct::move_faces(
                &sheet,
                &[f],
                Motion::Rotate {
                    point: p,
                    axis: u.length_and_unit().unwrap().1,
                    angle,
                },
                cx,
            )
            .unwrap();
            checked(&edit.body, cx);
            assert_eq!(edit.body.faces().len(), 3);
            for v in edit.body.vertices() {
                let p = v.point();
                assert!((p.z.abs() - 10.).abs() < 1e-6);
                if f == flat {
                    assert!((p.x * fmath::cos(angle) + p.y * fmath::sin(angle)).abs() < 1e-6);
                    assert!((p.x * p.x + p.y * p.y - 100.).abs() < 1e-6);
                }
            }
        }
    }
}
#[test]
fn both_trim_branches_must_reach_a_rounded_boundary() {
    use scx_local::{MateScope, mate_sheet_edge_with_round};
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let cube = block([-10.; 3], [20.; 3], cx);
    let ask = BlendAsk {
        edges: vec![edge(&cube, [-10., 0., 10.])],
        size: Size::Radius(Length::from_mm(2.)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let round = scx_blend::blend_with(&cube, &[ask], &options, cx)
        .unwrap()
        .done
        .body;
    let sheet = open(&round, [0., 0., 1.], [0., 0., 10.], cx);
    let round = sheet
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let side = plane(&sheet, [1., 0., 0.], [-10., 0., 0.]);
    for id in [round, side] {
        let point = sheet.face(id).unwrap().bounding_box().unwrap().mid();
        for sign in [-1., 1.] {
            for motion in [
                Motion::Translate(Vec3::X * sign),
                Motion::Rotate {
                    point,
                    axis: Vec3::Y.length_and_unit().unwrap().1,
                    angle: 0.1 * sign,
                },
            ] {
                let edit = direct::move_faces(&sheet, &[id], motion, cx).unwrap();
                checked(&edit.body, cx);
                let Surface::Cylinder(c) = edit.body.face(round).unwrap().surface() else {
                    panic!()
                };
                let Surface::Plane(p) = edit.body.face(side).unwrap().surface() else {
                    panic!()
                };
                assert!((c.radius().mm() - 2.).abs() < 1e-8);
                let n = p.frame().z().as_vec();
                assert!(((p.frame().origin() - c.frame().origin()).dot(n).abs() - 2.).abs() < 1e-8);
                assert!(n.dot(c.frame().z().as_vec()).abs() < 1e-8);
                assert_ne!(
                    edit.body.face(id).unwrap().surface(),
                    sheet.face(id).unwrap().surface()
                );
            }
        }
    }
    for y in [-10., 10.] {
        let e = edge(&sheet, [1., y, 10.]);
        let p = mid(sheet.edge(e).unwrap());
        let cut = wall(p, Vec3::new(-0.1, 0., 1.), Vec3::X);
        let result = scx_local::mate_sheet_edge(&sheet, e, &cut, cx).unwrap();
        checked(&result.body, cx);
    }
    // The opposite end lands exactly on the rail, collapsing a side.
    let e = edge(&sheet, [1., 10., 10.]);
    let cut = wall(
        mid(sheet.edge(e).unwrap()),
        Vec3::new(0., -0.1, 1.),
        Vec3::X,
    );
    assert!(matches!(
        scx_local::mate_sheet_edge(&sheet, e, &cut, cx),
        Err(scx_local::LocalError::Refused(
            scx_local::LocalRefusal::Extend(scx_local::ExtendRefusal::Flips(_))
        ))
    ));

    let mut draft = sheet.edit();
    draft.reverse_sheet(&doc).unwrap();
    let flipped = draft.finish(&doc).unwrap().0;
    for input in [&sheet, &flipped] {
        for rail in input.edges().filter(|e| e.fins().len() == 1) {
            for sign in [-1., 1.] {
                let p = mid(rail);
                for (point, n) in [
                    (p + Vec3::Z * sign, Vec3::Z),
                    (p, Vec3::new(0., -0.1 * sign, 1.)),
                    (p, Vec3::new(0.1 * sign, 0., 1.)),
                ] {
                    let Surface::Plane(target) = wall(point, n, Vec3::X) else {
                        panic!()
                    };
                    for scope in [MateScope::Contour, MateScope::Edge] {
                        let edit = mate_sheet_edge_with_round(input, rail.id(), &target, scope, cx)
                            .unwrap();
                        let b = &edit.body;
                        checked(b, cx);
                        assert_eq!(edit.changes.edges.kept(rail.id()), vec![rail.id()]);
                        assert_eq!(edit.changes.faces.kept(round), vec![round]);
                        let Surface::Cylinder(c) = b.face(round).unwrap().surface() else {
                            panic!()
                        };
                        assert!((c.radius().mm() - 2.).abs() < 1e-8);
                        assert!((c.frame().origin().x + 8.).abs() < 1e-8);
                        assert!(c.frame().z().x.abs() < 1e-8);
                        for old in input.edges().filter(|e| e.fins().len() == 1) {
                            let now = b.edge(old.id()).unwrap();
                            assert_eq!(now.fins().len(), 1);
                            if old.id() == rail.id() || scope == MateScope::Contour {
                                for pt in [now.start().point(), mid(now), now.end().point()] {
                                    assert!((pt - point).dot(n).abs() < 1e-7);
                                }
                            } else {
                                for v in old.ends().into_iter().filter(|v| !rail.ends().contains(v))
                                {
                                    assert!(
                                        input
                                            .vertex(v)
                                            .unwrap()
                                            .point()
                                            .distance(b.vertex(v).unwrap().point())
                                            < 1e-7
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
#[test]
fn elliptic_wall_preserves_its_free_end_when_the_floor_moves() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let tube = cylinder([0., 0., -10.], 10., 20., cx);
    let mut draft = open(&tube, [0., 0., 1.], [0., 0., 10.], cx).edit();
    let stretch =
        scx_num::math::Affine::from_axes(Vec3::X * 1.25, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    draft.transform(&stretch, &doc).unwrap();
    let sheet = draft.finish(&doc).unwrap().0;
    let floor = plane(&sheet, [0., 0., 1.], [0., 0., -10.]);
    let free = sheet.edges().find(|e| e.fins().len() == 1).unwrap();
    let support = free.fins().next().unwrap().face;
    let below = wall(Point3::new(0., 0., -12.), Vec3::Z, Vec3::X);
    assert!(scx_local::mate_sheet_edge_local(&sheet, free.id(), &below, cx).is_err());
    let inclined = wall(Point3::new(0., 0., 11.), Vec3::new(0., -0.1, 1.), Vec3::X);
    let trim = scx_local::mate_sheet_edge_local(&sheet, free.id(), &inclined, cx).unwrap();
    checked(&trim.body, cx);
    let EdgeShape::Curve { curve, interval } = trim.body.edge(free.id()).unwrap().shape() else {
        panic!()
    };
    for i in 0..16 {
        let p =
            curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.);
        assert!((p.x * p.x / 156.25 + p.y * p.y / 100. - 1.).abs() < 1e-7);
        assert!((p.z - 11. - 0.1 * p.y).abs() < 1e-7);
    }
    let level = wall(Point3::new(0., 0., 10.), Vec3::Z, Vec3::X);
    let back = scx_local::mate_sheet_edge(&trim.body, free.id(), &level, cx).unwrap();
    checked(&back.body, cx);
    assert!(same(&sheet, &back.body, false));
    let tilted = direct::move_faces(
        &sheet,
        &[support],
        Motion::Rotate {
            point: Point3::ORIGIN,
            axis: Vec3::X.length_and_unit().unwrap().1,
            angle: 0.1,
        },
        cx,
    )
    .unwrap();
    checked(&tilted.body, cx);
    assert_eq!(tilted.changes.faces.kept(support), [support]);
    assert_eq!(plane(&tilted.body, [0., 0., 1.], [0., 0., -10.]), floor);
    assert_ne!(free.shape(), tilted.body.edge(free.id()).unwrap().shape());
    for sign in [-1., 1.] {
        let change =
            direct::move_faces(&sheet, &[floor], Motion::Translate(Vec3::Z * sign), cx).unwrap();
        checked(&change.body, cx);
        let now = change.body.edge(free.id()).unwrap();
        assert_eq!(free.shape(), now.shape());
        assert_eq!(
            plane(&change.body, [0., 0., 1.], [0., 0., -10. + sign]),
            floor
        );
    }
}

#[test]
fn mitred_chamfer_lands_on_wall_without_a_seam() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let cube = block([-50.; 3], [100.; 3], cx);
    let ask = BlendAsk {
        edges: [
            [50., 0., 50.],
            [-50., 0., 50.],
            [0., 50., 50.],
            [0., -50., 50.],
        ]
        .map(|p| edge(&cube, p))
        .to_vec(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(2.))),
        section: Section::Chord,
    };
    let solid = scx_blend::blend_with(&cube, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body;
    let sheet = open(&solid, [0., 0., 1.], [0., 0., -50.], cx);
    let mut draft = sheet.edit();
    draft.reverse_sheet(&doc).unwrap();
    let flipped = draft.finish(&doc).unwrap().0;
    for body in [&solid, &sheet, &flipped] {
        let side = plane(body, [1., 0., 0.], [50., 0., 0.]);
        let hinge = edge(body, [50., 0., 48.]);
        let strip = body
            .edge(hinge)
            .unwrap()
            .fins()
            .find(|f| f.face != side)
            .unwrap()
            .face;
        let rail = edge(body, [48., 0., 50.]);
        let opposite = edge(body, [-48., 0., 50.]);
        let validate = |b: &Brep, cx: &mut Cx<'_>| {
            checked(b, cx);
            assert_eq!(b.faces().len(), body.faces().len() - 1);
            assert!(b.edge(hinge).is_none());
            assert!(b.face(strip).is_none());
            assert!(b.face(side).is_some());
            assert_eq!(
                b.edge(opposite).unwrap().shape(),
                body.edge(opposite).unwrap().shape()
            );
            for v in b.edge(rail).unwrap().ends() {
                let p = b.vertex(v).unwrap().point();
                assert!(
                    (p.x - 50.).abs() < 1e-8
                        && (p.z - 50.).abs() < 1e-8
                        && (p.y.abs() - 48.).abs() < 1e-8
                );
            }
            for e in body.edges().filter(|e| e.fins().len() == 1) {
                let after = b.edge(e.id()).unwrap();
                assert_eq!(after.fins().len(), 1);
                assert_eq!(e.shape(), after.shape());
            }
        };
        let merged = direct::replace_faces(
            body,
            &[(strip, body.face(side).unwrap().surface().clone())],
            cx,
        )
        .unwrap();
        validate(&merged.body, cx);
        assert_eq!(merged.changes.faces.kept(strip), [side]);
        let healed = direct::delete_faces(body, &[strip], cx).unwrap();
        validate(&healed.body, cx);
        let top = plane(&merged.body, [0., 0., 1.], [0., 0., 50.]);
        let raised =
            direct::move_faces(&merged.body, &[top], Motion::Translate(Vec3::Z), cx).unwrap();
        checked(&raised.body, cx);
        for dx in [1.9, 1.999, 2., 2.000_000_000_000_014, 2.001, 2.1] {
            let angle = std::f64::consts::FRAC_PI_4 - fmath::atan2(2. - dx, 2.);
            let (s, c) = (fmath::sin(angle), fmath::cos(angle));
            let motion = Motion::TurnThenShift {
                point: Point3::ORIGIN,
                axis: Vec3::Y.length_and_unit().unwrap().1,
                angle,
                shift: Vec3::new(50. - (50. * c + 48. * s), 0., 48. - (48. * c - 50. * s)),
            };
            let edit = direct::move_faces(body, &[strip], motion, cx).unwrap();
            assert_eq!(edit.changes.edges.kept(rail), [rail]);
            if (dx - 2.).abs() < 1e-10 {
                validate(&edit.body, cx);
                assert_eq!(edit.changes.faces.kept(strip), [side]);
            } else {
                checked(&edit.body, cx);
                assert_eq!(edit.body.faces().len(), body.faces().len());
                assert!((mid(edit.body.edge(rail).unwrap()).x - 48. - dx).abs() < 1e-8);
            }
        }
    }
}

fn mitred_block(cube: &Brep, mask: u32, cx: &mut Cx<'_>) -> Brep {
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let rails = [
        [-10., 0., 10.],
        [0., -10., 10.],
        [10., 0., 10.],
        [0., 10., 10.],
        [-10., 0., -10.],
        [0., -10., -10.],
        [10., 0., -10.],
        [0., 10., -10.],
    ];
    let edges = rails
        .iter()
        .enumerate()
        .filter(|(i, _)| mask & (1 << i) != 0)
        .map(|(_, &p)| edge(cube, p))
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(2.)),
        section: Section::Circle,
    };
    scx_blend::blend_with(cube, &[ask], &options, cx)
        .unwrap()
        .done
        .body
}

#[test]
fn tilted_mitres_keep_their_radius_and_can_return_after_reload() {
    use scx_local::{MateScope, mate_sheet_edge_with_round};
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let cube = block([-10.; 3], [20.; 3], cx);
    for mask in [3_u32, 5, 7, 15, 51, 255] {
        let original = mitred_block(&cube, mask, cx);
        let mut solid = original.clone();
        let top = plane(&solid, [0., 0., 1.], [0., 0., 10.]);
        let mut sheet = open(&solid, [0., 0., 1.], [0., 0., 10.], cx);
        if mask & 4 != 0 {
            let mut draft = sheet.edit();
            draft.reverse_sheet(&doc).unwrap();
            sheet = draft.finish(&doc).unwrap().0;
        }
        if matches!(mask, 3 | 5 | 7 | 51) {
            // With opposing rolls the unrounded rail moves. For two
            // touching rolls or a U select the rolled middle instead.
            let seed = sheet
                .edges()
                .filter(|e| e.fins().len() == 1)
                .min_by(|a, b| mid(*a).y.total_cmp(&mid(*b).y))
                .unwrap();
            let Surface::Plane(raised) = wall(Point3::new(0., 0., 11.), Vec3::Z, Vec3::X) else {
                unreachable!()
            };
            let edited =
                mate_sheet_edge_with_round(&sheet, seed.id(), &raised, MateScope::Edge, cx)
                    .unwrap();
            checked(&edited.body, cx);
            assert_eq!(edited.changes.edges.kept(seed.id()), [seed.id()]);
            for v in sheet
                .edges()
                .filter(|e| e.fins().len() == 1)
                .flat_map(scx_brep::Edge::ends)
            {
                let p = edited.body.vertex(v).unwrap().point();
                if seed.ends().contains(&v) {
                    assert!((p.z - 11.).abs() < 1e-7);
                } else {
                    assert!(p.distance(sheet.vertex(v).unwrap().point()) < 1e-7);
                }
            }
        }
        let pick = sheet.edges().find(|e| e.fins().len() == 1).unwrap().id();
        for (height, slope) in [(11., 0.), (10., 0.08), (10.5, 0.12), (9., -0.08), (10., 0.)] {
            let point = Point3::new(0., 0., height);
            let normal = Vec3::new(slope, -0.75 * slope, 1.);
            let Surface::Plane(target) = wall(point, normal, Vec3::X) else {
                unreachable!()
            };
            let closed =
                direct::replace_faces(&solid, &[(top, Surface::Plane(target))], cx).unwrap();
            let free =
                mate_sheet_edge_with_round(&sheet, pick, &target, MateScope::Contour, cx).unwrap();
            if slope == 0.12 {
                // A tilt of the same sign retains the short transition.
                for e in sheet.edges() {
                    assert_eq!(free.changes.edges.kept(e.id()), [e.id()]);
                }
            }
            assert_eq!(free.changes.edges.kept(pick), vec![pick]);
            assert_eq!(closed.changes.faces.kept(top), vec![top]);
            assert!(same(&closed.body, &free.body, true));
            for b in [&closed.body, &free.body] {
                checked(b, cx);
                let mut count = 0;
                for face in b.faces() {
                    if let Surface::Cylinder(c) = face.surface() {
                        assert!((c.radius().mm() - 2.).abs() < 1e-8);
                        count += 1;
                    }
                }
                assert_eq!(count, mask.count_ones());
            }
            for e in free.body.edges().filter(|e| e.fins().len() == 1) {
                for pt in [e.start().point(), mid(e), e.end().point()] {
                    assert!((pt - point).dot(normal).abs() < 1e-7);
                }
            }
            let copy = |body: &Brep| {
                scx_record::read_text(
                    &scx_record::write_text(body).unwrap(),
                    &doc,
                    scx_record::Limits::default(),
                )
                .unwrap()
            };
            solid = copy(&closed.body);
            sheet = copy(&free.body);
        }
        assert!(same(&original, &sheet, true));
    }
}

#[test]
fn tilted_elliptic_caps_keep_both_seam_lifts() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let tube = cylinder([0., 0., -10.], 10., 20., cx);
    let stretch =
        scx_num::math::Affine::from_axes(Vec3::X * 1.25, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    let make = |body: &Brep| {
        let mut d = body.edit();
        d.transform(&stretch, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    let solid = make(&tube);
    let sheet = make(&open(&tube, [0., 0., 1.], [0., 0., 10.], cx));
    let end = |body: &Brep, z| plane(body, [0., 0., 1.], [0., 0., z]);
    let tilt = |b: &Brep, cx: &mut Cx<'_>| {
        let bottom = end(b, -10.);
        let done = direct::move_faces(
            b,
            &[bottom],
            Motion::Rotate {
                point: Point3::new(0., 0., -10.),
                axis: Vec3::X.length_and_unit().unwrap().1,
                angle: 0.1,
            },
            cx,
        )
        .unwrap();
        assert_eq!(done.changes.faces.kept(bottom), [bottom]);
        checked(&done.body, cx);
        done.body
    };
    let inclined = tilt(&solid, cx);
    assert!(same(&inclined, &tilt(&sheet, cx), true));
    let saved = scx_record::read_text(
        &scx_record::write_text(&inclined).unwrap(),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let mut with = Vec::new();
    for (z, slope) in [(-10., -0.15), (10., 0.08)] {
        let cap = end(&solid, z);
        let Surface::Plane(p) = solid.face(cap).unwrap().surface() else {
            panic!()
        };
        let normal = Vec3::new(0., -slope, 1.) * p.frame().z().as_vec().z;
        with.push((cap, wall(Point3::new(0., 0., z), normal, Vec3::X)));
    }
    let out = direct::replace_faces(&saved, &with, cx).unwrap();
    checked(&out.body, cx);
    assert_eq!(out.body.edges().len(), solid.edges().len());
    for (z, slope) in [(-10., -0.15), (10., 0.08)] {
        let cap = end(&solid, z);
        let e = solid.face(cap).unwrap().uses().next().unwrap().edge().id();
        assert_eq!(out.changes.edges.kept(e), [e]);
        let EdgeShape::Curve { curve, interval } = out.body.edge(e).unwrap().shape() else {
            panic!()
        };
        for i in 0..=32 {
            let p = curve
                .point(interval.min() + (interval.max() - interval.min()) * f64::from(i) / 32.);
            assert!((p.x * p.x / 156.25 + p.y * p.y / 100. - 1.).abs() < 1e-7);
            assert!((p.z - z - slope * p.y).abs() < 1e-7);
        }
    }
}

fn check_returns(body: &Brep) {
    use scx_nurbs::Approach::{Above, Below};
    for f in body.faces() {
        let r = match f.surface() {
            Surface::Cylinder(c) => c.radius(),
            Surface::Torus(t) => t.minor(),
            Surface::Plane(_) => continue,
            _ => panic!("unexpected support"),
        };
        assert!((r.mm() - 2.).abs() < 1e-8);
    }
    for e in body.edges().filter(|e| {
        e.uses()
            .any(|u| matches!(u.face().surface(), Surface::Torus(_)))
    }) {
        if e.fins().len() == 1 {
            for v in [e.start(), e.end()] {
                let tangents: Vec<_> = v
                    .edges()
                    .filter(|l| l.fins().len() == 1)
                    .map(|l| {
                        let EdgeShape::Curve { curve, interval } = l.shape() else {
                            panic!()
                        };
                        if l.start().id() == v.id() {
                            curve.tangent_dir(interval.min(), Above).unwrap().as_vec()
                        } else {
                            -curve.tangent_dir(interval.max(), Below).unwrap().as_vec()
                        }
                    })
                    .collect();
                assert_eq!(tangents.len(), 2);
                assert!((tangents[0] + tangents[1]).length() < 1e-7);
            }
        } else {
            for t in [0.2, 0.5, 0.8] {
                let normals: Vec<_> = e
                    .uses()
                    .map(|u| {
                        let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                            panic!()
                        };
                        let uv = curve.point(interval.min() * (1. - t) + interval.max() * t);
                        u.face().surface().normal(uv, [Above; 2]).unwrap().as_vec()
                    })
                    .collect();
                assert_eq!(normals.len(), 2);
                assert!(
                    (normals[0] - normals[1]).length() < 1e-7,
                    "joint {:?}",
                    e.id()
                );
            }
        }
    }
}

#[test]
fn pinned_rounds_preserve_other_vertices_and_retract_after_reload() {
    use scx_local::{MateScope, mate_sheet_edge_with_round};
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let cube = block([-10.; 3], [20.; 3], cx);
    for mask in [1, 3, 5, 7, 15, 51, 85, 119, 255] {
        let solid = mitred_block(&cube, mask, cx);
        let mut sheet = open(&solid, [0., 0., 1.], [0., 0., 10.], cx);
        if mask & 4 != 0 {
            let mut draft = sheet.edit();
            draft.reverse_sheet(&doc).unwrap();
            sheet = draft.finish(&doc).unwrap().0;
        }
        for pick in sheet.edges().filter(|e| e.fins().len() == 1) {
            let mut body = sheet.clone();
            for (height, slope) in [(11., 0.), (9., 0.), (10., 0.08), (10., -0.08), (10., 0.)] {
                let p = Point3::new(0., 0., height);
                let n = Vec3::new(slope, -0.75 * slope, 1.);
                let Surface::Plane(target) = wall(p, n, Vec3::X) else {
                    unreachable!()
                };
                let edit =
                    mate_sheet_edge_with_round(&body, pick.id(), &target, MateScope::Edge, cx)
                        .unwrap();
                assert_eq!(edit.changes.edges.kept(pick.id()), [pick.id()]);
                let text = scx_record::write_text(&edit.body).unwrap();
                body = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
                assert!(
                    scx_check::check(&body, cx, scx_check::Scope::Full)
                        .unwrap()
                        .is_clean()
                );
                assert!(body.faces().len() <= sheet.faces().len() + 6);
                check_returns(&body);
                let rail = body.edge(pick.id()).unwrap();
                assert_eq!(rail.fins().len(), 1);
                for q in [rail.start().point(), mid(rail), rail.end().point()] {
                    assert!((q - p).dot(n).abs() < 1e-7);
                }
                for v in sheet
                    .edges()
                    .filter(|e| e.fins().len() == 1)
                    .flat_map(scx_brep::Edge::ends)
                    .filter(|v| !pick.ends().contains(v))
                {
                    assert!(
                        body.vertex(v)
                            .unwrap()
                            .point()
                            .distance(sheet.vertex(v).unwrap().point())
                            < 1e-7
                    );
                }
            }
            assert!(same(&sheet, &body, false));
        }
    }
}

#[test]
fn edit_a_pinned_return_from_the_opposite_end() {
    use scx_local::{MateScope, mate_sheet_edge_with_round};

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let solid = mitred_block(&block([-10.; 3], [20.; 3], cx), 15, cx);
    let sheet = open(&solid, [0., 0., 1.], [0., 0., 10.], cx);
    for reverse in [false, true] {
        let mut start = sheet.clone();
        if reverse {
            let mut d = start.edit();
            d.reverse_sheet(&doc).unwrap();
            start = d.finish(&doc).unwrap().0;
        }
        let left = edge(&start, [-8., 0., 10.]);
        let right = edge(&start, [8., 0., 10.]);
        let mut body = start.clone();
        for (id, z, far) in [
            (left, 11., 10.),
            (right, 10.2, 11.),
            (right, 9.8, 11.),
            (left, 10., 9.8),
            (right, 10., 10.),
        ] {
            let target = scx_surface::Plane::new(
                Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap(),
            );
            let edit = mate_sheet_edge_with_round(&body, id, &target, MateScope::Edge, cx).unwrap();
            for e in [left, right] {
                assert_eq!(edit.changes.edges.kept(e), [e]);
            }
            let text = scx_record::write_text(&edit.body).unwrap();
            body = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
            assert!(
                scx_check::check(&body, cx, scx_check::Scope::Full)
                    .unwrap()
                    .is_clean()
            );
            check_returns(&body);
            for (e, x) in [(left, -8.), (right, 8.)] {
                let edge = body.edge(e).unwrap();
                assert_eq!(edge.fins().len(), 1);
                let height = if e == id { z } else { far };
                for v in [edge.start(), edge.end()] {
                    let p = v.point();
                    assert!(
                        (p.x - x).abs() < 1e-7
                            && (p.y.abs() - 8.).abs() < 1e-7
                            && (p.z - height).abs() < 1e-7
                    );
                }
            }
        }
        assert!(same(&start, &body, false));
    }
}
