// Written for solidcorex. Apache-2.0.
//! The offset's result relations (research 74 MR1, docs/02-testing.md §5): where the Steiner
//! closed forms of `offset_round.rs` and `offset_executive.rs` say what one body is, these
//! say how bodies relate, on bodies no closed form reaches.
//!
//! - **First order.** Every boundary point moves `d` along its normal, so the volume grows
//!   by `∫₀^d A(t) dt`, between `d A(0)` and `d A(d)`; this holds for the extended join
//!   (faces at unit normal speed, edges and corners following) and the rounded one alike.
//! - **Composition.** A rounded offset by `a` then `b` is the rounded offset by `a + b`
//!   (Minkowski sums with balls add), faces included.
//! - **Equivariance.** An offset, shell or thickening of a moved, mirrored or scaled body is
//!   the moved result (distances scaled with the body). A mirror swaps every face's sides,
//!   so an outward normal read from the surface rather than the side shows here.
//! - **Order.** The asks' order gives one body.
//! - **Round trip.** The record's save and load gives the body back.
//!
//! The wide sweeps (`wide_*`, ignored; CI's slow tier) add distances and the far map.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_faces, shell, thicken};
use scx_planar::{Region, Segment};
use scx_testkit::relations::{self as rel, Known, Map, Outcome, Sweep};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    scx_make::block(
        &plain(),
        [mm(30.0), mm(20.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn cylinder() -> Brep {
    scx_make::cylinder(&plain(), mm(5.0), mm(8.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn sphere() -> Brep {
    scx_make::sphere(&plain(), mm(4.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn prism(segs: Vec<Segment>, h: f64) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The L of 20 x 20 with a 10 x 10 notch, 10 high: one reflex edge.
fn ell() -> Brep {
    prism(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        10.0,
    )
}

/// A slot: two lines and two half circles, 6 high.
fn slot() -> Brep {
    let p = Point2::new;
    prism(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10.0, 3.0), p(10.0, 0.0), p(10.0, 6.0), Sense::Forward),
            Segment::line(p(10.0, 6.0), p(0.0, 6.0)),
            Segment::arc(p(0.0, 3.0), p(0.0, 6.0), p(0.0, 0.0), Sense::Forward),
        ],
        6.0,
    )
}

#[test]
fn a_split_tool_leaves_an_editable_end_after_stretch_and_dissolve() {
    use scx_boolean::{BooleanOp, boolean_all};
    use scx_brep::Dissolve;
    use scx_num::math::Affine;

    // Each quarter has its own angular origin, including the two
    // freshly cut rims. Neither chart alone spans the whole end.
    let p = Point2::new;
    let tool = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10., 3.), p(10., 0.), p(13., 3.), Sense::Forward),
            Segment::arc(p(10., 3.), p(13., 3.), p(10., 6.), Sense::Forward),
            Segment::line(p(10.0, 6.0), p(0.0, 6.0)),
            Segment::arc(p(0.0, 3.0), p(0.0, 6.0), p(0.0, 0.0), Sense::Forward),
        ],
        6.0,
    );
    let stock = with_cx(|cx| {
        scx_make::block(
            &Frame::new(Point3::new(-8., -6., 1.), Vec3::Z, Vec3::X).unwrap(),
            [30., 20., 4.].map(mm),
            cx,
        )
    })
    .unwrap()
    .body;
    let cut = with_cx(|cx| boolean_all(&stock, &[&tool], BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    for x in [2., -2.] {
        let map = Affine::from_axes(Vec3::X * x, Vec3::Y * 3., Vec3::Z, Point3::ORIGIN);
        let mut draft = cut.edit();
        draft.transform(&map, &doc()).unwrap();
        let base = draft.finish_checking_all(&doc()).unwrap().0;
        let ends: Vec<_> = base
            .faces()
            .filter(|f| {
                f.outward_flat().is_none() && f.uses().all(|u| u.start().point().x / x > 5.)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(ends.len(), 2);
        let (body, changes) = base
            .dissolve(&Dissolve::default(), &doc())
            .unwrap()
            .result
            .unwrap();
        assert_eq!(body.faces().len() + 1, base.faces().len());
        let target = changes.faces.kept(ends[0]);
        assert_eq!(target.len(), 1);
        assert_eq!(target, changes.faces.kept(ends[1]));
        for size in [-0.1, 0.1] {
            let motion = scx_local::Motion::Offset(mm(size));
            let out =
                with_cx(|cx| scx_offset::direct::move_faces(&body, &target, motion, cx)).unwrap();
            assert!(
                with_cx(|cx| scx_check::check(&out.body, cx, scx_check::Scope::Full))
                    .unwrap()
                    .is_clean()
            );
            assert!(
                out.body
                    .dissolve(&Dissolve::default(), &doc())
                    .unwrap()
                    .result
                    .is_none()
            );
        }
    }
}

#[test]
fn tangent_walls_offset_together_after_stretch_and_reload() {
    use scx_local::Motion;
    use scx_num::math::Affine;
    use scx_offset::direct;

    let mut draft = slot().edit();
    let map = Affine::from_axes(Vec3::X * 2., Vec3::Y * 3., Vec3::Z, Point3::ORIGIN);
    draft.transform(&map, &doc()).unwrap();
    let b = draft.finish_checking_all(&doc()).unwrap().0;
    let mut walls: Vec<_> = b
        .faces()
        .filter(|f| f.outward_flat().is_none_or(|(_, n)| n.z.abs() < 0.5))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 4);
    let extent = |b: &Brep| {
        b.vertices()
            .map(scx_brep::Vertex::point)
            .max_by(|a, b| a.y.total_cmp(&b.y))
            .unwrap()
            .y
    };
    let old = extent(&b);
    let offset = |d| Motion::Offset(mm(d));
    let out = with_cx(|cx| direct::move_faces(&b, &walls, offset(0.1), cx)).unwrap();
    assert_eq!(out.body.faces().len(), b.faces().len());
    assert!(walls.iter().all(|&id| out.changes.faces.kept(id) == [id]));
    let delta = extent(&out.body) - old;
    let tol = doc().resolution().zone().mm();
    assert!((delta - 0.1).abs() < tol, "{delta:?}");
    let saved = scx_record::write_text(&out.body).unwrap();
    let read = scx_record::read_text(&saved, &doc(), scx_record::Limits::default()).unwrap();
    walls.reverse();
    let prep = with_cx(|cx| direct::prepare(&read, &walls, cx)).unwrap();
    let back = with_cx(|cx| prep.apply(offset(-0.1), cx)).unwrap();
    assert_eq!(back.body.faces().len(), b.faces().len());
    assert!((extent(&back.body) - old).abs() < tol);
}

#[test]
fn one_end_of_a_smooth_prism_steps_only_when_it_parts() {
    use scx_local::Motion;
    use scx_num::math::Affine;
    use scx_offset::direct;

    for scale in [None, Some((2., 3.)), Some((-2., 3.)), Some((2., 2.))] {
        let mut b = slot();
        if let Some((x, y)) = scale {
            let map = Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z, Point3::ORIGIN);
            let mut draft = b.edit();
            draft.transform(&map, &doc()).unwrap();
            b = draft.finish_checking_all(&doc()).unwrap().0;
        }
        let end = b.faces().find(|f| f.outward_flat().is_none()).unwrap().id();
        for d in [-0.1, 0.1] {
            let out = with_cx(|cx| direct::move_faces(&b, &[end], Motion::Offset(mm(d)), cx))
                .unwrap_or_else(|e| panic!("{scale:?} {d} {e:?}"));
            assert_eq!(out.changes.faces.kept(end), [end]);
            let c = out.body;
            // A second drag sees the new sections, not the original
            // tangent edges. No second pair of steps should be made.
            if scale.is_some() {
                let saved = scx_record::write_text(&c).unwrap();
                let again =
                    scx_record::read_text(&saved, &doc(), scx_record::Limits::default()).unwrap();
                let prep = with_cx(|cx| direct::prepare(&again, &[end], cx)).unwrap();
                let more = with_cx(|cx| prep.apply(Motion::Offset(mm(d)), cx)).unwrap();
                assert_eq!(more.body.faces().len(), c.faces().len());
                assert!(
                    with_cx(|cx| scx_check::check(&more.body, cx, scx_check::Scope::Full))
                        .unwrap()
                        .is_clean()
                );
            }
            if d < 0. {
                // Both sides of each riser disappear in a single move.
                // The two remaining rails must become the same edge.
                let saved = scx_record::write_text(&c).unwrap();
                let again =
                    scx_record::read_text(&saved, &doc(), scx_record::Limits::default()).unwrap();
                let back =
                    with_cx(|cx| direct::move_faces(&again, &[end], Motion::Offset(mm(-d)), cx))
                        .unwrap_or_else(|e| panic!("landing {scale:?} {d} {e:?}"));
                assert_eq!(back.body.faces().len(), b.faces().len());
                assert_eq!(back.body.edges().len(), b.edges().len());
                assert_eq!(back.body.vertices().len(), b.vertices().len());
                assert_eq!(back.changes.faces.kept(end), [end]);
                assert_eq!(back.changes.faces.removed.len(), 2);
                assert_eq!(back.changes.edges.merged.len(), 2);
                assert!(
                    with_cx(|cx| scx_check::check(&back.body, cx, scx_check::Scope::Full))
                        .unwrap()
                        .is_clean()
                );
            }
            let steps = if d < 0. { 2 } else { 0 };
            assert_eq!(c.faces().len(), b.faces().len() + steps);
            assert_eq!(c.vertices().len(), b.vertices().len() + 2 * steps);
            assert_eq!(c.edges().len(), b.edges().len() + 3 * steps);
            assert!(
                with_cx(|cx| scx_check::check(&c, cx, scx_check::Scope::Full))
                    .unwrap()
                    .is_clean()
            );
            assert!(
                with_cx(|cx| scx_check::contract(&c, cx, scx_check::Contacts::Manifold)).is_ok()
            );
        }
    }
}

fn plate() -> Brep {
    let region = Region::new(
        polygon(&[[0.0, 0.0], [12.0, 0.0], [12.0, 8.0], [0.0, 8.0]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    scx_make::sheet(&[region], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Every face of `b` offset by `d` with `join`.
fn grown(b: &Brep, d: f64, join: Join) -> Result<Brep, String> {
    let asks: Vec<(FaceId, Length)> = faces(b).into_iter().map(|f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, join, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The face of `b` whose box's middle is nearest `q` (ids survive a transform, so a case
/// picks its faces once on the base body).
fn face_at(b: &Brep, q: Point3) -> FaceId {
    b.faces()
        .filter_map(|f| f.bounding_box().map(|e| (f.id(), (e.mid() - q).length())))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
        .0
}

/// An operation of the equivariance sweep, distances carried by the map.
type Op = Box<dyn Fn(&Brep, &Map) -> Result<Brep, String>>;

struct Case {
    label: &'static str,
    body: Brep,
    op: Op,
}

fn cases(d: f64) -> Vec<Case> {
    let b = block();
    let top = face_at(&b, Point3::new(15.0, 10.0, 10.0));
    let side = face_at(&b, Point3::new(30.0, 10.0, 5.0));
    let asked = [(top, d), (side, -0.5 * d)];
    let e = ell();
    let e_top = face_at(&e, Point3::new(10.0, 10.0, 10.0));
    vec![
        Case {
            label: "block round",
            body: block(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "block extend",
            body: block(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "block two faces",
            body: b,
            op: Box::new(move |b, m| {
                let asks: Vec<_> = asked.iter().map(|&(f, x)| (f, mm(m.length(x)))).collect();
                with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
        Case {
            label: "ell round",
            body: ell(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "slot extend",
            body: slot(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "cylinder round",
            body: cylinder(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "sphere",
            body: sphere(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "ell shell",
            body: e,
            op: Box::new(move |b, m| {
                with_cx(|cx| shell(b, &[e_top], mm(m.length(0.25 * d)), Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
        Case {
            label: "plate thicken",
            body: plate(),
            op: Box::new(move |b, m| {
                // the side is named by a point, which the map carries: above the plate for
                // a positive distance, below it for a negative one
                let above = Point3::new(6.0, 4.0, d.signum() * 5.0);
                let how = Thicken::Toward {
                    point: m.point(above),
                    thickness: mm(m.length(d.abs())),
                };
                with_cx(|cx| thicken(b, how, Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
    ]
}

/// Known failures of the relations, each with its cause and the row proposed to fix it
/// (research 74 MR1). None now: `ell 1 + 2` holds since research 74 §87 proves a crease's
/// convexity along all of it.
const KNOWN: &[Known] = &[];

fn equivariance(cases: &[Case], maps: &[Map], sweep: &mut Sweep, tag: &str) {
    for c in cases {
        for m in maps {
            let label = format!("{}{tag} {}", c.label, m.name);
            sweep.case(KNOWN, &label, || rel::equivariant(&c.body, m, &c.op));
        }
    }
}

#[test]
fn an_offset_of_a_moved_body_is_the_moved_offset() {
    let mut sweep = Sweep::default();
    equivariance(&cases(1.5), &rel::maps(), &mut sweep, "");
    let report = sweep.report("offset equivariance");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn an_offset_grows_the_volume_by_its_area_to_first_order() {
    let mut sweep = Sweep::default();
    let bodies = [
        ("block", block()),
        ("ell", ell()),
        ("slot", slot()),
        ("cylinder", cylinder()),
        ("sphere", sphere()),
    ];
    for (name, b) in &bodies {
        for join in [Join::Round, Join::Extend] {
            for d in [0.01, 0.5, -0.01, -0.5] {
                let label = format!("{name} {join:?} {d}");
                sweep.case(KNOWN, &label, || {
                    rel::offset_first_order(b, d, |x, d| grown(x, d, join))
                });
            }
        }
    }
    let report = sweep.report("offset first order");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn two_rounded_offsets_are_one_of_their_sum() {
    let mut sweep = Sweep::default();
    for (name, b) in [("block", block()), ("ell", ell()), ("cylinder", cylinder())] {
        let label = format!("{name} 1 + 2");
        sweep.case(KNOWN, &label, || {
            let twice = grown(&b, 1.0, Join::Round).and_then(|x| grown(&x, 2.0, Join::Round));
            rel::all_same(&[
                ("once by 3", grown(&b, 3.0, Join::Round)),
                ("by 1 then 2", twice),
            ])
        });
    }
    let report = sweep.report("offset composition");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}

#[test]
fn the_order_of_the_asks_gives_one_body() {
    let b = block();
    let fs = faces(&b);
    let run = |order: &[FaceId]| {
        let asks: Vec<_> = order.iter().map(|&f| (f, mm(1.0))).collect();
        with_cx(|cx| offset_faces(&b, &asks, Join::Round, cx))
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    };
    let rev: Vec<FaceId> = fs.iter().rev().copied().collect();
    let out = rel::all_same(&[("in order", run(&fs)), ("reversed", run(&rev))]);
    assert_eq!(out, Outcome::Holds, "{out}");
}

#[test]
fn an_offset_body_saves_and_loads_unchanged() {
    for c in cases(1.5) {
        let Ok(b) = (c.op)(&c.body, &Map::IDENTITY) else {
            continue;
        };
        let out = rel::round_trip(&b, |x| {
            let bytes = scx_record::encode(x).map_err(|e| format!("{e:?}"))?;
            scx_record::decode(&bytes, &doc(), scx_record::Limits::default())
                .map_err(|e| format!("{e:?}"))
        });
        assert_eq!(out, Outcome::Holds, "{}: {out}", c.label);
    }
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_offsets_of_moved_bodies() {
    let mut sweep = Sweep::default();
    for d in [0.1, 1.5, 4.0, -0.5, -1.5] {
        equivariance(&cases(d), &rel::wide_maps(), &mut sweep, &format!(" d{d}"));
    }
    let report = sweep.report("offset equivariance, wide");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
