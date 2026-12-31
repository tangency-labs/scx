// Written for solidcorex. Apache-2.0.
//! A slot's or a step's whole mouth chamfered as wide as it is deep, or wider (row PF12247): what the
//! route by the sunk slot and the part under its floor keeps of the part and of the budget. The post's
//! own mouth and its sizes are in `slot_mouth_chamfer.rs`.
//!
//! Every volume is worked out from the part's sections: at each height the chamfers over the walls
//! have moved the walls back, each upright's has taken the triangle of its two feet, and under the
//! floor only what the floor's own chamfers take as well is gone ([`Cut::want`]).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::sync::atomic::{AtomicUsize, Ordering};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, Event, NoTrace, NotHonoured, PlainCx, Proofs, Scratch, Settings, Trace, WarningKind,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// The block: 40 x 40 about the z axis, 20 high.
const OUT: f64 = 20.0;
const TOP: f64 = 20.0;

type P2 = [f64; 2];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Who makes the solids: the two makers number the same block's edges in another order.
#[derive(Debug, Clone, Copy)]
enum Maker {
    Kit,
    Make,
}

const MAKERS: [Maker; 2] = [Maker::Kit, Maker::Make];

fn block(at: [f64; 3], size: [f64; 3], by: Maker) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    match by {
        Maker::Kit => made::block(&frame, size.map(mm), &doc).unwrap().body,
        Maker::Make => {
            let mut plain = PlainCx::new();
            scx_make::block(&frame, size.map(mm), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
    }
}

fn post(at: P2, r: f64, z: P2, by: Maker) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], z[0]), Vec3::Z, Vec3::Y).unwrap();
    let doc = Document::default();
    match by {
        Maker::Kit => made::cylinder(&frame, mm(r), mm(z[1]), &doc).unwrap().body,
        Maker::Make => {
            let mut plain = PlainCx::new();
            scx_make::cylinder(&frame, mm(r), mm(z[1]), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
    }
}

/// The prism on the convex outline `p` from `z[0]` to `z[1]`.
fn prism(p: &[P2], z: P2) -> Brep {
    let at = |p: &P2| Point2::new(p[0], p[1]);
    let sides = p.iter().zip(p.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(at(a), at(b))).collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let mut plain = PlainCx::new();
    let span = Span::new(mm(z[0]), mm(z[1]));
    scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, how, cx).unwrap().body)
}

fn less(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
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

fn full_clean(b: &Brep, proofs: Proofs, tag: &str) {
    let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
        "{tag} {proofs:?}: {found:?}"
    );
}

/// The middles of edges, where they are asked.
fn picked(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => on(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn ask(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn chamfered(body: &Brep, a: &BlendAsk, proofs: Proofs) -> Result<Blended, InsertError> {
    with(proofs, |cx| blend(body, core::slice::from_ref(a), cx))
}

/// The slot 6 wide out of the block's side at x = 20 from x = 0, its floor at 14.
fn slotted(by: Maker) -> Brep {
    less(
        &block([-OUT, -OUT, 0.0], [40.0, 40.0, TOP], by),
        &block([0.0, -3.0, 14.0], [40.0, 6.0, 20.0], by),
    )
}

/// The six edges of that slot on the block's side and top.
fn slot_mouth(body: &Brep) -> Vec<EdgeId> {
    picked(body, |p| {
        let wall = near(p.x, 0.0) || near(p.y.abs(), 3.0) || near(p.z, 14.0);
        let inside = p.x > -1e-6 && p.y.abs() < 3.0 + 1e-6 && p.z > 14.0 - 1e-6;
        wall && inside && (near(p.x, OUT) || near(p.z, TOP))
    })
}

/// The slot's volume chamfered 7, by hand.
const SLOT_7: f64 = 29500.0 + 1.0 / 6.0;

/// Where a vertex, an edge or a face of a small part of a body is: the points of its vertices.
fn at_v(b: &Brep, v: VertexId) -> [i64; 3] {
    let p = b.vertex(v).unwrap().point();
    [p.x, p.y, p.z].map(|x| {
        #[allow(clippy::cast_possible_truncation)]
        let grid = (x * 1e4).round() as i64;
        grid
    })
}

fn at_e(b: &Brep, e: EdgeId) -> Vec<[i64; 3]> {
    let mut at = b.edge(e).unwrap().ends().map(|v| at_v(b, v)).to_vec();
    at.sort_unstable();
    at
}

fn at_f(b: &Brep, f: FaceId) -> Vec<[i64; 3]> {
    let mut at: Vec<_> = (b.face(f).unwrap().uses())
        .map(|u| at_v(b, u.start().id()))
        .collect();
    at.sort_unstable();
    at
}

/// A closed hole in the block, wherever it is, stays itself: under the slot, where the sunk slot takes
/// it off and the part under the floor brings it back, beside it, across the sunk walls and flush with
/// one. Each of its faces, edges and vertices is followed to the one at its place, and so is all else
/// of the part that is still there.
#[test]
fn a_hole_the_mouth_does_not_reach_is_followed_wherever_it_is() {
    for proofs in PROOFS {
        for by in MAKERS {
            for at in [
                [5.0, -1.0, 1.0],
                [12.0, -1.0, 1.0],
                [5.0, -1.0, 9.0],
                [5.0, 5.0, 9.0],
                [5.0, 2.0, 1.0],
                [5.0, -3.0, 1.0],
                [-1.0, -1.0, 3.0],
            ] {
                let tag = format!("hole at {at:?} by {by:?} {proofs:?}");
                let hole = block(at, [2.0; 3], by);
                let body = less(&slotted(by), &hole);
                let a = ask(slot_mouth(&body), 7.0);
                assert_eq!(a.edges.len(), 6, "{tag}");
                let done = chamfered(&body, &a, proofs).unwrap_or_else(|e| panic!("{tag}: {e}"));
                let (out, c) = (&done.done.body, &done.done.changes);
                let v = vol(out);
                assert!((v - SLOT_7 + 8.0).abs() <= 1e-6, "{tag}: {v}");
                full_clean(out, proofs, &tag);
                // what stands where it stood is itself
                let mut same = [0; 3];
                for f in body.faces().map(scx_brep::Face::id) {
                    let on = at_f(&body, f);
                    if let Some(now) = out.faces().find(|o| at_f(out, o.id()) == on) {
                        assert_eq!(c.faces.kept(f), [now.id()], "{tag}: {f:?}");
                        same[0] += 1;
                    }
                }
                for e in body.edges().map(scx_brep::Edge::id) {
                    let on = at_e(&body, e);
                    if let Some(now) = out.edges().find(|o| at_e(out, o.id()) == on) {
                        assert_eq!(c.edges.kept(e), [now.id()], "{tag}: {e:?}");
                        same[1] += 1;
                    }
                }
                for x in body.vertices().map(scx_brep::Vertex::id) {
                    let on = at_v(&body, x);
                    if let Some(now) = out.vertices().find(|o| at_v(out, o.id()) == on) {
                        assert_eq!(c.vertices.kept(x), [now.id()], "{tag}: {x:?}");
                        same[2] += 1;
                    }
                }
                // the hole's six faces and the block's four that the mouth does not touch, the edges
                // and vertices of both
                assert!(
                    same[0] >= 10 && same[1] >= 23 && same[2] >= 16,
                    "{tag}: {same:?}"
                );
                // no face comes from nothing: a chamfer from its picks, any other from the part's
                for f in out.faces().map(scx_brep::Face::id) {
                    let from = c.faces.origins(f).map(|o| o.as_slice().to_vec());
                    let ok = from.as_ref().is_none_or(|o| {
                        o.iter().all(|o| {
                            matches!(o, Origin::Face(x) if body.face(*x).is_some())
                                || matches!(o, Origin::Edge(e) if a.edges.contains(e))
                        })
                    });
                    assert!(ok, "{tag}: {f:?} from {from:?}");
                }
            }
        }
    }
}

/// The phases a blend began, and a stop set as the one at a place begins.
struct Phases<'a> {
    began: AtomicUsize,
    stop: Option<(usize, &'a Stop)>,
}

impl Trace for Phases<'_> {
    fn event(&self, event: Event) {
        if let Event::Phase(name) = event
            && name.starts_with("mouth.")
        {
            let at = self.began.fetch_add(1, Ordering::Relaxed);
            if let Some((_, stop)) = self.stop.filter(|(when, _)| *when == at) {
                stop.set();
            }
        }
    }
}

/// The blend on `grant` units, stopped as the phase `halt` begins: the answer, the phases begun and the
/// work charged.
fn granted(
    b: &Brep,
    a: &BlendAsk,
    grant: u64,
    halt: Option<usize>,
) -> (Result<Blended, InsertError>, usize, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(grant);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let phases = Phases {
        began: AtomicUsize::new(0),
        stop: halt.map(|at| (at, &stop)),
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &phases);
    let got = blend(b, core::slice::from_ref(a), &mut cx);
    (got, phases.began.into_inner(), scratch.charged())
}

/// One allowance for the reading and every step: the report leaves out no more than any chamfer's, no mouth is built
/// on more than its grant, a grant that ends in any step is answered as spent and not overspent, and a
/// stop in any step ends the blend.
#[test]
fn a_mouth_is_built_on_one_allowance_and_stopped_in_any_step() {
    // of the route itself; with something near the mouth the same on the plain part, and the two of the comparison
    const ROUTE: usize = 5;
    let plain = slotted(Maker::Make);
    let hollow = less(&plain, &block([5.0, -1.0, 1.0], [2.0; 3], Maker::Make));
    for (case, b, steps) in [("plain", &plain, ROUTE), ("hollow", &hollow, 2 * ROUTE + 2)] {
        let a = ask(slot_mouth(b), 7.0);
        // the readings before any route that a blend's report leaves out, as for a chamfer the slot is
        // deep enough for
        let (plain, began, spent) = granted(b, &ask(slot_mouth(b), 1.0), u64::MAX, None);
        let unsaid = spent - plain.unwrap().done.report.work;
        assert!(began == 0 && unsaid < 10, "{case}: {began}, {unsaid}");
        let (made, began, all) = granted(b, &a, u64::MAX, None);
        let made = made.unwrap();
        assert_eq!(began, steps, "{case}");
        assert_eq!(made.done.report.work + unsaid, all, "{case}");
        let mut ended = vec![0; steps + 1];
        for k in 0..=136 {
            let grant = if k == 136 {
                all - 1
            } else {
                all * (136 - k) / 128
            };
            let (got, began, used) = granted(b, &a, grant, None);
            match got {
                Ok(m) => {
                    assert!(used <= grant && began == steps, "{case}: {used} of {grant}");
                    assert_eq!(m.done.report.work + unsaid, used, "{case}: {grant}");
                    let off = vol(&m.done.body) - vol(&made.done.body);
                    assert!(off.abs() < 1e-6, "{case}: {grant}, {off}");
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{case}: {grant} of {all}");
                    assert!(grant < all, "{case}: {grant} of {all}");
                    ended[began] += 1;
                }
            }
        }
        assert!(ended[1..].iter().all(|n| *n > 0), "{case}: {ended:?}");
        for halt in 0..steps {
            let (got, began, _) = granted(b, &a, u64::MAX, Some(halt));
            let got = got.map(|m| m.done.report.work);
            assert_eq!(
                got.unwrap_err().kind(),
                ErrorKind::Cancelled,
                "{case}: {halt}"
            );
            assert_eq!(began, halt + 1, "{case}");
        }
    }
}

/// Cavities that no pick names cost the joining of the histories, and that is on the allowance too: the
/// grant that is one or a few hundred units short ends in the last step, and with the exact one every cavity
/// keeps its faces.
#[test]
fn a_mouth_over_many_cavities_pays_for_their_histories() {
    let plain = slotted(Maker::Make);
    let with = |n: u32| {
        (0..n).fold(plain.clone(), |b, k| {
            let (x, y) = (f64::from(k % 6), f64::from(k / 6));
            let at = [
                -17.0 + 6.0 * x,
                -14.3 + 5.0 * y,
                0.5 + 1.5 * f64::from(k % 3),
            ];
            less(&b, &block(at, [1.0; 3], Maker::Make))
        })
    };
    let work = [0, 6, 30].map(|n| {
        let b = with(n);
        let a = ask(slot_mouth(&b), 7.0);
        let (made, _, all) = granted(&b, &a, u64::MAX, None);
        let made = made.unwrap();
        let v = vol(&b) - vol(&made.done.body);
        assert!((v - (vol(&plain) - (SLOT_7))).abs() < 1e-5, "{n}: {v}");
        for f in b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| plain.face(f).is_none())
        {
            assert_eq!(made.done.changes.faces.kept(f).len(), 1, "{n}: {f:?}");
        }
        assert!(granted(&b, &a, all, None).0.is_ok(), "{n}");
        // the least grant that pays for the five steps of the route, the histories the last of them
        let (mut low, mut high) = (0, all);
        while high - low > 1 {
            let mid = low + (high - low) / 2;
            let (got, began, _) = granted(&b, &a, mid, None);
            if began > 5 || got.is_ok() {
                high = mid;
            } else {
                low = mid;
            }
        }
        for short in [1, 10, 50, 200] {
            let (got, began, used) = granted(&b, &a, high - short, None);
            assert_eq!(
                got.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{n}: {short}"
            );
            assert!(
                began == 5 && used <= high - short + 1024,
                "{n}: {short}, {began}, {used}"
            );
        }
        high
    });
    // six faces, twelve edges and eight vertices of each, at least
    assert!(
        work[1] - work[0] >= 6 * 26 && work[2] - work[1] >= 24 * 26,
        "{work:?}"
    );
}

/// A line drawn on the block's far side, level with the slot's floor, is the part's own and stays.
#[test]
fn a_line_drawn_level_with_the_floor_stays() {
    for by in MAKERS {
        let plain = slotted(by);
        let far = |b: &Brep| {
            let on =
                |f: &scx_brep::Face<'_>| f.uses().all(|u| near(u.edge().start().point().x, -OUT));
            b.faces()
                .filter(on)
                .map(scx_brep::Face::id)
                .collect::<Vec<_>>()
        };
        let level = Frame::new(Point3::new(0.0, 0.0, 14.0), Vec3::Z, Vec3::X).unwrap();
        let level = scx_surface::Surface::Plane(scx_surface::Plane::new(level));
        let tool = [scx_boolean::Tool::Surface(&level)];
        let split = with(Proofs::Prove, |cx| {
            scx_boolean::split_faces(&plain, &far(&plain), &tool, cx).unwrap()
        });
        let body = split.body;
        assert_eq!(far(&body).len(), 2, "{by:?}");
        for proofs in PROOFS {
            let done = chamfered(&body, &ask(slot_mouth(&body), 7.0), proofs).unwrap();
            let v = vol(&done.done.body);
            assert!((v - (SLOT_7)).abs() < 1e-6, "{by:?}: {v}");
            assert_eq!(far(&done.done.body).len(), 2, "{by:?} {proofs:?}");
            full_clean(&done.done.body, proofs, &format!("{by:?}"));
        }
    }
}

/// The slotted block with the cuts of the planes, each a normal and a point, drawn on its side at x = 20.
fn lined(by: Maker, planes: &[(Vec3, [f64; 3])]) -> Brep {
    let mut body = slotted(by);
    for &(n, [x, y, z]) in planes {
        let side: Vec<_> = (body.faces())
            .filter(|f| f.uses().all(|u| near(u.edge().start().point().x, OUT)))
            .map(scx_brep::Face::id)
            .collect();
        let plane = Frame::new(Point3::new(x, y, z), n, Vec3::X).unwrap();
        let plane = scx_surface::Surface::Plane(scx_surface::Plane::new(plane));
        let tool = [scx_boolean::Tool::Surface(&plane)];
        body = with(Proofs::Prove, |cx| {
            scx_boolean::split_faces(&body, &side, &tool, cx)
                .unwrap()
                .body
        });
    }
    body
}

/// Lines drawn on the slot's side divide that side, or an upright run on under the floor, and take nothing from
/// the chamfers: every one is as wide as without them.
#[test]
fn lines_drawn_on_the_side_do_not_narrow_the_chamfers() {
    let level = |z| (Vec3::Z, [0.0, 0.0, z]);
    let upright = |y| (Vec3::Y, [0.0, y, 0.0]);
    let out = (Vec3::new(0.0, 1.0, 1.0), [0.0, 3.0, 14.0]);
    for by in MAKERS {
        for (name, planes) in [
            ("level with the floor", vec![level(14.0)]),
            ("down from a corner", vec![upright(3.0)]),
            ("down from the other corner", vec![upright(-3.0)]),
            ("down from both", vec![upright(3.0), upright(-3.0)]),
            ("down and out from a corner", vec![out]),
            ("level and down", vec![level(14.0), upright(3.0)]),
            ("across the uprights", vec![level(17.0)]),
            ("through the rim's chamfer", vec![level(10.0)]),
            ("under the chamfers", vec![level(5.0)]),
            ("past the chamfers", vec![upright(12.0)]),
            ("under the floor", vec![upright(0.5)]),
        ] {
            let body = lined(by, &planes);
            for proofs in PROOFS {
                let tag = format!("{name} by {by:?}");
                let done = chamfered(&body, &ask(slot_mouth(&body), 7.0), proofs)
                    .unwrap_or_else(|e| panic!("{tag} {proofs:?}: {e}"));
                let v = vol(&done.done.body);
                assert!((v - SLOT_7).abs() < 1e-6, "{tag} {proofs:?}: {v}");
                full_clean(&done.done.body, proofs, &tag);
            }
        }
    }
}

/// A line drawn to a corner of the floor is what is left of it past the chamfers, and nothing else: no edge of a
/// chamfer is named after it. The corner goes with the floor; where the line runs down from it, it is the
/// line's new end.
#[test]
fn a_line_drawn_to_the_floors_corner_keeps_what_is_left_of_it() {
    let at = |y: i64, z: i64| [200_000, y * 10_000, z * 10_000];
    let level = (Vec3::Z, [0.0, 0.0, 14.0]);
    let down = (Vec3::Y, [0.0, 3.0, 0.0]);
    for by in MAKERS {
        for (plane, was, left, corner) in [
            (
                level,
                [at(3, 14), at(20, 14)],
                [at(10, 14), at(20, 14)],
                None,
            ),
            (
                level,
                [at(-20, 14), at(-3, 14)],
                [at(-20, 14), at(-10, 14)],
                None,
            ),
            (
                down,
                [at(3, 0), at(3, 14)],
                [at(3, 0), at(3, 7)],
                Some(at(3, 7)),
            ),
        ] {
            let body = lined(by, &[plane]);
            let mut edges = body.edges().map(scx_brep::Edge::id);
            let line = edges.find(|&e| at_e(&body, e) == was).unwrap();
            let floor = if was[0][1] < 0 { was[1] } else { at(3, 14) };
            let mut ends = body.vertices().map(scx_brep::Vertex::id);
            let end = ends.find(|&v| at_v(&body, v) == floor).unwrap();
            for proofs in PROOFS {
                let done = chamfered(&body, &ask(slot_mouth(&body), 7.0), proofs).unwrap();
                let (out, c) = (&done.done.body, &done.done.changes);
                let to: Vec<_> = (c.edges.kept(line).iter()).map(|&e| at_e(out, e)).collect();
                assert_eq!(to, [left.to_vec()], "{by:?} {proofs:?}: {was:?}");
                let to: Vec<_> = (c.vertices.kept(end).iter())
                    .map(|&v| at_v(out, v))
                    .collect();
                let want: Vec<_> = corner.into_iter().collect();
                assert_eq!(to, want, "{by:?} {proofs:?}: {was:?}");
            }
        }
    }
}

/// What else is cut from the part under the mouth stays as it is, also where the slot sunk by twice the
/// chamfer meets it: another slot from below in line with the upper one, whose uprights are then one edge with
/// the upper one's, or a hole. The upper slot's floor is 14 over 0, the chamfers go down to 7 over it.
#[test]
fn a_slot_under_the_mouth_that_nobody_picked_stays_square() {
    const DEEP: f64 = 16.0;
    for by in MAKERS {
        let stock = block([-OUT, -OUT, -DEEP], [40.0, 40.0, TOP + DEEP], by);
        let top = less(&stock, &block([0.0, -3.0, 14.0], [40.0, 6.0, 20.0], by));
        for (sides, h) in [
            ([-3.0, 3.0], -0.1),
            ([-3.0, 3.0], 0.0),
            ([-3.0, 3.0], 0.1),
            ([-3.0, 3.0], 5.0),
            ([-2.0, 3.0], 1.0),
            ([-3.1, 3.1], 1.0),
        ] {
            let wide = sides[1] - sides[0];
            let slot = block([0.0, sides[0], -20.0], [40.0, wide, 20.0 + h], by);
            let part = less(&top, &slot);
            for proofs in PROOFS {
                let tag = format!("{sides:?} up to {h} by {by:?}");
                let picks = slot_mouth(&part);
                assert_eq!(picks.len(), 6, "{tag}");
                let done = chamfered(&part, &ask(picks, 7.0), proofs)
                    .unwrap_or_else(|e| panic!("{tag} {proofs:?}: {e}"));
                let (out, c) = (&done.done.body, &done.done.changes);
                let want = SLOT_7 + 1600.0 * DEEP - 20.0 * wide * (DEEP + h);
                let v = vol(out);
                assert!((v - want).abs() < 1e-6, "{tag} {proofs:?}: {v}, {want}");
                full_clean(out, proofs, &tag);
                // the lower slot's edges are themselves
                for e in part.edges().map(scx_brep::Edge::id) {
                    let on = at_e(&part, e);
                    if on.iter().any(|p| p[2] < 70_000) {
                        let to: Vec<_> = c.edges.kept(e).iter().map(|&x| at_e(out, x)).collect();
                        assert_eq!(to, [on], "{tag} {proofs:?}");
                    }
                }
            }
        }
    }
}

/// Where something else is cut across the way of the chamfers under the floor, an upright or the floor's rim is
/// in pieces there: the answer is what the chamfers take of the part without it, or none.
#[test]
fn a_cut_across_the_chamfers_leaves_no_stock_standing() {
    let by = Maker::Make;
    let top = slotted(by);
    let d = 7.0;
    let plain = chamfered(&top, &ask(slot_mouth(&top), d), Proofs::Prove).unwrap();
    let cut = less(&top, &plain.done.body);
    for (at, size) in [
        ([18.0, 4.0, -1.0], [9.0, 2.0, 30.0]),
        ([18.0, -6.0, -1.0], [9.0, 2.0, 30.0]),
        ([0.0, -5.0, -1.0], [30.0, 10.0, 11.0]),
        ([0.0, -5.0, -1.0], [30.0, 10.0, 13.0]),
        ([0.0, 5.0, 11.0], [30.0, 4.0, 30.0]),
        ([0.0, 9.0, 11.0], [30.0, 4.0, 30.0]),
        ([18.0, 2.0, 9.0], [9.0, 2.0, 2.0]),
    ] {
        let part = less(&top, &block(at, size, by));
        let want = vol(&less(&part, &cut));
        for proofs in PROOFS {
            match chamfered(&part, &ask(slot_mouth(&part), d), proofs) {
                Ok(done) => {
                    let v = vol(&done.done.body);
                    assert!((v - want).abs() < 1e-6, "{at:?} {d}: {v}, {want}");
                }
                Err(e) => assert!(
                    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                    "{at:?} {d}: {e}"
                ),
            }
        }
    }
}

/// How little something reaches into the place where the chamfers run under the floor does not matter: a groove
/// 0.000015 under the floor parts the rim as one of half the depth does, and the chamfer stops there. At each
/// of the place's bounds, on both sides of the resolution, the answer is what the chamfers take of the part
/// without it, or none.
#[test]
fn a_cut_that_just_reaches_the_chamfers_leaves_no_stock_standing() {
    let by = Maker::Make;
    for k in [1.0, 0.1, 100.0] {
        let scaled =
            |at: [f64; 3], size: [f64; 3]| block(at.map(|x| x * k), size.map(|x| x * k), by);
        let top = less(
            &scaled([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
            &scaled([0.0, -3.0, 14.0], [40.0, 6.0, 20.0]),
        );
        // the six edges of the part's mouth, by the plain one's
        let mouth = |b: &Brep| {
            picked(b, |p| {
                let p = Point3::ORIGIN + (p - Point3::ORIGIN) * (1.0 / k);
                let wall = near(p.x, 0.0) || near(p.y.abs(), 3.0) || near(p.z, 14.0);
                let inside = p.x > -1e-6 && p.y.abs() < 3.0 + 1e-6 && p.z > 14.0 - 1e-6;
                wall && inside && (near(p.x, OUT) || near(p.z, TOP))
            })
        };
        let whole = mouth(&top);
        let plain = chamfered(&top, &ask(whole, 7.0 * k), Proofs::Prove).unwrap();
        let v = vol(&plain.done.body);
        assert!((v / (k * k * k) - SLOT_7).abs() < 1e-6, "{k}: {v}");
        let cut = less(&top, &plain.done.body);
        for d in [0.0, 1.0e-5, 1.1e-5, 1.5e-5, 1.9e-5, 2.0e-5, 2.5e-5, 0.5 * k] {
            let d = d / k;
            for (name, at, size) in [
                ("under the floor", [0.0, 5.0, 14.0 - d], [30.0, 4.0, 12.0]),
                ("over the lowest", [0.0, 4.0, -1.0], [30.0, 5.0, 8.0 + d]),
                ("into the side", [20.0 - d, 5.0, -1.0], [5.0, 4.0, 30.0]),
                (
                    "to the innermost",
                    [-10.0, 4.0, -1.0],
                    [23.0 + d, 5.0, 12.0],
                ),
                ("from behind", [0.0, 10.0 - d, 11.0], [30.0, 4.0, 30.0]),
            ] {
                let part = less(&top, &scaled(at, size));
                let want = vol(&less(&part, &cut));
                for proofs in PROOFS {
                    let tag = format!("{name} {d} at {k} {proofs:?}");
                    let edges = mouth(&part);
                    assert_eq!(edges.len(), 6, "{tag}");
                    match chamfered(&part, &ask(edges, 7.0 * k), proofs) {
                        Ok(done) => {
                            let v = vol(&done.done.body);
                            // a skin of the resolution on what the chamfers take
                            let skin = 1e-5 * 1000.0 * k * k;
                            assert!((v - want).abs() < skin, "{tag}: {v}, {want}");
                            println!("NEAR {tag}: right, off {:e}", v - want);
                        }
                        Err(e) => {
                            assert!(
                                matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                                "{tag}: {e}"
                            );
                            println!("NEAR {tag}: {e}");
                        }
                    }
                }
            }
        }
    }
}

/// A convex outline cut by the half plane `n . p >= c`.
fn clipped(p: &[P2], n: P2, c: f64) -> Vec<P2> {
    let h = |q: &P2| q[0] * n[0] + q[1] * n[1] - c;
    let mut out = Vec::new();
    for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
        let (ha, hb) = (h(a), h(b));
        if ha >= 0.0 {
            out.push(*a);
        }
        if ha * hb < 0.0 {
            let t = ha / (ha - hb);
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

fn area(p: &[P2]) -> f64 {
    let sides = p.iter().zip(p.iter().cycle().skip(1));
    0.5 * sides.map(|(a, b)| a[0] * b[1] - a[1] * b[0]).sum::<f64>()
}

/// The part of `p` in the convex outline `q`, both counter-clockwise.
fn both(p: &[P2], q: &[P2]) -> Vec<P2> {
    let sides = q.iter().zip(q.iter().cycle().skip(1));
    sides.fold(p.to_vec(), |p, (a, b)| {
        let n = [a[1] - b[1], b[0] - a[0]];
        clipped(&p, n, n[0] * a[0] + n[1] * a[1])
    })
}

/// The area under any of the convex outlines `of`.
fn covered(of: &[Vec<P2>], within: Option<&[P2]>) -> f64 {
    let mut sum = 0.0;
    for (i, p) in of.iter().enumerate() {
        let q = within.map_or_else(|| p.clone(), |w| both(p, w));
        if area(&q) > 1e-12 {
            sum += area(&q) - covered(&of[i + 1..], Some(&q));
        }
    }
    sum
}

/// A cut from the block's top between upright planes, and the block's own sides.
struct Cut {
    /// The walls: the unit normal out of the part and `n . p` on the wall.
    walls: Vec<(P2, f64)>,
    floor: f64,
}

/// The block's sides: the unit normal out of it, each 20 from the axis.
const SIDES: [P2; 4] = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];

/// The block's outline.
const SQUARE: [P2; 4] = [[-OUT, -OUT], [OUT, -OUT], [OUT, OUT], [-OUT, OUT]];

impl Cut {
    /// The block's section the walls moved back by `t` leave open.
    fn open(&self, t: f64) -> Vec<P2> {
        (self.walls.iter()).fold(SQUARE.to_vec(), |p, (n, c)| clipped(&p, *n, c - t))
    }

    fn body(&self, by: Maker) -> Brep {
        let far = vec![[-90.0, -90.0], [90.0, -90.0], [90.0, 90.0], [-90.0, 90.0]];
        let tool = (self.walls.iter()).fold(far, |p, (n, c)| clipped(&p, *n, *c));
        less(
            &block([-OUT, -OUT, 0.0], [40.0, 40.0, TOP], by),
            &prism(&tool, [self.floor, TOP + 5.0]),
        )
    }

    /// Whether `p` lies on one of the walls, and whether on one of the block's sides.
    fn on(&self, p: P2) -> (bool, bool) {
        let dot = |n: &P2| p[0] * n[0] + p[1] * n[1];
        let open = self.walls.iter().all(|(n, c)| dot(n) > c - 1e-6);
        let wall = self.walls.iter().any(|(n, c)| near(dot(n), *c));
        (
            open && wall,
            open && SIDES.iter().any(|n| near(dot(n), OUT)),
        )
    }

    /// The edges of the cut on the block's top and sides.
    fn mouth(&self, body: &Brep) -> Vec<EdgeId> {
        picked(body, |p| {
            let (wall, side) = self.on([p.x, p.y]);
            (near(p.z, TOP) && wall && !side)
                || (near(p.z, self.floor) && side && !wall)
                || (p.z > self.floor + 1e-6 && p.z < TOP - 1e-6 && wall && side)
        })
    }

    /// The part's volume with the whole mouth chamfered `d` (module docs).
    fn want(&self, d: f64) -> f64 {
        // the uprights' triangles: the corner, a foot along the wall and one along the side
        let mut corners = Vec::new();
        let floor = self.open(0.0);
        for (a, b) in floor.iter().zip(floor.iter().cycle().skip(1)) {
            let l = fmath::hypot(b[0] - a[0], b[1] - a[1]);
            let u = [(b[0] - a[0]) / l, (b[1] - a[1]) / l];
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            if !self.on(mid).0 {
                continue;
            }
            for (at, along) in [(a, u), (b, [-u[0], -u[1]])] {
                let side = |n: &&P2| near(at[0] * n[0] + at[1] * n[1], OUT);
                let Some(n) = SIDES.iter().find(side) else {
                    continue;
                };
                // along the side, away from the cut
                let s = [-n[1], n[0]];
                let on = |(m, c): &&(P2, f64)| near(mid[0] * m[0] + mid[1] * m[1], *c);
                let (wall, _) = self.walls.iter().find(on).unwrap();
                let k = -(s[0] * wall[0] + s[1] * wall[1]).signum();
                let mut tri = vec![
                    *at,
                    [at[0] + d * along[0], at[1] + d * along[1]],
                    [at[0] + d * k * s[0], at[1] + d * k * s[1]],
                ];
                if area(&tri) < 0.0 {
                    tri.reverse();
                }
                // a foot past the block's own upright edge leaves the block
                corners.push(both(&tri, &SQUARE));
            }
        }
        let rims: Vec<P2> = SIDES
            .into_iter()
            .filter(|n| {
                let ends = floor
                    .iter()
                    .filter(|p| near(p[0] * n[0] + p[1] * n[1], OUT));
                ends.count() == 2
            })
            .collect();
        let gone = |z: f64| {
            let mut all = vec![self.open((z - (TOP - d)).max(0.0))];
            all.extend(corners.iter().cloned());
            if z < self.floor {
                let c = OUT - d + self.floor - z;
                let by = |p: &Vec<P2>| rims.iter().map(|n| clipped(p, *n, c)).collect::<Vec<_>>();
                all = all.iter().flat_map(by).collect();
            }
            covered(&all, None)
        };
        // Gauss's two points on each piece: the area is a quadratic between its events
        let mut ends = [self.floor - d, self.floor, TOP - d, TOP];
        ends.sort_by(f64::total_cmp);
        let mut sum = 0.0;
        for w in ends.windows(2) {
            let n = 200;
            let h = 0.5 * (w[1] - w[0]) / f64::from(n);
            for i in 0..n {
                let m = w[0] + h * f64::from(2 * i + 1);
                let x = h / 3.0_f64.sqrt();
                sum += h * (gone(m - x) + gone(m + x));
            }
        }
        4.0 * OUT * OUT * TOP - sum
    }
}

/// `cut`'s whole mouth chamfered `d`: the derived volume, Full clean, by each maker and in both modes.
fn judge(cut: &Cut, d: f64, tag: &str) {
    let want = cut.want(d);
    for by in MAKERS {
        let body = cut.body(by);
        let a = ask(cut.mouth(&body), d);
        for proofs in PROOFS {
            let tag = format!("{tag} chamfer {d} by {by:?} {proofs:?}");
            let done = chamfered(&body, &a, proofs).unwrap_or_else(|e| panic!("{tag}: {e}"));
            let v = vol(&done.done.body);
            assert!((v - want).abs() <= 1e-3, "{tag}: {v} against {want}");
            full_clean(&done.done.body, proofs, &tag);
        }
    }
}

/// The slot with parallel walls again, by the sections, which is how the others are judged.
#[test]
fn the_sections_give_the_volume_by_hand() {
    let cut = Cut {
        walls: vec![([1.0, 0.0], 0.0), ([0.0, 1.0], -3.0), ([0.0, -1.0], -3.0)],
        floor: 14.0,
    };
    let v = cut.want(7.0);
    assert!((v - SLOT_7).abs() < 1e-3, "{v}");
}

/// A wedge of `degrees` out of the side at x = 20, its tip at x = `tip`.
fn wedge(degrees: f64, tip: f64, floor: f64) -> Cut {
    let h = 0.5 * degrees.to_radians();
    let (s, c) = (fmath::sin(h), fmath::cos(h));
    Cut {
        walls: vec![([s, c], s * tip), ([s, -c], s * tip)],
        floor,
    }
}

/// Walls that meet at an acute angle: their chamfers' mitre runs back 3.9 sizes from the tip at 30
/// degrees, and stays one size behind each wall. One that opens towards the side, and one that narrows to
/// it, whose uprights are blunt.
#[test]
fn walls_at_an_acute_corner_are_chamfered_past_their_height() {
    judge(&wedge(30.0, 0.0, 17.0), 3.5, "30 degrees, 3 deep");
    judge(&wedge(60.0, -5.0, 15.0), 6.0, "60 degrees, 5 deep");
    judge(&wedge(90.0, 2.0, 16.0), 4.5, "90 degrees, 4 deep");
    let (s, c) = (fmath::sin(0.3), fmath::cos(0.3));
    let narrow = Cut {
        walls: vec![
            ([1.0, 0.0], -5.0),
            ([-s, c], -s * OUT - 4.0 * c),
            ([-s, -c], -s * OUT - 4.0 * c),
        ],
        floor: 16.0,
    };
    judge(&narrow, 5.0, "narrowing");
}

/// A step at the corner of the block's top: its floor is as wide as its wall is high, so the chamfer
/// uses both up, and the step read from its floor and from its wall is one body. Both of its long edges
/// are said to be passed over, whichever number the step's faces have, and so in any order of picks.
#[test]
fn a_step_used_up_both_ways_is_one_body_in_any_order_of_picks() {
    let cut = Cut {
        walls: vec![([1.0, 0.0], 14.0)],
        floor: 14.0,
    };
    let want = cut.want(7.0);
    for by in MAKERS {
        let body = cut.body(by);
        let edges = cut.mouth(&body);
        let long = picked(&body, |p| {
            near(p.y, 0.0)
                && ((near(p.x, 14.0) && near(p.z, TOP)) || (near(p.x, OUT) && near(p.z, 14.0)))
        });
        for turn in 0..edges.len() {
            let mut order = edges.clone();
            order.rotate_left(turn);
            let done = chamfered(&body, &ask(order, 7.0), Proofs::Prove)
                .unwrap_or_else(|e| panic!("{by:?} {turn}: {e}"));
            let v = vol(&done.done.body);
            assert!(
                (v - want).abs() <= 1e-3,
                "{by:?} {turn}: {v} against {want}"
            );
            let mut past: Vec<EdgeId> = (done.done.report.warnings.iter())
                .filter(|w| {
                    matches!(w.kind, WarningKind::PickNotHonoured { why } if why == NotHonoured::EdgeRolledPast)
                })
                .filter_map(|w| match w.entity {
                    scx_brep::Entity::Edge(e) => Some(e),
                    _ => None,
                })
                .collect();
            past.sort_unstable();
            assert_eq!(past, long, "{by:?} {turn}");
        }
    }
}

/// How the mouth's edges are divided says nothing of the body: one of them in two pieces, both picked,
/// or a wall's foot in two, gives the volume by the sections.
#[test]
fn a_mouth_with_a_divided_edge_is_the_same_mouth() {
    let cut = Cut {
        walls: vec![([1.0, 0.0], 0.0), ([0.0, 1.0], -3.0), ([0.0, -1.0], -3.0)],
        floor: 14.0,
    };
    let want = cut.want(7.0);
    let whole = cut.body(Maker::Make);
    let mut divided = cut.mouth(&whole);
    assert_eq!(divided.len(), 6);
    divided.extend(picked(&whole, |p| near(p.z, 14.0) && p.x < OUT - 1e-6));
    assert_eq!(divided.len(), 9);
    for (i, e) in divided.into_iter().enumerate() {
        let EdgeShape::Curve { interval, .. } = whole.edge(e).unwrap().shape() else {
            panic!("{e:?}");
        };
        let t = interval.min() + 0.4 * interval.length();
        let split = with(Proofs::Prove, |cx| scx_local::split_edge(&whole, e, t, cx)).unwrap();
        let body = split.done.body;
        let edges = cut.mouth(&body);
        assert_eq!(edges.len(), if i < 6 { 7 } else { 6 }, "{i}");
        for proofs in PROOFS {
            let done = chamfered(&body, &ask(edges.clone(), 7.0), proofs)
                .unwrap_or_else(|e| panic!("{i} {proofs:?}: {e}"));
            let v = vol(&done.done.body);
            assert!(
                (v - want).abs() <= 1e-3,
                "{i} {proofs:?}: {v} against {want}"
            );
            full_clean(&done.done.body, proofs, &format!("{i}"));
        }
    }
}

/// A pick that is none of the mouth's edges is never given back by the part under the floor: the block's
/// bottom edge asked with the mouth is refused, as the ordinary blend refuses the mouth.
#[test]
fn a_pick_beside_the_mouth_is_not_given_back() {
    for by in MAKERS {
        let body = slotted(by);
        let mut edges = slot_mouth(&body);
        edges.extend(picked(&body, |p| near(p.z, 0.0) && near(p.x, OUT)));
        assert_eq!(edges.len(), 7);
        for proofs in PROOFS {
            let got = chamfered(&body, &ask(edges.clone(), 7.0), proofs);
            let kind = got.map(|m| vol(&m.done.body)).unwrap_err().kind();
            assert!(
                matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
                "{kind:?}"
            );
        }
    }
}

/// The post's slot 2 wide and 2.2 deep either side of the sizes from which the part under the floor is
/// not cut behind its side walls (3.48) and behind its end wall (3.98), with other stock beside the mouth: a hole through the post, a boss on its back and a
/// second slot across it, each clear of the chamfers. Each size takes what it takes without them, or is
/// refused by name where the rim is not cut before one of them.
#[test]
fn other_stock_beside_the_mouth_stays_as_it_is() {
    let floor = 17.8;
    for by in MAKERS {
        let bare = less(
            &post([0.0; 2], 10.0, [0.0, TOP], by),
            &block([0.0, -1.0, floor], [40.0, 2.0, 20.0], by),
        );
        let hole = post([4.0, 7.0], 0.7, [-1.0, 30.0], by);
        let boss = block([-14.0, -2.0, 5.0], [6.0, 4.0, 15.0], by);
        let across = block([-7.0, -20.0, 16.0], [2.0, 40.0, 20.0], by);
        let others = [
            ("alone", bare.clone()),
            ("hole", less(&bare, &hole)),
            ("boss", op(&bare, &boss, BooleanOp::Union)),
            ("slot", less(&bare, &across)),
        ];
        // the rim chamfered all along the side meets what else is cut there, and says so
        let met = |name: &str, d: f64| (name == "hole" && d > 3.48) || (name == "slot" && d > 3.98);
        for d in [2.4, 2.6, 3.4, 3.6, 3.9, 4.1] {
            for proofs in PROOFS {
                let mut taken = None;
                for (name, body) in &others {
                    let tag = format!("{name} chamfer {d} by {by:?} {proofs:?}");
                    let edges = picked(body, |p| {
                        let out = near(fmath::hypot(p.x, p.y), 10.0) || near(p.z, TOP);
                        let wall = near(p.x, 0.0) || near(p.y.abs(), 1.0) || near(p.z, floor);
                        let rim = near(fmath::hypot(p.x, p.y), 10.0) && near(p.z, TOP);
                        out && wall
                            && !rim
                            && p.x > -1e-6
                            && p.y.abs() < 1.0 + 1e-6
                            && p.z > floor - 1e-6
                    });
                    assert_eq!(edges.len(), 6, "{tag}");
                    let done = match chamfered(body, &ask(edges, d), proofs) {
                        Ok(done) => done,
                        Err(e) => {
                            assert!(met(name, d), "{tag}: {e}");
                            assert_eq!(e.name(), "blend_into_material", "{tag}");
                            continue;
                        }
                    };
                    assert!(!met(name, d), "{tag}: built");
                    let v = vol(body) - vol(&done.done.body);
                    let want = *taken.get_or_insert(v);
                    assert!((v - want).abs() <= 1e-5, "{tag}: {v} against {want}");
                    full_clean(&done.done.body, proofs, &tag);
                }
            }
        }
    }
}
