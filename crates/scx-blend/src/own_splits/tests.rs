// Written for solidcorex. Apache-2.0.
//! What comes out and what stays (the module docs' rules).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, Imprint, Tool, boolean, imprint, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::Net;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use super::{BUDGET, Clean, Covers, farther, out, splits_at};
use crate::corner::{BlendOptions, SetBack};
use crate::plan::BlendAsk;
use crate::{Chamfer, InsertError, Size};
use std::collections::BTreeSet;
use std::sync::Arc;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let f = frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::block(&f, s.map(Length::from_mm), cx))
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn near(b: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// `b` with its face that holds the middle of `edge` and lies on z = `z` split by the plane
/// through `o` with normal `n`.
fn split(b: &Brep, z: f64, o: [f64; 3], n: [f64; 3]) -> Brep {
    let on = |s: &Surface| match s {
        Surface::Plane(p) => {
            p.frame().z().as_vec().z.abs() > 0.9 && (p.frame().origin().z - z).abs() < 1e-9
        }
        _ => false,
    };
    let faces: Vec<_> = b
        .faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(o, n, [0.0, 0.0, 1.0])));
    with_cx(|cx| split_faces(b, &faces, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body
}

fn asks(edges: &[EdgeId], size: &Size, section: Section) -> Vec<BlendAsk> {
    edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: size.clone(),
            section,
        })
        .collect()
}

fn radius(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

fn cleaned(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Option<Clean> {
    with_cx(|cx| out(b, asks, opts, &mut Budget::unlimited(), cx)).unwrap()
}

fn plain(b: &Brep, edges: &[EdgeId]) -> Option<Clean> {
    cleaned(
        b,
        &asks(edges, &radius(1.0), Section::Circle),
        &BlendOptions::default(),
    )
}

/// A block whose top is split by x = 10: the front's top edge is in two pieces.
fn split_block() -> (Brep, [EdgeId; 2]) {
    let b = split(
        &block([0.0; 3], [20.0, 10.0, 10.0]),
        10.0,
        [10.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    let picks = [near(&b, [5.0, 0.0, 10.0]), near(&b, [15.0, 0.0, 10.0])];
    (b, picks)
}

/// The split goes, the two pieces are one edge, and the second ask with its only edge gone is
/// left out. The vertex the split ended at on the back stays: no asked edge is there.
#[test]
fn a_split_between_two_asked_edges_goes_and_they_are_one() {
    let (b, picks) = split_block();
    let c = plain(&b, &picks).unwrap();
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (7, 15, 10)
    );
    assert_eq!(
        (
            c.body.faces().len(),
            c.body.edges().len(),
            c.body.vertices().len()
        ),
        (6, 13, 9)
    );
    let kept = picks[0].min(picks[1]);
    let place = usize::from(kept != picks[0]);
    assert_eq!(c.asks.len(), 1);
    assert_eq!(
        (c.asks[0].edges.clone(), c.places),
        (vec![kept], vec![place])
    );
}

/// Only one of the pieces asked, sizes that differ, a chamfer and a setback asked leave the
/// body as it is.
#[test]
fn what_is_not_this_step_s_is_left_alone() {
    let (b, picks) = split_block();
    let opts = BlendOptions::default();
    assert!(plain(&b, &picks[..1]).is_none());
    let mut mixed = asks(&picks, &radius(1.0), Section::Circle);
    mixed[1].size = radius(2.0);
    assert!(cleaned(&b, &mixed, &opts).is_none());
    let chamfer = Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0)));
    assert!(cleaned(&b, &asks(&picks, &chamfer, Section::Chord), &opts).is_none());
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: picks[0],
            vertex: None,
            distance: Length::from_mm(2.0),
        }],
        ..BlendOptions::default()
    };
    let same = asks(&picks, &radius(1.0), Section::Circle);
    assert!(cleaned(&b, &same, &opts).is_none());
}

/// Sizes that differ are no bar where no asked edges are joined: three meet at the block's
/// corner, where a split of the top ends.
#[test]
fn a_corner_of_three_asked_edges_loses_its_split_at_any_sizes() {
    let b = split(
        &block([0.0; 3], [20.0, 10.0, 10.0]),
        10.0,
        [0.0; 3],
        [1.0, -2.0, 0.0],
    );
    let picks = [
        near(&b, [10.0, 0.0, 10.0]),
        near(&b, [0.0, 5.0, 10.0]),
        near(&b, [0.0, 0.0, 5.0]),
    ];
    let mut three = asks(&picks, &radius(1.0), Section::Circle);
    three[1].size = radius(2.0);
    let c = cleaned(&b, &three, &BlendOptions::default()).unwrap();
    assert_eq!((c.body.faces().len(), c.body.edges().len()), (6, 12));
    assert_eq!((c.asks, c.places), (three, vec![0, 1, 2]));
}

/// The pin's `a_seam_from_a_corner_that_keeps_its_splits_stays_where_the_other_end_s_come_out`:
/// the stair twin's wall is split from its corner V = 0 to (0, 10, 0). With two asked edges at
/// each end the split stays, since the cliff's rim also ends at V.
#[test]
fn a_split_from_a_corner_that_keeps_its_splits_stays() {
    let part = with_cx(|cx| {
        boolean(
            &block([0.0, -10.0, -10.0], [10.0, 20.0, 10.0]),
            &block([0.0; 3], [10.0, 10.0, 10.0]),
            BooleanOp::Union,
            cx,
        )
    })
    .unwrap()
    .body;
    let tool = block([-5.0, 0.0, 0.0], [5.0, 10.0, 10.0]);
    let b = with_cx(|cx| imprint(&part, &tool, Imprint::EdgesAndFaces, cx))
        .unwrap()
        .body;
    let picks = [
        [0.0, -5.0, 0.0],
        [5.0, 0.0, 0.0],
        [0.0, 10.0, -5.0],
        [0.0, 10.0, 5.0],
    ]
    .map(|p| near(&b, p));
    assert!(plain(&b, &picks).is_none());
    // the two at the back alone take it out
    let c = plain(&b, &picks[2..]).unwrap();
    assert_eq!(c.body.faces().len() + 1, b.faces().len());
}

/// Two passes: a cylinder's wall in two halves by y = 0 and its caps by x = 0. The asked
/// pieces of the top's rim meet at one of the two splits between the halves, which the merge
/// leaves since the other is kept; the second pass holds that vertex, and the bottom's split,
/// where two pieces of its rim are asked, still comes out.
#[test]
fn a_split_the_merge_leaves_holds_its_vertex_only() {
    let disc = with_cx(|cx| {
        scx_make::cylinder(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(10.0),
            Length::from_mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let wall: Vec<_> = disc
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let b = with_cx(|cx| split_faces(&disc, &wall, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let b = split(&b, 10.0, [0.0; 3], [1.0, 0.0, 0.0]);
    let b = split(&b, 0.0, [0.0; 3], [1.0, 0.0, 0.0]);
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    assert_eq!(counts(&b), (6, 12, 8));
    let h = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
    let top = [near(&b, [h, h, 10.0]), near(&b, [h, -h, 10.0])];
    let bottom = [near(&b, [h, h, 0.0]), near(&b, [-h, h, 0.0])];
    assert!(plain(&b, &top).is_none());
    let c = plain(&b, &[top[0], top[1], bottom[0], bottom[1]]).unwrap();
    assert_eq!(counts(&c.body), (5, 10, 7));
    assert_eq!(c.asks.len(), 3);
}

/// A disc of radius 10 less x > 4, its wall in two faces by y = 0, the two pieces of the top's
/// arc, and the wall's face at y > 0.
fn split_wall() -> (Brep, [EdgeId; 2], FaceId) {
    let disc = with_cx(|cx| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&f, Length::from_mm(10.0), Length::from_mm(10.0), cx)
    })
    .unwrap()
    .body;
    let off = block([4.0, -20.0, -1.0], [20.0, 40.0, 12.0]);
    let d = with_cx(|cx| boolean(&disc, &off, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let tool = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let b = with_cx(|cx| split_faces(&d, &wall(&d), &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let (x, y) = (-3.0, 91.0_f64.sqrt());
    let picks = [near(&b, [x, y, 10.0]), near(&b, [x, -y, 10.0])];
    let at = b.edge(picks[0]).unwrap();
    let faces = wall(&b);
    let upper = at.fins().find(|f| faces.contains(&f.face)).unwrap().face;
    (b, picks, upper)
}

/// `b` with cylinder face `face` on the spline of that cylinder `off` wider, and every edge of
/// it recording `rec`.
fn refitted(b: &Brep, face: FaceId, off: f64, rec: Option<&Recorded>) -> Brep {
    let f = b.face(face).unwrap();
    let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
    let k = 1.0 + off / 10.0;
    let pts = net.points();
    let wider = pts.points().iter().map(|p| [k * p[0], k * p[1], p[2]]);
    let wider = Net::new(pts.nrows(), pts.ncols(), wider.collect()).unwrap();
    let net = net.with_points(wider).unwrap();
    let edges: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
    let doc = Document::default();
    let mut d = b.edit();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = rec.map(|r| Arc::new(*r));
    }
    d.face_mut(face).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.write_pcurves_fitting(
        face,
        &doc,
        scx_brep::op::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn stated(acc: f64) -> Recorded {
    Recorded {
        acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
        basis: Basis::Stated,
    }
}

/// A piece of the wall refitted as a spline is put back on the cylinder beside it, and the
/// split between them goes: exactly, and either side of it within the approximation tolerance.
/// Beyond that tolerance both stay.
#[test]
fn a_spline_proved_on_the_cylinder_beside_it_goes_onto_it() {
    let (b, picks, upper) = split_wall();
    let tol = Document::default().resolution().approx().mm();
    let same = plain(&b, &picks).unwrap();
    for (off, on) in [
        (0.0, true),
        (0.9 * tol, true),
        (-0.9 * tol, true),
        (1.1 * tol, false),
        (-1.1 * tol, false),
    ] {
        let rec = stated(2.0 * tol);
        let b = refitted(&b, upper, off, (off != 0.0).then_some(&rec));
        let got = plain(&b, &picks);
        assert_eq!(got.is_some(), on, "{off}");
        let Some(c) = got else { continue };
        let walls = |b: &Brep| {
            b.faces()
                .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                .map(|f| f.surface().clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(walls(&c.body), walls(&same.body), "{off}");
        assert_eq!(c.body.edges().len(), same.body.edges().len());
        // what the edges say of their distance takes in the spline's from the cylinder
        for e in c.body.edges() {
            if let Some(r) = e.accuracy() {
                let acc = r.acc.length().mm();
                assert!(acc >= 2.0 * tol + off.abs(), "{off}: {acc}");
                assert!(acc <= 4.0 * tol, "{off}: {acc}");
            }
        }
    }
}

/// A caller's budget spent in the proof, or its stop, ends the reading as that: neither says that the spline is
/// off the cylinder, so that the split would stay.
#[test]
fn a_proof_short_of_budget_or_stopped_is_no_split_that_stays() {
    let (b, picks, upper) = split_wall();
    let b = refitted(&b, upper, 0.0, None);
    let picked = asks(&picks, &radius(1.0), Section::Circle);
    let doc = Document::default();
    let read = |limit: u64, stop: &Stop| {
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let mut budget = Budget::new(limit);
        let got = out(&b, &picked, &BlendOptions::default(), &mut budget, &cx);
        (got.map(|clean| clean.is_some()), budget.charged())
    };
    let (go, stop) = (Stop::new(), Stop::new());
    let (got, used) = read(u64::MAX, &go);
    assert!(got == Ok(true) && used > 0, "{got:?} {used}");
    assert_eq!(read(used, &go), (Ok(true), used));
    for limit in 0..used {
        let (got, _) = read(limit, &go);
        assert!(
            matches!(got, Err(InsertError::Exhausted(x)) if x.limit == limit),
            "{limit} of {used}: {got:?}"
        );
    }
    stop.set();
    assert_eq!(read(u64::MAX, &stop).0, Err(InsertError::Stopped));
}

/// A proof that needs more than its own cap leaves the split as one that fails does, whatever the caller has, and
/// what it did up to the cap is paid.
#[test]
fn a_proof_past_its_own_cap_leaves_the_split() {
    let (b, picks, upper) = split_wall();
    let b = refitted(&b, upper, 0.0, None);
    let [p, q] = picks.map(|e| b.edge(e).unwrap().ends());
    let v = p.into_iter().find(|v| q.contains(v)).unwrap();
    let picks = BTreeSet::from(picks);
    let read = |cap: u64| {
        let mut covers = Covers {
            cap,
            ..Covers::default()
        };
        let mut budget = Budget::unlimited();
        let got =
            with_cx(|cx| splits_at(&b, v, &picks, false, &mut covers, &mut budget, cx)).unwrap();
        (got.is_some(), budget.charged())
    };
    let (on, used) = read(BUDGET);
    assert!(on && used > 1, "{used}");
    assert_eq!(read(1), (false, 1));
}

/// A round past a split beside a spline is out of budget on each twentieth of its work, and on the whole of it it is
/// the round without a limit. No limit one short of the work is held: the blend builds on a little less.
#[test]
fn a_round_past_a_spline_split_on_a_part_of_its_work_is_out_of_budget() {
    let (b, picks, upper) = split_wall();
    let b = refitted(&b, upper, 0.0, None);
    let picked = asks(&picks, &radius(1.0), Section::Circle);
    let doc = Document::default();
    let within = |limit: u64| {
        let (settings, stop) = (Settings::new().with_budget(limit), Stop::new());
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = crate::blend(&b, &picked, cx);
        let work = scratch.charged();
        made.map(|made| {
            let Done { body, report, .. } = made.done;
            let faces: Vec<_> = body.faces().map(|f| (f.id(), f.surface())).collect();
            let edges: Vec<_> = body.edges().map(|e| (e.id(), e.shape())).collect();
            (format!("{faces:?} {edges:?}"), report.warnings, work)
        })
    };
    let whole = within(u64::MAX).unwrap();
    let work = whole.2;
    for limit in (0..20).map(|k| work * k / 20) {
        let kind = within(limit).err().map(|e| e.kind());
        assert_eq!(kind, Some(ErrorKind::Exhausted), "{limit} of {work}");
    }
    assert_eq!(within(work).unwrap(), whole);
}

/// The upright of an L cut by 1 and its foot filled by 2, closed by a flat face, with the floor in three pieces
/// (the splits come out) and in one (none does): the reading of the splits and the blend after it are on one
/// budget. Each alone has enough in a limit that is one short of the two together.
#[test]
fn a_flat_corner_s_splits_and_its_blend_share_one_budget() {
    use crate::insert::{blend_as_split, blend_asked, unsplit_at_flats};
    use crate::plan::Earlier;

    let parts = [
        block([0.0; 3], [30.0, 20.0, 10.0]),
        block([0.0, 0.0, 10.0], [10.0, 20.0, 20.0]),
    ];
    let whole = with_cx(|cx| boolean(&parts[0], &parts[1], BooleanOp::Union, cx))
        .unwrap()
        .body;
    let pieces = [11.0, 10.5].into_iter().fold(whole.clone(), |b, x| {
        split(&b, 10.0, [x, 0.0, 0.0], [1.0, 0.0, 0.0])
    });
    assert_eq!((whole.faces().len(), pieces.faces().len()), (8, 10));
    let opts = BlendOptions {
        mixed_chamfers: crate::MixedChamfers::Flat,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let go = Stop::new();
    for (b, splits) in [(&pieces, true), (&whole, false)] {
        let cut = |at: [f64; 3], d: f64| BlendAsk {
            edges: vec![near(b, at)],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let picked = [cut([10.0, 0.0, 20.0], 1.0), cut([10.0, 10.0, 10.0], 2.0)];
        // the reading alone
        let mut budget = Budget::unlimited();
        let clean = with_cx(|cx| unsplit_at_flats(b, &picked, &opts, &mut budget, cx)).unwrap();
        let read = budget.charged();
        assert_eq!(clean.is_some(), splits);
        assert!(read > 0);
        // the whole blend, or what is blended after the reading
        let run = |limit: u64, after: bool, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let made = match &clean {
                _ if !after => blend_asked(b, &picked, &opts, Earlier::default(), cx),
                Some(c) => blend_asked(&c.body, &c.asks, &opts, Earlier::default(), cx),
                None => blend_as_split(b, &picked, &opts, Earlier::default(), cx),
            };
            made.map(|made| {
                let Done { body, report, .. } = made.done;
                let faces: Vec<_> = body.faces().map(|f| (f.id(), f.surface())).collect();
                let edges: Vec<_> = body.edges().map(|e| (e.id(), e.shape())).collect();
                let n = [
                    body.faces().len(),
                    body.edges().len(),
                    body.vertices().len(),
                ];
                (n, format!("{faces:?} {edges:?}"), report.work)
            })
        };
        let free = run(u64::MAX, false, &go).unwrap();
        let rest = run(u64::MAX, true, &go).unwrap();
        assert_eq!(free.0, [11, 25, 16]);
        assert_eq!((&free.1, free.2), (&rest.1, read + rest.2));
        // the least limit the blend after the reading is made on
        let (mut short, mut enough) = (0, rest.2);
        assert_eq!(run(enough, true, &go).unwrap(), rest);
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if run(mid, true, &go).is_ok() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        assert_eq!(run(read + enough, false, &go).unwrap(), free);
        for limit in [0, read - 1, read, enough, read + enough - 1] {
            let got = run(limit, false, &go).map(|m| m.0);
            assert!(
                matches!(&got, Err(e) if e.kind() == ErrorKind::Exhausted),
                "{limit} of {read} and {enough}, splits {splits}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = run(u64::MAX, false, &stop).err().map(|e| e.kind());
        assert_eq!(got, Some(ErrorKind::Cancelled));
    }
}

/// Either of the two may be the spline, in either order of asking.
#[test]
fn either_piece_may_be_the_spline() {
    let (b, picks, upper) = split_wall();
    let lower = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)) && f.id() != upper)
        .unwrap()
        .id();
    for face in [upper, lower] {
        for picks in [picks, [picks[1], picks[0]]] {
            assert!(plain(&refitted(&b, face, 0.0, None), &picks).is_some());
        }
    }
}

/// A proof of the distance from where two faces meet is, once one of them has moved, one of
/// the distance from each; the others keep their claim, and what is sampled or stated stays
/// that. Every bound grows by the move.
#[test]
fn a_record_takes_in_how_far_its_face_moved() {
    let by = Length::from_mm(1e-6);
    let cert = |claim| Cert {
        claim,
        bound: Length::from_mm(2e-6),
        method: Method::Interval,
        reads: Reads::NONE,
    };
    let moved = |basis| {
        let rec = Recorded {
            basis,
            ..stated(3e-6)
        };
        let got = farther(&rec, by).unwrap();
        let acc = got.acc.length().mm();
        assert!((4e-6..4.000_001e-6).contains(&acc), "{acc}");
        got.basis
    };
    for (from, to) in [
        (Claim::CurveToIntersection, Claim::CurveOnSurfaces),
        (Claim::CurveOnSurfaces, Claim::CurveOnSurfaces),
        (Claim::PcurveOnSurface, Claim::PcurveOnSurface),
    ] {
        for proved in [true, false] {
            let wrap = if proved {
                Basis::Certified
            } else {
                Basis::Unproven
            };
            let got = moved(wrap(cert(from)));
            let (Basis::Certified(c) | Basis::Unproven(c)) = got else {
                panic!("{got:?}");
            };
            assert_eq!(matches!(got, Basis::Certified(_)), proved);
            assert_eq!(c.claim, to);
            assert!((3e-6..3.000_001e-6).contains(&c.bound.mm()));
        }
    }
    let sampled = Basis::Sampled {
        owed: Owed::RibTrace,
    };
    for basis in [Basis::Stated, Basis::Measured, sampled] {
        assert_eq!(moved(basis), basis);
    }
}

/// The pin keys the vertices whose splits stay by the picks they hold (`splits_out_at`'s
/// `only`, a set of pick places); scx keys them by the vertex, as the pin's doc states its rule
/// (a vertex with another edge of the body is a corner and keeps its splits). Here the two
/// agree: a cylinder r 10, h 10, its seam at A = (0, -10, 10), every face split through its
/// axis by x = 0, with a triangular prism on its top whose corner is at B = (0, 10, 10). The
/// two halves of the top's rim both run from A to B. B has the prism's edges, so its splits
/// stay. A has only splits beside the picks, but the wall's two halves also meet at B's split,
/// which stays, so the merge leaves A's wall split, A holds, and nothing comes out: the body
/// is blended as it is, as the pin blends it (its pair {both halves} is held at B, so at A).
/// The keys differ only where the faces beside the picks do not meet again at the other
/// vertex; no case has that.
#[test]
fn a_split_kept_at_one_end_of_two_picks_holds_the_other_end_too() {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let cyl = with_cx(|cx| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
        scx_make::cylinder(&f, Length::from_mm(10.0), Length::from_mm(10.0), cx)
    })
    .unwrap()
    .body;
    let all: Vec<FaceId> = cyl.faces().map(scx_brep::Face::id).collect();
    let tool = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let halves = with_cx(|cx| split_faces(&cyl, &all, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(0.0, 10.0), p(-2.0, 7.0), p(2.0, 7.0)];
    let outline: Vec<Segment> = (0..3)
        .map(|i| Segment::Line {
            start: corners[i],
            end: corners[(i + 1) % 3],
        })
        .collect();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let on_top = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let prism = scx_testkit::bodies::made::extrude(
        &region,
        &on_top,
        scx_testkit::bodies::made::Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &doc,
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&halves, &prism, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let picks = [near(&b, [-10.0, 0.0, 10.0]), near(&b, [10.0, 0.0, 10.0])];
    let at = |q: [f64; 3]| Point3::new(q[0], q[1], q[2]);
    let (a, bv) = (at([0.0, -10.0, 10.0]), at([0.0, 10.0, 10.0]));
    // both halves run from A to B
    for e in picks {
        let mut ends: Vec<Point3> = b
            .edge(e)
            .unwrap()
            .ends()
            .iter()
            .map(|v| b.vertex(*v).unwrap().point())
            .collect();
        ends.sort_by(|p, q| p.y.total_cmp(&q.y));
        assert!((ends[0] - a).length() < 1e-9, "{ends:?}");
        assert!((ends[1] - bv).length() < 1e-9, "{ends:?}");
    }
    // A has only splits beside the picks (the wall's and the top's, each between two faces on
    // one surface); B has the prism's edges too
    let others = |q: Point3| {
        let v = b
            .vertices()
            .find(|v| (v.point() - q).length() < 1e-9)
            .unwrap();
        v.edges()
            .filter(|e| !picks.contains(&e.id()))
            .map(|e| {
                let mut s = e.fins().map(|f| b.face(f.face).unwrap().surface().clone());
                s.next() == s.next()
            })
            .collect::<Vec<bool>>()
    };
    assert_eq!(others(a), vec![true, true]);
    assert!(others(bv).contains(&false));
    assert!(plain(&b, &picks).is_none());
}

/// Row `PF9744`: the bends either side of a vertex are read on the caller's allowance: a spent one and a stop
/// end the reading, never join the edges, and an edge that is not read keeps the vertex.
#[test]
fn a_bend_not_read_joins_nothing() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let tube =
        with_cx(|cx| scx_make::cylinder(&f, Length::from_mm(5.0), Length::from_mm(10.0), cx))
            .unwrap()
            .body;
    let rims: Vec<_> = (tube.edges())
        .filter(|e| e.fins().map(|x| x.face).collect::<BTreeSet<_>>().len() == 2)
        .map(scx_brep::Edge::id)
        .collect();
    let both = [rims[0], rims[1]];
    let ask = |edges, limit, stop: &Stop| {
        super::turns_over(&tube, edges, 0.01, &mut Budget::new(limit), stop)
    };
    let go = Stop::new();
    assert_eq!(ask(both, 1_000_000, &go), Ok(false));
    assert_eq!(
        ask([rims[0], EdgeId::from_raw(9999)], 1_000_000, &go),
        Ok(true)
    );
    assert!(matches!(ask(both, 0, &go), Err(InsertError::Exhausted(_))));
    let set = Stop::new();
    set.set();
    assert_eq!(ask(both, 1_000_000, &set), Err(InsertError::Stopped));
}

/// Row `PF13149`: a round's pick in many pieces, across a narrow flat from another, is one edge with them, read
/// at a price that grows as the pieces do; a long spline among the picks is paid for by its poles, and what
/// ends the read is told as itself.
#[test]
fn a_pick_in_many_pieces_is_read_at_the_price_of_its_pieces() {
    let doc = Document::default();
    let corners = [
        [3.6, 0.0],
        [25.0, 0.0],
        [25.0, 25.0],
        [0.0, 25.0],
        [0.0, 3.5],
        [1.1, 0.9],
        [2.3, 0.3],
    ];
    let sides = (0..7).map(|i| {
        let [a, b] = [corners[i], corners[(i + 1) % 7]];
        let at = |p: [f64; 2]| scx_num::vector2d::Point2::new(p[0], p[1]);
        scx_planar::Segment::line(at(a), at(b))
    });
    let region = scx_planar::Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
    let whole = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    let used = [16_u32, 64].map(|n| {
        let mut body = whole.clone();
        for i in 1..n {
            let z = 20.0 * f64::from(i) / f64::from(n);
            let e = near(&body, [0.0, 3.5, 0.5 * (z + 20.0)]);
            let t = {
                let edge = body.edge(e).unwrap();
                let EdgeShape::Curve { interval, .. } = edge.shape() else {
                    unreachable!()
                };
                let (a, b) = (edge.start().point().z, edge.end().point().z);
                interval.min() + (z - a) / (b - a) * (interval.max() - interval.min())
            };
            body = with_cx(|cx| scx_local::split_edge(&body, e, t, cx))
                .unwrap()
                .done
                .body;
        }
        let pieces: BTreeSet<_> = (0..n)
            .map(|i| {
                near(
                    &body,
                    [0.0, 3.5, 20.0 * (f64::from(i) + 0.5) / f64::from(n)],
                )
            })
            .collect();
        assert_eq!(pieces.len(), n as usize);
        let edges = pieces
            .iter()
            .copied()
            .chain([near(&body, [1.1, 0.9, 10.0])]);
        let asks = [BlendAsk {
            edges: edges.collect(),
            size: radius(6.0),
            section: Section::Circle,
        }];
        let run = super::Run {
            pieces: pieces.iter().map(|&e| (e, 0)).collect(),
            at: BTreeSet::new(),
            ends: None,
        };
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let got = super::across_from_one(&body, &asks, &run, &mut budget, &cx);
            (got.map_err(|e| e.kind()), budget.used())
        };
        let (got, used) = read(u64::MAX, &Stop::new());
        assert_eq!(got, Ok(true));
        assert_eq!(read(used, &Stop::new()).0, Ok(true));
        assert_eq!(read(used - 1, &Stop::new()).0, Err(ErrorKind::Exhausted));
        let stop = Stop::new();
        stop.set();
        assert_eq!(read(u64::MAX, &stop).0, Err(ErrorKind::Cancelled));
        used
    });
    assert!(used[1] > used[0] && used[1] <= 4 * used[0], "{used:?}");
}
