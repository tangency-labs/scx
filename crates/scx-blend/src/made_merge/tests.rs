// Written for solidcorex. Apache-2.0.
//! Strips of a block's top on nets of their own, merged across the edges between them (row
//! `PF6007`): each merge is proved on the surfaces the strips have by then.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::{BUDGET, InsertError, apart_paid, merged, share};

/// The block's length, its width and height 1.
const LONG: f64 = 3.0;

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// Whether `f` lies on the block's top.
fn on_top(f: Face<'_>) -> bool {
    f.bounding_box()
        .is_some_and(|b| b.min().z > 1.0 - 1e-3 && b.max().z < 1.0 + 1e-3)
}

fn top(b: &Brep) -> Vec<FaceId> {
    b.faces().filter(|f| on_top(*f)).map(Face::id).collect()
}

/// The block over `0..3` by `0..1` by `0..1`, and it with its top cut at `cuts`, in that order.
fn strips(cuts: &[f64]) -> (Brep, Brep) {
    let frame = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    let (ex, ez) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    with_cx(&Settings::new(), |cx| {
        let f = frame(Point3::new(0.0, 0.0, 0.0), ez, ex);
        let block = scx_make::block(&f, [LONG, 1.0, 1.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let mut cut = block.clone();
        for &x in cuts {
            let tool = Surface::Plane(Plane::new(frame(Point3::new(x, 0.0, 0.0), ex, ez)));
            cut = split_faces(&cut, &top(&cut), &[Tool::Surface(&tool)], cx)
                .unwrap()
                .body;
        }
        assert_eq!(top(&cut).len(), cuts.len() + 1);
        (block, cut)
    })
}

/// `b` with `f` on `net`.
fn put_on(b: &Brep, f: FaceId, net: NurbsSurface<3>) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, budget, stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The biquadratic net of the whole top, its parameters the coordinates, with a knot at each
/// end of `own`; past them it leaves the plane by up to `bend / 4` inside each span, and is
/// back on it all round that span.
fn bent([a, b]: [f64; 2], bend: f64) -> NurbsSurface<3> {
    let mut ends = vec![0.0, a, b, LONG];
    ends.dedup();
    let mut knots = vec![0.0];
    let mut points = Vec::new();
    for (k, x) in ends.iter().enumerate() {
        knots.extend([*x, *x]);
        let next = ends.get(k + 1);
        let row = |x: f64, lift: f64| [0.0, 0.5, 1.0].map(|y| [x, y, lift]);
        points.extend(row(*x, 1.0));
        if let Some(n) = next {
            let lift = if *x == a { 1.0 } else { 1.0 + bend };
            let mut r = row(0.5 * (x + n), 1.0);
            r[1][2] = lift;
            points.extend(r);
        }
    }
    knots.push(LONG);
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(points.len() / 3, 3, points).unwrap();
    NurbsSurface::new(KnotVector::new(2, knots).unwrap(), v, net, None).unwrap()
}

/// `cut` with every strip on a net of its own, the lowest one's leaving the plane past the strip
/// by `bend`; that strip and its ends in `x`.
fn on_nets(cut: &Brep, bend: f64) -> (Brep, FaceId, [f64; 2]) {
    let faces = top(cut);
    let lo = *faces.iter().min().unwrap();
    let ends = {
        let b = cut.face(lo).unwrap().bounding_box().unwrap();
        [b.min().x, b.max().x].map(|x| (x * 1e3).round() / 1e3)
    };
    let mut out = cut.clone();
    for f in faces {
        let net = if f == lo {
            bent(ends, bend)
        } else {
            let face = out.face(f).unwrap();
            face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap()
        };
        out = put_on(&out, f, net);
    }
    (out, lo, ends)
}

/// The settings a NURBS twin runs under: no geometry promotion.
fn settings(proofs: Proofs) -> Settings {
    Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true)
}

/// Three strips become the one top they are, whichever edge is taken first: the second merge is
/// over what the first gave the face.
#[test]
fn a_chain_of_strips_on_nets_is_one_face_in_either_order() {
    for cuts in [[1.0, 2.0], [2.0, 1.0]] {
        let (block, cut) = strips(&cuts);
        let (nets, ..) = on_nets(&cut, 0.0);
        let (out, _) = with_cx(&settings(Proofs::Prove), |cx| {
            merged(
                &block,
                nets,
                Changes::default(),
                (&mut [], &mut []),
                &mut Budget::unlimited(),
                cx,
            )
        })
        .unwrap();
        let left = top(&out);
        assert_eq!(left.len(), 1, "{cuts:?}");
        assert!(matches!(
            out.face(left[0]).unwrap().surface(),
            Surface::Nurbs(_)
        ));
        assert_eq!(out.faces().count(), 6, "{cuts:?}");
    }
}

/// The lowest strip's net bends by 1e-7 / 4 mm under its neighbours, on the plane all round each
/// of them: every edge lies on it, but not the faces, so it takes neither, first or second.
#[test]
fn a_net_that_bends_under_the_next_strip_does_not_take_it() {
    for cuts in [[1.0, 2.0], [2.0, 1.0]] {
        let (block, cut) = strips(&cuts);
        let (nets, lo, ends) = on_nets(&cut, 1e-7);
        let was = nets.face(lo).unwrap().surface().clone();
        let (out, _) = with_cx(&settings(Proofs::Prove), |cx| {
            merged(
                &block,
                nets,
                Changes::default(),
                (&mut [], &mut []),
                &mut Budget::unlimited(),
                cx,
            )
        })
        .unwrap();
        let face = out.face(lo).unwrap();
        assert_eq!(*face.surface(), was, "{cuts:?}");
        let b = face.bounding_box().unwrap();
        assert!((b.max().x - b.min().x - (ends[1] - ends[0])).abs() < 1e-3);
        assert!(top(&out).len() >= 2, "{cuts:?}");
    }
}

/// A strip on a plane takes a net's strip only where geometry may be promoted: the net's face
/// would come out analytic.
#[test]
fn a_plane_takes_a_net_s_strip_only_under_promotion() {
    let (block, cut) = strips(&[1.0, 2.0]);
    let mut nets = cut.clone();
    let faces = top(&cut);
    let lo = *faces.iter().min().unwrap();
    for f in faces.into_iter().filter(|f| *f != lo) {
        let net = {
            let face = nets.face(f).unwrap();
            face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap()
        };
        nets = put_on(&nets, f, net);
    }
    for promotes in [true, false] {
        let settings = Settings::new().with_geometry_promotion_disabled(!promotes);
        let (out, _) = with_cx(&settings, |cx| {
            merged(
                &block,
                nets.clone(),
                Changes::default(),
                (&mut [], &mut []),
                &mut Budget::unlimited(),
                cx,
            )
        })
        .unwrap();
        let plane = out.face(lo).unwrap();
        let b = plane.bounding_box().unwrap();
        assert!(matches!(plane.surface(), Surface::Plane(_)));
        let one = (b.max().x - b.min().x) > 1.5;
        assert_eq!(one, promotes);
    }
}

/// What [`merged`] gives for `nets` made of `block` within `budget`, which is charged.
fn within(block: &Brep, nets: &Brep, budget: &mut Budget) -> Result<Brep, InsertError> {
    with_cx(&settings(Proofs::Prove), |cx| {
        merged(
            block,
            nets.clone(),
            Changes::default(),
            (&mut [], &mut []),
            budget,
            cx,
        )
        .map(|(b, _)| b)
    })
}

/// The merges of a chain are charged to one budget, the operation's: a limit each of them fits in
/// alone, and the two together do not, ends the operation; it does not leave the strips split.
#[test]
fn a_chain_of_merges_is_held_to_the_operations_budget() {
    let spent = |cuts: &[f64]| {
        let (block, cut) = strips(cuts);
        let (nets, ..) = on_nets(&cut, 0.0);
        let mut budget = Budget::unlimited();
        let out = within(&block, &nets, &mut budget).unwrap();
        assert_eq!(top(&out).len(), 1, "{cuts:?}");
        (block, nets, budget.used())
    };
    let alone = [1.0, 2.0].map(|x| spent(&[x]).2);
    let (block, nets, both) = spent(&[1.0, 2.0]);
    let limit = both - 1;
    assert!(
        alone.iter().all(|a| (1..limit).contains(a)),
        "{alone:?} {both}"
    );
    assert!(within(&block, &nets, &mut Budget::new(both)).is_ok());
    let mut budget = Budget::new(limit);
    let got = within(&block, &nets, &mut budget);
    assert!(
        matches!(&got, Err(InsertError::Exhausted(x)) if x.limit == limit),
        "{got:?}"
    );
}

/// A candidate that is declined is charged too, and its work ends the operation where the budget
/// does not hold it.
#[test]
fn a_declined_merge_is_charged() {
    let (block, cut) = strips(&[1.0]);
    let (nets, ..) = on_nets(&cut, 1e-7);
    let mut budget = Budget::unlimited();
    let out = within(&block, &nets, &mut budget).unwrap();
    assert_eq!(top(&out).len(), 2);
    let used = budget.used();
    assert!(used > 1);
    let got = within(&block, &nets, &mut Budget::new(used - 1));
    assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
}

/// Work past its own cap is the candidate's to decline, work past the operation's budget ends
/// the operation, and so does a stop.
#[test]
fn a_candidates_cap_is_not_the_operations_end() {
    let stop = Stop::new();
    let work = |own: &mut Budget| (0..20).all(|_| own.charge(1).is_ok());
    let mut budget = Budget::new(100);
    assert!(!share(&mut budget, 10, &stop, work).unwrap());
    assert_eq!(budget.used(), 10);
    assert!(share(&mut budget, 50, &stop, work).unwrap());
    assert_eq!(budget.used(), 30);
    // a request of several units past a cap below what is left ends the candidate; past a cap of all that
    // is left, the operation
    let steps = |own: &mut Budget| own.charge(99).is_ok() && own.charge(3).is_ok();
    let mut budget = Budget::new(101);
    assert!(!share(&mut budget, 100, &stop, steps).unwrap());
    assert_eq!(budget.used(), 100);
    let got = share(&mut Budget::new(100), 100, &stop, steps);
    assert!(matches!(got, Err(InsertError::Exhausted(x)) if x.limit == 100));
    let mut budget = Budget::new(5);
    let got = share(&mut budget, 10, &stop, work);
    assert!(matches!(got, Err(InsertError::Exhausted(x)) if x.limit == 5));
    stop.set();
    let got = share(&mut Budget::new(100), 50, &stop, work);
    assert!(matches!(got, Err(InsertError::Stopped)));
    let got = share(&mut Budget::new(101), 100, &stop, steps);
    assert!(matches!(got, Err(InsertError::Stopped)));
}

/// A stop set inside the candidate's work is the answer, and what was done up to it is paid: below the cap, past the
/// cap alone, and past all the operation had. Without the stop the same work past its cap is declined, the cap paid.
#[test]
fn a_stop_inside_a_candidates_work_leaves_that_work_paid() {
    for (limit, cap, units, paid) in [
        (100, 90, 37, 37),
        (100, 90, 95, 90),
        (100, 100, 100, 100),
        (30, 90, 37, 37),
    ] {
        let stop = Stop::new();
        let mut budget = Budget::new(limit);
        let got = share(&mut budget, cap, &stop, |own| {
            let on = own.charge(units).is_ok();
            stop.set();
            on
        });
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        assert_eq!(budget.used(), paid, "{units} of {cap} of {limit}");
    }
    let (go, mut budget) = (Stop::new(), Budget::new(100));
    let got = share(&mut budget, 90, &go, |own| own.charge(95).is_ok());
    assert!(matches!(got, Ok(false)), "{got:?}");
    assert_eq!(budget.used(), 90);
}

/// Two nets of one plane, `n` points along u by 2 and 2 by `n` along v: 4n numbers, and `(n - 1)^2` cells
/// between their knots. The cells are paid before one is made, either net first, and past the limit none
/// is: the two are not compared. Nets with the same knots one way have no such grid and no limit.
#[test]
fn the_grid_two_nets_make_together_is_paid_for() {
    let net = |n: usize, m: usize, weight: Option<f64>| {
        let at = |n: usize| (0..n).map(move |i| i as f64 / (n - 1) as f64);
        let knots = |n| [vec![0.0], at(n).collect(), vec![1.0]].concat();
        let points = at(n)
            .flat_map(|u| at(m).map(move |v| [u, v, 0.0]))
            .collect();
        let weights = weight.map(|w| Net::new(n, m, vec![w; n * m]).unwrap());
        NurbsSurface::new(
            KnotVector::new(1, knots(n)).unwrap(),
            KnotVector::new(1, knots(m)).unwrap(),
            Net::new(n, m, points).unwrap(),
            weights,
        )
        .unwrap()
    };
    let go = Stop::new();
    let paid = |a: &NurbsSurface<3>, b: &NurbsSurface<3>, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let gap = apart_paid([a, b], a.domain(), &mut budget, stop);
        (gap, budget.used())
    };
    let read = |n: u64| 2 * (2 * n + (n + 2) + 4);
    // a cell: a patch of 2 x 2 from each, and for rational ones their products
    for (n, weight, cell) in [(40, None, 8), (40, Some(2.0), 64)] {
        let (a, b) = (net(n, 2, weight), net(2, n, None));
        let n = n as u64;
        let all = read(n) + (n - 1) * (n - 1) * cell;
        for (a, b) in [(&a, &b), (&b, &a)] {
            let (gap, used) = paid(a, b, u64::MAX, &go);
            assert!(gap.unwrap().unwrap() < 1e-12);
            assert_eq!(used, all);
            for short in [0, read(n), all - 1] {
                let (gap, _) = paid(a, b, short, &go);
                assert!(matches!(gap, Err(InsertError::Exhausted(_))), "{short}");
            }
            let stop = Stop::new();
            stop.set();
            let (gap, used) = paid(a, b, u64::MAX, &stop);
            assert!(matches!(gap, Err(InsertError::Stopped)) && used == 0);
        }
    }
    let n = 1000;
    let (a, b) = (net(n, 2, None), net(2, n, None));
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (gap, used) = paid(a, b, u64::MAX, &go);
        assert_eq!((gap.unwrap(), used), (None, read(n as u64)));
    }
    let (a, b) = (net(400, 400, None), net(400, 401, None));
    let (gap, used) = paid(&a, &b, u64::MAX, &go);
    assert!(gap.unwrap().unwrap() < 1e-12 && used > BUDGET, "{used}");
}
