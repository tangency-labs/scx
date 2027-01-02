// Written for solidcorex. Apache-2.0.

//! What the plan takes for a round of a rim and for its circle, and what all of it is charged.
//! The bodies are those of `tests/rims_touch_once.rs`, where the volumes are held.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::{Mutex, PoisonError};

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::units::Length;

use super::*;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// After how many more cuts each stop, by its address, is set.
static STOP_AFTER: Mutex<Vec<(usize, u32)>> = Mutex::new(Vec::new());

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop).addr()
}

/// `stop` set once `cuts` more regions are taken away; never at 0.
fn stop_after(cuts: u32, stop: &Stop) {
    let mut all = STOP_AFTER.lock().unwrap_or_else(PoisonError::into_inner);
    all.retain(|(of, _)| *of != key(stop));
    if cuts > 0 {
        all.push((key(stop), cuts));
    }
}

/// A region is taken away.
pub(super) fn cut_made(stop: &Stop) {
    let mut all = STOP_AFTER.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some((_, left)) = all.iter_mut().find(|(of, _)| *of == key(stop)) {
        *left = left.saturating_sub(1);
        if *left == 0 {
            stop.set();
        }
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>, &Stop) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx, &stop)
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx, _| boolean(a, b, op, cx)).unwrap().body
}

fn block(at: [f64; 3], sides: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx, _| scx_make::block(&at, sides.map(mm), cx))
        .unwrap()
        .body
}

/// The ball of radius `10 sqrt 2` about the origin, less all past 10 along each of `sides`.
fn part(sides: &[Vec3]) -> Brep {
    let at = Frame::new(ORIGIN, Vec3::X, -Vec3::Z).unwrap();
    let mut b = with_cx(|cx, _| sphere(&at, mm(200.0_f64.sqrt()), cx))
        .unwrap()
        .body;
    for n in sides {
        let at = |x: f64| if x > 0.5 { 10.0 } else { -20.0 };
        b = cut(
            &b,
            &block([at(n.x), at(n.y), at(n.z)], [40.0; 3]),
            BooleanOp::Subtract,
        );
    }
    b
}

/// What `b` has of the rim at 10 along `n`: the edges between the plane there and the ball.
fn rim(b: &Brep, n: Vec3) -> Vec<EdgeId> {
    let flat = |f: FaceId| {
        let (at, out) = b.face(f).unwrap().outward_flat()?;
        Some((out - n).length() < 1e-9 && ((at - ORIGIN).dot(n) - 10.0).abs() < 1e-9)
    };
    let ball = |f: FaceId| matches!(surface(b, f), Some(Surface::Sphere(_)));
    b.edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces.iter().any(|f| flat(*f) == Some(true)) && faces.iter().any(|f| ball(*f))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn rounded(b: &Brep, n: Vec3) -> Brep {
    with_cx(|cx, _| crate::blend(b, &[round(rim(b, n), 1.0)], cx))
        .unwrap()
        .done
        .body
}

/// `asks` planned on `grant` units: whether they are this case, and what it took.
fn planned(b: &Brep, asks: &[BlendAsk], grant: u64) -> (Result<bool, PlanError>, u64) {
    let mut budget = Budget::new(grant);
    let acc = Accuracy::new(b.resolution().approx()).unwrap();
    let got = plan(b, asks, acc, &mut budget, &Stop::new());
    (got.map(|rims| rims.is_some()), budget.used())
}

/// `asks` built on `grant` units, the stop set after `cuts` cuts (never at 0): whether they were built,
/// and what it took, which the scratch and the report say too.
fn built(b: &Brep, asks: &[BlendAsk], grant: u64, cuts: u32) -> (Result<bool, ErrorKind>, u64) {
    with_cx(|cx, stop| {
        stop_after(cuts, stop);
        let mut budget = Budget::new(grant);
        let got = first(b, asks, &BlendOptions::default(), &mut budget, cx);
        stop_after(0, stop);
        assert_eq!(cx.scratch.charged(), budget.used());
        assert_eq!(cx.scratch.unreported(), 0);
        if let Ok(Some(got)) = &got {
            assert_eq!(got.done.report.work, budget.used());
        }
        let got = got.map(|got| got.is_some()).map_err(|e| e.kind());
        (got, budget.used())
    })
}

/// An end whose place is not told while the cap's rim is rounded is the blend's answer, the cause of the
/// pick's own refusal: no other way is tried for the rim.
#[test]
fn an_unread_end_on_the_cap_is_told_of_the_rim_asked() {
    use crate::end_unread::with_unread_pass;
    let b = rounded(&part(&[Vec3::Z, Vec3::Y]), Vec3::Z);
    let ask = round(rim(&b, Vec3::Y), 1.0);
    let run = |unread| {
        with_cx(|cx, stop| {
            with_unread_pass(stop, unread, || {
                crate::blend(&b, std::slice::from_ref(&ask), cx).map(|_| ())
            })
        })
    };
    let (got, passes) = run(None);
    assert_eq!(got, Ok(()));
    assert!(passes >= 1);
    for k in 0..passes {
        let (got, came) = run(Some(k));
        let Err(InsertError::RunOutDefect { edge, cause }) = got else {
            panic!("{k}: {got:?}");
        };
        assert!(ask.edges.contains(&edge), "{k}: {edge:?}");
        assert!(
            matches!(&*cause, crate::RunOutWhy::Blend(e) if e.is_final()),
            "{k}: {cause:?}"
        );
        assert_eq!(came, k + 1);
    }
}

/// Pockets in the rim's plane and an edge of its loop on a plane wall, which makes it no such rim: every
/// use of the face is paid for before that is known, and so are the picks before one that is no rim.
#[test]
fn a_miss_found_late_is_paid_for_and_stopped() {
    let mut b = rounded(&part(&[Vec3::Z, Vec3::Y]), Vec3::Z);
    for k in 0..9_u8 {
        let at = [f64::from(k % 3) - 4.0, 9.0, f64::from(k / 3) - 4.0];
        b = cut(&b, &block(at, [0.5, 2.0, 0.5]), BooleanOp::Subtract);
    }
    let good = round(rim(&b, Vec3::Y), 1.0);
    assert_eq!(
        planned(&b, std::slice::from_ref(&good), u64::MAX).0,
        Ok(true)
    );
    let walled = cut(
        &b,
        &block([8.0, -20.0, -20.0], [20.0, 40.0, 40.0]),
        BooleanOp::Subtract,
    );
    let late = round(rim(&walled, Vec3::Y), 1.0);
    // a rim of the pockets' own after the good one
    let other = b
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    let picks = [good, round(vec![other], 1.0)];
    for (b, asks, least) in [
        (&walled, std::slice::from_ref(&late), 36),
        (&b, &picks[..], 3),
    ] {
        let (got, all) = planned(b, asks, u64::MAX);
        assert_eq!(got, Ok(false));
        assert!(all > least, "{all}");
        assert_eq!(planned(b, asks, all), (Ok(false), all));
        for grant in 0..all {
            let (got, used) = planned(b, asks, grant);
            assert!(
                matches!(got, Err(PlanError::Exhausted(_))),
                "{grant} of {all}"
            );
            assert!(used > grant);
        }
        let stop = Stop::new();
        stop.set();
        let acc = Accuracy::new(b.resolution().approx()).unwrap();
        let mut budget = Budget::unlimited();
        let got = plan(b, asks, acc, &mut budget, &stop);
        assert!(matches!(got, Err(PlanError::Stopped)));
        assert_eq!(budget.used(), 0);
    }
}

/// A region that would take a pin's foot away is not built, and what it took to know is paid for; two
/// rims are paid for within the grant; and a stop set after either of their cuts ends the blend.
#[test]
fn a_route_given_up_and_a_later_rim_are_on_one_balance() {
    let one = rounded(&part(&[Vec3::Z, Vec3::Y]), Vec3::Z);
    let at = Frame::new(Point3::new(9.5, 8.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let pin = with_cx(|cx, _| scx_make::cylinder(&at, mm(0.3), mm(5.0), cx))
        .unwrap()
        .body;
    let pinned = cut(&one, &pin, BooleanOp::Union);
    let up = [round(rim(&pinned, Vec3::Y), 1.0)];
    let cube = rounded(&part(&[Vec3::Z, Vec3::Y, Vec3::X]), Vec3::Z);
    let two = [Vec3::Y, Vec3::X].map(|n| round(rim(&cube, n), 1.0));
    for (b, asks, builds) in [(&pinned, &up[..], false), (&cube, &two[..], true)] {
        let (got, all) = built(b, asks, u64::MAX, 0);
        assert_eq!(got, Ok(builds));
        let (_, read) = planned(b, asks, u64::MAX);
        assert!(all > 100 * read, "{all}, of it {read} to plan");
        // a step of the cuts may take a share of what is left, so less is done on less, and more grants
        // than one may stand at the edge: halving ends at a grant that is short beside one that is
        // enough, and wherever an answer is given it took no more than the grant
        let (mut short, mut enough) = (0, all);
        while enough - short > 1 {
            let grant = short.midpoint(enough);
            let (got, used) = built(b, asks, grant, 0);
            if got == Ok(builds) {
                assert!(used <= grant, "{used} on {grant}");
                enough = grant;
            } else {
                assert_eq!(got, Err(ErrorKind::Exhausted), "{grant} of {all}");
                assert!(used > grant, "{used} on {grant}");
                short = grant;
            }
        }
        assert!(short > read, "{short}, {read} to plan");
        for grant in (0..12).map(|k| short * k / 12).chain([read]) {
            let (got, used) = built(b, asks, grant, 0);
            assert_eq!(got, Err(ErrorKind::Exhausted), "{grant} of {all}");
            assert!(used > grant);
        }
        for cuts in 1..=u32::try_from(asks.len()).unwrap() {
            let (got, used) = built(b, asks, u64::MAX, cuts);
            assert_eq!(got, Err(ErrorKind::Cancelled), "after {cuts} cuts");
            assert!(used < all, "after {cuts} cuts");
        }
    }
}

/// A torus is the round of a rim of the ball only where it touches that ball, the ball and a plane it ends
/// on beside it: not one that touches the ball as well and rounds a cylinder's rim, nor one of a ball
/// that is displaced and larger by less than a zone each but by more together.
#[test]
fn a_torus_that_touches_the_ball_is_not_enough() {
    let one = rounded(&part(&[Vec3::Z, Vec3::Y]), Vec3::Z);
    let torus = |b: &Brep| {
        b.faces()
            .find_map(|f| match f.surface() {
                Surface::Torus(t) => Some((f.id(), *t)),
                _ => None,
            })
            .unwrap()
    };
    let (f, t) = torus(&one);
    let zone = one.resolution().zone().mm();
    let is = |b: &Brep, f, ball: &Sphere| {
        rounds_a_rim(b, f, ball, zone, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .is_some()
    };
    let ball = |off: f64, more: f64| {
        let at = Frame::new(ORIGIN + Vec3::X * off, Vec3::Z, Vec3::X).unwrap();
        Sphere::new(at, mm(200.0_f64.sqrt() + more), Sense::Forward).unwrap()
    };
    let off = 0.6 * zone;
    assert!(is(&one, f, &ball(0.0, 0.0)));
    assert!(is(&one, f, &ball(off, 0.0)));
    assert!(is(&one, f, &ball(0.0, off)));
    assert!(!is(&one, f, &ball(off, off)));

    let post = with_cx(|cx, _| {
        let wide = mm(t.major().mm() + t.minor().mm());
        scx_make::cylinder(&Frame::WORLD, wide, mm(10.0), cx)
    })
    .unwrap()
    .body;
    let top = post
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if c.frame().origin().z > 9.0)
        })
        .unwrap()
        .id();
    let post = with_cx(|cx, _| crate::blend(&post, &[round(vec![top], 1.0)], cx))
        .unwrap()
        .done
        .body;
    let (g, u) = torus(&post);
    assert!((u.major().mm() - t.major().mm()).abs() < 1e-9);
    assert!(u.frame().origin().distance(t.frame().origin()) < 1e-9);
    assert!(!is(&post, g, &ball(0.0, 0.0)));

    // the picked arcs against the circle of a ball displaced along their plane, larger, and both
    let asks = [round(rim(&one, Vec3::Y), 1.0)];
    let on = |off: f64, more: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let rims = picks(&one, &asks, zone, &mut budget, &stop).unwrap();
        let mut rim = rims.unwrap().pop().unwrap();
        (rim.ball, rim.out) = (ball(off, more), Vec3::Y);
        rim.at = Point3::new(0.0, 10.0, 0.0);
        on_circle(&one, &rim, zone, &mut budget, &stop)
            .unwrap()
            .is_some()
    };
    assert!(on(0.0, 0.0) && on(off, 0.0) && on(0.0, off));
    assert!(!on(off, off));
}

/// A plane ends a tube only where the whole circle the torus draws there is within a zone of it, by the
/// axes it stores: one a little short of square lifts the circle's far side, by 1e-9 mm on a radius of
/// 1e6 mm, and past the zone where the plane is near its end. On either side of the torus.
#[test]
fn a_plane_ends_a_tube_by_the_axes_the_torus_stores() {
    let zone = scx_num::units::Resolution::default().zone().mm();
    let torus = |x: Vec3| {
        let at = Frame::from_axes(ORIGIN, x, Vec3::Z).unwrap();
        Torus::new(at, mm(1e6), mm(1.0), Sense::Forward).unwrap()
    };
    let (square, leaning) = (torus(Vec3::X), torus(Vec3::new(1.0, 0.0, 1e-15)));
    for side in [1.0, -1.0] {
        let ends = |t: &Torus, z: f64| {
            let plane = (Point3::new(0.0, 0.0, side * z), Vec3::Z * side);
            ends_tube(t, plane, zone)
        };
        assert!(ends(&square, 1.0) && ends(&leaning, 1.0));
        assert!(ends(&square, 1.0 + 9.9995e-6), "{side}");
        assert!(!ends(&leaning, 1.0 + 9.9995e-6), "{side}");
        assert!(!ends(&square, 1.0 + 1.00005e-5));
        assert!(!ends(&leaning, 1.0 + 1.00005e-5));
        // the plane of the other side
        assert!(!ends(&square, -1.0));
    }
    // a plane along the axis ends nothing
    assert!(!ends_tube(&square, (ORIGIN + Vec3::X, Vec3::X), zone));
}

/// The circle a far plane gives is not taken for the ball's: with its origin 1e8 mm along it, the height
/// is 4.5e-9 mm short, and that near the pole the circle by three zones. Measured against what is
/// computed the same way it would be off by nothing. The same plane told from near by is sure.
#[test]
fn a_plane_told_from_far_away_leaves_its_circle_unsure() {
    let r = 1000.0;
    let at = Frame::new(ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = Sphere::new(at, mm(r), Sense::Forward).unwrap();
    let zone = scx_num::units::Resolution::default().zone().mm();
    let frame = |at: Point3| Frame::new(at, Vec3::new(0.6, 0.0, 0.8), Vec3::Y).unwrap();
    // the rim made of the numbers as they come: its height, foot and radius
    let rim = |at: Point3| {
        let out = Vec3::from(frame(at).z());
        let h = (at - ORIGIN).dot(out);
        let foot = frame(ORIGIN + out * h);
        (
            h,
            Circle::new(foot, mm(((r - h) * (r + h)).sqrt()), Sense::Forward).unwrap(),
        )
    };
    let far = Point3::new(80_000_599.999_994, 0.0, -59_999_200.000_008);
    let (h, c) = rim(far);
    let near = ORIGIN + Vec3::from(frame(ORIGIN).z()) * h;
    let out = Vec3::from(frame(ORIGIN).z());
    let sure = Common::of(&ball, near, out).unwrap();
    assert!(off_circle(&rim(near).1, &sure) < 0.1 * zone);
    // (either no circle or one too wide)
    let unsure = Common::of(&ball, far, out).is_none_or(|on| off_circle(&c, &on) > zone);
    assert!(unsure);
    // at the pole, and past it
    for h in [r, r + 1.0] {
        assert!(Common::of(&ball, ORIGIN + out * h, out).is_none(), "{h}");
    }
}

/// A history is paid for by all it tells, of every kind and not of the faces alone, and by each pick for
/// each time the round is named; it ends where the grant does, and at a stop.
#[test]
fn a_history_is_paid_for_before_it_is_walked() {
    let b = part(&[Vec3::Z]);
    let (face, edge) = (
        b.faces().next().unwrap().id(),
        b.edges().next().unwrap().id(),
    );
    let made = Origin::Operand(Operand::from_raw(1), Entity::Face(face));
    let long = |n: usize| {
        let mut c = Changes::default();
        c.edges.created = vec![(edge, scx_brep::Origins::new(vec![Origin::Free])); n];
        c.faces.created = vec![(face, scx_brep::Origins::new(vec![made])); 2];
        c
    };
    let all = |n: usize, picks: usize| {
        let mut budget = Budget::unlimited();
        let size = history(&long(n), (Some(face), picks), &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), size as u64);
        size
    };
    assert!(all(5000, 1) - all(50, 1) >= 4950);
    assert_eq!(all(50, 300) - all(50, 1), 2 * 299);
    let whole = all(5000, 300) as u64;
    for grant in [0, 1, whole / 2, whole - 1] {
        let mut budget = Budget::new(grant);
        let got = history(&long(5000), (Some(face), 300), &mut budget, &Stop::new());
        assert!(matches!(got, Err(PlanError::Exhausted(_))), "{grant}");
    }
    // a face of many picks named by 40 later ones is written out for each of them
    let picks = (b.edges().map(|e| Origin::Edge(e.id()))).cycle().take(300);
    let origins = scx_brep::Origins::new(picks.collect());
    let wide = origins.as_slice().len();
    let mut before = Changes::default();
    before.faces.created = vec![(face, origins)];
    let mut next = Changes::default();
    let of = scx_brep::Origins::new(vec![Origin::Face(face)]);
    next.edges.created = vec![(edge, of); 40];
    let mut budget = Budget::unlimited();
    expansion(&Stood::of(&before), &next, &mut budget, &Stop::new()).unwrap();
    assert!(wide > 1 && budget.used() == 40 * wide as u64);
    // and so it is where a merge tells of that face too
    before.faces.merged = vec![scx_brep::Merge {
        survivor: face,
        absorbed: Vec::new(),
        taken: vec![Origin::Free],
    }];
    let mut budget = Budget::unlimited();
    expansion(&Stood::of(&before), &next, &mut budget, &Stop::new()).unwrap();
    assert_eq!(budget.used(), 40 * wide as u64);
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let got = history(&long(5000), (Some(face), 300), &mut budget, &stop);
    assert!(matches!(got, Err(PlanError::Stopped)) && budget.used() == 0);
}

/// Composing two edits puts the pieces of a split in order by their outlines, the face they were cut
/// from among them where it is still there: each use is paid for first, though the edits tell of one
/// face alone; it ends where the grant does, and at a stop.
#[test]
fn the_outlines_of_a_split_are_paid_for_before_they_are_read() {
    let mut b = part(&[Vec3::Y]);
    let mut spent = Vec::new();
    for _ in 0..7 {
        for e in rim(&b, Vec3::Y) {
            let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
                panic!("{e:?}")
            };
            let middle = interval.mid();
            b = with_cx(|cx, _| scx_local::split_edge(&b, e, middle, cx))
                .unwrap()
                .done
                .body;
        }
        let uses = |f: FaceId| b.face(f).unwrap().uses().count();
        let old = b
            .faces()
            .map(scx_brep::Face::id)
            .max_by_key(|f| uses(*f))
            .unwrap();
        let new = b
            .faces()
            .map(scx_brep::Face::id)
            .min_by_key(|f| uses(*f))
            .unwrap();
        let before = Changes::default();
        let mut next = Changes::default();
        next.faces.replaced = vec![(old, scx_brep::Touch::Geometry)];
        let from = scx_brep::Origins::new(vec![Origin::Face(old)]);
        next.faces.created = vec![(new, from)];
        let stood = Stood::of(&before);
        let read = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let got = outlines((&before, &stood), &next, &b, &mut budget, stop);
            (got, budget.used())
        };
        let (got, all) = read(u64::MAX, &Stop::new());
        got.unwrap();
        assert_eq!(all, 2 * (uses(old) + uses(new)) as u64);
        for grant in [0, 1, all / 2, all - 1] {
            let (got, _) = read(grant, &Stop::new());
            assert!(matches!(got, Err(PlanError::Exhausted(_))), "{grant}");
        }
        assert!(read(all, &Stop::new()).0.is_ok());
        let stop = Stop::new();
        stop.set();
        let (got, used) = read(u64::MAX, &stop);
        assert!(matches!(got, Err(PlanError::Stopped)) && used == 0);
        spent.push(all);
    }
    assert!(spent[6] > spent[0] + 200, "{spent:?}");
}

/// A second rim in many arcs, in a part with many pockets clear of it: what is done after the cut is
/// paid for by the arc, a stop set there is heard, and so is the end of the grant.
#[test]
fn a_rim_in_many_arcs_is_paid_for_after_its_cut() {
    let mut b = rounded(&part(&[Vec3::Z, Vec3::Y]), Vec3::Z);
    for k in 0..9_u8 {
        let at = [f64::from(k % 3) - 4.0, 9.0, f64::from(k / 3) - 4.0];
        b = cut(&b, &block(at, [0.5, 2.0, 0.5]), BooleanOp::Subtract);
    }
    let mut spent = Vec::new();
    for _ in 0..6 {
        for e in rim(&b, Vec3::Y) {
            let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
                panic!("{e:?}")
            };
            let middle = interval.mid();
            b = with_cx(|cx, _| scx_local::split_edge(&b, e, middle, cx))
                .unwrap()
                .done
                .body;
        }
        let asks = [round(rim(&b, Vec3::Y), 1.0)];
        let arcs = asks[0].edges.len() as u64;
        let (got, all) = built(&b, &asks, u64::MAX, 0);
        assert_eq!(got, Ok(true), "{arcs} arcs");
        let (got, cut) = built(&b, &asks, u64::MAX, 1);
        assert_eq!(got, Err(ErrorKind::Cancelled), "{arcs} arcs");
        assert!(cut < all);
        spent.push((arcs, all - cut));
        let (got, used) = built(&b, &asks, cut, 0);
        assert!(
            got == Err(ErrorKind::Exhausted) || used <= cut,
            "{arcs} arcs"
        );
    }
    let ((few, less), (many, more)) = (spent[0], spent[5]);
    assert!(many >= 16 * few, "{spent:?}");
    assert!(more - less >= 4 * (many - few), "{spent:?}");
}
