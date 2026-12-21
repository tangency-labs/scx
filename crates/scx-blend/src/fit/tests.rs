// Written for solidcorex. Apache-2.0.
//! Where the largest size on a blend's faces is bound (#24997).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{Feet, FitKind, STEPS, Sized, Touch, largest_size_on_its_faces, least_meeting};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The wall `[0, 30] x [0, 2] x [0, 10]`.
fn wall() -> Brep {
    let doc = Document::default();
    let c = [[0.0, 0.0], [30.0, 0.0], [30.0, 2.0], [0.0, 2.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// A round 3 on one top edge of the 2-wide wall: its rail on the top runs off at the far top
/// edge (y = 0) at radius 2, and the fit names the top face and a point of that edge.
#[test]
fn the_fit_names_the_face_and_the_boundary_point_its_rail_reaches() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let Some(Sized::Fit(fit, site, _)) = largest_size_on_its_faces(
        Feet::Proved,
        &b,
        e,
        &ball,
        FitKind::Radius,
        3.0,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap() else {
        panic!("no fit");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let top = b.edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0))).unwrap();
    assert!(top.fins().any(|f| f.face == site.face));
    assert!(b.edge(e).unwrap().fins().any(|f| f.face == site.face));
    let at = site.at.unwrap();
    assert!(at.y.abs() < 1e-9 && (at.z - 10.0).abs() < 1e-9, "{at:?}");
    assert!((0.0..=30.0).contains(&at.x), "{at:?}");
}

/// The pin's `only` (`LargestSizeOnItsFaces(pOnly)`): sized on the top alone, the round 3 on
/// the wall's top back edge is bound at 2 as on both faces; on the side alone, whose far edge
/// (z = 0) lies past twice the round, nothing bounds it.
#[test]
fn only_one_face_sizes_only_the_rail_on_it() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let top = b
        .edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0)))
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| ball.faces.contains(f))
        .unwrap();
    let side = *ball.faces.iter().find(|f| **f != top).unwrap();
    let mut sized = |only| {
        largest_size_on_its_faces(
            Feet::Proved,
            &b,
            e,
            &ball,
            FitKind::Radius,
            3.0,
            [1.0, 1.0],
            None,
            Some(only),
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    let Some(Sized::Fit(fit, site, _)) = sized(top) else {
        panic!("no fit");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    assert_eq!(site.face, top);
    assert!(sized(side).is_none());
}

/// Row PF2896: a plate 0.975 thick on y in `[0, 0.975]` less a ball of radius 0.974 whose pole
/// is turned 0.1 rad off the plate's face into the plate, its seam over the top in the plane
/// x = 0, then drilled by a hole of radius 0.05 along y through the top, which cuts the seam
/// in two: the piece from the hole to the pole lies inside the band a round 0.3 on the rim
/// takes off. The seam is no boundary of the sphere face: nothing bounds the round below
/// its own size (the piece read as a boundary bound it at 0, at the pole).
#[test]
fn a_seam_cut_by_a_hole_bounds_nothing() {
    use scx_boolean::{BooleanOp, boolean};
    let doc = Document::default();
    let made = |f: &dyn Fn(&mut scx_brep::op::Cx<'_>) -> Brep| f(&mut PlainCx::new().cx(&doc));
    let (s, c) = scx_num::fmath::sin_cos(0.1);
    let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            scx_num::vector3d::Vec3::new(z[0], z[1], z[2]),
            scx_num::vector3d::Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    };
    let plate = made(&|cx| {
        let f = frame([-2.4375, 0.0, -2.4375], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::block(&f, [mm(4.875), mm(0.975), mm(4.875)], cx)
            .unwrap()
            .body
    });
    let ball = made(&|cx| {
        let f = frame([0.0; 3], [0.0, s, c], [0.0, c, -s]);
        scx_make::sphere(&f, mm(0.974), cx).unwrap().body
    });
    let drill = made(&|cx| {
        let f = frame([0.0, 0.5, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&f, mm(0.05), mm(1.0), cx).unwrap().body
    });
    let op = |a: &Brep, b: &Brep| made(&|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body);
    let b = op(&op(&plate, &ball), &drill);
    let e = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.y.abs() < 1e-9 && (scx_num::fmath::hypot(p.x, p.z) - 0.974).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 0.3, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let fit = largest_size_on_its_faces(
        Feet::Proved,
        &b,
        e,
        &ball,
        FitKind::Radius,
        0.3,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(
        match fit {
            None => true,
            Some(Sized::Fit(f, ..) | Sized::Withheld(f)) => f >= 0.3,
        },
        "{fit:?}"
    );
}

/// The face of `ball` whose surface holds `q`, and the other.
fn rails_at(ball: &super::Ball<'_>, q: Point3) -> (usize, usize) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let k = (0..2)
        .find(|&k| {
            let inv = ball.surfaces[k]
                .invert(q, None, None, &mut budget, &stop)
                .unwrap();
            inv.foot().distance < 1e-9
        })
        .unwrap();
    (k, 1 - k)
}

/// The pin's far test (#27610, solidcore#3553): a point of one face whose foot on the other
/// face's surface lies past twice the farthest a ball up to the largest radius reaches has no
/// ball, found after that one drop (the budget charged one foot, as one drop of it charges),
/// where the search would make up to 94; a point within reach is searched as before, and the
/// ball found is the one through it.
#[test]
fn a_point_past_the_reach_of_every_ball_takes_one_drop() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    // on the top's plane, 52 from the back's (y = 2): past 2 x (3 + 3) and the zone
    let far = Point3::new(15.0, -50.0, 10.0);
    let (k, j) = rails_at(&ball, far);
    let mut one = Budget::unlimited();
    super::foot(ball.surfaces[j], far, None, &mut one, &stop)
        .unwrap()
        .unwrap();
    let mut spent = Budget::unlimited();
    let through = super::ball_through(
        Feet::Proved,
        &ball,
        k,
        far,
        3.0,
        [1.0, 1.0],
        &mut spent,
        &stop,
    )
    .unwrap();
    assert!(through.is_none());
    assert_eq!(spent.used(), one.used());
    // on the top 2 from the back: the ball of radius 2, after the search's drops
    let near = Point3::new(15.0, 0.0, 10.0);
    let mut spent = Budget::unlimited();
    let through = super::ball_through(
        Feet::Proved,
        &ball,
        k,
        near,
        3.0,
        [1.0, 1.0],
        &mut spent,
        &stop,
    )
    .unwrap();
    let Some(Touch::Ball(through)) = through else {
        panic!("{through:?}");
    };
    assert!((through.rho - 2.0).abs() < 1e-9, "{}", through.rho);
    assert!(
        spent.used() > 30 * one.used(),
        "{} {}",
        spent.used(),
        one.used()
    );
}

/// Rows PF3745 and PF5557: a fit's feet run through decision site `FitFoot`, and a ball's
/// centre on a NURBS surface is dropped from its last foot in every mode. The round 3 on the
/// wall's top back edge, its back face's plane as a NURBS surface: the ball through the top's
/// far edge is 2 in every mode. Under Sample (a NURBS surface among the balls') the fit gets
/// the sampled feet and is marked decided (`Owed::FitFoot`); under Prove and Defer the
/// certified feet and no such mark. The centres' drops after the first follow the sheet from
/// the last foot (`Owed::FitSheet`, pending: marked in every mode); with the back as its
/// plane they are its closed form and owe nothing.
#[test]
fn a_ball_s_centre_follows_its_sheet_in_every_mode() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings, decided, settle};
    use scx_num::cert::{Owed, Proofs};
    use scx_num::extent2d::Extent2d;
    use scx_surface::Surface;
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (plain, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let near = Point3::new(15.0, 0.0, 10.0);
    let (k, j) = rails_at(&plain, near);
    let over =
        Extent2d::from_corners(Point2::new(-1000.0, -1000.0), Point2::new(1000.0, 1000.0)).unwrap();
    let Surface::Plane(back) = plain.surfaces[j] else {
        panic!("the back is a plane");
    };
    let nurbs = Surface::Nurbs(back.to_nurbs(&over).unwrap().into());
    for (proofs, with_nurbs, sampled) in [
        (Proofs::Prove, true, false),
        (Proofs::Defer, true, false),
        (Proofs::Sample, false, false),
        (Proofs::Sample, true, true),
    ] {
        let mut surfaces = plain.surfaces;
        if with_nurbs {
            surfaces[j] = &nurbs;
        }
        let ball = super::Ball {
            faces: plain.faces,
            surfaces,
            sides: plain.sides,
            spine: plain.spine,
            zone: plain.zone,
            owes: super::Owing::default(),
            sheets: true,
        };
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mark = cx.scratch.owed_mark();
        let (took, touch) = super::fit_feet(&mut cx, &[&ball], 1e-5, |feet, _| {
            let mut budget = Budget::unlimited();
            let touch =
                super::ball_through(feet, &ball, k, near, 3.0, [1.0, 1.0], &mut budget, &stop)?;
            Ok((matches!(feet, Feet::Sampled(..)), touch))
        })
        .unwrap();
        assert_eq!(took, sampled, "{proofs:?} {with_nurbs}");
        let Some(Touch::Ball(through)) = touch else {
            panic!("{proofs:?} {with_nurbs}: {touch:?}");
        };
        assert!(
            (through.rho - 2.0).abs() < 1e-9,
            "{proofs:?} {with_nurbs}: {}",
            through.rho
        );
        let mut out = b.clone();
        let _ = settle(&mut out, &mut scratch, mark);
        let owed: Vec<Owed> = decided(&out).iter().map(|(_, o)| *o).collect();
        let marked = |o: Owed| owed.contains(&o) || out.noted().iter().any(|n| n.owed() == Some(o));
        assert_eq!(marked(Owed::FitFoot), sampled, "{proofs:?} {with_nurbs}");
        assert_eq!(
            marked(Owed::FitSheet),
            with_nurbs,
            "{proofs:?} {with_nurbs}"
        );
    }
}

/// Row PF5608: the two balls one exactly at a station (their radii's difference `0.0`
/// there) meet there, and nowhere else. The difference `s - 1/2` is `0.0` at station 16
/// of 32 and changes sign there alone; the mean `1 - s` is least past it. Bracketed by
/// signs alone, the interval from that station to the next (both `+`) was bisected to its
/// far end, `s = 17/32`, where the two balls are not one, and its mean kept as the least.
#[test]
fn two_balls_one_at_a_station_meet_there() {
    assert_eq!(STEPS, 32);
    let found = least_meeting(|s| Ok(Some((s - 0.5, 1.0 - s)))).unwrap();
    assert_eq!(found, Some((0.5, 0.5)));
    // the difference the other way, and one at the edge's start
    let found = least_meeting(|s| Ok(Some((0.5 - s, s)))).unwrap();
    assert_eq!(found, Some((0.5, 0.5)));
    let found = least_meeting(|s| Ok(Some((s, 1.0 - s)))).unwrap();
    assert_eq!(found, Some((1.0, 0.0)));
}

/// Row PF5614 (t2's synthetic): a midpoint that does not read breaks its bracket, as a
/// station that does not read brackets nothing. The difference `s - 0.51` changes sign
/// between stations 16 and 17 of 32 (`0.5`, `0.53125`); the bisection reads `0.515625`
/// (difference `0.005625`, not a meeting) and then `0.5078125`, which does not read. The
/// last midpoint read, mean `0.484375` at `s = 0.515625`, was kept as the meeting.
#[test]
fn a_bisection_meeting_a_point_that_does_not_read_is_no_meeting() {
    assert_eq!(STEPS, 32);
    let holed = |s: f64| Ok((s != 0.507_812_5).then_some((s - 0.51, 1.0 - s)));
    assert_eq!(least_meeting(holed).unwrap(), None);
    // the same difference reading everywhere meets at `0.51`, mean `0.49`
    let (mean, s) = least_meeting(|s| Ok(Some((s - 0.51, 1.0 - s))))
        .unwrap()
        .unwrap();
    assert!(
        (s - 0.51).abs() < 1e-12 && (mean - 0.49).abs() < 1e-12,
        "{mean} {s}"
    );
    // a clean bracket elsewhere on the edge is still the meeting, and the broken one's
    // midpoint no longer undercuts it: the difference `(s - 0.51)(s - 0.8)` changes sign
    // again at `0.8`, mean `s` there `0.8` (the broken bracket's last midpoint `0.515625`)
    let two = |s: f64| Ok((s != 0.507_812_5).then_some(((s - 0.51) * (s - 0.8), s)));
    let (mean, s) = least_meeting(two).unwrap().unwrap();
    assert!(
        (s - 0.8).abs() < 1e-12 && (mean - 0.8).abs() < 1e-12,
        "{mean} {s}"
    );
}

/// Row PF5557: a boundary point sizes a ball only where the blend's own section shows it
/// touches there. The round 3 on the wall's top back edge, confirmed on its section: bound
/// at 2 where the rail reaches the far top edge. With no section ever settling (an accuracy
/// no residual is within: the failed-section control) no point is shown to bound or not, so
/// the size is withheld, no bound below 2, never named.
#[test]
fn a_fit_whose_sections_fail_names_no_size() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let mut sized = |accuracy: f64| {
        let rolled = super::Rolled {
            off: [None, None],
            radius: 3.0,
            tolerance: 1e-6,
            accuracy,
        };
        largest_size_on_its_faces(
            Feet::Proved,
            &b,
            e,
            &ball,
            FitKind::Radius,
            3.0,
            [1.0, 1.0],
            Some(&rolled),
            None,
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    let Some(Sized::Fit(fit, ..)) = sized(1e-6) else {
        panic!("no fit confirmed");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let Some(Sized::Withheld(below)) = sized(f64::NAN) else {
        panic!("a fit named on failed sections");
    };
    assert!((below - 2.0).abs() < 1e-6, "{below}");
}

/// Docs/12 `drop-verdict-takes-a-saddle` (t2's case, review 1218zz30): on `S = (u, u^2, v)`
/// over `[-1, 1]^2`, `p = (0, 1, 0)` is square to the surface at `(0, 0)`, distance 1, a
/// farthest point along u (the nearest are `(+-sqrt(1/2), 0)`, distance `sqrt(3/4)`): no
/// foot, for the search. `p = (0, -1, 0)` there is the nearest: a foot. `p = (4, 1, 0)` from
/// `(0.9, 0)` reaches the end u = 1 pointing out of it, moved from its guess: a candidate
/// for the search (the pin's `MovedFoot`), not the answer.
#[test]
fn a_square_point_is_a_foot_only_where_nearest() {
    use super::{Verdict, verdict};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let u = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [-1.0, 1.0, -1.0],
        [-1.0, 1.0, 1.0],
        [0.0, -1.0, -1.0],
        [0.0, -1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, 1.0, 1.0],
    ];
    let s = Surface::Nurbs(
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    );
    let at = Point2::new(0.0, 0.0);
    assert!((s.point(at) - Point3::ORIGIN).length() < 1e-12);
    let up = Point3::new(0.0, 1.0, 0.0);
    assert_eq!(verdict(&s, up, at, at), Verdict::Refused);
    assert_eq!(
        verdict(&s, Point3::new(0.0, -1.0, 0.0), at, at),
        Verdict::Foot
    );
    let end = Point2::new(1.0, 0.0);
    let p = Point3::new(4.0, 1.0, 0.0);
    assert_eq!(verdict(&s, p, Point2::new(0.9, 0.0), end), Verdict::Moved);
    assert_eq!(verdict(&s, p, end, end), Verdict::Foot);
    // t2's boundary saddle (review 1218zz55): held at the end v = 1 by p = (0, 1, 1.5), free
    // along u, where the distance falls both ways (second derivative 1 - 2 = -1): no foot
    let top = Point2::new(0.0, 1.0);
    assert_eq!(
        verdict(&s, Point3::new(0.0, 1.0, 1.5), top, top),
        Verdict::Refused
    );
    // held there with the distance rising along u (p below the parabola): a foot
    assert_eq!(
        verdict(&s, Point3::new(0.0, -1.0, 1.5), top, top),
        Verdict::Foot
    );
}

/// The parabola patch `S = (u, u^2, v)` with u over `[0, 1]` only, v over `[-1, 1]`.
fn half_parabola() -> scx_surface::Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, -1.0],
        [0.0, 0.0, 1.0],
        [0.5, 0.0, -1.0],
        [0.5, 0.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, 1.0, 1.0],
    ];
    scx_surface::Surface::Nurbs(
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    )
}

/// t2's boundary saddle (review 1218zz55): on `S = (u, u^2, v)` with u from 0, `p = (0, 1, 0)`
/// is square to the surface at `(0, 0)`, the domain's end in u, where moving inward is
/// feasible and the distance falls (`1 - u^2 + u^4`): no foot, for the search (the nearest,
/// `(sqrt(1/2), 0)`, lies inside). Controls: `p = (0, -1, 0)` there, the distance rising
/// inward (`1 + 3 u^2 + u^4`), and `p = (-1, 0, 0)`, pointing out of the end with v free:
/// feet.
#[test]
fn a_square_point_at_a_domain_end_is_a_foot_only_where_nearest() {
    use super::{Verdict, verdict};
    let s = half_parabola();
    let at = Point2::new(0.0, 0.0);
    assert!((s.point(at) - Point3::ORIGIN).length() < 1e-12);
    assert_eq!(
        verdict(&s, Point3::new(0.0, 1.0, 0.0), at, at),
        Verdict::Refused
    );
    assert_eq!(
        verdict(&s, Point3::new(0.0, -1.0, 0.0), at, at),
        Verdict::Foot
    );
    assert_eq!(
        verdict(&s, Point3::new(-1.0, 0.0, 0.0), at, at),
        Verdict::Foot
    );
}

/// `body` with the planes of the faces `which` picks written as degree-one NURBS over their
/// face's parameter box widened by `pad` (in the face's u and v as `pad_of` gives them for
/// the box's size), the faces' pcurves refitted.
fn planes_as_nurbs(
    body: Brep,
    which: impl Fn(&scx_brep::Face<'_>) -> bool,
    pad_of: impl Fn(scx_num::extent2d::Extent2d) -> [f64; 2],
) -> Brep {
    use scx_num::cert::Proofs;
    use scx_num::extent2d::Extent2d;
    use scx_surface::Surface;
    let doc = Document::default();
    let picked: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && which(f))
        .map(|f| (f.id(), f.uv_box().unwrap()))
        .collect();
    assert!(!picked.is_empty());
    let mut draft = body.into_draft();
    for (id, uv) in &picked {
        let [pu, pv] = pad_of(*uv);
        let over = Extent2d::from_corners(
            Point2::new(uv.min().x - pu, uv.min().y - pv),
            Point2::new(uv.max().x + pu, uv.max().y + pv),
        )
        .unwrap();
        let face = draft.face_mut(*id).unwrap();
        let image = face.surface.to_nurbs(&over).unwrap();
        face.surface = Surface::Nurbs(std::sync::Arc::new(image));
        draft
            .write_pcurves_fitting(
                *id,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// t2's conic preflight (review 1218zz55): the two-distance fillet of the wall's top back
/// edge with both its faces written as NURBS planes reads the room on its faces before their
/// class (the pin's order): no room for setbacks 3, 3 (fit 2) or 3, 4 (fit 8/3), as on the
/// planes, and for 1, 1 the class refuses (`ConicNotStraight`). The drops of that read, which
/// has no `cx` to note what a drop from the last foot owes, are the nearest: the ball through
/// the far top edge's midpoint touches at radius 2 and owes nothing.
#[test]
fn a_conic_preflight_on_nurbs_planes_owes_nothing_untracked() {
    use crate::{SizeError, TraceError, two_distance_conic};
    let plain = wall();
    let mid = Point3::new(15.0, 2.0, 10.0);
    let e_plain = edge_at(&plain, mid);
    let adjacent: Vec<_> = plain
        .edge(e_plain)
        .unwrap()
        .fins()
        .map(|fin| fin.face)
        .collect();
    let b = planes_as_nurbs(
        plain.clone(),
        |f| adjacent.contains(&f.id()),
        |_| [20.0, 20.0],
    );
    let e = edge_at(&b, mid);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let refused = |body: &Brep, edge: EdgeId, [a, c]: [f64; 2], budget: &mut Budget| {
        match two_distance_conic(body, &[edge], [mm(a), mm(c)], false, budget, &stop) {
            Err(TraceError::Size { cause, .. }) => cause,
            other => panic!("{a}, {c}: {other:?}"),
        }
    };
    for (d, fits) in [([3.0, 3.0], 2.0), ([3.0, 4.0], 8.0 / 3.0)] {
        for (body, edge) in [(&plain, e_plain), (&b, e)] {
            let SizeError::ConicNoRoom { fits: got, .. } = refused(body, edge, d, &mut budget)
            else {
                panic!("{d:?}: no room not named");
            };
            assert!((got.mm() - fits).abs() < 1e-6, "{d:?}: {}", got.mm());
        }
    }
    assert!(matches!(
        refused(&b, e, [1.0, 1.0], &mut budget),
        SizeError::ConicNotStraight { .. }
    ));
    // the preflight's ball: the nearest drops, nothing owed
    let (mut ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    ball.sheets = false;
    let near = Point3::new(15.0, 0.0, 10.0);
    let (k, _) = rails_at(&ball, near);
    let touch = super::ball_through(
        Feet::Proved,
        &ball,
        k,
        near,
        3.0,
        [1.0, 1.0],
        &mut budget,
        &stop,
    )
    .unwrap();
    let Some(Touch::Ball(through)) = touch else {
        panic!("{touch:?}");
    };
    assert!((through.rho - 2.0).abs() < 1e-9, "{}", through.rho);
    assert_eq!(ball.owes.get(), super::FitOwes::default());
}

/// t2's trapezoid (review 1218zz55): the prism over (2, 0), (28, 0), (30, 2), (0, 2), z 0 to
/// 1, its back face y = 2 written as a NURBS plane over x -1 to 31, z -0.1 to 1.1. The ball
/// of a round 3 on the top back edge through either front top corner, touching the top, has
/// its centre at z = -1, past the back patch's end: its last foot there lies
/// sqrt(4 + 0.9^2) from it, not 2, so the ball is not shown to touch, and the largest ball
/// reaching the top names no size (it could be any above). On the plane, unbounded, the
/// ball touches at radius 2, at a front corner: the fit.
#[test]
fn a_ball_reaching_a_face_not_shown_to_touch_names_no_size() {
    let doc = Document::default();
    let c = [[2.0, 0.0], [28.0, 0.0], [30.0, 2.0], [0.0, 2.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plain = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(1.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // a face's middle point
    let middle = |f: &scx_brep::Face<'_>| {
        let uv = f.uv_box().unwrap();
        f.surface().point(Point2::new(
            0.5 * (uv.min().x + uv.max().x),
            0.5 * (uv.min().y + uv.max().y),
        ))
    };
    let back = |f: &scx_brep::Face<'_>| (middle(f).y - 2.0).abs() < 1e-9;
    // the box's long side (30) is x: pad it 1, the short (1) z 0.1
    let b = planes_as_nurbs(plain.clone(), back, |uv| {
        if uv.max().x - uv.min().x > 10.0 {
            [1.0, 0.1]
        } else {
            [0.1, 1.0]
        }
    });
    let mid = Point3::new(15.0, 2.0, 1.0);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut reaching = |body: &Brep| {
        let e = edge_at(body, mid);
        let (ball, _) = crate::insert::edge_ball(body, e, 3.0, &mut budget, &stop)
            .unwrap()
            .unwrap();
        let top = ball
            .faces
            .iter()
            .position(|&f| {
                body.face(f)
                    .is_some_and(|f| (middle(&f).z - 1.0).abs() < 1e-9)
            })
            .unwrap();
        super::largest_reaching_face(Feet::Proved, body, e, &ball, top, 3.0, &mut budget, &stop)
            .unwrap()
    };
    let Some((fit, site)) = reaching(&plain) else {
        panic!("no fit on the plane");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let at = site.at.unwrap();
    assert!(at.y.abs() < 1e-6 && (at.z - 1.0).abs() < 1e-6, "{at:?}");
    assert!(reaching(&b).is_none());
}

/// t2's C1 knot (review 1218zz69): `S(u, v) = (u, y(u), v)` over `[-1, 1] x [-2, 2]`, `y = u^2`
/// on the bent side of u = 0 and 0 on the other, written with the double knot at 0 (degree two
/// in u, knots `[-1, -1, -1, 0, 0, 1, 1, 1]`, controls `(-1, 1), (-0.5, 0), (0, 0), (0.5, 0),
/// (1, 0)` mirrored by `bend`, extruded linearly in v), and the curve `(u, y(u), 4 (y(u) -
/// 0.2) / 3)` on the same knots, the plane's spine below.
fn knot_patch(bend: f64) -> (scx_surface::Surface, scx_curve::Curve) {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut xy: Vec<[f64; 2]> = [(-1.0, 1.0), (-0.5, 0.0), (0.0, 0.0), (0.5, 0.0), (1.0, 0.0)]
        .iter()
        .map(|&(x, y)| [bend * x, y])
        .collect();
    if bend < 0.0 {
        xy.reverse();
    }
    let v = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
    let points = xy
        .iter()
        .flat_map(|&[x, y]| [[x, y, -2.0], [x, y, 2.0]])
        .collect();
    let s = scx_surface::Surface::Nurbs(
        NurbsSurface::new(knots(), v, Net::new(5, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    );
    let spine = xy
        .iter()
        .map(|&[x, y]| [x, y, 4.0 * (y - 0.2) / 3.0])
        .collect();
    let c = scx_curve::Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots(), spine, None).unwrap(),
    ));
    (s, c)
}

/// t2's C1 knot (review 1218zz69), the verdict: at `(0, 0)` on the knot, `p = (0, 1, 0)` is
/// square to the surface and the distance is least on the flat side (second derivative 1)
/// but falls on the bent side (`1 - u^2 + u^4`, second derivative `1 - 2 = -1`): no foot,
/// for the search, whichever side the bend is on. `p = (0, -1, 0)` there is the nearest on
/// both sides (`1 + 3 u^2 + u^4` on the bent one): a foot.
#[test]
fn a_square_point_on_a_c1_knot_is_a_foot_only_where_nearest_on_both_sides() {
    use super::{Verdict, verdict};
    for bend in [1.0, -1.0] {
        let (s, _) = knot_patch(bend);
        let at = Point2::new(0.0, 0.0);
        assert!((s.point(at) - Point3::ORIGIN).length() < 1e-12);
        assert_eq!(
            verdict(&s, Point3::new(0.0, 1.0, 0.0), at, at),
            Verdict::Refused,
            "{bend}"
        );
        assert_eq!(
            verdict(&s, Point3::new(0.0, -1.0, 0.0), at, at),
            Verdict::Foot,
            "{bend}"
        );
    }
}

/// t2's C1 knot (review 1218zz69), the ball: surface 0 the plane through `q = (0, 0.2, 0)`
/// with unit normal `(0, 0.8, -0.6)` (the ball in front), surface 1 [`knot_patch`] (the ball
/// behind, toward +y), the ball touching the plane at `q`. Its centre is `(0, 0.2 + 0.8 rho,
/// -0.6 rho)`, `y_c = 0.2 + 0.8 rho`. The patch's nearest point to it: `(0, 0)` while `y_c <=
/// 1/2`, at distance `y_c`; past that on the bent half at `u^2 = y_c - 1/2`, squared distance
/// `u^2 + (y_c - u^2)^2 = y_c - 1/4`, below `y_c^2` by `(y_c - 1/2)^2`. `y_c = rho` would need
/// rho 1, past `y_c = 1/2`, so the ball touches first where `rho^2 = 0.8 rho - 0.05`: `rho =
/// 0.4 + sqrt(0.11) = 0.7316624790` (the other root, 0.068, has `y_c < 1/2`). At search
/// limits 0.9 and 1.5, with the bend on either side and either drop route (from the last foot,
/// or the nearest), the ball is that one, shown to touch. Before the fix the drop from the
/// last foot kept the knot's saddle with the bend on the side read from below: no ball at
/// 0.9, an unresolved one at 0.99999999 at 1.5, above the true contact.
#[test]
fn a_ball_whose_centre_leaves_a_c1_knot_touches_where_nearest() {
    use scx_num::extent1d::Extent1d;
    use scx_surface::blend::Side;
    use scx_surface::{Plane, Surface};
    let truth = 0.4 + 0.11_f64.sqrt();
    assert!((truth - 0.731_662_479_0).abs() < 1e-10);
    let q = Point3::new(0.0, 0.2, 0.0);
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            q,
            scx_num::vector3d::Vec3::new(0.0, 0.8, -0.6),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    // faces and zone of a body, unread but the zone
    let w = wall();
    let ids: Vec<_> = w.faces().map(scx_brep::Face::id).take(2).collect();
    let stop = Stop::new();
    for bend in [1.0, -1.0] {
        let (patch, spine) = knot_patch(bend);
        for sheets in [true, false] {
            for max in [0.9, 1.5] {
                let ball = super::Ball {
                    faces: [ids[0], ids[1]],
                    surfaces: [&plane, &patch],
                    sides: [Side::Front, Side::Back],
                    spine: (&spine, Extent1d::new(-1.0, 1.0).unwrap(), false),
                    zone: w.resolution().zone().mm(),
                    owes: super::Owing::default(),
                    sheets,
                };
                let touch = super::ball_through(
                    Feet::Proved,
                    &ball,
                    0,
                    q,
                    max,
                    [1.0, 1.0],
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                let Some(Touch::Ball(through)) = touch else {
                    panic!("{bend} {sheets} {max}: {touch:?}");
                };
                assert!(
                    (through.rho - truth).abs() < 1e-9,
                    "{bend} {sheets} {max}: {}",
                    through.rho
                );
            }
        }
    }
}

/// t2's degenerate back (reviews 1218zz69, 1218zz86): the round 3 on the wall's top back
/// edge, its back written as `(30 u, 2, 10 - 10 v^2)` over `[0, 1]^2` (degree two in v, z
/// controls 10, 10, 0), the ball behind it. From `q = (15, 0, 10)` on the top, q's foot on the
/// back is `(0.5, 0)`, where `S_v = (0, 0, -20 v)` vanishes and the back has no normal: q's side
/// of the back is not known, so the ball is lost from radius 0 (ruling A, 1218zz86; the
/// `z = -v|v|` wall below shows a search from there can find a contact from the wrong side).
/// The same back written regularly, linearly `(30 u, 2, 10 - 10 v)` or quadratically with z
/// controls 10, 6, 0 (`S_v` = -8 at v = 0, -12 at v = 1), has its normal there: the ball of
/// radius 2, centre `(15, 0, 8)`, touching the back at `(15, 2, 8)`.
#[test]
fn a_ball_whose_point_drops_where_the_other_surface_has_no_normal_is_lost() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use scx_surface::blend::Side;
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (plain, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let q = Point3::new(15.0, 0.0, 10.0);
    let (k, j) = rails_at(&plain, q);
    let back = |z: &[f64]| {
        let n = z.len();
        let v = if n == 3 {
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
        } else {
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
        }
        .unwrap();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 30.0]
            .iter()
            .flat_map(|&x| z.iter().map(move |&z| [x, 2.0, z]))
            .collect();
        Surface::Nurbs(
            NurbsSurface::new(u, v, Net::new(2, n, points).unwrap(), None)
                .unwrap()
                .into(),
        )
    };
    let bent = back(&[10.0, 10.0, 0.0]);
    let quadratic = back(&[10.0, 6.0, 0.0]);
    let straight = back(&[10.0, 0.0]);
    let at = Point2::new(0.5, 0.0);
    assert!(bent.normal(at, [scx_nurbs::Approach::Above; 2]).is_none());
    assert!(
        quadratic
            .normal(at, [scx_nurbs::Approach::Above; 2])
            .is_some()
    );
    for (s, regular) in [(&bent, false), (&quadratic, true), (&straight, true)] {
        let mut surfaces = plain.surfaces;
        surfaces[j] = s;
        let mut sides = plain.sides;
        sides[j] = Side::Back;
        let ball = super::Ball {
            faces: plain.faces,
            surfaces,
            sides,
            spine: plain.spine,
            zone: plain.zone,
            owes: super::Owing::default(),
            sheets: true,
        };
        let touch = super::ball_through(
            Feet::Proved,
            &ball,
            k,
            q,
            3.0,
            [1.0, 1.0],
            &mut budget,
            &stop,
        )
        .unwrap();
        if !regular {
            assert!(
                matches!(touch, Some(Touch::Lost(r)) if r == 0.0),
                "{touch:?}"
            );
            continue;
        }
        let Some(Touch::Ball(through)) = touch else {
            panic!("{touch:?}");
        };
        assert!((through.rho - 2.0).abs() < 1e-9, "{}", through.rho);
    }
}

/// t2's `z = -v|v|` wall (review 1218zz86): a missing normal at q's foot leaves q's side
/// unknown, and a search from there can find a later contact from the wrong side where the
/// offsets differ (`FitKind::Scale`). Surface 0 the plane through `q = (15, -d, 0)`, `d =
/// 1/1024`, with unit normal `(0, 0.8, -0.6)`; surface 1 `(30 u, z^2, z)`, its normal toward
/// +y at z = 0, so q lies past it; both sides Front, offsets in ratio `[1, 0.5]`, limit 2; the
/// spine the two surfaces' meeting line `(t, h^2, h)`, `h = 0.375 - sqrt(0.375^2 - d)`. Written
/// regularly (`z = -v`, degree two) no ball touches from q's side: none. Written `z = -v|v|`
/// (degree four, 0 a fourfold knot, `(y, z)` controls `(1, 1), (0, 1/2), (0, 1/6), (0, 0), (0,
/// 0), (0, 0), (0, -1/6), (0, -1/2), (1, -1)`) the surface has no normal at q's foot `(0.5,
/// 0)`, and the search past it found a ball at 0.4882099864744842: the centre `(15, 0.8 rho -
/// d, -0.6 rho)` crosses to the surface's front side at rho 0.003268 and its gap, `(Y - z^2)
/// sqrt(1 + 4 z^2) - rho / 2` at the nearest `z` (`2 z^3 + (1 - 2 Y) z - Z = 0`), comes back
/// to 0 there. Lost from radius 0 instead (ruling A).
#[test]
fn a_ball_from_past_a_surface_with_no_normal_at_its_foot_is_lost() {
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::blend::Side;
    use scx_surface::{Plane, Surface};
    let d = 1.0 / 1024.0;
    let q = Point3::new(15.0, -d, 0.0);
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            q,
            scx_num::vector3d::Vec3::new(0.0, 0.8, -0.6),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let wall_of = |degree: usize, knots: Vec<f64>, yz: &[[f64; 2]]| {
        let n = yz.len();
        let points = [0.0, 30.0]
            .iter()
            .flat_map(|&x| yz.iter().map(move |&[y, z]| [x, y, z]))
            .collect();
        Surface::Nurbs(
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(degree, knots).unwrap(),
                Net::new(2, n, points).unwrap(),
                None,
            )
            .unwrap()
            .into(),
        )
    };
    let regular = wall_of(
        2,
        vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0],
        &[[1.0, 1.0], [-1.0, 0.0], [1.0, -1.0]],
    );
    let mut knots = vec![-1.0; 5];
    knots.extend([0.0; 4]);
    knots.extend([1.0; 5]);
    let (sixth, half) = (1.0 / 6.0, 0.5);
    let pinched = wall_of(
        4,
        knots,
        &[
            [1.0, 1.0],
            [0.0, half],
            [0.0, sixth],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, -sixth],
            [0.0, -half],
            [1.0, -1.0],
        ],
    );
    // the same surface: y = z^2, z = -v on one, -v|v| on the other
    for v in [-0.75_f64, -0.25, 0.25, 0.75] {
        let at = |s: &Surface, v: f64| s.point(Point2::new(0.5, v));
        let (r, p) = (at(&regular, v * v.abs()), at(&pinched, v));
        assert!((r - p).length() < 1e-12, "{v}: {r:?} {p:?}");
    }
    let at = Point2::new(0.5, 0.0);
    assert!(
        pinched
            .normal(at, [scx_nurbs::Approach::Above; 2])
            .is_none()
    );
    assert!(
        regular
            .normal(at, [scx_nurbs::Approach::Above; 2])
            .is_some()
    );
    let h = 0.375 - (0.375_f64 * 0.375 - d).sqrt();
    let spine = scx_curve::Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 30.0, 30.0]).unwrap(),
            vec![[0.0, h * h, h], [30.0, h * h, h]],
            None,
        )
        .unwrap(),
    ));
    // faces and zone of a body, unread but the zone
    let w = wall();
    let ids: Vec<_> = w.faces().map(scx_brep::Face::id).take(2).collect();
    let stop = Stop::new();
    for (other, pinch) in [(&regular, false), (&pinched, true)] {
        for sheets in [true, false] {
            let ball = super::Ball {
                faces: [ids[0], ids[1]],
                surfaces: [&plane, other],
                sides: [Side::Front, Side::Front],
                spine: (&spine, Extent1d::new(0.0, 30.0).unwrap(), false),
                zone: w.resolution().zone().mm(),
                owes: super::Owing::default(),
                sheets,
            };
            let touch = super::ball_through(
                Feet::Proved,
                &ball,
                0,
                q,
                2.0,
                [1.0, 0.5],
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            if pinch {
                assert!(
                    matches!(touch, Some(Touch::Lost(r)) if r == 0.0),
                    "{sheets}: {touch:?}"
                );
            } else {
                assert!(touch.is_none(), "{sheets}: {touch:?}");
            }
        }
    }
}

/// t2's bilinear corner (review 1218zz86): `S(u, v) = (u, y, v)`, degree one each way on knots
/// `[-1, -1, 0, 1, 1]`, its 3 x 3 controls at u, v in {-1, 0, 1} all at y = 0 but `(-1, 1)`
/// (or, mirrored, `(1, -1)`) at y = 4. C0 knot lines cross at the origin, where the surface is
/// continuous with one tangent plane; on the raised quadrant `y = -4 u v`. The two diagonal
/// pieces' jets agree there (y and its derivatives 0) and the raised quadrant's does not
/// (`S_uv = (0, -4, 0)`), so every feasible quadrant is read. From `p = (0, 1, 0)` the squared
/// distance along `(-t, t)` is `1 - 6 t^2 + 16 t^4`: the origin is no foot (the nearest drop
/// `(-sqrt3/4, sqrt3/4)`, squared distance `7/16`).
fn corner_patch(mirror: f64) -> scx_surface::Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = || KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [-1.0, 0.0, 1.0]
        .iter()
        .flat_map(|&u: &f64| {
            [-1.0, 0.0, 1.0].iter().map(move |&v: &f64| {
                let raised = u == -mirror && v == mirror;
                [u, if raised { 4.0 } else { 0.0 }, v]
            })
        })
        .collect();
    scx_surface::Surface::Nurbs(
        NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None)
            .unwrap()
            .into(),
    )
}

/// [`corner_patch`]'s verdict: `p = (0, 1, 0)` at the origin is square to every piece, least
/// on three, and falls on the raised one (its Hessian `[[1, 4], [4, 1]]`, falling along `(-1,
/// 1)`, into that quadrant): refused, not a foot. `p = (0, -1, 0)` there is nearest on every
/// piece: a foot. On the raised piece its Hessian `[[1, -4], [-4, 1]]` is indefinite, but it
/// falls only along `(1, 1)` and `(-1, -1)`, into other quadrants: over the raised quadrant's
/// directions `(-a, b)` it is `a^2 + 8 a b + b^2`, rising (the squared distance
/// `1 + a^2 + b^2 + 8 a b + 16 a^2 b^2`).
#[test]
fn a_square_point_where_c0_knot_lines_cross_is_read_on_every_quadrant() {
    use super::{Verdict, verdict};
    for mirror in [1.0, -1.0] {
        let s = corner_patch(mirror);
        let at = Point2::new(0.0, 0.0);
        let raised = Point2::new(-0.5 * mirror, 0.5 * mirror);
        assert!((s.point(raised).y - 1.0).abs() < 1e-12, "{mirror}");
        assert_eq!(
            verdict(&s, Point3::new(0.0, 1.0, 0.0), at, at),
            Verdict::Refused,
            "{mirror}"
        );
        assert_eq!(
            verdict(&s, Point3::new(0.0, -1.0, 0.0), at, at),
            Verdict::Foot,
            "{mirror}"
        );
    }
}

/// [`corner_patch`]'s ball: surface 0 the plane `y = 0.2` through `q = (0, 0.2, 0)` (the ball
/// in front, toward +y), surface 1 the patch (the ball behind it, toward +y), equal offsets,
/// limit 0.9, the spine their meeting hyperbola `u v = -0.05` (t2's rational quadratic,
/// controls `(-0.5, 0.2, 0.1), (-1/6, 0.2, 1/6), (-0.1, 0.2, 0.5)`, weights 0.1, 0.3, 0.5, on
/// `[-1, 1]`; mirrored with the patch). The centre `(0, Y, 0)`, `Y = 0.2 + rho`: the flat
/// pieces lie Y off, the raised one nearest at `u = -v = t`, `4 t^2 = Y - 1/4` (a least of
/// `2 t^2 + (Y - 4 t^2)^2`), its squared distance `Y / 2 - 1/16`, so the ball touches where
/// `rho^2 = (0.2 + rho) / 2 - 1/16`: `rho = 1/4 + sqrt(1/10) = 0.566227766016838`. Both drop
/// routes find it; before every quadrant was read the drop from the last foot kept the origin
/// as a foot (the diagonal jets agreeing) and found none.
#[test]
fn a_ball_whose_centre_leaves_where_c0_knot_lines_cross_touches_where_nearest() {
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::Side;
    use scx_surface::{Plane, Surface};
    let truth = 0.25 + 0.1_f64.sqrt();
    assert!((truth - 0.566_227_766_016_838).abs() < 1e-15);
    let q = Point3::new(0.0, 0.2, 0.0);
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            q,
            scx_num::vector3d::Vec3::new(0.0, 1.0, 0.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    // faces and zone of a body, unread but the zone
    let w = wall();
    let ids: Vec<_> = w.faces().map(scx_brep::Face::id).take(2).collect();
    let stop = Stop::new();
    for mirror in [1.0, -1.0] {
        let patch = corner_patch(mirror);
        let spine = scx_curve::Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap(),
                [(-0.5, 0.1), (-1.0 / 6.0, 1.0 / 6.0), (-0.1, 0.5)]
                    .iter()
                    .map(|&(x, z)| [mirror * x, 0.2, mirror * z])
                    .collect(),
                Some(vec![0.1, 0.3, 0.5]),
            )
            .unwrap(),
        ));
        for sheets in [true, false] {
            let ball = super::Ball {
                faces: [ids[0], ids[1]],
                surfaces: [&plane, &patch],
                sides: [Side::Front, Side::Back],
                spine: (&spine, Extent1d::new(-1.0, 1.0).unwrap(), false),
                zone: w.resolution().zone().mm(),
                owes: super::Owing::default(),
                sheets,
            };
            let touch = super::ball_through(
                Feet::Proved,
                &ball,
                0,
                q,
                0.9,
                [1.0, 1.0],
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let Some(Touch::Ball(through)) = touch else {
                panic!("{mirror} {sheets}: {touch:?}");
            };
            assert!(
                (through.rho - truth).abs() < 1e-9,
                "{mirror} {sheets}: {}",
                through.rho
            );
        }
    }
}

/// t2's smooth bilinear patch (review 1218zz94): `S = (x, -4 x z, z)`, `x = 2u/d - 1`, `z =
/// 2v/d - 1`, degree 1 in both on the knots `[0, 0, d, d]`, its controls at x, z in {-1, 1}.
/// One polynomial piece, its centre `(d/2, d/2)` the origin.
fn saddle_patch(d: f64) -> scx_surface::Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = || KnotVector::new(1, vec![0.0, 0.0, d, d]).unwrap();
    let points = [-1.0, 1.0]
        .iter()
        .flat_map(|&x: &f64| [-1.0, 1.0].iter().map(move |&z: &f64| [x, -4.0 * x * z, z]))
        .collect();
    scx_surface::Surface::Nurbs(
        NurbsSurface::new(knots(), knots(), Net::new(2, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    )
}

/// The domain lengths t2 read [`saddle_patch`] at: 1, and 2^-39 and 2^-40, where the centre
/// lies within 1e-12 of both ends of each parameter.
const SADDLE_SPANS: [f64; 3] = [1.0, 1.0 / (1u64 << 39) as f64, 1.0 / (1u64 << 40) as f64];

/// [`saddle_patch`]'s centre from `p = (0, 1, 0)`: square to the surface, its Hessian `[[1,
/// 4], [4, 1]]` (in x, z) falling along `x = -z = t` (squared distance `1 - 6 t^2 + 16 t^4`),
/// so no foot at any domain length, and the drop from it finds the nearest, `sqrt(7)/4` at
/// `t^2 = 3/16`. Before the ends were read by membership, a centre within 1e-12 of `0` in
/// both parameters was an end in both, read on the (+, +) quadrant alone, and a foot at
/// distance 1.
#[test]
fn a_saddle_inside_a_tiny_domain_is_read_both_ways() {
    use super::{FitOwes, Verdict, foot_from, verdict};
    let p = Point3::new(0.0, 1.0, 0.0);
    let stop = Stop::new();
    for d in SADDLE_SPANS {
        let s = saddle_patch(d);
        let at = Point2::new(0.5 * d, 0.5 * d);
        assert!((s.point(at) - Point3::ORIGIN).length() < 1e-12, "{d}");
        assert_eq!(verdict(&s, p, at, at), Verdict::Refused, "{d}");
        let mut owes = FitOwes::default();
        let foot = foot_from(
            Feet::Proved,
            &s,
            p,
            at,
            &mut owes,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .unwrap();
        let gap = p.distance(s.point(foot));
        assert!((gap - 7f64.sqrt() / 4.0).abs() < 1e-9, "{d}: {gap}");
        assert!(owes.retried, "{d}");
    }
}

/// [`saddle_patch`]'s ball (t2's review 1218zz94): as
/// `a_ball_whose_centre_leaves_where_c0_knot_lines_cross_touches_where_nearest`, the plane
/// `y = 1/16` through `q = (0, 1/16, 0)` and the patch, meeting on `x z = -1/64` (t2's
/// rational quadratic spine with y 1/16 and z scaled by 5/16), limit 1. The centre `(0, Y,
/// 0)`, `Y = 1/16 + rho`, is nearest the patch at `x = -z = t`, `4 t^2 = Y - 1/4`, squared
/// distance `Y / 2 - 1/16`, so the ball touches where `rho^2 = rho / 2 - 1/32`: `rho = 1/4 +
/// sqrt(1/32) = 0.426776695296637`, by both drop routes at every domain length. Before the
/// ends were read by membership the drop from the last foot kept the saddle as a foot at
/// 2^-39 and 2^-40 and found no ball.
#[test]
fn a_ball_whose_centre_leaves_a_saddle_in_a_tiny_domain_touches_where_nearest() {
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::Side;
    use scx_surface::{Plane, Surface};
    let truth = 0.25 + (1.0_f64 / 32.0).sqrt();
    assert!((truth - 0.426_776_695_296_637).abs() < 1e-15);
    let q = Point3::new(0.0, 1.0 / 16.0, 0.0);
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            q,
            scx_num::vector3d::Vec3::new(0.0, 1.0, 0.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let spine = scx_curve::Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap(),
            [(-0.5, 0.1), (-1.0 / 6.0, 1.0 / 6.0), (-0.1, 0.5)]
                .iter()
                .map(|&(x, z)| [x, 1.0 / 16.0, z * 5.0 / 16.0])
                .collect(),
            Some(vec![0.1, 0.3, 0.5]),
        )
        .unwrap(),
    ));
    let w = wall();
    let ids: Vec<_> = w.faces().map(scx_brep::Face::id).take(2).collect();
    let stop = Stop::new();
    for d in SADDLE_SPANS {
        let patch = saddle_patch(d);
        for sheets in [true, false] {
            let ball = super::Ball {
                faces: [ids[0], ids[1]],
                surfaces: [&plane, &patch],
                sides: [Side::Front, Side::Back],
                spine: (&spine, Extent1d::new(-1.0, 1.0).unwrap(), false),
                zone: w.resolution().zone().mm(),
                owes: super::Owing::default(),
                sheets,
            };
            let touch = super::ball_through(
                Feet::Proved,
                &ball,
                0,
                q,
                1.0,
                [1.0, 1.0],
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let Some(Touch::Ball(through)) = touch else {
                panic!("{d} {sheets}: {touch:?}");
            };
            assert!(
                (through.rho - truth).abs() < 1e-9,
                "{d} {sheets}: {}",
                through.rho
            );
        }
    }
}

/// t2's cubic Bezier patch (review 1218zz94) on the unit square: `S = (u, u^2/2 + u^3 - 2 u
/// v, v)`, degrees 3 and 1, x controls `[0, 1/3, 2/3, 1]`, y controls `[0, 0, 1/6, 3/2]` at
/// v = 0 less `2 x` at v = 1.
fn cubic_corner_patch() -> scx_surface::Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [
        (0.0, 0.0),
        (1.0 / 3.0, 0.0),
        (2.0 / 3.0, 1.0 / 6.0),
        (1.0, 1.5),
    ]
    .iter()
    .flat_map(|&(x, y): &(f64, f64)| [[x, y, 0.0], [x, y - 2.0 * x, 1.0]])
    .collect();
    scx_surface::Surface::Nurbs(
        NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    )
}

/// [`cubic_corner_patch`] from `p = (0, 1, 0)` at its corner `(0, 0)`: square to the surface,
/// its Hessian over the corner's quadrant `[[0, 2], [2, 1]]`, rising on the quadrant to
/// second order but zero along `v = 0`, where the squared distance `1 - 2 u^3 + (u^2/2 +
/// u^3)^2` falls at third order: no foot (before, the positive mixed term let it be one, at
/// distance 1). The drop from it finds the nearest, `u = 0.74494106359` on `v = 0` at
/// distance `0.80653716406` (t2's search).
#[test]
fn a_corner_flat_along_an_axis_is_no_foot() {
    use super::{FitOwes, Verdict, foot_from, verdict};
    let s = cubic_corner_patch();
    let p = Point3::new(0.0, 1.0, 0.0);
    for (u, v) in [(0.25, 0.0), (0.5, 0.5), (0.75, 1.0)] {
        let y: f64 = u * u / 2.0 + u * u * u - 2.0 * u * v;
        let at = s.point(Point2::new(u, v));
        assert!((at - Point3::new(u, y, v)).length() < 1e-12, "{u} {v}");
    }
    let at = Point2::new(0.0, 0.0);
    assert_eq!(verdict(&s, p, at, at), Verdict::Refused);
    let mut owes = FitOwes::default();
    let foot = foot_from(
        Feet::Proved,
        &s,
        p,
        at,
        &mut owes,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let gap = p.distance(s.point(foot));
    assert!((gap - 0.806_537_164_06).abs() < 1e-9, "{gap} at {foot:?}");
    assert!((foot.x - 0.744_941_063_59).abs() < 1e-8, "{foot:?}");
    assert!(foot.y.abs() < 1e-9, "{foot:?}");
    assert!(owes.retried);
}

/// A NURBS unit cylinder about Z, `u` its angle from +x over `[0, 2 pi]` made periodic (the
/// pin's closed surface), `v` its height over `[0, 1]`.
fn closed_cylinder() -> scx_surface::Surface {
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::{Cylinder, Surface};
    let c = Cylinder::new(
        Frame::new(
            Point3::ORIGIN,
            scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, std::f64::consts::TAU, 1.0).unwrap();
    let n = Surface::Cylinder(c)
        .to_nurbs(&over)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    Surface::Nurbs(std::sync::Arc::new(n))
}

/// The pin's choice among its global drop's answers (row PF5599, `drop_point_from`, pin
/// `surface/surface/p5.rs:1338-1420`, with `check_seams`): the nearest point and its copies
/// across a seam, the copy nearest the guess. `p = (2, 0, 1/2)` is nearest the cylinder on its
/// seam, `u = 0` and `u = 2 pi` one point: from a guess at `u = 6` the drop answers `2 pi`,
/// from `0.2` it answers `0`, each at distance 1; a foot `1e-5` short of the seam (within
/// `0.001` of the diagonal, `0.0063`) is moved onto it, being no farther; a foot off the seam
/// (`u = 1`, `p` on its normal) has no copy, whatever the guess. A bounded surface has none.
#[test]
fn a_global_foot_on_a_seam_is_the_copy_nearest_the_guess() {
    use super::copy_nearest;
    use std::f64::consts::TAU;
    let s = closed_cylinder();
    let p = Point3::new(2.0, 0.0, 0.5);
    for (foot_u, guess_u, want) in [
        (0.0, 6.0, TAU),
        (TAU, 0.2, 0.0),
        (0.0, 0.2, 0.0),
        (TAU, 6.0, TAU),
        (1e-5, 6.0, TAU),
        (TAU - 1e-5, 0.2, 0.0),
    ] {
        let uv = copy_nearest(&s, p, Point2::new(foot_u, 0.5), Point2::new(guess_u, 0.5));
        assert_eq!(uv, Point2::new(want, 0.5), "{foot_u} {guess_u}");
        assert!((p.distance(s.point(uv)) - 1.0).abs() < 1e-12);
    }
    let (sin1, cos1) = scx_num::fmath::sin_cos(1.0);
    let q = Point3::new(2.0 * cos1, 2.0 * sin1, 0.5);
    for guess_u in [0.2, 6.0] {
        let at = Point2::new(1.0, 0.5);
        assert_eq!(copy_nearest(&s, q, at, Point2::new(guess_u, 0.5)), at);
    }
    let bounded = saddle_patch(1.0);
    let at = Point2::new(0.0, 0.0);
    assert_eq!(copy_nearest(&bounded, p, at, Point2::new(1.0, 1.0)), at);
}
