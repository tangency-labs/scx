// Written for solidcorex. Apache-2.0.
//! The foot of a post on a floor, sides stored as nets (rows `PF7014`, `PF7009`): a
//! 10 x 12 post, 20 high, on a 40 x 42 x 5 slab, its four foot edges rounded alone. The
//! turn's choice holds at every corner of the blend, whatever its sides are stored as.
//!
//! With the round's section `A = r^2 (1 - pi / 4)` and the foot 44 long, the body is
//! `10800 + 44 A` and the four corners: rolled ([`TurnChoice::Auto`]) four quarter turns of
//! the section about the uprights, `2 pi (r A - r^3 / 6)`; mitred `4 r^3 (5 / 3 - pi / 2)`.
//! The pin builds both on every body here (10822.262083 and 10822.539831 at 1.5,
//! 10893.114337 and 10895.336324 at 3). With one side a net scx mitred the two corners
//! beside it and rolled the other two (10822.400957, 10894.225331), and with all four it
//! refused both choices.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Corner, CornerEvent, CornerRoute, EdgeTurn, EndStyle, InsertError,
    Size, SweptRefusal, TurnChoice, TurnKind, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::Scope;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::x::only_turns_left_open;

fn with_cx<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The post, set 2 into the slab.
fn post() -> Brep {
    post_of(20.0)
}

/// The post `h` high.
fn post_of(h: f64) -> Brep {
    with_cx(Proofs::Sample, true, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = |s: [f64; 3]| s.map(Length::from_mm);
        let post = block(&at(0.0, 0.0, -2.0), mm([10.0, 12.0, h + 2.0]), cx).unwrap();
        let slab = block(&at(-15.0, -15.0, -5.0), mm([40.0, 42.0, 5.0]), cx).unwrap();
        boolean(&slab.body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The post's side at x = 0, or all four.
fn sides(body: &Brep, all: bool) -> Vec<FaceId> {
    let found: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            let at: Vec<Point3> = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.start().point())
                .collect();
            let on =
                |g: &dyn Fn(&Point3) -> f64| at.iter().all(|p| g(p).abs() < 1e-9 && p.z > -1e-9);
            on(&|p| p.x) || (all && (on(&|p| p.x - 10.0) || on(&|p| p.y) || on(&|p| p.y - 12.0)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), if all { 4 } else { 1 });
    found
}

fn finished(draft: scx_brep::Draft, body: &Brep) -> Brep {
    draft
        .finish(&Document::with_resolution(body.resolution()))
        .unwrap()
        .0
}

/// `body` with its side at x = 0 a net flat above `knot` and bent away from the post below
/// it, by the plane's own parameters.
fn bent(body: &Brep, knot: f64) -> Brep {
    let id = sides(body, false)[0];
    let own = body.face(id).unwrap().surface().clone();
    let o = own.point(Point2::ORIGIN);
    let unit = [Point2::new(1.0, 0.0), Point2::new(0.0, 1.0)].map(|p| own.point(p) - o);
    let tall = usize::from(unit[1].z.abs() > 0.5);
    let (dz, dy) = (unit[tall].z, unit[1 - tall].y);
    // the control points of a quadratic of two pieces, by their Greville heights
    let mut ups = [
        (-10.0, 25.0),
        (f64::midpoint(-10.0, knot), 0.0),
        (f64::midpoint(knot, 20.0), 0.0),
        (20.0, 0.0),
    ]
    .map(|(z, x)| ((z - o.z) / dz, x, z));
    ups.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut outs = [0.0, 12.0].map(|y| ((y - o.y) / dy, y));
    outs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (first, last, at) = (ups[0].0, ups[3].0, (knot - o.z) / dz);
    let up = KnotVector::new(2, vec![first, first, first, at, last, last, last]).unwrap();
    let across = KnotVector::new(1, vec![outs[0].0, outs[0].0, outs[1].0, outs[1].0]).unwrap();
    let net = if tall == 0 {
        let points = (ups.iter())
            .flat_map(|&(_, x, z)| outs.map(|(_, y)| [x, y, z]))
            .collect();
        NurbsSurface::new(up, across, Net::new(4, 2, points).unwrap(), None)
    } else {
        let points = (outs.iter())
            .flat_map(|&(_, y)| ups.iter().map(move |&(_, x, z)| [x, y, z]))
            .collect();
        NurbsSurface::new(across, up, Net::new(2, 4, points).unwrap(), None)
    };
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    finished(draft, body)
}

/// `body` with its side at x = 0, or all four, bowed out by a half in the middle, its four
/// edges as they were: a wall that is no extrusion, its normal turning up the uprights.
fn bowed(body: &Brep, all: bool) -> Brep {
    bowed_at(body, &sides(body, all))
}

/// [`bowed`] at the sides `ids`.
fn bowed_at(body: &Brep, ids: &[FaceId]) -> Brep {
    let mut draft = body.edit();
    for &id in ids {
        let f = body.face(id).unwrap();
        let over = f.uv_box().unwrap();
        let (i, j) = (over.x_interval(), over.y_interval());
        let middle = f.surface().point(over.mid());
        let out = if middle.x.abs() < 1e-9 {
            Vec3::new(-2.0, 0.0, 0.0)
        } else if (middle.x - 10.0).abs() < 1e-9 {
            Vec3::new(2.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, if middle.y < 6.0 { -2.0 } else { 2.0 }, 0.0)
        };
        let knots = |e: Extent1d| {
            let (a, b) = (e.min(), e.max());
            KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
        };
        let mut points = Vec::new();
        for a in 0..3 {
            for b in 0..3 {
                let at = Point2::new(
                    i.evaluate(f64::from(a) / 2.0),
                    j.evaluate(f64::from(b) / 2.0),
                );
                let p = f.surface().point(at) + if (a, b) == (1, 1) { out } else { out * 0.0 };
                points.push([p.x, p.y, p.z]);
            }
        }
        let net = NurbsSurface::new(knots(i), knots(j), Net::new(3, 3, points).unwrap(), None);
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net.unwrap()));
    }
    finished(draft, body)
}

fn placed(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut draft = body.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The foot's edges, the post's corner at `x`.
fn foot(body: &Brep, x: f64) -> Vec<EdgeId> {
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.5, 1.0].iter().all(|t| {
                let p = curve.point(interval.evaluate(*t));
                p.z.abs() < 1e-6
                    && p.x > x - 1e-6
                    && p.x < x + 10.0 + 1e-6
                    && p.y > -1e-6
                    && p.y < 12.0 + 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    edges
}

/// The foot of `body` rounded, its post's corner at `x`: the volume and the tori's count,
/// the full check without a finding, and with nothing undecided where `decided`, else nothing
/// but tori against the walls at their poles.
fn rounded(
    at: (&Brep, f64),
    r: f64,
    turn: TurnChoice,
    how: (Proofs, bool),
    decided: bool,
) -> (f64, usize) {
    rounded_to(at, r, (turn, EndStyle::AsBefore), how, decided)
}

/// [`rounded`] with the ends' style.
fn rounded_to(
    (body, x): (&Brep, f64),
    r: f64,
    (turn, ends): (TurnChoice, EndStyle),
    (proofs, promotes): (Proofs, bool),
    decided: bool,
) -> (f64, usize) {
    let ask = BlendAsk {
        edges: foot(body, x),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ends,
        ..BlendOptions::default()
    };
    let what = format!("r {r} {turn:?} {ends:?} {proofs:?} promotes {promotes}");
    let made = with_cx(proofs, promotes, |cx| {
        let made = blend_with(body, &[ask], &opts, cx)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found = scx_check::check(&made, cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        if decided {
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
        } else {
            only_turns_left_open((body, &made), &found, false, &what);
        }
        made
    });
    let v = volume(
        &made,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let tori = made
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .count();
    (v, tori)
}

fn truth(r: f64, turn: TurnChoice) -> f64 {
    let a = (1.0 - FRAC_PI_4) * r * r;
    let corners = if turn == TurnChoice::Mitre {
        4.0 * r * r * r * (5.0 / 3.0 - FRAC_PI_2)
    } else {
        TAU * (r * a - r * r * r / 6.0)
    };
    10800.0 + 44.0 * a + corners
}

/// Both radii, choices and modes on `body` at `x`, against the closed forms.
fn holds(body: &Brep, x: f64) {
    for promotes in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for turn in [TurnChoice::Auto, TurnChoice::Mitre] {
                for r in [1.5, 3.0] {
                    let (v, tori) = rounded((body, x), r, turn, (proofs, promotes), true);
                    let want = truth(r, turn);
                    // two nets' mitre rib is fitted within the approximation tolerance, 1e-5,
                    // over the r by r it crosses at each of the four corners; the choices
                    // stand 0.27 and 2.2 apart
                    assert!(
                        (v - want).abs() < 4.0 * r * r * 1e-5,
                        "x {x} r {r} {turn:?} {proofs:?} promotes {promotes}: {v} for {want}"
                    );
                    assert_eq!(tori, if turn == TurnChoice::Mitre { 0 } else { 4 });
                }
            }
        }
    }
}

#[test]
fn a_foot_beside_one_net_side_turns_one_way_at_all_corners() {
    holds(&bent(&post(), 0.0), 0.0);
}

#[test]
fn a_foot_beside_one_net_side_moved_far_and_mirrored_turns_the_same() {
    let body = bent(&post(), 0.0);
    holds(
        &placed(&body, &Affine::translation(Vec3::new(2000.0, 0.0, 0.0))),
        2000.0,
    );
    // mirrored in x = 5: the net on the other side
    let mirror = Affine::reflection(Point3::new(5.0, 0.0, 0.0), Vec3::X).unwrap();
    holds(&placed(&body, &mirror), 0.0);
}

#[test]
fn a_foot_beside_a_net_side_whose_knot_lies_below_the_foot_turns_the_same() {
    holds(&bent(&post(), -1.0), 0.0);
}

#[test]
fn a_foot_beside_flat_net_sides_turns_as_beside_planes() {
    let post = post();
    for faces in [sides(&post, false), sides(&post, true)] {
        holds(&scx_bodyq::nurbs_twin_of(&post, &faces).unwrap().body, 0.0);
    }
}

#[test]
fn a_foot_of_a_post_and_floor_all_nets_turns_as_the_planes() {
    holds(&scx_bodyq::nurbs_twin(&post(), &[]).unwrap().body, 0.0);
}

/// A wall that is no extrusion: the ball touches it where the upright is, so the corner is
/// the torus about the upright from the wall's normal at the pole.
#[test]
fn a_foot_beside_bowed_sides_rolls_at_all_corners() {
    let post = post();
    for all in [false, true] {
        let body = bowed(&post, all);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            // under Prove the check leaves the pair of a curved wall and the torus open in the
            // cell beside their shared pole, as beside an ellipse's wall
            let decided = proofs == Proofs::Sample;
            let (_, tori) = rounded((&body, 0.0), 1.5, TurnChoice::Auto, (proofs, true), decided);
            assert_eq!(tori, 4, "all {all} {proofs:?}");
        }
    }
}

/// The post's uprights are sharp edges on its foot, so each bowed wall goes on straight past them
/// under the styles asked by name (issue 3695). The ball still rolls about each upright on the wall
/// as it is: the same volume and four tori, on one bowed side and on four.
#[test]
fn a_foot_beside_bowed_sides_rolls_the_same_where_the_walls_go_on_straight() {
    let post = post();
    let how = (Proofs::Sample, true);
    for all in [false, true] {
        let body = bowed(&post, all);
        let before = rounded((&body, 0.0), 1.5, TurnChoice::Auto, how, true);
        for ends in [EndStyle::Square, EndStyle::RunOn] {
            let (v, tori) = rounded_to((&body, 0.0), 1.5, (TurnChoice::Auto, ends), how, true);
            // the rails on the walls are fitted within 1e-5 over the foot's 44 by the round's 1.5
            assert!(
                (v - before.0).abs() < 1e-4,
                "{ends:?}: {v} for {}",
                before.0
            );
            assert_eq!(tori, 4, "all {all} {ends:?}");
        }
    }
}

/// The slab's top as a net flat in space whose parameters run unevenly over it: quadratic both
/// ways, its middle control points off the middle, so a circle on it has no closed-form pcurve.
fn uneven_floor(body: &Brep) -> (Brep, FaceId) {
    let id = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .unwrap()
        .id();
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    // the slab's top is 40 x 42 from (-15, -15)
    let mut points = Vec::new();
    for x in [-20.0, -4.0, 30.0] {
        for y in [-20.0, 14.0, 32.0] {
            points.push([x, y, 0.0]);
        }
    }
    let net = NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None).unwrap();
    let with = [(id, Surface::Nurbs(Arc::new(net)))];
    let made = with_cx(Proofs::Sample, true, |cx| {
        scx_local::replace_faces(body, &with, cx).unwrap()
    });
    (made.body, id)
}

/// The turn's arc on a floor stored as a net is a fitted pcurve, so its use records how far
/// that stands from the arc: a use with no record reads as exact.
#[test]
fn the_arc_on_a_net_floor_records_its_distance_from_it() {
    let (body, floor) = uneven_floor(&post());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for r in [1.5, 3.0] {
            let ask = BlendAsk {
                edges: foot(&body, 0.0),
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let made = with_cx(proofs, false, |cx| {
                let made = blend_with(&body, &[ask], &BlendOptions::default(), cx)
                    .unwrap()
                    .done
                    .body;
                let found = scx_check::check(&made, cx, Scope::Full).unwrap();
                assert!(found.list.is_empty(), "r {r} {proofs:?}: {:?}", found.list);
                made
            });
            let on = made.face(floor).unwrap();
            assert!(matches!(on.surface(), Surface::Nurbs(_)));
            let mut arcs = 0;
            for u in on.uses() {
                let e = made.edge(u.record().edge).unwrap();
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let torus = e
                    .fins()
                    .any(|f| matches!(made.face(f.face).unwrap().surface(), Surface::Torus(_)));
                if !torus {
                    continue;
                }
                arcs += 1;
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    panic!("no pcurve");
                };
                let bound = u
                    .bound()
                    .expect("the arc's use states its distance")
                    .acc
                    .length()
                    .mm();
                let seen = (0..=2000)
                    .map(|k| {
                        let t = interval.evaluate(f64::from(k) / 2000.0);
                        (on.surface().point(pc.point(t)) - curve.point(t)).length()
                    })
                    .fold(0.0, f64::max);
                assert!(
                    seen <= bound && bound <= 1e-5,
                    "r {r} {proofs:?}: {seen} seen, {bound} recorded"
                );
                // fitted, not a closed form
                assert!(seen > 1e-12, "r {r} {proofs:?}: {seen}");
            }
            assert_eq!(arcs, 4, "r {r} {proofs:?}");
        }
    }
}

/// The routes of `body`'s foot corners at radius `r`, a swept turn asked.
fn foot_routes(body: &Brep, r: f64) -> Vec<CornerRoute> {
    let asks = [BlendAsk {
        edges: foot(body, 0.0),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        turn: TurnChoice::Swept,
        ..BlendOptions::default()
    };
    let made = plan(
        body,
        &asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let at = |c: &Corner| classify(body, &made, &asks, c, &opts);
    made.corners().iter().map(at).collect()
}

/// The ball beside a net wall touches it `r` up the upright, where the wall's normal is read.
/// An upright a hair shorter than that has no wall there and the turn is refused; a hair
/// longer, it is swept. Beside a net that is a plane no normal is read there: its round is the
/// plane's own cylinder, and the corners route as the plain post's at either height.
#[test]
fn a_foot_beside_a_net_side_is_swept_only_where_the_upright_reaches_the_ball() {
    let r = 3.0;
    let swept = CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept));
    let refused = CornerRoute::TurnRefused(SweptRefusal::NotSquare);
    for (h, want) in [(r + 1e-3, &swept), (r - 1e-3, &refused)] {
        let post = post_of(h);
        assert_eq!(
            foot_routes(&bowed(&post, true), r),
            vec![want.clone(); 4],
            "{h} high"
        );
        let flat = scx_bodyq::nurbs_twin_of(&post, &sides(&post, true)).unwrap();
        assert_eq!(
            foot_routes(&flat.body, r),
            foot_routes(&post, r),
            "{h} high"
        );
    }
}

/// The slab's top as a net flat about the post and raised by a bump beside it, `x` 15 to 22.5
/// and `y` 11.25 to 19.125 past the ball's reach, and the volume the bump adds.
fn bumped_floor(body: &Brep) -> (Brep, f64) {
    let f = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .unwrap();
    let (s, over) = (f.surface(), f.uv_box().unwrap());
    // sixteen equal pieces each way, quadratic, by the plane's own parameters
    let axis = |e: Extent1d| {
        let mut knots = vec![e.min(); 2];
        knots.extend((0..=16).map(|k| e.evaluate(f64::from(k) / 16.0)));
        knots.extend([e.max(); 2]);
        knots
    };
    let (us, vs) = (axis(over.x_interval()), axis(over.y_interval()));
    let greville = |k: &[f64], i: usize| 0.5 * (k[i + 1] + k[i + 2]);
    let mut points = Vec::new();
    let mut raised = 0;
    for i in 0..18 {
        for j in 0..18 {
            let p = s.point(Point2::new(greville(&us, i), greville(&vs, j)));
            let bump = (p.x - 18.75).abs() < 1e-6 && (p.y - 15.1875).abs() < 1e-6;
            raised += usize::from(bump);
            points.push([p.x, p.y, if bump { 0.5 } else { p.z }]);
        }
    }
    assert_eq!(raised, 1);
    let knots = |k: Vec<f64>| KnotVector::new(2, k).unwrap();
    let net = Net::new(18, 18, points).unwrap();
    let net = NurbsSurface::new(knots(us), knots(vs), net, None).unwrap();
    let id = f.id();
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    // a basis function's integral is a third of its three pieces' length
    (finished(draft, body), 0.5 * 2.5 * 2.625)
}

/// A floor that is no plane, flat where the ball touches it: the turn's arc is proved on the
/// net itself, with promotion on or off, and the rest of the floor does not matter.
#[test]
fn a_foot_on_a_floor_flat_only_about_the_post_rolls_at_all_corners() {
    let (body, bump) = bumped_floor(&post());
    for promotes in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for r in [1.5, 3.0] {
                let how = (proofs, promotes);
                let (v, tori) = rounded((&body, 0.0), r, TurnChoice::Auto, how, true);
                let want = truth(r, TurnChoice::Auto) + bump;
                assert_eq!(tori, 4, "r {r} {how:?}");
                assert!(
                    (v - want).abs() < 4.0 * r * r * 1e-5,
                    "r {r} {how:?}: {v} for {want}"
                );
            }
        }
    }
}

/// A post filling one corner of its slab, its one free upright on the origin, and the floor
/// about it a net of circles: about the upright from `0.9 r` out, nested off its axis inside,
/// so that the net is regular at the upright's foot and its hole and seam lie under the post.
/// The floor is flat from `r - 1e-6` out, where the rounds' rails run and the arc lies. The
/// circle at `r - 1.7e-6` is a control row, where the floor has the slope `slope`: the end of a dip
/// `1.7e-6 slope` deep that begins at `r - 5.1e-6`.
fn shouldered(r: f64, slope: f64) -> (Brep, FaceId) {
    let body = with_cx(Proofs::Sample, true, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = |s: [f64; 3]| s.map(Length::from_mm);
        let post = block(&at(0.0, 0.0, -2.0), mm([10.0, 12.0, 22.0]), cx).unwrap();
        let slab = block(&at(-15.0, -15.0, -5.0), mm([25.0, 27.0, 5.0]), cx).unwrap();
        boolean(&slab.body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let floor = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .unwrap()
        .id();
    // the circles by their radius: its knots, and the floor's slope at each from the third
    let (a, b, end) = (0.15 * r, 0.9 * r, 30.0);
    let [p, q, m, n] = [1e-6, 1.7e-6, 4.4e-6, 5.1e-6].map(|d| r - d);
    let radial = [a, a, a, b, n, m, q, q, p, end, end, end];
    let slopes = [0.0, 0.0, 0.0, -slope, slope, slope, 0.0, 0.0];
    let mut heights = vec![0.0];
    for (i, s) in slopes.iter().enumerate() {
        heights.push(heights[i] + s * 0.5 * (radial[i + 3] - radial[i + 1]));
    }
    assert!(heights[8].abs() < 1e-12, "the dip closes: {}", heights[8]);
    // four quarter arcs, their seam along the post's diagonal, run so that the net faces up: one
    // that faces down is turned round as it is put in, and the closed form reads rows from 0 only
    let half = fmath::cos(FRAC_PI_4);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for k in 0..9 {
        let odd = k % 2 == 1;
        let t = FRAC_PI_4 * f64::from(1 - k);
        for (i, z) in heights.iter().enumerate() {
            let out = 0.5 * (radial[i + 1] + radial[i + 2]) / if odd { half } else { 1.0 };
            let off = if i == 0 { 0.2 * r } else { 0.0 };
            points.push([off + out * fmath::cos(t), off + out * fmath::sin(t), *z]);
            weights.push(if odd { half } else { 1.0 });
        }
    }
    let round = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let net = NurbsSurface::new(
        KnotVector::new(2, round).unwrap(),
        KnotVector::new(2, radial.to_vec()).unwrap(),
        Net::new(9, 9, points).unwrap(),
        Some(Net::new(9, 9, weights).unwrap()),
    )
    .unwrap();
    let with = [(floor, Surface::Nurbs(Arc::new(net)))];
    let made = with_cx(Proofs::Sample, true, |cx| {
        scx_local::replace_faces(&body, &with, cx).unwrap()
    });
    (made.body, floor)
}

/// The ball touches the floor along the track the blend stores, not one beside it: on a floor
/// whose circle within the approximation tolerance of the arc is a control row with another
/// normal, the stored track is the flat one. A short distance between two tracks says nothing
/// of the turn from one's normal to the other's.
#[test]
fn the_arc_stored_on_a_net_floor_is_the_one_the_ball_touches() {
    for r in [1.5, 3.0] {
        for slope in [0.0, 0.05] {
            let (body, floor) = shouldered(r, slope);
            let edges: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let on = |p: Point3| {
                        p.z.abs() < 1e-9 && p.x > -1e-9 && p.y > -1e-9 && p.x.min(p.y).abs() < 1e-9
                    };
                    on(e.start().point()) && on(e.end().point())
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(edges.len(), 2);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("r {r} slope {slope} {proofs:?}");
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                // promotion off: a floor of no slope would be read as its plane
                let made = with_cx(proofs, false, |cx| {
                    let made = blend_with(&body, &[ask], &BlendOptions::default(), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e}"))
                        .done
                        .body;
                    let found = scx_check::check(&made, cx, Scope::Full).unwrap();
                    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
                    made
                });
                let on = made.face(floor).unwrap();
                let mut arcs = 0;
                for u in on.uses() {
                    let e = made.edge(u.record().edge).unwrap();
                    let torus = e
                        .fins()
                        .any(|f| matches!(made.face(f.face).unwrap().surface(), Surface::Torus(_)));
                    let (EdgeShape::Curve { curve, interval }, true) = (e.shape(), torus) else {
                        continue;
                    };
                    arcs += 1;
                    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                        panic!("{what}: no pcurve");
                    };
                    let bound = u.bound().expect("a distance").acc.length().mm();
                    let (mut gap, mut turn) = (0.0_f64, 0.0_f64);
                    for k in 0..=2000 {
                        let t = interval.evaluate(f64::from(k) / 2000.0);
                        let uv = pc.point(t);
                        gap = gap.max((on.surface().point(uv) - curve.point(t)).length());
                        let n = on.surface().normal(uv, [Approach::Above; 2]).unwrap();
                        turn = turn.max(Vec3::from(n).cross(Vec3::Z).length());
                    }
                    assert!(gap <= bound && bound <= 5e-6, "{what}: {gap}, {bound}");
                    // the tangent plane leaves the arc's by the tolerance over the arc's length
                    let most = 5e-6 / (r * FRAC_PI_2);
                    assert!(
                        turn <= most,
                        "{what}: the normal turns by {turn}, over {most}"
                    );
                }
                assert_eq!(arcs, 1, "{what}");
                let v = volume(
                    &made,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                // two rounds along the walls, 10 and 12, and one of the four turns
                let a = (1.0 - FRAC_PI_4) * r * r;
                let want = 5775.0 + 22.0 * a + FRAC_PI_2 * (r * a - r * r * r / 6.0);
                assert!((v - want).abs() < 1e-4, "{what}: {v} for {want}");
            }
        }
    }
}

/// All nets, one side bowed: the two corners beside it stay on their nets, the other two go to
/// their planes, and a turn asked swept between unequal rounds on the slab's rim refuses the
/// blend on either body. The refusal is the same whichever side is bowed, so wherever the
/// corners left on their nets come in the plan.
#[test]
fn a_flat_body_that_refuses_answers_the_same_in_every_order_of_the_corners() {
    let post = post();
    for side in sides(&post, true) {
        for flipped in [false, true] {
            let twin = scx_bodyq::nurbs_twin(&post, &[]).unwrap().body;
            let body = bowed_at(&twin, &[side]);
            // two edges of the slab's top meeting at (25, 27)
            let rim: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let (a, b) = (e.start().point(), e.end().point());
                    let on = |g: &dyn Fn(Point3) -> f64| g(a).abs() < 1e-6 && g(b).abs() < 1e-6;
                    on(&|p| p.z) && (on(&|p| p.x - 25.0) || on(&|p| p.y - 27.0))
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(rim.len(), 2);
            let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let mut asks = vec![
                ask(foot(&body, 0.0), 1.5),
                ask(vec![rim[0]], 1.0),
                ask(vec![rim[1]], 2.0),
            ];
            if flipped {
                asks.reverse();
            }
            let opts = BlendOptions {
                edge_turns: rim
                    .iter()
                    .map(|&e| EdgeTurn::new(e, TurnChoice::Swept, 0))
                    .collect(),
                ..BlendOptions::default()
            };
            let got = with_cx(Proofs::Sample, true, |cx| {
                blend_with(&body, &asks, &opts, cx).map(|_| ())
            });
            assert!(
                matches!(
                    got,
                    Err(InsertError::TurnRefused {
                        why: SweptRefusal::NotEqualConstant,
                        ..
                    })
                ),
                "{got:?}"
            );
        }
    }
}
