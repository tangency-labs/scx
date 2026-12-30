// Written for solidcorex. Apache-2.0.
//! Faces held as NURBS nets, moved to the exact place where something ends and past it (issue #1252).
//! With geometry promotion off the nets are read as the planes they are for the move, and every face
//! of the result is on its net again. The offset and the direct move give one body. The volumes are
//! sums and differences of blocks.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_local::{DraftAngle, Motion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{acos, asin, atan, powf};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_offset::{Join, OffsetError, direct, draft_faces, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn cube() -> Brep {
    block([-10.; 3], [10.; 3])
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// `b` with every face on a net.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// `b` with the face `f` on a net of the degree raised by `degree` and with `knots` inner knots, both ways:
/// flat, and not of the form that a Boolean reads as a plane.
fn dense(b: &Brep, f: FaceId, (degree, knots): (usize, usize)) -> Brep {
    let mut draft = scx_bodyq::nurbs_twin_of(b, &[f]).unwrap().body.edit();
    let face = draft.face_mut(f).unwrap();
    let Surface::Nurbs(net) = &face.surface else {
        panic!("no net");
    };
    let mut net = (**net).clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        net = net.elevate(axis, degree).unwrap_or(net);
        let over = net.knot_vector(axis).domain();
        for k in 1..=knots {
            let at = over.min() + over.length() * k as f64 / (knots + 1) as f64;
            net = net.insert_knot(axis, at, 1).unwrap();
        }
    }
    face.surface = Surface::Nurbs(Arc::new(net));
    draft.finish(&Document::default()).unwrap().0
}

/// The face lying at `z` along `axis`.
fn at(b: &Brep, axis: usize, z: f64) -> FaceId {
    let on = |p: Point3| (p.to_array()[axis] - z).abs() < 1e-8;
    let flat = |f: &Face<'_>| (f.uses()).all(|u| on(u.start().point()) && on(u.end().point()));
    b.faces().find(flat).unwrap().id()
}

/// The volume of `b`, which passes the full check.
fn sound(b: &Brep, name: &str) -> f64 {
    let checked = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    v.unwrap().value
}

const fn on_net(f: &Face<'_>) -> bool {
    matches!(f.surface(), Surface::Nurbs(_))
}

/// `f` of `b` moved by `by` along its outward normal, as an offset and as a direct move, sampled and
/// proved: every body has the volume `want`. With promotion on or off, and
/// `kept` told of each.
fn moved(b: &Brep, f: FaceId, by: f64, want: f64, promoted: bool, kept: impl Fn(&Brep) -> bool) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promoted);
        for direct in [false, true] {
            let name = format!("by {by}, promoted {promoted}, {proofs:?}, direct {direct}");
            let doc = Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made: Result<Brep, OffsetError> = if direct {
                direct::move_faces(b, &[f], Motion::Offset(mm(by)), cx).map(|d| d.body)
            } else {
                offset_faces(b, &[(f, mm(by))], Join::Extend, cx).map(|d| d.body)
            };
            let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let v = sound(&made, &name);
            assert!((v - want).abs() < 1e-6, "{name}: {v} not {want}");
            assert!(kept(&made), "{name}: the nets");
        }
    }
}

/// `b`, all nets, with `f` moved: whatever the setting the volume is right, and with promotion off every
/// face is a net.
fn moved_as_nets(b: &Brep, f: FaceId, by: f64, want: f64) {
    moved(b, f, by, want, true, |_| true);
    moved(b, f, by, want, false, |made| {
        made.faces().all(|f| on_net(&f))
    });
}

/// t1: a post 12 x 12 beside the block, 4 of it under the block, stands out 7 below, and its end goes back
/// by exactly that. All of it is nets here; `pulled_past_flush.rs` has the planes.
#[test]
fn a_post_of_nets_is_pushed_back_flush_and_a_hair_either_side() {
    let post = block([-18., -6., -17.], [-6., 6., 3.]);
    let b = nets(&both(&cube(), &post, BooleanOp::Union));
    let end = at(&b, 2, -17.);
    // The post beside the block and under it, less what the end gives.
    let whole = 8000. + 12. * 12. * 20. - 4. * 12. * 13.;
    for by in [6.99, 7., 7.01] {
        moved_as_nets(&b, end, -by, whole - 144. * by);
    }
}

/// t2: a boss 6 x 6, 7 high, pushed back flush, and past it into the block.
#[test]
fn a_boss_of_nets_is_pushed_back_flush_and_past_it() {
    let boss = block([-3., -3., -17.], [3., 3., -10.]);
    let b = nets(&both(&cube(), &boss, BooleanOp::Union));
    let end = at(&b, 2, -17.);
    for by in [6.99, 7., 7.01, 12.] {
        moved_as_nets(&b, end, -by, 8000. + 36. * (7. - by));
    }
}

/// t3: a flat face on a net of three rows and of degree three is read as the plane it is, whether promotion
/// is on or off, and is that net again where it is left.
#[test]
fn a_flat_net_of_any_rows_is_read_as_its_plane() {
    let one = |made: &Brep| made.faces().filter(on_net).count() == 1;
    let pocket = block([-4., -4., 4.], [4., 4., 12.]);
    let slot = block([-12., -2., -4.], [12., 2., 0.]);
    let holed = both(&cube(), &pocket, BooleanOp::Subtract);
    let slotted = both(&holed, &slot, BooleanOp::Subtract);
    for net in [(0, 1), (2, 0), (2, 2)] {
        for promoted in [true, false] {
            // The pocket's floor up past the top, and down past the underside, where none is left.
            let floor = at(&holed, 2, 4.);
            let b = dense(&holed, floor, net);
            moved(&b, floor, 6., 8000., promoted, |_| true);
            moved(&b, floor, 7., 8064., promoted, one);
            moved(&b, floor, -14., 8000. - 64. * 20., promoted, |made| {
                !made.faces().any(|f| on_net(&f))
            });
            // Down onto the roof of a slot 4 below it, and into the slot.
            let b = dense(&slotted, floor, net);
            let whole = 8000. - 64. * 6. - 20. * 4. * 4.;
            moved(&b, floor, -4., whole - 256., promoted, |_| true);
            moved(&b, floor, -5., whole - 256. - 32., promoted, |_| true);
        }
    }
}

/// t5: the wall of a pocket pushed through the gap beside it into a second arm of the plate, onto the arm's
/// near side, into it and out of its far end.
#[test]
fn a_wall_of_nets_is_pushed_through_a_gap_into_the_next_arm() {
    for (floor, depth) in [(-1., 5.), (2., 3.)] {
        let plate = block([0., 0., 0.], [40., 20., 5.]);
        let gap = block([30., 3., -1.], [36., 21., 7.]);
        let pocket = block([8., 7., floor], [14., 13., 8.]);
        let b = both(&plate, &gap, BooleanOp::Subtract);
        let b = nets(&both(&b, &pocket, BooleanOp::Subtract));
        let wall = at(&b, 0, 14.);
        let start = 40. * 20. * 5. - 6. * 17. * 5. - 36. * depth;
        for by in [15.99_f64, 16., 17., 22., 23., 26., 27.] {
            let cut = by.min(16.) + (by - 22.).clamp(0., 4.);
            moved_as_nets(&b, wall, -by, start - 6. * depth * cut);
        }
    }
}

/// A frustum of 10 by 10 whose sides, all four or two of them, meet 10 over its foot, cut off at 6.
fn tapered(all: bool) -> Brep {
    let r = 5. * (1. - 0.6);
    let y = if all { r } else { 5. };
    let p = Point3::new;
    let points = [
        p(-5., -5., 0.),
        p(5., -5., 0.),
        p(5., 5., 0.),
        p(-5., 5., 0.),
        p(-r, -y, 6.),
        p(r, -y, 6.),
        p(r, y, 6.),
        p(-r, y, 6.),
    ];
    let faces = [
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    run(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body
}

/// t4: a tapered top between walls that are nets, moved up to where they meet and past it, alone and on a
/// plate. The whole tip is on it then: a third of the foot by the height, or half of it for two sides.
#[test]
fn a_tapered_top_between_nets_closes_where_they_meet() {
    let plate = block([-10., -10., -5.], [20., 10., 0.]);
    for all in [true, false] {
        let over = tapered(all);
        let share = if all { 3. } else { 2. };
        let whole = 100. * 10. / share;
        for (b, more) in [
            (over.clone(), 0.),
            (both(&plate, &over, BooleanOp::Union), 3000.),
        ] {
            let b = nets(&b);
            let top = at(&b, 2, 6.);
            let left = whole * powf(0.001, share);
            moved_as_nets(&b, top, 3.99, more + whole - left);
            moved_as_nets(&b, top, 4., more + whole);
            moved_as_nets(&b, top, 5., more + whole);
        }
    }
}

/// t6: a pocket 12 deep in the top of the block, 2 from its side x = 10. The side leans in by 3 over the
/// block's 20, so past the pocket's wall from 40/3 up: the pocket is open there. With every face a net the
/// pocket's walls, flat or round, are read as what they are.
#[test]
fn a_side_drafted_past_a_pocket_of_nets_opens_it() {
    let lean = 0.15_f64;
    let block = block([-10., -10., 0.], [10., 10., 20.]);
    let round = {
        let f = Frame::new(Point3::new(0., 0., 8.), Vec3::Z, Vec3::X).unwrap();
        run(|cx| scx_make::cylinder(&f, mm(8.), mm(20.), cx))
            .unwrap()
            .body
    };
    let square = self::block([-8., -8., 8.], [8., 8., 28.]);
    // The pocket's section left of the plane at the distance `x` from its axis.
    let disc = |x: f64| 64. * (PI - acos(x / 8.)) + x * (64. - x * x).max(0.).sqrt();
    let row = |x: f64| 16. * (x + 8.);
    let sections: [(&Brep, &dyn Fn(f64) -> f64); 2] = [(&round, &disc), (&square, &row)];
    for (pocket, section) in sections {
        let b = both(&block, pocket, BooleanOp::Subtract);
        // Simpson's rule over the heights below the opening and above it.
        let over = |from: f64, to: f64| {
            let (n, h) = (20_000, (to - from) / 20_000.);
            let at = |i: i32| section((10. - lean * (from + h * f64::from(i))).min(8.));
            let sum: f64 = (0..=n)
                .map(|i| match i {
                    _ if i == 0 || i == n => at(i),
                    _ if i % 2 == 1 => 4. * at(i),
                    _ => 2. * at(i),
                })
                .sum();
            sum * h / 3.
        };
        let opens = 2. / lean;
        let want = 8000. - 20. * lean * 200. - over(8., opens) - over(opens, 20.);
        let b = nets(&b);
        let side = at(&b, 0, 10.);
        let foot = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
        for promoted in [true, false] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("promoted {promoted}, {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(!promoted);
                let doc = Document::default();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let lean = DraftAngle::FromPull(atan(lean));
                let made = draft_faces(&b, &[side], &foot, UnitVec3::Z, lean, cx);
                let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
                let v = sound(&made, &name);
                assert!((v - want).abs() < 1e-5, "{name}: {v} not {want}");
                assert!(promoted || made.faces().all(|f| on_net(&f)), "{name}");
            }
        }
    }
}

/// `b` with `f` on a net whose directions stand turned in its plane, no larger than the face takes.
fn turned_net(b: &Brep, f: FaceId) -> Brep {
    let face = b.face(f).unwrap();
    let Surface::Plane(p) = face.surface() else {
        panic!("no plane");
    };
    let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
    let (x, y) = (p.frame().x().as_vec(), p.frame().y().as_vec());
    let (x, y) = (x * 0.8 + y * 0.6, y * 0.8 - x * 0.6);
    let ends = |d: Vec3| {
        let along = face.uses().map(|u| (u.start().point() - o).dot(d));
        along.fold([f64::MAX, f64::MIN], |[lo, hi], t| [lo.min(t), hi.max(t)])
    };
    let ([x0, x1], [y0, y1]) = (ends(x), ends(y));
    let large = Plane::new(Frame::new(o + x * x0 + y * y0, z, x).unwrap());
    let over = Extent2d::from_bounds(0., 0., x1 - x0, y1 - y0).unwrap();
    let net = Surface::Nurbs(Arc::new(Surface::Plane(large).to_nurbs(&over).unwrap()));
    let doc = Document::default();
    let mut draft = b.edit();
    let loops = face.record().loops.iter();
    let loops: Vec<Vec<_>> = loops
        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
        .collect();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let written = draft.fitted_loops(&net, &loops, &[], &doc, Proofs::Prove, budget, stop);
    let written = written.unwrap().0;
    draft.edit_face(f, |r| {
        r.surface = net;
        r.loops = written;
    });
    draft.finish(&doc).unwrap().0
}

/// The top of a step, 4 above the rest, moved down to 2e-5 under it, every face on a net that stands turned in
/// it. The wall left is 2e-5 high and runs off its net by less than the resolution: the net is continued under
/// it all the same, so that no edge stands off its face.
#[test]
fn a_net_is_continued_under_a_wall_that_runs_off_it_by_a_hair() {
    let low = block([-15., -10., 0.], [15., 10., 10.]);
    let high = block([-15., -10., 10.], [-1., 10., 14.]);
    let mut b = both(&low, &high, BooleanOp::Union);
    let faces: Vec<FaceId> = b.faces().map(Face::id).collect();
    for f in faces {
        b = turned_net(&b, f);
    }
    let top = at(&b, 2, 14.);
    for by in [4.00002, 4.5] {
        moved_as_nets(&b, top, -by, 6000. + 280. * (4. - by));
    }
}

/// t7: a top between a round wall and an upright one, all nets: the wall of radius 10 about the edge
/// `x = 10` of the foot, the upright one at `x = 6`. They meet `sqrt(84)` over the foot; the top, at 8,
/// goes up to there and past it by the direct move.
#[test]
fn a_top_beside_a_round_net_closes_where_the_walls_meet() {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0., 0.), p(6., 0.)),
        Segment::line(p(6., 0.), p(6., 8.)),
        Segment::line(p(6., 8.), p(4., 8.)),
        Segment::arc(p(10., 0.), p(4., 8.), p(0., 0.), Sense::Forward),
    ];
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0., -1., 0.), Vec3::X).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(20.));
    let made = run(|cx| scx_make::extrude(&region, &frame, span, cx)).unwrap();
    let high = 84_f64.sqrt();
    // Under the arc up to `h`, less the strip from 6 to 10.
    let section = |h: f64| 0.5 * (h * (100. - h * h).sqrt() + 100. * asin(h / 10.)) - 4. * h;
    let b = nets(&made.body);
    let top = at(&b, 2, 8.);
    moved_as_nets(&b, top, 1., 20. * section(9.));
    for by in [high - 8., 3.] {
        for promoted in [true, false] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("by {by}, promoted {promoted}, {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(!promoted);
                let doc = Document::default();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = direct::move_faces(&b, &[top], Motion::Offset(mm(by)), cx);
                let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
                let v = sound(&made, &name);
                let want = 20. * section(high);
                assert!((v - want).abs() < 1e-6, "{name}: {v} not {want}");
                assert_eq!(made.faces().len(), 5, "{name}");
                assert!(promoted || made.faces().all(|f| on_net(&f)), "{name}");
            }
        }
    }
}
