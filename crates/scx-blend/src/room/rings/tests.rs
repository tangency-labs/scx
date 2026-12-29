// Written for solidcorex. Apache-2.0.
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeUse, RegionId, ShellId, ShellRecord, VertexRecord,
};
use scx_curve::{Circle, Circle2, Line, Line2};
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use scx_testkit::bodies::made;

use super::*;

type Said = (Result<Passed, InsertError>, u64);

/// [`inside_out`] of `face` as if the blend had made `new`: what it says, and the units it took. The stop
/// is set after `halt` of them.
fn ask_of(face: Face<'_>, new: &BTreeSet<FaceId>, grant: u64, halt: u64) -> Said {
    let (mut budget, stop) = (Budget::new(grant), Stop::new());
    let mut meter = Meter::new(&mut budget, &stop);
    meter.halt = halt;
    let said = inside_out(face, &[], new, 1e-5, &mut meter);
    (said, budget.used())
}

/// The top of `body`, a plate 5 high.
fn top(body: &Brep) -> Face<'_> {
    let mut tops = body.faces().filter(|f| {
        let plane = matches!(f.surface(), Surface::Plane(_));
        plane && f.bounding_box().is_some_and(|b| b.z_min() > 4.0)
    });
    tops.next().unwrap()
}

/// [`ask_of`] the top of a plate, every other face made.
fn ask(body: &Brep, grant: u64, halt: u64) -> Said {
    let top = top(body);
    let new = body.faces().map(Face::id).filter(|&f| f != top.id());
    ask_of(top, &new.collect(), grant, halt)
}

/// The walls of round holes of radius `r`.
fn bores(body: &Brep, r: f64) -> BTreeSet<FaceId> {
    let bore = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
    body.faces().filter(bore).map(Face::id).collect()
}

/// A plate 5 high of `outline` with round holes: the centre and radius of each.
fn plate(outline: Vec<Segment>, holes: &[(Point2, f64)]) -> Brep {
    let doc = Document::default();
    let holes = holes.iter().map(|&(c, r)| {
        let on = Point2::new(c.x + r, c.y);
        vec![Segment::circle_seamed_at(c, r, on, Sense::Reversed).unwrap()]
    });
    let region = Region::new(outline, holes.collect(), doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc);
    body.unwrap().body
}

fn polygon(corners: &[Point2]) -> Vec<Segment> {
    let next = corners.iter().cycle().skip(1);
    corners
        .iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

fn boxed(x: f64, y: f64) -> Vec<Segment> {
    polygon(&[[0.0, 0.0], [x, 0.0], [x, y], [0.0, y]].map(|[x, y]| Point2::new(x, y)))
}

/// Every short grant and every stop end the reading of `body`'s top, which takes `all` units: `steps`
/// of each tried.
fn ends_early(body: &Brep, all: u64, steps: u64) {
    let short = ask(body, all - 1, u64::MAX).0;
    assert!(matches!(short, Err(InsertError::Exhausted(_))));
    for part in 0..steps {
        let at = all * part / steps;
        let (short, used) = ask(body, at, u64::MAX);
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{at} of {all}: {used}"
        );
        let (halted, used) = ask(body, u64::MAX, at);
        assert!(
            matches!(halted, Err(InsertError::Stopped)),
            "{at} of {all}: {used}"
        );
    }
}

/// Row PF11386: a plate with `n` holes, every loop of its top the blend's: none is refused, and
/// every short grant and a stop end it. Four times the holes are sixteen times the pairs, and
/// cost no more than eight times: a hole meets those of its own column in the sweep.
#[test]
fn a_plate_of_many_rounded_holes_is_not_asked_pair_by_pair() {
    let work = [250_u32, 1000].map(|n| {
        let holes = (0..n).map(|i| {
            let c = [i % 25, i / 25].map(|k| f64::from(k) * 10.0 + 5.0);
            (Point2::new(c[0], c[1]), 3.0)
        });
        let side = f64::from(n.div_ceil(25)) * 10.0;
        let body = plate(boxed(250.0, side), &holes.collect::<Vec<_>>());
        let (said, used) = ask(&body, u64::MAX, u64::MAX);
        assert!(matches!(said, Ok(Passed::None)));
        if n == 250 {
            ends_early(&body, used, 16);
        }
        used
    });
    println!("{work:?} units for 250 and 1,000 holes");
    assert!(work[1] < 8 * work[0], "{work:?}");
    // most of it the regions the holes bound, each read once alone and once with the others
    assert!(work[1] < 200_000, "{work:?}");
}

/// Row PF11386 (t2 1380D): of a plate with 3,000 holes the blend made the wall of one: nothing is asked,
/// and the walk over the short loops of the others is paid for together.
#[test]
fn the_loops_a_blend_does_not_bound_are_paid_for_together() {
    let holes = (0..3000).map(|i| {
        let c = [i % 100, i / 100].map(|k| f64::from(k) * 10.0 + 5.0);
        (Point2::new(c[0], c[1]), if i == 1500 { 2.0 } else { 3.0 })
    });
    let body = plate(boxed(1000.0, 300.0), &holes.collect::<Vec<_>>());
    let (top, new) = (top(&body), bores(&body, 2.0));
    assert_eq!(new.len(), 1);
    let (said, used) = ask_of(top, &new, u64::MAX, u64::MAX);
    assert!(matches!(said, Ok(Passed::None)));
    assert!(used >= 3 * 3000 / 16, "{used}");
    for at in [0, used / 2, used - 1] {
        let (short, _) = ask_of(top, &new, at, u64::MAX);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{at}");
        let (halted, _) = ask_of(top, &new, u64::MAX, at);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{at}");
    }
}

/// The uv circle of radius `r` about the origin, run by `sense`.
fn round(r: f64, sense: Sense) -> Curve2 {
    let at = Frame2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
    Curve2::Circle(Circle2::new(at, Length::from_mm(r), sense).unwrap())
}

/// The patch `(u, v, u^2 + v^2)` over `[-4, 4]^2` with the loop of radius 3 about its middle as its
/// outside and, in this order, holes of `radii`; each loop lies level, and a flat disc fills it.
/// The patch, and the discs of the loops in order.
fn bowl(radii: &[f64]) -> (Brep, FaceId, Vec<FaceId>) {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
    let (mut loops, mut discs) = (Vec::new(), Vec::new());
    for (k, &r) in [3.0].iter().chain(radii).enumerate() {
        let o = Point3::new(0.0, 0.0, r * r);
        let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let v = d.add_vertex(VertexRecord::new(o + Vec3::X * r)).unwrap();
        let curve = Curve::Circle(Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap());
        let shape = EdgeShape::Curve {
            curve,
            interval: turn,
        };
        let edge = d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
        let along = |sense: Sense| {
            let curve = round(r, Sense::Forward);
            let interval = turn;
            LoopRecord::new(vec![EdgeUse::new(
                edge,
                sense,
                UseGeom::Pcurve { curve, interval },
            )])
        };
        loops.push(along(if k == 0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }));
        let disc = Surface::Plane(Plane::new(at));
        let disc = FaceRecord::new(disc, [shell; 2], vec![along(Sense::Forward)]);
        discs.push(d.add_face(disc).unwrap());
    }
    let knots = || KnotVector::new(2, vec![-4.0, -4.0, -4.0, 4.0, 4.0, 4.0]).unwrap();
    let at = [(-4.0, 16.0), (0.0, -16.0), (4.0, 16.0)];
    let net = at
        .iter()
        .flat_map(|u| at.iter().map(|v| [u.0, v.0, u.1 + v.1]));
    let net = Net::new(3, 3, net.collect()).unwrap();
    let patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let patch = Surface::Nurbs(std::sync::Arc::new(patch));
    let patch = d
        .add_face(FaceRecord::new(patch, [shell; 2], loops))
        .unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (body, patch, discs)
}

/// Row PF11386 (t2 1380D): a hole of a bowl that has passed into another stands 3 below it, far apart in
/// space, and the face's outside, which the blend did not make, is larger than both. It is refused, in
/// either order, and with the outside made too; one hole alone, and one in the outside, are clear.
#[test]
fn a_hole_passed_into_another_far_below_it_is_refused() {
    let asked = |radii: &[f64], outside: bool| {
        let (body, patch, discs) = bowl(radii);
        let new = discs.into_iter().skip(usize::from(!outside)).collect();
        let face = body.face(patch).unwrap();
        ask_of(face, &new, u64::MAX, u64::MAX).0.unwrap()
    };
    for radii in [[2.0, 1.0], [1.0, 2.0]] {
        for outside in [false, true] {
            let said = asked(&radii, outside);
            assert!(matches!(said, Passed::Refused(_)), "{radii:?} {outside}");
        }
    }
    assert!(matches!(asked(&[2.0], false), Passed::None));
    assert!(matches!(asked(&[2.0], true), Passed::None));
}

/// Row PF11386: two holes that stand apart in a bar's round side are clear by their boxes in uv, the bar's
/// rims not asked.
#[test]
fn holes_apart_in_a_round_side_are_clear_by_their_boxes() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let mut body = {
        let bar = scx_make::cylinder(
            &Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(40.0),
            &mut cx,
        );
        bar.unwrap().body
    };
    for z in [10.0, 30.0] {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Y, Vec3::X).unwrap();
        let bore = scx_make::cylinder(&at, Length::from_mm(2.0), Length::from_mm(12.0), &mut cx);
        let cut = boolean(&body, &bore.unwrap().body, BooleanOp::Subtract, &mut cx);
        body = cut.unwrap().body;
    }
    let new = bores(&body, 2.0);
    let side = bores(&body, 10.0);
    let side = body.face(*side.first().unwrap()).unwrap();
    let mut meter = (Budget::unlimited(), Stop::new());
    let mut meter = Meter::new(&mut meter.0, &meter.1);
    let mut loops = Vec::new();
    for l in side.loops() {
        let uses: Vec<_> = l.uses().collect();
        let across = uses.iter().flat_map(|u| u.edge().fins()).map(|f| f.face);
        if let Some(f) = across.into_iter().find(|f| new.contains(f)) {
            loops.push(Rails::new(side, uses, f, 1e-5, &mut meter).unwrap());
        }
    }
    assert!(loops.len() == 2 && loops.iter().all(|l| l.hole));
    let near = neighbours(&mut loops, side.surface(), &mut meter).unwrap();
    assert!(near.iter().all(BTreeSet::is_empty), "{near:?}");
    let said = ask_of(side, &new, u64::MAX, u64::MAX).0;
    assert!(matches!(said, Ok(Passed::None)));
}

/// Row PF11386 (t2 1381R): a place read 3.3e12 from its pcurve's origin is told to 2e-3 only, and a net
/// may have any number of knots there. Over 16 patches it is enclosed, and they are paid for after the
/// side is told and before the first is read; over 1,156 it is no witness, for one unit more than the side.
#[test]
fn a_place_over_many_patches_is_no_witness() {
    let (far, h) = (1_099_511_627_776.0, 1.0 / 4096.0); // 2^40
    let net = |n: u32| {
        let inner = (0..=n).map(|i| (2.5 + f64::from(i) / f64::from(n)) * h);
        let at: Vec<f64> = [-4.0].into_iter().chain(inner).chain([4.0]).collect();
        let knots = [-4.0].into_iter().chain(at.iter().copied()).chain([4.0]);
        let knots = KnotVector::new(1, knots.collect()).unwrap();
        let rows = at
            .iter()
            .flat_map(|&u| at.iter().map(move |&v| [u, v, 0.0]));
        let rows = Net::new(at.len(), at.len(), rows.collect()).unwrap();
        let net = NurbsSurface::new(knots.clone(), knots, rows, None).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    };
    let corners = [[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]].map(|[u, v]| Point2::new(u, v));
    let next = corners.iter().cycle().skip(1);
    let uses = corners.iter().zip(next).enumerate().map(|(k, (&p, &q))| {
        let curve = Curve2::Line(Line2::new(p, q - p).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let edge = EdgeId::from_raw(k as u32);
        EdgeUse::new(edge, Sense::Forward, UseGeom::Pcurve { curve, interval })
    });
    let square = LoopRecord::new(uses.collect());
    let from = Point2::new(-3.0 * far, -3.0 * far);
    let away = Curve2::Line(Line2::new(from, Vec2::new(3.0, 3.0)).unwrap());
    for (n, told) in [(2, true), (32, false)] {
        let rec = FaceRecord::new(net(n), [ShellId::from_raw(0); 2], vec![square.clone()]);
        let region = PaidRegion::read(rec, &mut |_| Ok::<_, InsertError>(())).unwrap();
        let ask = |grant: u64, halt: u64, side: bool| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            meter.halt = halt;
            let said = if side {
                let on = is_on(&region, &away, far + h, UvSide::Outside, &mut meter);
                on.map(|cell| cell.is_some())
            } else {
                is_past(&region, &away, far + h, core::iter::empty(), &mut meter)
            };
            (said, budget.used())
        };
        let (on, side) = ask(u64::MAX, u64::MAX, true);
        assert!(on.unwrap(), "{n}");
        let (said, used) = ask(u64::MAX, u64::MAX, false);
        assert_eq!(said.unwrap(), told, "{n}");
        // 16 patches of four poles
        assert_eq!(used, side + 1 + if told { 64 } else { 0 }, "{n}");
        // spent or stopped once the side is told: before the knots are searched, and before a patch is read
        for at in (side..used).take(2) {
            let (short, _) = ask(at, u64::MAX, false);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{n} {at}");
            let (halted, _) = ask(u64::MAX, at, false);
            assert!(matches!(halted, Err(InsertError::Stopped)), "{n} {at}");
        }
    }
}

/// Row PF11386 (t2 1380D): a place of a pcurve read 3.3e12 from its origin comes out 7.7e-4 from where it
/// is, on the other side of a straight side 5e-6 away. Nothing is said of it, whichever side the
/// material is on; of a place as near, read near the origin, both are told.
#[test]
fn a_pcurve_s_rounded_place_is_no_witness() {
    let (far, h) = (1_099_511_627_776.0, 1.0 / 4096.0); // 2^40
    let ten = 10f64.sqrt();
    let (d, n) = (
        Vec2::new(3.0 / ten, 1.0 / ten),
        Vec2::new(1.0 / ten, -3.0 / ten),
    );
    // the square 200 wide on one side of the line `n . p = 5e-6`
    let square = |greater: bool| {
        let o = Point2::new(0.0, 0.0) + n * 5e-6;
        let (a, b) = (o - d * 100.0, o + d * 100.0);
        let corners = if greater {
            [b, a, a + n * 200.0, b + n * 200.0]
        } else {
            [a, b, b - n * 200.0, a - n * 200.0]
        };
        let next = corners.iter().cycle().skip(1);
        let uses = corners.iter().zip(next).enumerate().map(|(k, (&p, &q))| {
            let curve = Curve2::Line(Line2::new(p, q - p).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            let edge = EdgeId::from_raw(k as u32);
            EdgeUse::new(edge, Sense::Forward, UseGeom::Pcurve { curve, interval })
        });
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let loops = vec![LoopRecord::new(uses.collect())];
        FaceRecord::new(plane, [ShellId::from_raw(0); 2], loops)
    };
    let line = |x: f64, y: f64| Line2::new(Point2::new(x, y), Vec2::new(3.0, 1.0)).unwrap();
    let away = line(-3.0 * far, -far);
    // it is at (3h, h), on the line n . p = 0, and evaluated at (4h, h)
    let at = Curve2::Line(away).point(far + h);
    assert!(at.x == 4.0 * h && at.y == h, "{at:?}");
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut meter = Meter::new(&mut budget, &stop);
    let mut told = |greater: bool, line: Line2, t: f64| {
        let region = meter.region(square(greater)).unwrap();
        let curve = Curve2::Line(line);
        let inside = is_on(&region, &curve, t, UvSide::Inside, &mut meter).unwrap();
        let out = is_past(&region, &curve, t, core::iter::empty(), &mut meter).unwrap();
        (inside.is_some(), out)
    };
    assert_eq!(told(false, away, far + h), (false, false));
    assert_eq!(told(true, away, far + h), (false, false));
    assert_eq!(told(false, line(0.0, 0.0), h), (true, false));
    assert_eq!(told(true, line(0.0, 0.0), h), (false, true));
}

/// Row PF11386: holes over one another, so that the sweep along x tells none from another and every
/// pair of boxes is asked: a stop during it ends it, and so does the grant.
#[test]
fn a_stop_ends_a_sweep_of_holes_over_one_another() {
    let holes: Vec<_> = (0..200)
        .map(|i| (Point2::new(5.0, f64::from(i) * 10.0 + 5.0), 3.0))
        .collect();
    let body = plate(boxed(10.0, 2000.0), &holes);
    let (said, used) = ask(&body, u64::MAX, u64::MAX);
    assert!(matches!(said, Ok(Passed::None)));
    // each pair of the 201 boxes
    assert!(used > 200 * 201 / 2, "{used}");
    ends_early(&body, used, 64);
}

/// Row PF11386: a face with one loop has nothing to ask. A short loop is free; a long one is walked
/// over for a vertex it comes back to, which is paid for and can be stopped before it starts.
#[test]
fn a_long_loop_alone_is_paid_for_though_nothing_is_asked() {
    let (said, used) = ask(&plate(boxed(10.0, 10.0), &[]), 0, u64::MAX);
    assert!(matches!(said, Ok(Passed::None)) && used == 0, "{used}");
    let n = 2000;
    let corners: Vec<_> = (0..n)
        .map(|i| {
            let (s, c) =
                scx_num::fmath::sin_cos(f64::from(i) / f64::from(n) * core::f64::consts::TAU);
            Point2::new(100.0 * c, 100.0 * s)
        })
        .collect();
    let body = plate(polygon(&corners), &[]);
    let (said, used) = ask(&body, u64::MAX, u64::MAX);
    assert!(
        matches!(said, Ok(Passed::None)) && used >= 3 * 2000 / 16,
        "{used}"
    );
    assert!(matches!(
        ask(&body, 0, u64::MAX),
        (Err(InsertError::Exhausted(_)), _)
    ));
    assert!(matches!(
        ask(&body, u64::MAX, 0),
        (Err(InsertError::Stopped), 0)
    ));
}

/// Row PF11386: a trim of 2,000 spans about a hole. Its box, its boundary and the way from it to the
/// hole are paid by the spans, not as one edge.
#[test]
fn a_trim_of_many_spans_is_paid_for_by_its_spans() {
    let doc = Document::default();
    let spans = 2000_u32;
    let at = |i: u32| f64::from(i) / f64::from(spans);
    let knots: Vec<f64> = [0.0; 3]
        .into_iter()
        .chain((0..=spans).map(at))
        .chain([1.0; 3])
        .collect();
    let poles = spans + 3;
    let net: Vec<[f64; 2]> = (0..poles)
        .map(|i| {
            let x = f64::from(i) / f64::from(poles - 1);
            [40.0 * x, 3.0 * x * (1.0 - x)]
        })
        .collect();
    let block = scx_testkit::bodies::spline_block((3, &knots), &net, 20.0, [0.0, 5.0], &doc);
    let block = block.unwrap().draft.finish(&doc).unwrap().0;
    let low = Frame::new(Point3::new(20.0, 10.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let post = scx_make::cylinder(&low, Length::from_mm(3.0), Length::from_mm(7.0), &mut cx);
    let body = boolean(&block, &post.unwrap().body, BooleanOp::Subtract, &mut cx);
    let body = body.unwrap().body;
    let (said, used) = ask(&body, u64::MAX, u64::MAX);
    assert!(matches!(said, Ok(Passed::None)));
    assert!(used > 2 * u64::from(spans), "{used}");
    ends_early(&body, used, 32);
    // the bore's wall alone made, neither the outline nor its box is read: a walk over five uses
    let (said, used) = ask_of(top(&body), &bores(&body, 3.0), u64::MAX, u64::MAX);
    assert!(matches!(said, Ok(Passed::None)) && used <= 1, "{used}");
}

/// Row PF11386: a slanting plate with one hole, every loop of its top the blend's. At 2e-5 from
/// a straight side it is proved clear, all sides straight. With the next side an arc whose circle
/// runs on through the hole it is clear at 1, by pieces; at 2e-5 they are not all told apart, and
/// that is said.
#[test]
fn a_hole_a_hair_from_a_side_is_in_doubt_beside_an_arc_that_runs_at_it() {
    let (s, c) = scx_num::fmath::sin_cos(0.5);
    let at = |x: f64, y: f64| Point2::new(c * x - s * y, s * x + c * y);
    for (arc, wall, clear) in [(false, 2e-5, true), (true, 1.0, true), (true, 2e-5, false)] {
        let q = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]].map(|[x, y]| at(x, y));
        let mut outline = polygon(&q);
        if arc {
            outline[1] = Segment::arc(at(15.0, 10.0), q[1], q[2], Sense::Forward);
        }
        let body = plate(outline, &[(at(10.0, 3.0 + wall), 3.0)]);
        match ask(&body, u64::MAX, u64::MAX).0.unwrap() {
            Passed::None => assert!(clear, "{arc} {wall}"),
            Passed::Doubt => assert!(!clear, "{arc} {wall}"),
            Passed::Refused(e) => panic!("{arc} {wall}: {e:?}"),
        }
    }
}

/// Row PF11386 (t2 1377W): an arc whose parameters are far out. The middle of its interval rounds to
/// a sixteenth past its start, two thirds of the way along, and half its length from there does not
/// reach the start; the crest at angle 0 is on the arc and counts, 2e-5 past where its ends stand.
/// Of the same arc near 0, and of one a tenth of a radian past the crest, the ends say it all.
#[test]
fn an_arc_s_crest_is_kept_where_its_middle_is_rounded() {
    let far = 140_737_488_355_328.0; // 2^47
    let arc = |turn: f64, from: f64, long: f64| {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let x = Vec3::new(c, s, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
        let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        (
            Curve::Circle(circle),
            Extent1d::new(from, from + long).unwrap(),
        )
    };
    let (c, over) = arc(3.066_662_303_111_628_7, far, 0.09375);
    let ends = [over.min(), over.max()].map(|t| c.point(t).x);
    assert!(ends.iter().all(|&x| x < 0.99998), "{ends:?}");
    assert!(farthest(&c, over, Vec3::X).hi >= 1.0);
    let (c, over) = arc(-0.01, 0.0, 0.09375);
    assert!(farthest(&c, over, Vec3::X).hi >= 1.0);
    let (c, over) = arc(0.1, 0.0, 0.09375);
    let most = farthest(&c, over, Vec3::X);
    assert!(most.hi < 0.996, "{most:?}");
}

/// Row PF11386 (t2 1377W): two lines that cross, one of them read 3.3e12 from its origin, where its
/// middle rounds to a 4,096th past the crossing: they are not said to be apart, and a place 4.7e-6 from
/// it, whose foot comes out 7.7e-4 away, is not said to be farther than 1e-5. Near the origin both are
/// told.
#[test]
fn what_a_line_far_from_its_origin_loses_is_no_proof() {
    let line = |x: f64, y: f64, dx: f64, dy: f64| {
        let d = Vec3::new(dx, dy, 0.0);
        Curve::Line(Line::new(Point3::new(x, y, 0.0), d).unwrap())
    };
    let (far, h) = (1_099_511_627_776.0, 1.0 / 4096.0); // 2^40
    let a = line(-3.0 * far, -far, 3.0, 1.0);
    let ta = Extent1d::new(far - 1.0, far + 1.0 + 2.0 * h).unwrap();
    let b = line(0.0, 0.0, 0.0, 1.0);
    let tb = Extent1d::new(-4e-5, 4e-5).unwrap();
    assert!(!lines_apart(&a, ta, &b, tb) && !lines_apart(&b, tb, &a, ta));
    let p = wide(Vec3::new(3.0 * h, h + 5e-6, 0.0));
    let farther = |curve: &Curve, over: Extent1d, limit: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        farther(p, curve, over, limit, &mut Meter::new(&mut budget, &stop)).unwrap()
    };
    assert!(!farther(&a, ta, 1e-5));
    let (a, ta) = (line(0.0, 0.0, 3.0, 1.0), Extent1d::new(-1.0, 1.0).unwrap());
    assert!(!farther(&a, ta, 4.8e-6) && farther(&a, ta, 4.7e-6));
    assert!(!lines_apart(&a, ta, &b, tb));
    assert!(lines_apart(&a, ta, &line(0.0, 1e-12, 3.0, 1.0), ta));
}

/// Row PF11386: past the tip of a wedge of 0.02 radians a place 5e-5 from it is no more than 5e-7
/// beyond either side. That does not hold it within 1e-5 of the face.
#[test]
fn a_place_past_a_sharp_tip_is_not_held_by_the_sides() {
    let (s, c) = scx_num::fmath::sin_cos(0.01);
    let sides = [(-s, -c, 0.0), (1.0, 0.0, 100.0 * c), (-s, c, 0.0)];
    let sides = sides.map(|(x, y, side)| (Vec3::new(x, y, 0.0), side));
    let wedge = Convex {
        sides: sides.to_vec(),
        sharp: s,
    };
    let to = |x: f64| {
        let d = Vec3::new(x - 1.0, 0.0, 0.0);
        let line = Line::new(Point3::new(1.0, 0.0, 0.0), d).unwrap();
        let line = Curve::Line(line);
        wedge.holds(&line, Extent1d::new(0.0, 1.0).unwrap(), 1e-5)
    };
    assert!(to(1e-6) && to(-1e-6));
    assert!(!to(-5e-5));
}
