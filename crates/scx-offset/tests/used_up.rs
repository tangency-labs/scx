// Written for solidcorex. Apache-2.0.
//! The faces an offset uses up where a strip comes off or the winding rule builds it (row
//! `PF7500`, Brett's D128):
//! tapered blocks whose walls lean in 1 in 2, so a block `w` wide closes `w` up, and every
//! place, distance and volume below is worked out by hand from that.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Ended, Mm, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::GapCause;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use std::sync::Arc;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The profile of points (across, up) extruded `depth` from the frame at `from` along `to`.
fn prism(pts: &[[f64; 2]], from: Point3, to: Vec3, across: Vec3, depth: f64) -> Brep {
    let area: f64 = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    let mut pts: Vec<Point2> = pts.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    if area < 0.0 {
        pts.reverse();
    }
    let outer = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    let at = Frame::new(from, to, across).unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(depth)), cx))
        .unwrap()
        .body
}

/// The tapered block on the z axis, `2 a` by `2 b` at height `foot`, 6 high to its small end,
/// up or (`up` = -1) down.
fn tapered(a: f64, b: f64, foot: f64, up: f64) -> Brep {
    let side = |w: f64| {
        let end = foot + 6.0 * up;
        [[-w, foot], [w, foot], [w - 3.0, end], [3.0 - w, end]]
    };
    let along_y = prism(
        &side(a),
        Point3::new(0.0, b + 1.0, 0.0),
        -Vec3::Y,
        Vec3::X,
        2.0 * b + 2.0,
    );
    let along_x = prism(
        &side(b),
        Point3::new(-a - 1.0, 0.0, 0.0),
        Vec3::X,
        Vec3::Y,
        2.0 * a + 2.0,
    );
    op(&along_y, &along_x, BooleanOp::Intersect)
}

/// The box between two corners.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x0, y0, z0] = lo;
    let [x1, y1, z1] = hi;
    let foot = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    prism(&foot, Point3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X, z1 - z0)
}

/// The one level face of `b` at height `h`.
fn level(b: &Brep, h: f64) -> FaceId {
    let mut on = b.faces().filter(|f| {
        let e = f.bounding_box().unwrap();
        e.min().z > h - 0.1 && e.max().z < h + 0.1
    });
    let f = on.next().unwrap().id();
    assert!(on.next().is_none());
    f
}

/// The four leaning sides of [`tapered`] alone, first the one toward +x.
fn sides(b: &Brep) -> Vec<FaceId> {
    let mut on: Vec<(f64, FaceId)> = b
        .faces()
        .filter_map(|f| {
            let e = f.bounding_box().unwrap();
            (e.max().z - e.min().z > 1.0).then(|| (-e.min().x, f.id()))
        })
        .collect();
    on.sort_by(|p, q| p.0.total_cmp(&q.0));
    on.into_iter().map(|(_, f)| f).collect()
}

/// `b` with `faces` offset by `d`: the sound solid of volume `want`, and what it warns.
fn moved(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> (Brep, Vec<Warning>) {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).unwrap();
    let got = volume(
        &done.body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-8 * want, "{got} is not {want}");
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
    assert_eq!(done.report.closed, []);
    (done.body, done.report.warnings)
}

fn close(got: [Mm; 3], want: [f64; 3]) {
    for (g, w) in got.iter().zip(want) {
        assert!((g.mm() - w).abs() < 1e-9, "{got:?} is not {want:?}");
    }
}

/// `warnings` are the one that `face` alone was used up, at `at`, `after` along the move, the
/// body standing `clear` off its plane.
fn used_up(warnings: &[Warning], face: FaceId, at: [f64; 3], after: f64, clear: f64) {
    let [w] = warnings else {
        panic!("{warnings:?}")
    };
    let WarningKind::FaceUsedUp {
        at: got,
        after: Some(a),
        clear: Some(c),
        others: 0,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    assert_eq!(w.entity, Entity::Face(face));
    close(got, at);
    assert!((a.mm() - after).abs() < 1e-9, "{w:?}");
    assert!((c.mm() - clear).abs() < 1e-9, "{w:?}");
}

/// `warnings` are the one that the end asked of `face` is not reached: the walls meet at `at`,
/// `reached` of `asked` along, and the vertex named is at `vertex`.
fn short(
    (body, warnings): &(Brep, Vec<Warning>),
    face: FaceId,
    (at, vertex): ([f64; 3], [f64; 3]),
    (reached, asked): (Option<f64>, f64),
    what: Ended,
) {
    let [w] = &warnings[..] else {
        panic!("{warnings:?}")
    };
    let WarningKind::EndedShort {
        at: got,
        reached: r,
        asked: a,
        lost,
        what: kind,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    close(got, at);
    let Entity::Vertex(v) = w.entity else {
        panic!("{w:?}")
    };
    let p = body.vertex(v).unwrap().point();
    close([p.x, p.y, p.z].map(Mm::new), vertex);
    assert_eq!(r.is_some(), reached.is_some(), "{w:?}");
    if let (Some(r), Some(want)) = (r, reached) {
        assert!((r.mm() - want).abs() < 1e-9, "{w:?}");
    }
    assert!((a.mm() - asked).abs() < 1e-12, "{w:?}");
    assert_eq!((lost, kind), (Some(face), what));
}

const PYRAMID: f64 = 1000.0 / 3.0;

/// 10 x 10 at its foot, 6 high, the walls meeting at 10. The top up 2 is still there, 2 wide
/// at 8; up 4 it is used up exactly; up 10 the part ends 6 short.
#[test]
fn a_top_pushed_to_its_point_is_used_up_and_past_it_ends_short() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    assert_eq!(moved(&b, &[(top, 2.0)], PYRAMID * 0.992).1, []);
    let apex = [0.0, 0.0, 10.0];
    let (_, exact) = moved(&b, &[(top, 4.0)], PYRAMID);
    used_up(&exact, top, apex, 4.0, 0.0);
    let past = moved(&b, &[(top, 10.0)], PYRAMID);
    short(&past, top, (apex, apex), (Some(4.0), 10.0), Ended::Part);
}

/// 14 x 10 at its foot the walls meet along a ridge 4 long: shown on its middle, the vertex
/// one of its ends.
#[test]
fn a_top_pushed_past_a_ridge_ends_short_on_the_middle_of_it() {
    let b = tapered(7.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    // sections (14 - z)(10 - z) over 10
    let want = 1400.0 - 24.0 * 50.0 + 1000.0 / 3.0;
    let past = moved(&b, &[(top, 10.0)], want);
    let p = {
        let Entity::Vertex(v) = past.1.first().unwrap().entity else {
            panic!("{:?}", past.1)
        };
        past.0.vertex(v).unwrap().point()
    };
    assert!((p.x.abs() - 2.0).abs() < 1e-9, "{p:?}");
    let end = [2.0f64.copysign(p.x), 0.0, 10.0];
    short(
        &past,
        top,
        ([0.0, 0.0, 10.0], end),
        (Some(4.0), 10.0),
        Ended::Part,
    );
}

/// A wall offset in by `d` is `d sqrt 5 / 2` in at any height. The top, 4 wide, is not asked
/// of: it is used up on the way, and the part ends lower than it stood.
#[test]
fn walls_pushed_in_use_up_the_top_between_them() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let (top, walls) = (level(&b, 6.0), sides(&b));
    let root = 5f64.sqrt();
    // all four in 2.5: the foot is 10 - 2.5 root wide, and that is the height
    let h = 10.0 - 2.5 * root;
    let asks: Vec<_> = walls.iter().map(|&f| (f, -2.5)).collect();
    let (_, four) = moved(&b, &asks, h * h * h / 3.0);
    used_up(&four, top, [0.0, 0.0, h], 4.0 / root, 6.0 - h);
    // one in 5: a ridge as high, half its foot in from the wall across
    let wall = *walls.first().unwrap();
    // sections (h - z)(10 - z)
    let want = 5.0 * h * h - h * h * h / 6.0;
    let (_, one) = moved(&b, &[(wall, -5.0)], want);
    used_up(&one, top, [h / 2.0 - 5.0, 0.0, h], 8.0 / root, 6.0 - h);
}

/// The top asked up 1 as the four walls go in 2.5: the part ends 1.590 under where the top
/// began, so no length along the ask is told, and the end is still said to be missed.
#[test]
fn an_end_carried_back_past_where_it_began_has_no_length_reached() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    let h = 10.0 - 2.5 * 5f64.sqrt();
    let mut asks: Vec<_> = sides(&b).into_iter().map(|f| (f, -2.5)).collect();
    asks.push((top, 1.0));
    let made = moved(&b, &asks, h * h * h / 3.0);
    let apex = [0.0, 0.0, h];
    short(&made, top, (apex, apex), (None, 1.0), Ended::Part);
}

/// The block on a plate: the point is as far as the boss goes, and nothing stands higher.
#[test]
fn a_boss_pushed_past_its_point_ends_short_on_a_body_that_is_not_convex() {
    let plate = cuboid([-15.0, -15.0, -5.0], [15.0, 15.0, 0.0]);
    let b = op(&plate, &tapered(5.0, 5.0, 0.0, 1.0), BooleanOp::Union);
    let apex = [0.0, 0.0, 10.0];
    let top = level(&b, 6.0);
    let (_, exact) = moved(&b, &[(top, 4.0)], 4500.0 + PYRAMID);
    used_up(&exact, top, apex, 4.0, 0.0);
    let past = moved(&b, &[(top, 10.0)], 4500.0 + PYRAMID);
    short(&past, top, (apex, apex), (Some(4.0), 10.0), Ended::Part);
}

/// A three-sided block, 10 along two axes at its foot and 6 high, walls meeting 10 up at the
/// origin's corner, alone and on a plate. Past the point the winding rule alone built the walls
/// run on turned over as well, a second cone up to the height asked for (187.5 at 5 past it).
#[test]
fn a_three_sided_top_pushed_past_its_point_ends_there() {
    let p = Point3::new;
    let points = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 6.0),
        p(4.0, 0.0, 6.0),
        p(0.0, 4.0, 6.0),
    ];
    let faces = [
        vec![0, 2, 1],
        vec![3, 4, 5],
        vec![0, 1, 4, 3],
        vec![1, 2, 5, 4],
        vec![2, 0, 3, 5],
    ];
    let boss = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body;
    let plate = cuboid([-15.0, -15.0, -5.0], [15.0, 15.0, 0.0]);
    let on_plate = op(&plate, &boss, BooleanOp::Union);
    let apex = [0.0, 0.0, 10.0];
    for (b, below) in [(boss, 0.0), (on_plate, 4500.0)] {
        let top = level(&b, 6.0);
        let want = below + 500.0 / 3.0;
        used_up(&moved(&b, &[(top, 4.0)], want).1, top, apex, 4.0, 0.0);
        let past = moved(&b, &[(top, 9.0)], want);
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Part);
    }
}

/// The same block's three walls pushed in by 1: its top, not asked of, is used up, where the
/// winding rule alone built a second cone over the point. The wall `x + y + z = 10` goes `sqrt 3` in and the two upright ones 1, so what
/// is left is a corner `10 - sqrt 3 - 2` along each axis, as high.
#[test]
fn a_three_sided_top_between_walls_pushed_in_is_used_up() {
    let p = Point3::new;
    let points = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 9.0),
        p(1.0, 0.0, 9.0),
        p(0.0, 1.0, 9.0),
    ];
    let faces = [
        vec![0, 2, 1],
        vec![3, 4, 5],
        vec![0, 1, 4, 3],
        vec![1, 2, 5, 4],
        vec![2, 0, 3, 5],
    ];
    let b = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body;
    let top = level(&b, 9.0);
    let asks: Vec<_> = b
        .faces()
        .filter(|f| {
            let e = f.bounding_box().unwrap();
            e.max().z - e.min().z > 1.0
        })
        .map(|f| (f.id(), -1.0))
        .collect();
    assert_eq!(asks.len(), 3);
    let root = 3f64.sqrt();
    let h = 8.0 - root;
    let (_, warnings) = moved(&b, &asks, h * h * h / 6.0);
    // the top, 1 along each axis, closes after 1 / (2 + sqrt 3)
    used_up(&warnings, top, [1.0, 1.0, h], 1.0 / (2.0 + root), 9.0 - h);
}

/// A block of `n` even walls leaning in 1 in 2, 5 from the axis at its foot, 6 high: they meet
/// 10 up. With `nets`, its top and bottom on the NURBS images of their planes.
fn regular(n: usize, nets: bool) -> Brep {
    spike(n, 5.0, nets)
}

/// [`regular`], its walls `out` from the axis at the foot, leaning in `out / 10`.
fn spike(n: usize, out: f64, nets: bool) -> Brep {
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize, r: f64| {
        let (s, c) = scx_num::fmath::sin_cos(TAU * k as f64 / n as f64);
        (r * c, r * s)
    };
    #[allow(clippy::cast_precision_loss)]
    let foot = out / scx_num::fmath::cos(PI / n as f64);
    let ring = |r: f64, z: f64| {
        (0..n).map(move |k| {
            let (x, y) = at(k, r);
            Point3::new(x, y, z)
        })
    };
    let points: Vec<_> = ring(foot, 0.0).chain(ring(0.4 * foot, 6.0)).collect();
    let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    faces.extend((0..n).map(|k| {
        let next = (k + 1) % n;
        vec![k, next, next + n, k + n]
    }));
    let b = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body;
    if !nets {
        return b;
    }
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = b.edit();
    let ends = [level(&b, 0.0), level(&b, 6.0)];
    for f in ends {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for f in ends {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row PF7962: the top of three or five even walls pushed out short of the point they meet in, to
/// it and past it.
#[test]
fn a_top_of_three_or_five_sides_pushed_to_and_past_its_point() {
    for n in [3, 5] {
        #[allow(clippy::cast_precision_loss)]
        let whole = n as f64 * 25.0 * scx_num::fmath::tan(PI / n as f64) * 10.0 / 3.0;
        let b = regular(n, false);
        let top = level(&b, 6.0);
        let apex = [0.0, 0.0, 10.0];
        assert_eq!(moved(&b, &[(top, 3.9)], whole * (1.0 - 1e-6)).1, []);
        used_up(&moved(&b, &[(top, 4.0)], whole).1, top, apex, 4.0, 0.0);
        let past = moved(&b, &[(top, 9.0)], whole);
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Part);
    }
}

/// The same tops on nets, their walls planes: built short of the point. At it and past it no
/// closing is read on a net, and the move is refused by name, as the pin refuses it on planes.
#[test]
fn a_top_on_a_net_pushed_to_its_point_is_refused_by_name() {
    for n in [3, 5] {
        #[allow(clippy::cast_precision_loss)]
        let whole = n as f64 * 25.0 * scx_num::fmath::tan(PI / n as f64) * 10.0 / 3.0;
        let b = regular(n, true);
        let top = level(&b, 6.0);
        assert_eq!(moved(&b, &[(top, 3.9)], whole * (1.0 - 1e-6)).1, []);
        for d in [4.0, 9.0] {
            let refused = with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx));
            assert!(
                matches!(
                    &refused,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges {
                            cause: Some(TopologyCause::Gap(GapCause::EdgeVanishes { .. })),
                            ..
                        }
                    ))
                ),
                "{n} {d}: {refused:?}"
            );
        }
    }
}

/// The tops of three, four and five sides on a plate with a post 20 high beside them: the post
/// is clear of the tip the walls make, so it stands in nothing's way (row `PF7962`). To the
/// point, past it, the walls in past it, and every face in: as the same body without the post.
#[test]
fn a_top_beside_a_higher_post_comes_off_as_it_does_alone() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    for n in [3, 4, 5] {
        #[allow(clippy::cast_precision_loss)]
        let area = n as f64 * scx_num::fmath::tan(PI / n as f64) / 4.0;
        // The spike `h` high, on the plate and beside the post, each `d` in all round.
        let whole = |h: f64, d: f64| {
            let (long, wide) = (60.0 - 2.0 * d, 40.0 - 2.0 * d);
            let side = 10.0 - 2.0 * d;
            area * h * h * h / 3.0 + long * wide * (12.0 - 2.0 * d) + side * side * 20.0
        };
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&b, &post, BooleanOp::Union);
        let top = level(&b, 6.0);
        let apex = [0.0, 0.0, 10.0];
        let (_, exact) = moved(&b, &[(top, 4.0)], whole(10.0, 0.0));
        used_up(&exact, top, apex, 4.0, 0.0);
        // to 15 the post stands across the plane asked for, to 25 nothing does
        for (by, what) in [(9.0, Ended::Arm), (19.0, Ended::Part)] {
            let past = moved(&b, &[(top, by)], whole(10.0, 0.0));
            short(&past, top, (apex, apex), (Some(4.0), by), what);
        }

        // A wall leaning 1 in 2 moved `d` in lowers the point `d sqrt 5`.
        let lean = 5f64.sqrt();
        let walls: Vec<_> = b
            .face(top)
            .unwrap()
            .uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
            .filter(|&f| f != top)
            .map(|f| (f, -2.5))
            .collect();
        assert_eq!(walls.len(), n);
        let h = 10.0 - 2.5 * lean;
        let (_, said) = moved(&b, &walls, whole(h, 0.0));
        used_up(&said, top, [0.0, 0.0, h], 4.0 / lean, 6.0 - h);

        let all: Vec<_> = b.faces().map(|f| (f.id(), -3.5)).collect();
        // The top was asked down to 2.5, and the walls meet under that.
        let end = [0.0, 0.0, 10.0 - 3.5 * lean];
        let made = moved(&b, &all, whole(end[2] + 3.5, 3.5));
        // With four sides the body is right and nothing is said yet: a whole body moved in at one
        // distance may be built from its parts, which state no closing (research 88, PF7500 slice 2).
        if n != 4 {
            short(&made, top, (end, end), (None, 3.5), Ended::Arm);
        }
    }
}

/// The post with an arm out over the block, 8 to 12 up: the tip would run into it, so nothing
/// is built without the top.
#[test]
fn a_top_under_an_arm_its_tip_would_meet_is_refused() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let arm = cuboid([-5.0, -5.0, 8.0], [12.0, 5.0, 12.0]);
    // Asked out by 19 every face of the result would be under the plane asked for.
    for (n, by) in [(3, 4.0), (5, 4.0), (3, 19.0), (4, 19.0), (5, 19.0)] {
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&op(&b, &post, BooleanOp::Union), &arm, BooleanOp::Union);
        let top = level(&b, 6.0);
        let refused = with_cx(|cx| offset_faces(&b, &[(top, mm(by))], Join::Extend, cx));
        assert!(
            matches!(
                &refused,
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }))
                    if faces.contains(&top)
            ),
            "{n}: {refused:?}"
        );
    }
}

/// The spikes' walls pushed in to within a part of a zone of closing the top, and past it, alone
/// and beside the higher post (row `PF7962`). A part of a zone short, the walls meet over the
/// plane of the top, by as much as they are steep: 0.8 of a zone short, leaning in 1 in 10, 8
/// zones over. Nothing may stand there: the slack that groups warnings is no proof.
#[test]
fn walls_that_stop_a_part_of_a_zone_short_leave_nothing_over_the_top() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let zone = Document::default().resolution().zone().mm();
    let tol = Document::default().resolution().xsect().mm();
    for (n, out) in [3, 4, 5].into_iter().flat_map(|n| [(n, 5.0), (n, 1.0)]) {
        let lean = out / 10.0;
        #[allow(clippy::cast_precision_loss)]
        let area = n as f64 * scx_num::fmath::tan(PI / n as f64) * lean * lean;
        // how far the point sinks for each unit the walls go in
        let sinks = (1.0 + lean * lean).sqrt() / lean;
        let alone = spike(n, out, false);
        let high = op(
            &op(&plate, &alone, BooleanOp::Union),
            &post,
            BooleanOp::Union,
        );
        for (b, below) in [(alone, 0.0), (high, 60.0 * 40.0 * 12.0 + 2000.0)] {
            let top = level(&b, 6.0);
            let walls: Vec<_> = b
                .face(top)
                .unwrap()
                .uses()
                .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
                .filter(|&f| f != top)
                .collect();
            for short in [0.8, 0.1, 0.0, -0.1, -0.8] {
                let asks: Vec<_> = walls
                    .iter()
                    .map(|&f| (f, short * zone - 4.0 / sinks))
                    .collect();
                // where the walls meet now; what the top still cuts off is beyond the figures
                let h = 6.0 + short * zone * sinks;
                let (made, _) = moved(&b, &asks, below + area * h * h * h / 3.0);
                let over = made
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| p.x.abs() < 10.0 && p.y.abs() < 10.0 && p.z > 1.0)
                    .map(|p| p.z)
                    .fold(0.0, f64::max);
                assert!(
                    over <= 6.0 + tol && over > h.min(6.0) - 3.0 * zone,
                    "{n} {out} {short}: {} zones over",
                    (over - 6.0) / zone
                );
            }
        }
    }
}

/// The top out past its point while the post's near side comes on by 1.5, to 0.5 from the foot
/// of the walls: what stands higher has moved too, and is still clear.
#[test]
fn a_post_that_moves_with_the_top_stays_clear_of_its_tip() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    for n in [3, 4, 5] {
        #[allow(clippy::cast_precision_loss)]
        let area = n as f64 * scx_num::fmath::tan(PI / n as f64) / 4.0;
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&b, &post, BooleanOp::Union);
        let side = b
            .faces()
            .find(|f| f.uses().all(|u| (u.start().point().x - 12.0).abs() < 1e-9))
            .unwrap()
            .id();
        let want = area * 1000.0 / 3.0 + 60.0 * 40.0 * 12.0 + 11.5 * 10.0 * 20.0;
        let top = level(&b, 6.0);
        let past = moved(&b, &[(top, 9.0), (side, 1.5)], want);
        let apex = [0.0, 0.0, 10.0];
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Arm);
    }
}

/// An arm 12 to 16 up, over the point 10 up, its underside pushed down to 8 with the top out to
/// the point, or by 19, past everything: clear of the tip before the move and across it after.
/// Refused by the top's name. With the underside down to 11 alone it is built.
#[test]
fn an_arm_pushed_onto_the_tip_is_refused() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let arm = cuboid([-5.0, -5.0, 12.0], [12.0, 5.0, 16.0]);
    for (n, by) in [3, 4, 5].into_iter().flat_map(|n| [(n, 4.0), (n, 19.0)]) {
        #[allow(clippy::cast_precision_loss)]
        let area = n as f64 * scx_num::fmath::tan(PI / n as f64) / 4.0;
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&op(&b, &post, BooleanOp::Union), &arm, BooleanOp::Union);
        let (top, under) = (level(&b, 6.0), level(&b, 12.0));
        let asks = [(top, mm(by)), (under, mm(4.0))];
        let refused = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
        assert!(
            matches!(
                &refused,
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }))
                    if faces == &[top]
            ),
            "{n} {by}: {refused:?}"
        );
        let want = area * 1000.0 / 3.0 + 60.0 * 40.0 * 12.0 + 2000.0 + 17.0 * 10.0 * 5.0;
        moved(&b, &[(top, by), (under, 1.0)], want);
    }
}
