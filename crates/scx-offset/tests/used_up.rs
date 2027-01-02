// Written for solidcorex. Apache-2.0.
//! The faces an offset uses up where a strip comes off or the winding rule builds it (row
//! `PF7500`, Brett's D128):
//! tapered blocks whose walls lean in 1 in 2, so a block `w` wide closes `w` up, and every
//! place, distance and volume below is worked out by hand from that.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, Done, Ended, Mm, NoTrace, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind,
};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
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

/// `b` with `faces` offset by `d`: the sound solid of volume `want`, and what it warns; the
/// same under both proof modes.
fn moved(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> (Brep, Vec<Warning>) {
    let [proved, sampled] = [Proofs::Prove, Proofs::Sample].map(|p| moved_by(b, asks, want, p));
    // On nets the sampled meets say so (`Decided`), and that alone.
    let said: Vec<_> = sampled
        .1
        .into_iter()
        .filter(|w| !matches!(w.kind, WarningKind::Decided { .. }))
        .collect();
    assert_eq!(proved.1, said);
    proved
}

fn moved_by(b: &Brep, asks: &[(FaceId, f64)], want: f64, proofs: Proofs) -> (Brep, Vec<Warning>) {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let done = offset_faces(b, &asks, Join::Extend, &mut cx).unwrap();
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

/// `warnings` but the one that the part touches itself at `at` alone (row `PF8581`), which is there.
fn besides_the_touch(warnings: &[Warning], at: [f64; 3]) -> Vec<Warning> {
    let touch = |w: &&Warning| matches!(w.kind, WarningKind::Pinched { .. });
    let (touches, rest): (Vec<&Warning>, Vec<&Warning>) = warnings.iter().partition(touch);
    let [w] = touches[..] else {
        panic!("{warnings:?}")
    };
    if let WarningKind::Pinched { at: got } = w.kind {
        close(got, at);
    }
    rest.into_iter().copied().collect()
}

/// `warnings` but the one that `by`, asked to go past `passed`, a face of the body given at height
/// `z`, left it standing `above` the plane asked for (row `PF8520`), which is there.
fn besides_standing(
    warnings: &[Warning],
    (passed, by): (FaceId, FaceId),
    (z, above): (f64, f64),
) -> Vec<Warning> {
    let left = |w: &&Warning| matches!(w.kind, WarningKind::LeftStanding { .. });
    let (stand, rest): (Vec<&Warning>, Vec<&Warning>) = warnings.iter().partition(left);
    let [w] = stand[..] else {
        panic!("{warnings:?}")
    };
    if let WarningKind::LeftStanding {
        at,
        above: a,
        passed: p,
        by: b,
    } = w.kind
    {
        assert_eq!((p, b), (passed, by), "{w:?}");
        assert!((at[2].mm() - z).abs() < 1e-9, "{w:?}");
        assert!((a.mm() - above).abs() < 1e-9, "{w:?}");
    }
    rest.into_iter().copied().collect()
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

/// The corner of a cube cut off by `x + y + z = 10` and at 6 up: its top has three sides and closes at 10.
fn three_sided() -> Brep {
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
    with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body
}

/// A three-sided block, 10 along two axes at its foot and 6 high, walls meeting 10 up at the
/// origin's corner, alone and on a plate. Past the point the winding rule alone built the walls
/// run on turned over as well, a second cone up to the height asked for (187.5 at 5 past it).
#[test]
fn a_three_sided_top_pushed_past_its_point_ends_there() {
    let boss = three_sided();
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

/// The work such a move says is the least limit that makes it, the look for the face that closes with it.
#[test]
fn a_top_goes_past_its_point_on_the_work_it_says() {
    let b = three_sided();
    let asks = [(level(&b, 6.0), mm(9.0))];
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (body.faces().count(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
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
    if nets {
        on_nets(&b, &[level(&b, 0.0), level(&b, 6.0)])
    } else {
        b
    }
}

/// `b` with the plane faces `ends` on the NURBS images of their planes.
fn on_nets(b: &Brep, ends: &[FaceId]) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = b.edit();
    for &f in ends {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in ends {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The volume of [`regular`] run on to its point, 10 up.
fn whole(n: usize) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let n = n as f64;
    n * 25.0 * scx_num::fmath::tan(PI / n) * 10.0 / 3.0
}

/// A block 30 square and `deep` under its top at 0, less [`regular`] turned over: a pocket 6
/// deep whose walls meet 10 down. `nets` says which faces are on one.
fn pit(n: usize, deep: f64, nets: Nets) -> Brep {
    #[allow(clippy::cast_precision_loss)]
    let ring = |r: f64, z: f64| {
        (0..n).map(move |k| {
            let (s, c) = scx_num::fmath::sin_cos(TAU * k as f64 / n as f64);
            Point3::new(r * c, r * s, z)
        })
    };
    #[allow(clippy::cast_precision_loss)]
    let foot = 5.0 / scx_num::fmath::cos(PI / n as f64);
    let points: Vec<_> = ring(foot, 0.0).chain(ring(0.4 * foot, -6.0)).collect();
    let mut faces = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
    faces.extend((0..n).map(|k| {
        let next = (k + 1) % n;
        vec![k, k + n, next + n, next]
    }));
    let tool = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body;
    let block = cuboid([-15.0, -15.0, -deep], [15.0, 15.0, 0.0]);
    let b = op(&block, &tool, BooleanOp::Subtract);
    match nets {
        Nets::None => b,
        Nets::Floor => on_nets(&b, &[level(&b, -6.0)]),
        Nets::All => on_nets(&b, &b.faces().map(scx_brep::Face::id).collect::<Vec<_>>()),
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Nets {
    None,
    Floor,
    All,
}

/// A tapered pocket's floor pushed down short of the point its walls meet in, to it and past it
/// (row PF7500): the pocket ends in the point, and what ends short is the opening. The same with
/// the floor on a net, and with every face on one.
#[test]
fn a_tapered_pockets_floor_pushed_to_and_past_its_point() {
    for (n, nets) in [3, 4, 5]
        .into_iter()
        .flat_map(|n| [Nets::None, Nets::Floor, Nets::All].map(|k| (n, k)))
    {
        let b = pit(n, 20.0, nets);
        let left = |cut: f64| 30.0 * 30.0 * 20.0 - whole(n) * cut;
        let floor = level(&b, -6.0);
        let point = [0.0, 0.0, -10.0];
        assert_eq!(moved(&b, &[(floor, -3.9)], left(1.0 - 1e-6)).1, []);
        used_up(
            &moved(&b, &[(floor, -4.0)], left(1.0)).1,
            floor,
            point,
            4.0,
            0.0,
        );
        let past = moved(&b, &[(floor, -9.0)], left(1.0));
        let ends = (Some(4.0), 9.0);
        short(&past, floor, (point, point), ends, Ended::Opening);
    }
}

/// A pocket 16 by 10 at its mouth, whose two long walls meet along a line 10 down and 6 long: its
/// floor pushed past it ends the opening on the middle of that ridge.
#[test]
fn a_tapered_pockets_floor_pushed_past_a_ridge() {
    let block = cuboid([-15.0, -15.0, -20.0], [15.0, 15.0, 0.0]);
    let b = op(&block, &tapered(8.0, 5.0, 0.0, -1.0), BooleanOp::Subtract);
    let floor = level(&b, -6.0);
    let (body, said) = moved(&b, &[(floor, -9.0)], 18000.0 - 1900.0 / 3.0);
    let [w] = &said[..] else { panic!("{said:?}") };
    let WarningKind::EndedShort {
        at,
        reached: Some(reached),
        lost,
        what,
        ..
    } = w.kind
    else {
        panic!("{w:?}")
    };
    close(at, [0.0, 0.0, -10.0]);
    assert!((reached.mm() - 4.0).abs() < 1e-9);
    assert_eq!((lost, what), (Some(floor), Ended::Opening));
    let low: Vec<_> = body
        .vertices()
        .filter(|v| (v.point().z + 10.0).abs() < 1e-9)
        .collect();
    assert_eq!(low.len(), 2);
}

/// The pocket's walls moved into it by 2.5, its floor asked nothing: it closes on the way, and
/// the point stands where the block's walls would put it, `2.5 sqrt 5` higher.
#[test]
fn walls_moved_into_a_tapered_pocket_use_up_its_floor() {
    let lean = 5f64.sqrt();
    let h = 10.0 - 2.5 * lean;
    for n in [3, 4, 5] {
        let b = pit(n, 20.0, Nets::None);
        let floor = level(&b, -6.0);
        let walls: Vec<_> = b
            .face(floor)
            .unwrap()
            .uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
            .filter(|&f| f != floor)
            .map(|f| (f, 2.5))
            .collect();
        assert_eq!(walls.len(), n);
        let want = 30.0 * 30.0 * 20.0 - whole(n) * h * h * h / 1000.0;
        let (_, said) = moved(&b, &walls, want);
        used_up(&said, floor, [0.0, 0.0, -h], 4.0 / lean, 6.0 - h);
    }
}

/// `b` with `face` moved by `d` on its own, by the offset of faces in both proof modes and by the
/// direct move: the sound solid of volume `want` each time, and the same words.
fn pushed(b: &Brep, face: FaceId, d: f64, want: f64) -> (Brep, Vec<Warning>) {
    let made = moved(b, &[(face, d)], want);
    let direct = moved_direct(b, face, d, want);
    assert_eq!(direct.len(), made.1.len());
    for (a, b) in direct.iter().zip(&made.1) {
        assert_eq!((a.entity, a.kind), (b.entity, b.kind));
    }
    made
}

/// What the direct move of `face` by `d` warns, its body a sound solid of volume `want`.
fn moved_direct(b: &Brep, face: FaceId, d: f64, want: f64) -> Vec<Warning> {
    let by = scx_local::Motion::Offset(mm(d));
    let direct = with_cx(|cx| scx_offset::direct::move_faces(b, &[face], by, cx)).unwrap();
    let got = volume(
        &direct.body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-8 * want, "{got} is not {want}");
    let class = with_cx(|cx| {
        scx_check::check(&direct.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
    direct.report.warnings
}

/// `warnings` are the one that the end asked of `face` is not reached, the walls meeting at `at`,
/// `reached` of `asked` along, in no vertex of the result.
fn short_unseen(
    warnings: &[Warning],
    face: FaceId,
    at: [f64; 3],
    (reached, asked): (f64, f64),
    what: Ended,
) {
    let [w] = warnings else {
        panic!("{warnings:?}")
    };
    let WarningKind::EndedShort {
        at: got,
        reached: Some(r),
        asked: a,
        lost,
        what: kind,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    close(got, at);
    assert_eq!(w.entity, Entity::Region(scx_brep::RegionId::OUTSIDE));
    assert!((r.mm() - reached).abs() < 1e-9 && (a.mm() - asked).abs() < 1e-12);
    assert_eq!((lost, kind), (Some(face), what));
}

/// A pocket whose point lies under the underside, 8 down: it comes out there, as wide as its walls
/// are then, and pushed on nothing changes. No end is left to speak of.
#[test]
fn a_tapered_pocket_pushed_past_its_point_comes_out_through_the_underside() {
    for n in [3, 4, 5] {
        let b = pit(n, 8.0, Nets::None);
        let floor = level(&b, -6.0);
        // all but the last 2 of the 10 to the point
        let want = 30.0 * 30.0 * 8.0 - whole(n) * (1.0 - 0.008);
        for by in [-3.0, -4.0, -9.0, -30.0] {
            assert_eq!(pushed(&b, floor, by, want).1, [], "{n} {by}");
        }
    }
}

/// The same with a foot under the block that ends below the pocket's point. Beside the way out it
/// changes nothing, and nothing is said. One all round the way out is read as standing behind it
/// though the way is free, and the end that is not reached is told.
#[test]
fn a_foot_beside_the_way_out_of_a_tapered_pocket_is_not_what_stops_it() {
    let beside = cuboid([-14.0, -14.0, -14.0], [-10.0, -10.0, -8.0]);
    let skirt = op(
        &cuboid([-14.0, -14.0, -14.0], [14.0, 14.0, -8.0]),
        &cuboid([-12.0, -12.0, -15.0], [12.0, 12.0, -7.0]),
        BooleanOp::Subtract,
    );
    let round = 28.0 * 28.0 - 24.0 * 24.0;
    for (n, (foot, area)) in [3, 4, 5]
        .into_iter()
        .flat_map(|n| [(n, (&beside, 16.0)), (n, (&skirt, round))])
    {
        let b = op(&pit(n, 8.0, Nets::None), foot, BooleanOp::Union);
        let floor = level(&b, -6.0);
        let want = 30.0 * 30.0 * 8.0 - whole(n) * (1.0 - 0.008) + 6.0 * area;
        for by in [-3.0, -4.0, -9.0, -30.0] {
            let said = pushed(&b, floor, by, want).1;
            if area == 16.0 || by == -3.0 {
                assert_eq!(said, [], "{n} {by}");
            } else {
                assert_eq!(said.len(), 1, "{n} {by}: {said:?}");
            }
        }
    }
}

/// A pocket whose point lies in a hollow between 7 and 12 down: it opens into the hollow. The body
/// goes on under that, where the floor was asked to go and does not come.
#[test]
fn a_tapered_pocket_pushed_past_its_point_opens_into_a_hollow() {
    let hollow = cuboid([-6.0, -6.0, -12.0], [6.0, 6.0, -7.0]);
    for n in [3, 4, 5] {
        let b = op(&pit(n, 20.0, Nets::None), &hollow, BooleanOp::Subtract);
        let floor = level(&b, -6.0);
        // all but the last 3 of the 10 to the point
        let want = 30.0 * 30.0 * 20.0 - 12.0 * 12.0 * 5.0 - whole(n) * (1.0 - 0.027);
        let point = [0.0, 0.0, -10.0];
        assert_eq!(pushed(&b, floor, -3.0, want).1, []);
        used_up(&pushed(&b, floor, -4.0, want).1, floor, point, 4.0, 0.0);
        let past = pushed(&b, floor, -9.0, want).1;
        short_unseen(&past, floor, point, (4.0, 9.0), Ended::Opening);
    }
}

/// Row PF7962: the top of three or five even walls pushed out short of the point they meet in, to
/// it and past it.
#[test]
fn a_top_of_three_or_five_sides_pushed_to_and_past_its_point() {
    for n in [3, 5] {
        let whole = whole(n);
        let b = regular(n, false);
        let top = level(&b, 6.0);
        let apex = [0.0, 0.0, 10.0];
        assert_eq!(moved(&b, &[(top, 3.9)], whole * (1.0 - 1e-6)).1, []);
        used_up(&moved(&b, &[(top, 4.0)], whole).1, top, apex, 4.0, 0.0);
        let past = moved(&b, &[(top, 9.0)], whole);
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Part);
    }
}

/// The same tops on nets, their walls planes, and with every face on a net: at the point and
/// past it as on planes (row PF7500).
#[test]
fn a_top_on_a_net_pushed_to_and_past_its_point() {
    for (n, all) in [3, 4, 5].into_iter().flat_map(|n| [(n, false), (n, true)]) {
        let b = regular(n, !all);
        let b = if all {
            on_nets(&b, &b.faces().map(scx_brep::Face::id).collect::<Vec<_>>())
        } else {
            b
        };
        let top = level(&b, 6.0);
        let apex = [0.0, 0.0, 10.0];
        assert_eq!(moved(&b, &[(top, 3.9)], whole(n) * (1.0 - 1e-6)).1, []);
        used_up(&moved(&b, &[(top, 4.0)], whole(n)).1, top, apex, 4.0, 0.0);
        let past = moved(&b, &[(top, 9.0)], whole(n));
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Part);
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

/// The post with an arm out over the block, from 8 up: the tip runs into it and is joined to it, as
/// the top is that stops inside it. An arm 4 thick holds the point; one 1 thick lets it out on top.
#[test]
fn a_top_whose_tip_runs_into_an_arm_is_joined_to_it() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    for n in [3, 4, 5] {
        #[allow(clippy::cast_precision_loss)]
        let area = n as f64 * scx_num::fmath::tan(PI / n as f64) / 4.0;
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&b, &post, BooleanOp::Union);
        let rest = 60.0 * 40.0 * 12.0 + 2000.0;
        let apex = [0.0, 0.0, 10.0];

        let thick = cuboid([-5.0, -5.0, 8.0], [12.0, 5.0, 12.0]);
        let under = op(&b, &thick, BooleanOp::Union);
        let top = level(&under, 6.0);
        // the spike up to 8, 2 short of its point
        let want = rest + 17.0 * 10.0 * 4.0 + area * (1000.0 - 8.0) / 3.0;
        assert_eq!(pushed(&under, top, 3.0, want).1, []);
        used_up(&pushed(&under, top, 4.0, want).1, top, apex, 4.0, 0.0);
        for (by, what) in [(9.0, Ended::Arm), (19.0, Ended::Part)] {
            let past = pushed(&under, top, by, want).1;
            short_unseen(&past, top, apex, (4.0, by), what);
        }

        let thin = cuboid([-5.0, -5.0, 8.0], [12.0, 5.0, 9.0]);
        let through = op(&b, &thin, BooleanOp::Union);
        let top = level(&through, 6.0);
        // and the last 1 of it over the arm
        let want = rest + 17.0 * 10.0 + area * (1000.0 - 8.0 + 1.0) / 3.0;
        let (body, said) = pushed(&through, top, 9.0, want);
        // asked to 15, the top goes past the arm's, which stays at 9
        let arm = level(&through, 9.0);
        let past = (body, besides_standing(&said, (arm, top), (9.0, 9.0 - 15.0)));
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Arm);
    }
}

/// The arm 4 thick over the boss, on nets: once the boss's walls, which end where it does, so the tip
/// runs on past them; once every face but those and the top, so that the arm the tip goes into is on
/// them. The direct move closes the top between net walls as the offset does, and says the same (issue
/// #1252).
#[test]
fn a_top_whose_tip_runs_into_an_arm_is_joined_to_it_on_nets() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let arm = cuboid([-5.0, -5.0, 8.0], [12.0, 5.0, 12.0]);
    for n in [3, 4, 5] {
        let b = [&regular(n, false), &post, &arm]
            .into_iter()
            .fold(plate.clone(), |b, part| op(&b, part, BooleanOp::Union));
        let top = level(&b, 6.0);
        let walls: Vec<FaceId> = b
            .face(top)
            .unwrap()
            .uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face))
            .filter(|&f| f != top)
            .collect();
        assert_eq!(walls.len(), n);
        let others: Vec<FaceId> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| *f != top && !walls.contains(f))
            .collect();
        let rest = 60.0 * 40.0 * 12.0 + 2000.0 + 17.0 * 10.0 * 4.0;
        let want = rest + whole(n) * (1.0 - 0.008);
        let apex = [0.0, 0.0, 10.0];

        let leaning = on_nets(&b, &walls);
        for go in [
            |b: &Brep, top, d, want| moved(b, &[(top, d)], want).1,
            moved_direct,
        ] {
            used_up(&go(&leaning, top, 4.0, want), top, apex, 4.0, 0.0);
            let past = go(&leaning, top, 9.0, want);
            short_unseen(&past, top, apex, (4.0, 9.0), Ended::Arm);
        }

        let around = on_nets(&b, &others);
        used_up(&pushed(&around, top, 4.0, want).1, top, apex, 4.0, 0.0);
        let past = pushed(&around, top, 9.0, want).1;
        short_unseen(&past, top, apex, (4.0, 9.0), Ended::Arm);
    }
}

/// Two walls 2^28 long that meet in a ridge 256 up at one end and 2^-13 higher at the other, over
/// six times the resolution: a slope so small that the closing is read as level. An arm across the
/// low end keeps the tip from standing alone. Asked by 256, the ridge would stand past the asked
/// plane, so the move is refused whichever end the face's loop starts from, and nothing past
/// the plane is built. The
/// same down, a pocket with a hollow across it.
#[test]
fn a_ridge_that_climbs_past_the_asked_plane_is_refused() {
    let long = 268_435_456.0;
    let wide = long / 562_949_953_421_312.0;
    for side in [1.0, -1.0] {
        // the block under the top, 4 across at its foot and 256 high, its top at 0
        let ring = |r: f64, z: f64| {
            [
                [r, 0.0, z],
                [r + wide, long, z],
                [-r - wide, long, z],
                [-r, 0.0, z],
            ]
            .map(|[x, y, z]| Point3::new(x, y, z * side))
        };
        let points: Vec<_> = ring(2.0, -256.0)
            .into_iter()
            .chain(ring(1.0, 0.0))
            .collect();
        let mut faces: Vec<Vec<usize>> = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        faces.extend((0..4).map(|k| vec![k, (k + 1) % 4, (k + 1) % 4 + 4, k + 4]));
        if side < 0.0 {
            for f in &mut faces {
                f.reverse();
            }
        }
        let wedge = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
            .unwrap()
            .body;
        let whole = if side > 0.0 {
            let post = cuboid([4.0, 1.0, -266.0], [6.0, 3.0, 120.0]);
            let foot = cuboid([-6.0, 1.0, -266.0], [6.0, 3.0, -250.0]);
            let arm = cuboid([-6.0, 1.0, 100.0], [6.0, 3.0, 120.0]);
            [&foot, &post, &arm]
                .into_iter()
                .fold(wedge, |b, part| op(&b, part, BooleanOp::Union))
        } else {
            let block = cuboid([-8.0, -8.0, -300.0], [8.0, long + 8.0, 256.0]);
            let hollow = cuboid([-6.0, 1.0, -120.0], [6.0, 3.0, -100.0]);
            let holed = op(&block, &wedge, BooleanOp::Subtract);
            op(&holed, &hollow, BooleanOp::Subtract)
        };
        let top = level(&whole, 0.0);
        let mut starts = Vec::new();
        for turn in 0..4 {
            let mut d = whole.edit();
            d.edit_face(top, |f| f.loops[0].uses.rotate_left(turn))
                .unwrap();
            let b = d
                .finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0;
            let start = b.face(top).unwrap().uses().next().unwrap().start().point();
            starts.push(start.y > 1.0);
            let by = mm(256.0 * side);
            let refused = |e: &OffsetError| {
                matches!(e, OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces, ..
                }) if faces.contains(&top))
            };
            let e = with_cx(|cx| offset_faces(&b, &[(top, by)], Join::Extend, cx)).err();
            let motion = scx_local::Motion::Offset(by);
            let direct = with_cx(|cx| scx_offset::direct::move_faces(&b, &[top], motion, cx)).err();
            assert!(e.as_ref().is_some_and(refused), "{side} {turn}: {e:?}");
            // Read from the high end the closing is not one, and the deletion the direct move asks
            // for refuses instead, by the face its walls run into.
            let blocked = |e: &OffsetError| {
                matches!(
                    e,
                    OffsetError::Local(scx_local::LocalError::Refused(
                        scx_local::LocalRefusal::Delete(_)
                    ))
                )
            };
            let named = |e: &OffsetError| refused(e) || (start.y > 1.0 && blocked(e));
            assert!(
                direct.as_ref().is_some_and(named),
                "{side} {turn}: {direct:?}"
            );
        }
        assert!(starts.contains(&true) && starts.contains(&false));
    }
}

/// A top 6 by 0 over its ridge, 16 by 10 at the foot, under an arm across one end of the ridge: the
/// ridge runs into the arm's side, and what is seen of it is its other end.
#[test]
fn a_ridge_that_runs_into_an_arm_is_joined_to_it() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let arm = cuboid([0.0, -5.0, 8.0], [12.0, 5.0, 12.0]);
    let b = op(&plate, &tapered(8.0, 5.0, 0.0, 1.0), BooleanOp::Union);
    let b = op(&op(&b, &post, BooleanOp::Union), &arm, BooleanOp::Union);
    let top = level(&b, 6.0);
    // Over 8 the roof is 8 by 2 at its foot with a ridge of 6; the arm takes half.
    let roof = 1900.0 / 3.0;
    let over = 2.0 * 2.0 * (2.0 * 8.0 + 6.0) / 6.0;
    let want = 60.0 * 40.0 * 12.0 + 2000.0 + 480.0 + roof - 0.5 * over;
    let past = pushed(&b, top, 9.0, want);
    let [w] = &past.1[..] else {
        panic!("{:?}", past.1)
    };
    let WarningKind::EndedShort { at, reached, .. } = w.kind else {
        panic!("{w:?}")
    };
    close(at, [-1.5, 0.0, 10.0]);
    assert!((reached.unwrap().mm() - 4.0).abs() < 1e-9);
}

/// An arm whose underside is just where the walls meet, 10 up: the whole tip is built, and its point
/// and the arm share one vertex, as the Boolean joins every exact touch (row `PF3336`), and says so
/// (row `PF8581`). The Full check finds nothing.
#[test]
fn a_top_whose_point_just_reaches_an_arm_touches_it_there() {
    let plate = cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]);
    let post = cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]);
    let arm = cuboid([-5.0, -5.0, 10.0], [12.0, 5.0, 14.0]);
    for n in [3, 4, 5] {
        let b = op(&plate, &regular(n, false), BooleanOp::Union);
        let b = op(&op(&b, &post, BooleanOp::Union), &arm, BooleanOp::Union);
        let top = level(&b, 6.0);
        let want = 60.0 * 40.0 * 12.0 + 2000.0 + 17.0 * 10.0 * 4.0 + whole(n);
        let apex = [0.0, 0.0, 10.0];
        let exact = besides_the_touch(&pushed(&b, top, 4.0, want).1, apex);
        used_up(&exact, top, apex, 4.0, 0.0);
        let (body, said) = pushed(&b, top, 9.0, want);
        let past = (body, besides_the_touch(&said, apex));
        short(&past, top, (apex, apex), (Some(4.0), 9.0), Ended::Arm);
        let body = &past.0;
        let mut there = body
            .vertices()
            .filter(|v| (v.point() - Point3::new(0.0, 0.0, 10.0)).length() < 1e-6);
        let point = there.next().unwrap();
        assert!(there.next().is_none(), "{n}: one vertex");
        // the arm's underside holds it as a loop of one point
        let round = body
            .faces()
            .filter(|f| f.uses().any(|u| u.start().id() == point.id()))
            .count();
        assert_eq!(round, n + 1, "the walls and the arm's underside");
        let full = with_cx(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
        assert_eq!(full.class, Class::Solid);
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{full:?}"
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
