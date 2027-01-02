// Written for solidcorex. Apache-2.0.
//! Rounds given by their width or by two distances, where two of their edges meet at a corner
//! (row `PF12367`, issue #2835). A width between faces at one angle all along the edge is a
//! radius, `w / (2 cos(a/2))`; two distances are the conic between them.
//!
//! Truth: at each height the body's outline is the block's, each rounded side moved in by what
//! the round takes there, so the volume removed is the integral of that area over the height. A
//! round of distances `a` along the top and `b` down an upright wall takes
//! `d(h) = a (1 - sqrt(1 - (1 - h/b)^2))` at depth `h`, with `int d = a b (1 - pi/4)` and
//! `int d^2 = a^2 b (5/3 - pi/2)`. A block `l x m` loses `(l + m) int d - int d^2` to two edges
//! that meet, and `2 (l + m) int d - 4 int d^2` to all four of its top.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerChoice, InsertError, Size, TurnChoice, blend_with,
    two_distance_conic,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let at = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, at, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The box from `at` of these sizes.
fn cuboid(at: Point3, size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&frame, size.map(mm), cx).unwrap().body
}

/// A block 32 x 24 x 15.
fn block() -> Brep {
    with_cx(Proofs::Prove, |cx| {
        cuboid(p(0., 0., 0.), [32., 24., 15.], cx)
    })
}

/// The edge whose middle is `q`.
fn edge(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() < 1e-6
        })
        .unwrap()
        .id()
}

/// The top edges of [`block`], the first two meeting at the origin's corner.
fn tops(b: &Brep) -> [EdgeId; 4] {
    [[16., 0.], [0., 12.], [32., 12.], [16., 24.]].map(|[x, y]| edge(b, p(x, y, 15.)))
}

fn ask(edges: &[EdgeId], size: Size) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size,
        section: Section::Circle,
    }
}

fn built(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    with_cx(proofs, |cx| blend_with(b, asks, &opts, cx))
}

/// `b` is a solid with no finding, of volume `truth`.
fn right(b: &Brep, truth: f64, what: &str) {
    let report = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {report:?}");
    let v = vol(b);
    assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
}

/// What `n` rounded top edges, two or four, take off [`block`] (module docs).
fn taken([a, b]: [f64; 2], n: usize) -> f64 {
    let (first, second) = (a * b * (1. - PI / 4.), a * a * b * (5. / 3. - PI / 2.));
    if n == 2 {
        56. * first - second
    } else {
        112. * first - 4. * second
    }
}

#[test]
fn a_width_at_a_square_corner_is_its_radius() {
    let b = block();
    let top = tops(&b);
    for proofs in MODES {
        for (n, w) in [(2, 1.7), (4, 1.7), (2, 9.)] {
            let what = format!("{n} edges, width {w}, {proofs:?}");
            let got = built(&b, &[ask(&top[..n], Size::ChordWidth(mm(w)))], proofs).unwrap();
            right(&got.done.body, 11520. - taken([w / SQRT_2; 2], n), &what);
        }
    }
}

/// Three edges at one vertex: a ball of radius `r` in the corner, so each round takes its
/// section `r^2 (1 - pi/4)` along its edge less `r`, and the corner `r^3 (1 - pi/6)`.
#[test]
fn a_width_at_a_corner_of_three_edges_is_a_ball() {
    let b = block();
    let [x, y, ..] = tops(&b);
    let z = edge(&b, p(0., 0., 7.5));
    let w = 1.7;
    let r = w / SQRT_2;
    let taken = r * r * (1. - PI / 4.) * (71. - 3. * r) + r * r * r * (1. - PI / 6.);
    for proofs in MODES {
        let got = built(&b, &[ask(&[x, y, z], Size::ChordWidth(mm(w)))], proofs).unwrap();
        right(&got.done.body, 11520. - taken, &format!("{proofs:?}"));
    }
}

/// A corner asked to be set back keeps its patch, by a width as by its radius.
#[test]
fn a_width_at_a_corner_asked_set_back_keeps_the_patch() {
    let b = block();
    let [x, y, ..] = tops(&b);
    let edges = [x, y, edge(&b, p(0., 0., 7.5))];
    let opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..BlendOptions::default()
    };
    for proofs in MODES {
        let [width, radius] =
            [Size::ChordWidth(mm(1.7)), Size::Radius(mm(1.7 / SQRT_2))].map(|size| {
                let got = with_cx(proofs, |cx| blend_with(&b, &[ask(&edges, size)], &opts, cx));
                let got = got.unwrap();
                assert_eq!(got.fills().len(), 1, "{proofs:?}");
                vol(&got.done.body)
            });
        assert!((width - radius).abs() < 1e-6, "{width} for {radius}");
    }
}

/// The body of [`a_width_at_unlike_angles_is_each_edge_s_own_radius`]: the area of its level
/// section integrated over the height apart from the kernel (Gauss, 40 points on each stretch
/// between the feet of the rounds).
const LEANING: f64 = 9_819.833_337_724;

/// One wall leans in by 25 degrees, so one width is two radii, each edge's by its own angle.
#[test]
fn a_width_at_unlike_angles_is_each_edge_s_own_radius() {
    let lean = 25.0_f64.to_radians();
    let (s, c) = (fmath::sin(lean), fmath::cos(lean));
    let b = with_cx(Proofs::Prove, |cx| {
        let b = cuboid(p(0., 0., 0.), [32., 24., 15.], cx);
        // what lies outside the wall that leans in from the bottom edge y = 0: 150 along it
        // and up it, 50 out
        let out = Vec3::new(0., -c, s);
        let up = out.cross(Vec3::X);
        let at = p(-50., 0., 0.) - up * 75.;
        let frame = Frame::new(at, out, Vec3::X).unwrap();
        let tool = scx_make::block(&frame, [mm(150.), mm(150.), mm(50.)], cx)
            .unwrap()
            .body;
        boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body
    });
    let y = 15. * s / c;
    let edges = [
        edge(&b, p(16., y, 15.)),
        edge(&b, p(0., 0.5 * (24. + y), 15.)),
    ];
    for proofs in MODES {
        let got = built(&b, &[ask(&edges, Size::ChordWidth(mm(2.4)))], proofs).unwrap();
        right(&got.done.body, LEANING, &format!("{proofs:?}"));
    }
}

#[test]
fn two_distances_meet_at_a_corner() {
    let b = block();
    let top = tops(&b);
    for proofs in MODES {
        for (n, d) in [(2, [1.8, 0.7]), (2, [0.7, 1.8]), (4, [1.8, 0.7])] {
            let mut budget = Budget::unlimited();
            let asks =
                two_distance_conic(&b, &top[..n], d.map(mm), false, &mut budget, &Stop::new());
            let got = built(&b, &asks.unwrap(), proofs).unwrap();
            right(
                &got.done.body,
                11520. - taken(d, n),
                &format!("{n} edges, {d:?}, {proofs:?}"),
            );
        }
    }
}

/// Two edges whose distances differ, along the top and down the walls: each round keeps its own
/// section to where the two cross. The corner gives back `int d1 d2` over the height, integrated
/// apart from the kernel (Simpson, 200,000 steps in `t`, `h = 0.7 sin^2 t`).
#[test]
fn unlike_distances_meet_at_a_corner() {
    const BOTH: f64 = 0.206_222_130_037;
    let b = block();
    let [x, y, ..] = tops(&b);
    let truth = 11520. - (32. * 1.8 * 0.7 + 24. * 1.2 * 1.8) * (1. - PI / 4.) + BOTH;
    for proofs in MODES {
        let mut asks = Vec::new();
        for (e, d) in [(x, [1.8, 0.7]), (y, [1.2, 1.8])] {
            let mut budget = Budget::unlimited();
            asks.extend(
                two_distance_conic(&b, &[e], d.map(mm), false, &mut budget, &Stop::new()).unwrap(),
            );
        }
        let got = built(&b, &asks, proofs).unwrap();
        right(&got.done.body, truth, &format!("{proofs:?}"));
    }
}

/// A wall lower than the round: the ball of that radius rests on the wall's far edge, and its feet no
/// longer stand the width apart. So a width is not built from its radius there: it is refused by name.
#[test]
fn a_width_at_a_corner_of_walls_too_low_for_it_is_not_another_round() {
    let b = with_cx(Proofs::Prove, |cx| {
        cuboid(p(0., 0., 0.), [32., 24., 2.], cx)
    });
    let edges = [edge(&b, p(16., 0., 2.)), edge(&b, p(0., 12., 2.))];
    for proofs in MODES {
        for (r, fits) in [(1.9, true), (2.4, false)] {
            let by = |size| {
                let opts = BlendOptions::default();
                with_cx(proofs, |cx| blend_with(&b, &[ask(&edges, size)], &opts, cx))
            };
            let radius = by(Size::Radius(mm(r))).unwrap();
            match by(Size::ChordWidth(mm(r * SQRT_2))) {
                Ok(got) if fits => right(&got.done.body, vol(&radius.done.body), "a width"),
                Err(InsertError::TooLarge { .. }) if !fits => {}
                other => panic!("{r}, {proofs:?}: {:?}", other.map(|m| vol(&m.done.body))),
            }
        }
    }
}

/// A wall on the top, nearer the edge than the foot of the ball and beside a part of it only: it cuts the
/// round off there, so the width is refused where the ball's foot is past the wall.
#[test]
fn a_width_at_a_corner_is_not_cut_off_by_a_wall_beside_a_part_of_it() {
    let wall = |lo, size| {
        with_cx(Proofs::Prove, |cx| {
            let base = cuboid(p(0., 0., 0.), [30., 20., 10.], cx);
            boolean(&base, &cuboid(lo, size, cx), BooleanOp::Union, cx)
                .unwrap()
                .body
        })
    };
    for b in [
        wall(p(3., 12., 10.), [27., 8., 5.]),
        wall(p(3., 8., 10.), [5., 6., 5.]),
    ] {
        let edges = [edge(&b, p(15., 0., 10.)), edge(&b, p(0., 10., 10.))];
        for proofs in MODES {
            for (r, fits) in [(2.9, true), (3.1, false), (4.0, false)] {
                let by = |size| {
                    let opts = BlendOptions::default();
                    with_cx(proofs, |cx| blend_with(&b, &[ask(&edges, size)], &opts, cx))
                };
                match by(Size::ChordWidth(mm(r * SQRT_2))) {
                    Ok(got) if fits => {
                        let radius = by(Size::Radius(mm(r))).unwrap();
                        right(&got.done.body, vol(&radius.done.body), "a width");
                    }
                    Err(InsertError::TooLarge { .. }) if !fits => {}
                    other => panic!("{r}, {proofs:?}: {:?}", other.map(|m| vol(&m.done.body))),
                }
            }
        }
    }
}

/// The block of 30 by 20 by 10 with a post of 5 by 6 by 5 on its top, 3 from the edge at `x = 0`, all
/// `scale` times as large, and its top edges in front and on that side.
fn beside_a_post(scale: f64) -> (Brep, [EdgeId; 2]) {
    let at = |x: f64, y: f64, z: f64| p(x * scale, y * scale, z * scale);
    let of = |size: [f64; 3]| size.map(|l| l * scale);
    let b = with_cx(Proofs::Prove, |cx| {
        let base = cuboid(at(0., 0., 0.), of([30., 20., 10.]), cx);
        let post = cuboid(at(3., 8., 10.), of([5., 6., 5.]), cx);
        boolean(&base, &post, BooleanOp::Union, cx).unwrap().body
    });
    let edges = [edge(&b, at(15., 0., 10.)), edge(&b, at(0., 10., 10.))];
    (b, edges)
}

/// How far apart the lines round the face made of `e` are at `y`, the outermost two of them.
fn apart_at(got: &Blended, e: EdgeId, y: f64) -> f64 {
    let face = got.made.iter().find(|m| m.edge() == e).unwrap().face();
    let mut cut = Vec::new();
    for u in got.done.body.face(face).unwrap().uses() {
        let edge = u.edge();
        let (a, b) = (edge.start().point(), edge.end().point());
        if (a.y - y) * (b.y - y) < 0. {
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                panic!("no curve");
            };
            assert!(matches!(curve, scx_curve::Curve::Line(_)), "{curve:?}");
            cut.push(a + (b - a) * ((y - a.y) / (b.y - a.y)));
        }
    }
    let far = |a: &Point3| cut.iter().map(|b| (*a - *b).length()).fold(0., f64::max);
    cut.iter().map(far).fold(0., f64::max)
}

/// The width is read off the body, halfway along the post: the foot of the ball is 2.9 from the edge and
/// clear of it, 1e-6 behind its wall, where the round still has its width within the resolution, and then
/// further behind it, where the wall takes the foot's place, by less than an angle shows.
#[test]
fn a_width_at_a_corner_has_that_width_beside_a_post() {
    let past = |x: f64| 3. + x;
    for scale in [0.1, 1., 1000.] {
        let (b, edges) = beside_a_post(scale);
        for proofs in MODES {
            for (r, fits) in [
                (2.9, true),
                (past(1e-6 / scale), true),
                (past(3e-5 / scale), false),
                (3.00025, false),
                (3.0004, false),
            ] {
                let w = r * scale * SQRT_2;
                let opts = BlendOptions::default();
                let asks = [ask(&edges, Size::ChordWidth(mm(w)))];
                let what = format!("{r} times {scale}, {proofs:?}");
                match with_cx(proofs, |cx| blend_with(&b, &asks, &opts, cx)) {
                    Ok(got) if fits => {
                        let is = apart_at(&got, edges[1], 11. * scale);
                        assert!((is - w).abs() <= 1e-5, "{what}: {is} for {w}");
                    }
                    Err(InsertError::TooLarge { edge, .. }) if !fits => {
                        assert_eq!(edge, edges[1], "{what}");
                    }
                    other => panic!("{what}: {:?}", other.map(|m| vol(&m.done.body))),
                }
            }
        }
    }
}

/// The look for the width is part of the blend's one budget and of its report, once. What builds is told
/// at what it took, never more than was granted. Where the width is not there the refusal needs every unit
/// it takes, one less runs out, and the scratch is charged for all of them: none is told beside that as in no
/// report, for a caller adds the two up (row PF13345).
#[test]
fn a_width_at_a_corner_is_looked_for_on_what_the_blend_left() {
    let (b, edges) = beside_a_post(1.);
    let run = |r: f64, proofs: Proofs, grant: u64| {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_proofs(proofs).with_budget(grant);
        let mut scratch = Scratch::new();
        let asks = [ask(&edges, Size::ChordWidth(mm(r * SQRT_2)))];
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = blend_with(&b, &asks, &BlendOptions::default(), &mut cx);
        (got, scratch.charged(), scratch.unreported())
    };
    for proofs in MODES {
        let (got, charged, _) = run(2.9, proofs, u64::MAX);
        let work = got.unwrap().done.report.work;
        assert_eq!(work, charged, "{proofs:?}");
        // (a route may ask for more room than it takes, so the first grant that builds is not told here)
        let mut built = 0;
        for grant in (work / 2..8 * work).step_by(7) {
            match run(2.9, proofs, grant) {
                (Ok(got), charged, _) => {
                    built += 1;
                    let work = got.done.report.work;
                    assert!(
                        work == charged && work <= grant,
                        "{work}, {charged} of {grant}"
                    );
                }
                (Err(InsertError::Exhausted(_)), ..) => assert_eq!(built, 0, "{grant}"),
                (other, ..) => panic!("{grant}: {:?}", other.map(|m| vol(&m.done.body))),
            }
        }
        assert!(built > 0, "{proofs:?}");
        let (got, all, unreported) = run(3.0004, proofs, u64::MAX);
        assert!(
            matches!(got, Err(InsertError::TooLarge { .. })),
            "{proofs:?}"
        );
        assert!(all > 0 && unreported == 0, "{proofs:?}: {all} {unreported}");
        let got = run(3.0004, proofs, all).0;
        assert!(
            matches!(got, Err(InsertError::TooLarge { .. })),
            "{proofs:?}"
        );
        let (got, charged, unreported) = run(3.0004, proofs, all - 1);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{proofs:?}");
        assert!(
            charged >= all && unreported == 0,
            "{proofs:?}: {charged} {unreported}"
        );
    }
}

/// How many warnings of the blend, and of its body read again, say that a width is told by samples.
fn told_by_samples(got: &Blended) -> [usize; 2] {
    let owed = Owed::RoundWidth;
    let kept = sampled_warnings(&got.done.body);
    [&got.done.report.warnings, &kept].map(|all| {
        let said = all
            .iter()
            .filter(|w| w.kind == WarningKind::Sampled { owed });
        said.count()
    })
}

/// Between two planes a width is proved, and nothing is said.
#[test]
fn a_width_between_planes_owes_nothing() {
    let b = block();
    let [x, y, ..] = tops(&b);
    for proofs in MODES {
        let got = built(&b, &[ask(&[x, y], Size::ChordWidth(mm(1.7)))], proofs).unwrap();
        assert_eq!(told_by_samples(&got), [0, 0], "{proofs:?}");
    }
}

/// A bar comes out of a cone, and the round where they meet is asked by its width. The angle changes along
/// every edge, so the section does too: the width is there, read off both sides of the nets, and the faces
/// say in both modes that it is not proved, in the report and on the body.
#[test]
fn a_width_whose_section_changes_is_said_to_be_sampled() {
    let w = 0.9;
    let (b, edges) = with_cx(Proofs::Prove, |cx| {
        let frame = Frame::new(p(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let cone = scx_make::cone(&frame, [mm(18.), mm(8.)], mm(32.), cx).unwrap();
        let bar = cuboid(p(-25., -3., 4.), [50., 6., 14.], cx);
        let b = boolean(&cone.body, &bar, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let meets = |q: Point3| {
            let cone = (q.x * q.x + q.y * q.y).sqrt() - (18. - 10. * q.z / 32.);
            let side = (q.y.abs() - 3.).abs();
            let bar = side.min((q.z - 4.).abs()).min((q.z - 18.).abs());
            q.x < 0. && cone.abs() < 1e-5 && bar < 1e-5
        };
        let there = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let at = |i: u32| interval.min() + interval.length() * f64::from(i) / 4.;
            (0..=4).all(|i| meets(curve.point(at(i))))
        };
        let edges: Vec<EdgeId> = (b.edges().filter(there)).map(scx_brep::Edge::id).collect();
        (b, edges)
    });
    assert_eq!(edges.len(), 4);
    for proofs in MODES {
        let opts = BlendOptions::default();
        let asks = [ask(&edges, Size::ChordWidth(mm(w)))];
        let got = with_cx(proofs, |cx| blend_with(&b, &asks, &opts, cx)).unwrap();
        let mut nets = 0;
        for m in &got.made {
            let face = got.done.body.face(m.face()).unwrap();
            if !matches!(face.surface(), Surface::Procedural(_)) {
                continue;
            }
            nets += 1;
            // the outline in the net's parameters: `u` along the round, `v` across it
            let mut uv: Vec<Point2> = Vec::new();
            for u in face.uses() {
                if let EdgeShape::Curve { interval, .. } = u.edge().shape() {
                    let at = |i: u32| interval.min() + interval.length() * f64::from(i) / 32.;
                    uv.extend((0..=32).map(|i| u.uv_at(at(i))));
                }
            }
            let lo = uv.iter().map(|q| q.y).fold(f64::INFINITY, f64::min);
            let hi = uv.iter().map(|q| q.y).fold(f64::NEG_INFINITY, f64::max);
            for side in [lo, hi] {
                let on: Vec<_> = uv.iter().filter(|q| (q.y - side).abs() < 1e-6).collect();
                assert!(on.len() > 20, "{proofs:?}: {} at {side}", on.len());
                for q in on {
                    let [a, b] = [lo, hi].map(|v| face.surface().point(Point2::new(q.x, v)));
                    let wide = a.distance(b);
                    assert!((wide - w).abs() < 1e-5, "{proofs:?}: {wide}");
                }
            }
        }
        assert!(nets > 0, "{proofs:?}");
        let [said, kept] = told_by_samples(&got);
        assert!(said > 0 && kept > 0, "{proofs:?}: {said} said, {kept} kept");
    }
}
