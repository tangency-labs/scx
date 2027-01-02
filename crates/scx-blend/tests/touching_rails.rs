// Written for solidcorex. Apache-2.0.
//! Two rounds whose rails touch at a point on the support they share (row `LP1-NG7`; the
//! pin's `a_boss_round_touching_the_pocket_floor_round_builds_on_every_side`,
//! tangency-labs/solidcraft#23835): each rail is split at the touch, and the support's
//! boundary there is one loop through the touch vertex, met by both rounds. Also the pin's
//! `a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Contacts, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| block(&frame, [mm(size[0]), mm(size[1]), mm(size[2])], cx))
        .unwrap()
        .body
}

/// The edges all of whose points satisfy `on`.
fn edges_where(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                on(curve.point(t))
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A 90 x 90 x 8 plate with a 40 x 40 pocket 5 deep and a radius 5 boss standing on its
/// floor, its axis `15 - gap` from the middle towards side `(dx, dy)`, its seam turned
/// `seam` from that side; the floor's four edges rounded and the boss's foot, both `r`.
fn pocket_with_boss(dx: f64, dy: f64, gap: f64, r: f64, seam: f64) -> Brep {
    let plate = boxed([-45.0, -45.0, 0.0], [90.0, 90.0, 8.0]);
    let pocket = boxed([-20.0, -20.0, 3.0], [40.0, 40.0, 8.0]);
    let at = 20.0 - gap - 5.0;
    let (cx0, cy0) = (dx * at, dy * at);
    let (s, c) = fmath::sin_cos(fmath::atan2(dy, dx) + seam);
    let frame = Frame::new(
        Point3::new(cx0, cy0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| cylinder(&frame, mm(5.0), mm(6.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| {
        let p = boolean(&plate, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&p, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let floor = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9
            && ((p.x.abs() - 20.0).abs() < 1e-9 || (p.y.abs() - 20.0).abs() < 1e-9)
    });
    let foot = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9 && (fmath::hypot(p.x - cx0, p.y - cy0) - 5.0).abs() < 1e-9
    });
    assert_eq!(floor.len(), 4);
    assert!(!foot.is_empty());
    let round = |edges| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| {
        blend_with(
            &body,
            &[round(floor), round(foot)],
            &BlendOptions::default(),
            cx,
        )
        .unwrap()
        .done
        .body
    })
}

/// The closed form (the pin test's): plate less pocket, the boss standing 5 above the
/// floor, the floor's strips of section `A = r^2 (1 - pi/4)` along 160 less their four
/// mitred corners `r^3 (5/3 - pi/2)` each, and the foot round by Pappus.
fn expected(r: f64) -> f64 {
    let a = r * r * (1.0 - PI / 4.0);
    90.0 * 90.0 * 8.0 - 40.0 * 40.0 * 5.0 + 125.0 * PI + 160.0 * a
        - 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)
        + 2.0 * PI * (5.0 * a + r * r * r * (5.0 / 6.0 - PI / 4.0))
}

/// The faces with a vertex within `near` of `p`, each as its loop count.
fn faces_at(b: &Brep, p: Point3, near: f64) -> Vec<(FaceId, usize)> {
    b.faces()
        .filter(|f| f.uses().any(|u| (u.start().point() - p).length() <= near))
        .map(|f| (f.id(), f.loops().len()))
        .collect()
}

/// What the body's warnings say it owes, and where for a vertex.
fn owed(b: &Brep) -> Vec<(Owed, Option<Point3>)> {
    sampled_warnings(b)
        .into_iter()
        .map(|w| {
            let WarningKind::Sampled { owed } = w.kind else {
                panic!("{w:?}");
            };
            let at = match w.entity {
                Entity::Vertex(v) => b.vertex(v).map(scx_brep::Vertex::point),
                _ => None,
            };
            (owed, at)
        })
        .collect()
}

/// No face has a vertex on two of its loops.
fn loops_apart(b: &Brep) -> bool {
    b.faces().all(|f| {
        let per: Vec<Vec<_>> = f
            .loops()
            .map(|l| l.uses().map(|u| u.start().id()).collect())
            .collect();
        per.iter().enumerate().all(|(i, a)| {
            per.iter()
                .skip(i + 1)
                .all(|b| a.iter().all(|v| !b.contains(v)))
        })
    })
}

#[test]
fn a_boss_round_touching_the_pocket_floor_round_builds_on_every_side() {
    let sides = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
    for r in [1.0, 0.5] {
        // touching, apart by less than a vertex's reach, and overlapping by as little (the
        // pin's third gap, row PF575: the touch is the middle of the run within the reach)
        for d in [0.0, 1e-5, -1e-5] {
            for (dx, dy) in sides {
                // the boss's seam away from the touch, at it, anywhere, and next to it: inside
                // the run within the reach (the pin's turns of 1e-5) and, at r 1, d 0 and the
                // sides along x as in the pin's test, past it (1e-4, 1e-3: a floor edge from the
                // touch to the seam vertex, 6e-4 and 6e-3 long, lies within reach of the wall's
                // rail all along and leaves it only past the seam vertex, row PF1693)
                let far: &[f64] = if r == 1.0 && d == 0.0 && dy == 0.0 {
                    &[1e-4, -1e-4, 1e-3, -1e-3]
                } else {
                    &[]
                };
                for &seam in [PI, 0.0, 0.6131, 1e-5, -1e-5].iter().chain(far) {
                    let case = format!("r {r} d {d:e} side ({dx}, {dy}) seam {seam}");
                    let b = pocket_with_boss(dx, dy, 2.0 * r + d, r, seam);
                    let touch = Point3::new(dx * (20.0 - r), dy * (20.0 - r), 3.0);
                    let at = faces_at(&b, touch, 1e-4);
                    // the floor, its one loop through the touch, and the two rounds
                    assert_eq!(at.len(), 3, "{case}: {at:?}");
                    assert!(at.iter().all(|f| f.1 == 1), "{case}: {at:?}");
                    assert!(loops_apart(&b), "{case}");
                    // the touch is proved the only one; where the bands overlap, the two
                    // rails also cross inside the run, past the reach of the touch, so the
                    // touch is not proved and the body owes it, there
                    // the two rounds' rails meet at the touch, so the band test reads them at
                    // its samples and the pieces' middles (row PF1970): they may owe RailBand
                    let owes: Vec<_> = owed(&b)
                        .into_iter()
                        .filter(|o| o.0 != Owed::RailBand)
                        .collect();
                    if d < 0.0 {
                        assert!(
                            matches!(&owes[..], [(Owed::RailMeetings, Some(p))]
                                if (*p - touch).length() < 1e-5),
                            "{case}: {owes:?}"
                        );
                    } else {
                        assert_eq!(owes, [], "{case}");
                    }
                    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                    assert!(report.list.is_empty(), "{case}: {report:?}");
                    // the checker's intersector does not resolve the two rounds' tangent
                    // point; nothing else is left open
                    assert!(
                        report.undecided.iter().all(|u| matches!(
                            u,
                            Undecided::SsiRefused { a, b: o, .. }
                                if at.iter().any(|f| f.0 == *a) && at.iter().any(|f| f.0 == *o)
                        )),
                        "{case}: {report:?}"
                    );
                    with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
                    let (v, e) = (vol(&b), expected(r));
                    assert!((v - e).abs() / e < 1e-9, "{case}: {v} vs {e}");
                }
            }
        }
    }
}

/// Row `PF4355` (pin #31415's 24200 case, `fillets_bt`): the boss round's band overlapping the
/// floor round's by more than a vertex's reach but less than the pin's solver tolerance (4e-5
/// at the default zone). The two rails cross twice, 0.039 apart about the touch, and lie up to
/// the overlap apart between. The pin's `curve_contacts` reads the run as one stretch, which
/// its stitch makes one edge; here each rail is split at both crossings and the two pieces
/// between are one edge: the floor's one loop passes through both crossings, no face of the
/// three runs through another, and each crossing owes the meeting it is not proved.
#[test]
fn a_boss_round_overlapping_the_floor_round_by_under_the_pins_tolerance_shares_one_edge() {
    let r = 1.0;
    for d in [-3e-5, -2.5e-5, -3.5e-5] {
        for (dx, dy) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
            for seam in [PI, 0.6131] {
                let case = format!("d {d:e} side ({dx}, {dy}) seam {seam}");
                let b = pocket_with_boss(dx, dy, 2.0 * r + d, r, seam);
                let touch = Point3::new(dx * (20.0 - r), dy * (20.0 - r), 3.0);
                // the two crossings, each a vertex of the floor and both rounds, no other
                // vertex near the touch
                let near: Vec<Point3> = b
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| (*p - touch).length() < 0.1)
                    .collect();
                assert_eq!(near.len(), 2, "{case}: {near:?}");
                let at = faces_at(&b, touch, 0.1);
                assert_eq!(at.len(), 3, "{case}: {at:?}");
                assert!(at.iter().all(|f| f.1 == 1), "{case}: {at:?}");
                assert!(loops_apart(&b), "{case}");
                // the two crossings are one edge apart, shared by the two rounds
                let shared = b
                    .edges()
                    .filter(|e| {
                        let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
                        ends.iter().all(|p| near.contains(p))
                    })
                    .count();
                assert_eq!(shared, 1, "{case}");
                let owes: Vec<_> = owed(&b)
                    .into_iter()
                    .filter(|o| o.0 != Owed::RailBand)
                    .collect();
                assert!(
                    owes.len() == 2
                        && owes.iter().all(|o| o.0 == Owed::RailMeetings
                            && o.1
                                .is_some_and(|p| near.iter().any(|q| (*q - p).length() < 1e-9))),
                    "{case}: {owes:?}"
                );
                let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                assert!(report.list.is_empty(), "{case}: {report:?}");
                let (v, e) = (vol(&b), expected(r));
                assert!((v - e).abs() / e < 1e-9, "{case}: {v} vs {e}");
            }
        }
    }
}

/// A plate's 40 x 40 pocket with a boss whose side towards the wall at x = 20 is `side`, one
/// curve going up in y, its nearest point to the wall at x = 18. The wall's foot and the side's
/// are each rounded 1, so the wall's rail is at x = 19 and the side's touches it there. The
/// finished body, and how many warnings the report has.
fn beside_a_wall(side: &[Segment]) -> (Brep, usize) {
    let r = 1.0;
    let plate = boxed([-45.0, -45.0, 0.0], [90.0, 90.0, 8.0]);
    let pocket = boxed([-20.0, -20.0, 3.0], [40.0, 40.0, 8.0]);
    let (from, to) = (side[0].start(), side[side.len() - 1].end());
    let [near, far] = [from.y, to.y].map(|y| Point2::new(5.0, y));
    let mut segs = side.to_vec();
    segs.extend([(to, far), (far, near), (near, from)].map(|(a, b)| Segment::line(a, b)));
    let joins: Vec<bool> = (0..segs.len()).map(|i| 0 < i && i < side.len()).collect();
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let span = scx_make::Span::new(mm(2.0), mm(8.0));
    let body = with_cx(|cx| {
        let boss = scx_make::extrude_joined(&region, &[joins], &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        let p = boolean(&plate, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&p, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let floor = |p: Point3| (p.z - 3.0).abs() < 1e-9;
    let edges = edges_where(&body, |p| {
        floor(p) && ((p.x - 20.0).abs() < 1e-9 || (p.x - 18.0).abs() < 0.4)
    });
    assert_eq!(edges.len(), 2);
    let asks: Vec<BlendAsk> = edges
        .into_iter()
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let done = with_cx(|cx| blend_with(&body, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done;
    (done.body, done.report.warnings.len())
}

/// [`beside_a_wall`] with an arc of radius `big`, its crest at y = 0 and its ends at y = `-half`
/// and `half`. The arc's rail is of radius `big + 1` about (18 - `big`, 0), so it lies about
/// `y^2 / (2 big + 2)` short of the wall's rail at x = 19: the two touch at (19, 0, 3) and nowhere
/// else, and lie within a vertex's reach of each other for too long a stretch to prove it the only
/// place.
fn flat_touch(half: f64, big: f64) -> (Brep, usize) {
    let x = 18.0 - big + (big * big - half * half).sqrt();
    beside_a_wall(&[Segment::Arc {
        centre: Point2::new(18.0 - big, 0.0),
        start: Point2::new(x, -half),
        end: Point2::new(x, half),
        sense: Sense::Forward,
    }])
}

/// The integral of `f` over `[lo, hi]` by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    const N: u32 = 2000;
    let step = (hi - lo) / f64::from(N);
    let inner: f64 = (1..N)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(lo + step * f64::from(i)))
        .sum();
    (f(lo) + f(hi) + inner) * step / 3.0
}

/// How far an arc of radius `big` lies behind its crest at `y` from it.
fn sag(big: f64, y: f64) -> f64 {
    y * y / (big + (big * big - y * y).sqrt())
}

/// The volume of [`flat_touch`]'s body: the plate less its pocket, the boss, and what the two
/// rounds fill in.
fn flat_volume(half: f64, big: f64) -> f64 {
    let boss = 26.0 * half - simpson(|y| sag(big, y), -half, half);
    // the foot's round is 1 - cos t high at big + 1 - sin t from the arc's axis, and is cut by
    // the boss's sides at y = -half and half
    let foot = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let far = big + 1.0 - s;
        (1.0 - c) * c * 2.0 * far * fmath::asin(half / far)
    };
    90.0 * 90.0 * 8.0 - 40.0 * 40.0 * 5.0
        + 5.0 * boss
        + 40.0 * (1.0 - PI / 4.0)
        + simpson(foot, 0.0, PI / 2.0)
}

/// What a body owes but for the band test's samples (rows PF1970, PF7569), which are not these
/// tests'.
fn owed_past_bands(b: &Brep, warnings: usize) -> Vec<(Owed, Option<Point3>)> {
    let all = owed(b);
    // one warning for each thing owed
    assert_eq!(warnings, all.len());
    all.into_iter().filter(|o| o.0 != Owed::RailBand).collect()
}

/// The body of [`flat_touch`] whose touch is found: the two rounds and the floor share one vertex
/// there, which owes that it is not proved the only meeting, and the rest is sound.
fn found_flat_touch(half: f64, big: f64) {
    let (b, warnings) = flat_touch(half, big);
    // the full round's run-out is decided up front (row PF1204): no retry is owed
    let owed = owed_past_bands(&b, warnings);
    let [(Owed::RailMeetings, Some(p))] = owed[..] else {
        panic!("{owed:?}");
    };
    let touch = Point3::new(19.0, 0.0, 3.0);
    assert!((p - touch).length() <= 1e-6, "{p:?}");
    // the floor's boundary is one loop through the touch, as each round's is
    let at = faces_at(&b, touch, 1e-6);
    assert!(at.len() == 3 && at.iter().all(|f| f.1 == 1), "{at:?}");
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let (v, e) = (vol(&b), flat_volume(half, big));
    assert!((v - e).abs() / e < 1e-9, "{v} vs {e}");
}

#[test]
fn a_touch_too_flat_to_prove_is_owed_by_the_finished_body() {
    found_flat_touch(18.0, 500.0);
}

/// The rails' nearest samples lie at y = 1.9 and 1.6 here, on either side, and the touch at
/// y = 0 is not beside them. The first search misses it, and until #4103 the rails stayed whole:
/// the floor had two loops that touch (`LoopNotNested`), and the body owed the rails' meetings.
/// The search by the distance to the rail itself finds the touch.
#[test]
fn a_touch_away_from_the_nearest_samples_is_found() {
    found_flat_touch(10.0, 500.0);
}

/// Flatter arcs: the rails lie within the reach of each other for 1.3 mm about the touch, and for
/// 13 mm, more than half a step between the wall rail's samples (0.65 mm). They part from the
/// touch as before, so it is no stretch they run together over (#4103).
#[test]
fn a_touch_of_a_flatter_arc_is_found() {
    found_flat_touch(10.0, 5_000.0);
    found_flat_touch(10.0, 500_000.0);
}

/// A bar 40 long and 30 high whose top is 20 wide, its two long top edges rounded in one call. One
/// side is straight or, of radius `big`, bent in by an arc, narrowest at the middle; `turn` is the
/// segment its outline starts at, which sets the order of the two rails. Its flats on top, each
/// with its corners, and its volume less the one it is to have.
fn rounded_bar(big: Option<f64>, turn: usize, r: f64, section: Section) -> (Vec<Vec<Point3>>, f64) {
    // how much wider than in the middle the top is at `y`
    let wider = |y: f64| big.map_or(0.0, |big| sag(big, y - 20.0));
    let at = Point2::new;
    let [from, to] = [0.0, 40.0].map(|y| at(20.0 + wider(y), y));
    let side = match big {
        Some(big) => Segment::Arc {
            centre: at(20.0 + big, 20.0),
            start: from,
            end: to,
            sense: Sense::Reversed,
        },
        None => Segment::line(from, to),
    };
    let mut segs = vec![
        Segment::line(at(0.0, 0.0), from),
        side,
        Segment::line(to, at(0.0, 40.0)),
        Segment::line(at(0.0, 40.0), at(0.0, 0.0)),
    ];
    segs.rotate_left(turn);
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(30.0));
    let bar = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx));
    let bar = bar.unwrap().body;
    // not its two short ones, along which x changes
    let edges = edges_where(&bar, |p| {
        (p.z - 30.0).abs() < 1e-9 && (p.x < 0.1 || p.x > 19.9)
    });
    assert_eq!(edges.len(), 2);
    let asks: Vec<BlendAsk> = edges
        .into_iter()
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section,
        })
        .collect();
    let done = with_cx(|cx| blend_with(&bar, &asks, &BlendOptions::default(), cx));
    let b = done.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty(),
        "{big:?} {r} {section:?}: {report:?}"
    );
    // a round is r (1 - cos t) deep at r (1 - sin t) in from its side
    let off = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let long = big.map_or(40.0, |big| {
            let far = big + r * (1.0 - s);
            2.0 * far * fmath::asin(20.0 / far)
        });
        r * (1.0 - c) * r * c * (40.0 + long)
    };
    let want = 30.0 * (800.0 + simpson(wider, 0.0, 40.0)) - simpson(off, 0.0, PI / 2.0);
    let flats = b.faces().filter_map(|f| {
        let at: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
        at.iter().all(|p| (p.z - 30.0).abs() < 1e-6).then_some(at)
    });
    (flats.collect(), vol(&b) - want)
}

/// Two rails that touch at one point, and two that lie side by side over their whole length. Beside
/// a side of radius 50000 the two rounds of half the width touch in the middle: two flats that
/// share one vertex there. Beside a straight one they leave a strip, 2e-5 wide at 9.99999 and 6e-6
/// at 9.999997. It is no touch: it stays one flat with no vertex between its ends, or it goes,
/// always for the circle and for the G2 round within the resolution (row `PF7192`).
#[test]
fn a_touch_splits_the_flat_and_a_strip_stays_whole_or_goes() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let middle = Point3::new(10.0, 20.0, 30.0);
    for turn in [0, 3] {
        for section in [Section::Circle, g2] {
            let (flats, off) = rounded_bar(Some(50_000.0), turn, 10.0, section);
            let case = format!("touch, {turn}, {section:?}: {flats:?}");
            let touch = |f: &Vec<Point3>| f.iter().filter(|p| p.distance(middle) < 1e-5).count();
            assert_eq!(
                flats.iter().map(touch).collect::<Vec<_>>(),
                [1, 1],
                "{case}"
            );
            assert!(off.abs() < 1e-5, "{case}: off by {off}");
        }
        for (r, section, stays) in [
            (9.999_99, g2, true),
            (9.999_997, g2, false),
            (9.999_99, Section::Circle, false),
            (9.999_997, Section::Circle, false),
        ] {
            let (flats, off) = rounded_bar(None, turn, r, section);
            let case = format!("strip, {turn}, {r}, {section:?}: {flats:?}");
            assert_eq!(flats.len(), usize::from(stays), "{case}");
            let between = |p: &Point3| 0.1 < p.y && p.y < 39.9;
            assert!(!flats.iter().flatten().any(between), "{case}");
            assert!(off.abs() < 1e-5, "{case}: off by {off}");
        }
    }
}

/// A side that leans away from the wall by 0.0005 a mm, with a crest 0.01 high and 0.6 wide on it.
/// The crest touches, 0.00075 below y = 0, and lies between two samples of the wall's rail, at
/// y = -0.65 and 0.65. No sample lies nearer the side than the ones beside it there, so the search
/// misses the touch. The rails stay whole, and the finished body owes their meetings at the first
/// vertex of each, which is in the result. The full check does not see the touch either: what the
/// body owes is all that tells of it.
#[test]
fn a_touch_the_search_misses_is_owed_by_the_finished_body() {
    let (lean, wide, off) = (0.0005, 0.3, 0.0025);
    // the crest is `high (1 - u^2)^3` over `u = y / wide`, a curve of degree 6 that goes on from
    // the straight parts with their slope and curvature; its slope is `lean` at `u = -off`, and
    // the side is `short` of x = 18 at y = 0 but for the crest, so that it is at 18 there
    let flat = 1.0 - off * off;
    let high = lean * wide / (6.0 * off * flat * flat);
    let short = high * flat * flat * flat + lean * off * wide;
    let at = |y: f64, up: f64| Point2::new(18.0 - short - lean * y + up, y);
    let crest: Vec<Point2> = (-3..=3)
        .map(|i| {
            at(
                wide * f64::from(i) / 3.0,
                if i == 0 { 3.2 * high } else { 0.0 },
            )
        })
        .collect();
    let (b, warnings) = beside_a_wall(&[
        Segment::line(at(-10.0, 0.0), at(-wide, 0.0)),
        Segment::bezier(&crest).unwrap(),
        Segment::line(at(wide, 0.0), at(10.0, 0.0)),
    ]);
    let owed = owed_past_bands(&b, warnings);
    assert_eq!(owed.len(), 2, "{owed:?}");
    for (o, p) in &owed {
        let p = p.unwrap();
        assert_eq!(*o, Owed::RailMeetings);
        // an end of its rail, not the touch
        assert!(
            (p.z - 3.0).abs() < 1e-9 && (p.x - 19.0).abs() < 0.2 && p.y.abs() > 9.0,
            "{p:?}"
        );
    }
}

/// A blend that replaces a vertex passes on what it owed, so a mixed corner's second pass
/// keeps what its first one recorded there (row `PF853`).
#[test]
fn a_vertex_a_blend_replaces_passes_on_what_it_owes() {
    let mut d = boxed([0.0; 3], [10.0; 3]).edit();
    let corner = Point3::new(0.0, 0.0, 10.0);
    let v = d
        .vertices()
        .find(|v| (v.point() - corner).length() < 1e-9)
        .map(scx_brep::Vertex::id)
        .unwrap();
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(2e-6)).unwrap(),
        basis: Basis::Sampled {
            owed: Owed::RailMeetings,
        },
    }));
    let body = d.finish(&Document::default()).unwrap().0;
    let edges = edges_where(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
    let round = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(&body, &[round], &BlendOptions::default(), cx)).unwrap();
    assert!(out.done.body.vertex(v).is_none(), "the corner is gone");
    let owed = owed(&out.done.body);
    assert_eq!(owed.len(), 2, "one at each rail's end there: {owed:?}");
    assert!(owed.iter().all(|(o, at)| *o == Owed::RailMeetings
        && at.is_some_and(|p| ((p - corner).length() - 1.0).abs() < 1e-9)));
    assert_eq!(out.done.report.warnings.len(), 2);
}

/// `p` turned a quarter about z, `q` times.
fn turn(q: usize, p: [f64; 3]) -> [f64; 3] {
    let (mut x, mut y) = (p[0], p[1]);
    for _ in 0..q {
        (x, y) = (-y, x);
    }
    [x, y, p[2]]
}

/// `p` turned back a quarter about z, `q` times.
fn unturn(q: usize, p: Point3) -> Point3 {
    let r = turn((4 - q % 4) % 4, [p.x, p.y, p.z]);
    Point3::new(r[0], r[1], r[2])
}

/// The box from `lo` to `hi` turned `q` quarters about z.
fn turned_box(q: usize, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let (a, b) = (turn(q, lo), turn(q, hi));
    boxed(
        [a[0].min(b[0]), a[1].min(b[1]), lo[2]],
        [(a[0] - b[0]).abs(), (a[1] - b[1]).abs(), hi[2] - lo[2]],
    )
}

/// The pin's third round: a wall 1 thick with both top edges rounded 0.5 (a full round),
/// a plate on its end, and a radius 0.2 boss on the plate whose foot round's rail (radius
/// `0.2 + rb`) touches the full round's rail at a point for `rb` 0.1, and misses it by
/// 1e-4 for 0.0999. Every quarter turn about z moves the faces' seams; each builds, valid,
/// to the closed form.
#[test]
fn a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds() {
    let (rho, a) = (0.2, 1.0 - PI / 4.0);
    for q in 0..4 {
        for rb in [0.1, 0.0999] {
            let case = format!("turn {q}, boss round {rb}");
            let wall = turned_box(q, [9.0, -50.0, -20.0], [10.0, 0.0, 0.0]);
            let plate = turned_box(q, [0.0, 0.0, -20.0], [10.0, 1.0, 0.0]);
            let c = turn(q, [9.2, 0.5, 0.0]);
            let frame = Frame::new(
                Point3::new(c[0], c[1], -0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let boss = with_cx(|cx| cylinder(&frame, mm(rho), mm(1.5), cx))
                .unwrap()
                .body;
            let body = with_cx(|cx| {
                let b = boolean(&wall, &plate, BooleanOp::Union, cx).unwrap().body;
                boolean(&b, &boss, BooleanOp::Union, cx).unwrap().body
            });
            let at = |q: usize, pick: fn(Point3) -> bool| {
                let got = edges_where(&body, |p| pick(unturn(q, p)));
                assert_eq!(got.len(), 1, "{case}: {got:?}");
                got
            };
            let outer = at(q, |p| (p.x - 10.0).abs() < 1e-9 && p.z.abs() < 1e-9);
            let inner = at(q, |p| {
                (p.x - 9.0).abs() < 1e-9 && p.z.abs() < 1e-9 && p.y < 1e-9
            });
            let foot = at(q, |p| {
                p.z.abs() < 1e-9 && (fmath::hypot(p.x - 9.2, p.y - 0.5) - 0.2).abs() < 1e-9
            });
            let round = |edges, r: f64| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let b = with_cx(|cx| {
                blend_with(
                    &body,
                    &[round(outer, 0.5), round(inner, 0.5), round(foot, rb)],
                    &BlendOptions::default(),
                    cx,
                )
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body
            });
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.list.is_empty(), "{case}: {report:?}");
            with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
            let want = 1200.0 + PI * rho * rho - a * 0.25 * 101.0
                + 2.0 * PI * (rho * a * rb * rb + rb * rb * rb * (5.0 / 6.0 - PI / 4.0));
            let got = vol(&b);
            assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} vs {want}");
        }
    }
}

/// Two rounds of one radius on the two top edges of a box that meet at a vertex, asked as
/// two separate blends (their rails on the shared top face end at the corner vertex, a
/// meeting at an end of both rails: row `LP1-NG7`, TG19), build as asked in one: no
/// split, the box's six faces and the two rounds. The volume is closed-form: the two
/// removed strips `A l` each less their overlap at the mitre, `r^3 (5/3 - pi/2)`.
#[test]
fn two_rounds_meeting_at_a_corner_split_nothing() {
    let l = 20.0;
    let b = boxed([0.0; 3], [l, l, l]);
    let along_x = edges_where(&b, |p| (p.y).abs() < 1e-9 && (p.z - l).abs() < 1e-9);
    let along_y = edges_where(&b, |p| (p.x - l).abs() < 1e-9 && (p.z - l).abs() < 1e-9);
    assert_eq!((along_x.len(), along_y.len()), (1, 1));
    let round = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let r = 2.0;
    let build = |asks: &[BlendAsk]| {
        with_cx(|cx| blend_with(&b, asks, &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body
    };
    let a = (1.0 - PI / 4.0) * r * r;
    let want = l * l * l - 2.0 * a * l + r * r * r * (5.0 / 3.0 - PI / 2.0);
    let both: Vec<EdgeId> = along_x.iter().chain(&along_y).copied().collect();
    for asks in [
        vec![round(along_x.clone(), r), round(along_y.clone(), r)],
        vec![round(both, r)],
    ] {
        let out = build(&asks);
        assert_eq!(out.faces().count(), 8, "no rail was split");
        // A sphere-like body: Euler's V - E + F = 2 with no vertex of a split rail.
        let (v, e) = (out.vertices().count(), out.edges().count());
        assert_eq!(v + 8, e + 2, "V = {v}, E = {e}");
        assert!(
            (vol(&out) - want).abs() < 1e-8 * want,
            "{} vs {want}",
            vol(&out)
        );
    }
}

/// Two posts on a plate, with the cylinder seams at the given angles in degrees.
/// Round both feet in one operation (#641).
fn post_feet(gap: f64, seams: [f64; 2], r: f64) -> Result<Brep, scx_blend::InsertError> {
    let mut body = boxed([-20.0, -10.0, -10.0], [40.0, 20.0, 10.0]);
    let x = 5.0 + gap / 2.0;
    for (at, angle) in [-x, x].into_iter().zip(seams) {
        let (s, c) = fmath::sin_cos(angle.to_radians());
        let frame = Frame::new(
            Point3::new(at, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap();
        let post = with_cx(|cx| cylinder(&frame, mm(5.0), mm(8.0), cx))
            .unwrap()
            .body;
        body = with_cx(|cx| boolean(&body, &post, BooleanOp::Union, cx))
            .unwrap()
            .body;
    }
    let edges = edges_where(&body, |p| {
        p.z.abs() < 1e-9 && (fmath::hypot(p.x.abs() - x, p.y) - 5.0).abs() < 1e-9
    });
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(&body, &[ask], cx)).map(|out| out.done.body)
}

#[test]
fn two_post_feet_touch_even_when_both_seams_start_at_the_contact() {
    let seams = [
        [0.0, 180.0],
        [0.0, 0.0],
        [180.0, 180.0],
        [1.0, 179.0],
        [37.0, 37.0],
        [90.0, 90.0],
    ];
    for (gap, r) in [(2.0, 1.0), (4.0, 2.0), (2.0, 0.9999)] {
        // Pappus: the area and first moment about the post wall of a square
        // less a quarter disc, swept about an axis 5 mm from the wall.
        let area = r * r * (1.0 - PI / 4.0);
        let moment = r * r * r * (5.0 / 6.0 - PI / 4.0);
        let want = 8000.0 + 400.0 * PI + 4.0 * PI * (5.0 * area + moment);
        for pair in seams {
            let case = format!("gap {gap}, r {r}, seams {pair:?}");
            let b = post_feet(gap, pair, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(b.regions().filter(|v| v.is_solid()).count(), 1, "{case}");
            assert_eq!(b.faces().count(), 12, "{case}");
            assert!(loops_apart(&b), "{case}");
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{case}: {report:?}");
            with_cx(|cx| scx_check::contract(&b, cx, Contacts::Manifold)).unwrap();
            let got = vol(&b);
            assert!((got - want).abs() < 1e-6, "{case}: {got} vs {want}");
        }
    }
}

/// Past the touch the two rounds meet in the line where they cross, sharp, as two feet do at every size up to
/// it (row `PF10873`). Such a pair was refused before, with the radius that fits, which this test then asked
/// for. The material added is both rings together, each counted where it is the higher one, on its own post's
/// side.
#[test]
fn overlapping_post_feet_meet_in_a_sharp_line() {
    let ring = |gap: f64, r: f64| {
        let n = 40_000_u32;
        let mut sum = 0.0;
        for i in 0..n {
            // rho = 5 + r sin^2 u takes the root at the contact smooth
            let u = 0.5 * PI * (f64::from(i) + 0.5) / f64::from(n);
            let (s, c) = (fmath::sin(u), fmath::cos(u));
            let rho = 5.0 + r * s * s;
            let in_from_rail = r - r * s * s;
            let height = r - (r * r - in_from_rail * in_from_rail).max(0.0).sqrt();
            let past = fmath::acos(((5.0 + 0.5 * gap) / rho).min(1.0));
            sum += 2.0 * (PI - past) * rho * height * r * 2.0 * s * c * 0.5 * PI / f64::from(n);
        }
        sum
    };
    for (gap, r) in [(1.9998, 1.0), (1.9, 1.0), (3.0, 2.0)] {
        let want = 8000.0 + 400.0 * PI + 2.0 * ring(gap, r);
        for seams in [[0.0, 180.0], [37.0, 37.0]] {
            let case = format!("gap {gap}, r {r}, seams {seams:?}");
            let b = post_feet(gap, seams, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(b.regions().filter(|v| v.is_solid()).count(), 1, "{case}");
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{case}: {report:?}");
            let got = vol(&b);
            assert!((got - want).abs() < 1e-6, "{case}: {got} vs {want}");
        }
    }
}

/// Rounds higher than their posts (8) are refused, and a radius that fits is named.
#[test]
fn overlapping_post_feet_higher_than_the_posts_name_a_radius_that_fits() {
    let (gap, seams) = (1.9998, [0.0, 180.0]);
    let Err(scx_blend::InsertError::TooLarge { fits, .. }) = post_feet(gap, seams, 8.5) else {
        panic!("rounds higher than the posts should report a size that fits");
    };
    assert!(fits > 0.9 * gap && fits < 8.0, "fits {fits}");
    post_feet(gap, seams, fits).unwrap();
}

/// A foot of a row of blends: where its axis stands, its seam in degrees, whether it is a post
/// (or a bore through the plate), its radius, its size and whether that is a chamfer's.
#[derive(Clone, Copy, Debug)]
struct RowFoot {
    x: f64,
    seam: f64,
    post: bool,
    wall: f64,
    r: f64,
    flat: bool,
}

/// A 60 x 40 x 10 plate with `feet`, blended in `turns`, each one call, and its volume by
/// Pappus: a square less a quarter disc for a round, half a square for a chamfer.
fn row_of_feet(feet: &[RowFoot], turns: &[&[usize]]) -> (Brep, f64) {
    let mut body = boxed([-30.0, -20.0, -10.0], [60.0, 40.0, 10.0]);
    let mut want = 24000.0;
    for f in feet {
        let (s, c) = match f.seam {
            180.0 => (0.0, -1.0),
            a => fmath::sin_cos(a.to_radians()),
        };
        let z = if f.post { 0.0 } else { -12.0 };
        let frame = Frame::new(
            Point3::new(f.x, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        )
        .unwrap();
        let h = if f.post { 8.0 } else { 14.0 };
        let bar = with_cx(|cx| cylinder(&frame, mm(f.wall), mm(h), cx))
            .unwrap()
            .body;
        let op = if f.post {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        body = with_cx(|cx| boolean(&body, &bar, op, cx)).unwrap().body;
        let (area, moment) = if f.flat {
            (f.r * f.r / 2.0, f.r * f.r * f.r / 6.0)
        } else {
            let k = PI / 4.0;
            (f.r * f.r * (1.0 - k), f.r * f.r * f.r * (5.0 / 6.0 - k))
        };
        let ring = 2.0 * PI * (f.wall * area + moment);
        let disc = PI * f.wall * f.wall;
        want += if f.post {
            8.0 * disc + ring
        } else {
            -10.0 * disc - ring
        };
    }
    for turn in turns {
        let asks: Vec<BlendAsk> = turn
            .iter()
            .map(|&i| {
                let f = feet[i];
                let edges = edges_where(&body, |p| {
                    p.z.abs() < 1e-9 && (fmath::hypot(p.x - f.x, p.y) - f.wall).abs() < 1e-9
                });
                assert!(!edges.is_empty());
                let (size, section) = if f.flat {
                    let set = scx_blend::Chamfer::Equal(mm(f.r));
                    (Size::Chamfer(set), Section::Chord)
                } else {
                    (Size::Radius(mm(f.r)), Section::Circle)
                };
                BlendAsk {
                    edges,
                    size,
                    section,
                }
            })
            .collect();
        body = with_cx(|cx| scx_blend::blend(&body, &asks, cx))
            .unwrap_or_else(|e| panic!("{feet:?} {turns:?}: {e:?}"))
            .done
            .body;
    }
    (body, want)
}

/// `b` is one sound solid of volume `want`, with no vertex on two loops of a face and no two
/// vertices at one place.
fn one_contact(case: &str, b: &Brep, want: f64) {
    assert!(loops_apart(b), "{case}");
    let at: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
    for (i, p) in at.iter().enumerate() {
        assert!(
            at.iter().skip(i + 1).all(|q| (*p - *q).length() > 1e-4),
            "{case}: two vertices at {p:?}"
        );
    }
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{case}: {report:?}");
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Manifold)).unwrap();
    let got = vol(b);
    assert!((got - want).abs() < 1e-6, "{case}: {got} vs {want}");
}

/// Both seams at the contact, for unlike feet and in every order: a round against a round of
/// another size, a chamfer, a bore's rim. Made one after the other, the second foot's rail starts
/// on the vertex the first one left, and used to keep one of its own there (#641).
#[test]
fn unlike_feet_touch_at_both_seams_in_every_order() {
    let foot = |x, seam, post, wall, r, flat| RowFoot {
        x,
        seam,
        post,
        wall,
        r,
        flat,
    };
    let first = foot(-6.0, 0.0, true, 5.0, 1.0, false);
    for second in [
        foot(6.0, 180.0, true, 5.0, 1.0, false),
        foot(5.0, 180.0, true, 3.0, 2.0, false),
        foot(6.0, 180.0, true, 5.0, 1.0, true),
        foot(6.0, 180.0, false, 5.0, 1.0, false),
    ] {
        let turns: [&[&[usize]]; 3] = [&[&[0, 1]], &[&[0], &[1]], &[&[1], &[0]]];
        for turns in turns {
            let (b, want) = row_of_feet(&[first, second], turns);
            one_contact(&format!("{second:?} {turns:?}"), &b, want);
        }
    }
}

/// A foot's rail that starts on the vertex of a wall nobody rounds: the plate's face takes that
/// vertex once.
#[test]
fn a_foot_reaches_the_seam_of_a_bare_post_or_bore() {
    for post in [true, false] {
        let bare = RowFoot {
            x: 6.0,
            seam: 180.0,
            post,
            wall: 5.0,
            r: 0.0,
            flat: false,
        };
        let foot = RowFoot {
            x: -6.0,
            seam: 0.0,
            post: true,
            r: 2.0,
            ..bare
        };
        let (b, want) = row_of_feet(&[foot, bare], &[&[0]]);
        one_contact(&format!("bare post {post}"), &b, want);
    }
}

/// Three feet in a row: the middle one's seam at one contact, inside its rail at the other.
#[test]
fn three_feet_in_a_row_touch_at_two_points() {
    for seams in [[0.0, 180.0, 180.0], [0.0, 0.0, 180.0], [0.0, 180.0, 90.0]] {
        let feet = [0, 1, 2].map(|i| RowFoot {
            x: [-12.0, 0.0, 12.0][i],
            seam: seams[i],
            post: true,
            wall: 5.0,
            r: 1.0,
            flat: false,
        });
        let turns: [&[&[usize]]; 2] = [&[&[0, 1, 2]], &[&[0, 2], &[1]]];
        for turns in turns {
            let (b, want) = row_of_feet(&feet, turns);
            one_contact(&format!("seams {seams:?} {turns:?}"), &b, want);
        }
    }
}

/// The body with a post of radius 5 at `x`, its seam on the side `way` along x, its foot rounded
/// by 1.
fn with_rounded_post(body: &Brep, x: f64, way: f64) -> Brep {
    let towards = Vec3::new(way, 0.0, 0.0);
    let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), towards).unwrap();
    let post = with_cx(|cx| cylinder(&frame, mm(5.0), mm(8.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(body, &post, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let edges = edges_where(&body, |p| {
        p.z.abs() < 1e-9 && (fmath::hypot(p.x - x, p.y) - 5.0).abs() < 1e-7
    });
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(&body, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// The second foot's rail starts off the vertex the first one left, within the coincidence: it
/// takes the vertex, whose record then covers how far the rail was moved. The coincidence is the
/// larger of the zone and the vertex's own record, and the rounding of copies at that size past
/// it. So a record is raised only where the rail starts within that rounding, 3.7e-9 at 1e6 mm out.
/// Where it starts on the vertex, or within what is recorded, nothing is added.
#[test]
fn a_rail_moved_onto_an_old_vertex_is_covered_by_its_record() {
    let far_out = 1_048_576.0;
    for (x, off, own, raised) in [
        (0.0, 0.0, None, false),
        (0.0, 2e-5, Some(3e-5), false),
        (far_out, 1.0e-5 + 2e-9, None, true),
        (far_out, 3.0e-5 + 2e-9, Some(3e-5), true),
    ] {
        let case = format!("x {x}, off {off}, own {own:?}");
        let plate = boxed([x - 30.0, -20.0, -10.0], [60.0, 40.0, 10.0]);
        let first = with_rounded_post(&plate, x - 6.0, 1.0);
        let near =
            |v: &scx_brep::Vertex<'_>| (v.point() - Point3::new(x, 0.0, 0.0)).length() < 1e-4;
        let old = first.vertices().find(near).unwrap().id();
        let mut d = first.edit();
        if let Some(own) = own {
            d.vertex_mut(old).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(own)).unwrap(),
                basis: Basis::Sampled {
                    owed: Owed::RailMeetings,
                },
            }));
        }
        let first = d.finish(&Document::default()).unwrap().0;
        let b = with_rounded_post(&first, x + 6.0 + off, -1.0);
        let at: Vec<_> = b.vertices().filter(near).collect();
        assert_eq!(at.len(), 1, "{case}: {at:?}");
        let v = at[0];
        assert!(loops_apart(&b), "{case}");
        // the farthest end of an edge there
        let mut far = 0.0_f64;
        for e in v.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            for (end, t) in e.ends().into_iter().zip([interval.min(), interval.max()]) {
                if end == v.id() {
                    far = far.max((curve.point(t) - v.point()).length());
                }
            }
        }
        assert!((far - off).abs() < 1e-9, "{case}: {far}");
        let had = own.unwrap_or(0.0);
        let has = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
        if raised {
            assert!(far > had.max(1e-5), "{case}: {far}");
            assert!(has >= far && has < far + 1e-8, "{case}: {has} for {far}");
        } else {
            assert_eq!(has, had, "{case}");
        }
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{case}: {report:?}");
    }
}
