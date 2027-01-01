// Written for solidcorex. Apache-2.0.
//! Row `PF11009`: a boss on a plate, its foot rounded so wide that the ring on the plate's top just
//! touches the plate's sides. The plate reaches 12 either side of the boss's axis, the boss has
//! radius 10, and a foot of 2 reaches 12. The top is then two faces that meet at the touches and
//! nowhere else, and whatever else stands on it goes with the part it is in; a boss that touches one
//! side leaves the top whole, its outline passing the touch twice.
//!
//! The volume is closed form: the prisms, and the ring by Pappus (the square of the radius less
//! its quarter disc, about the axis), whole up to the touch and at it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::InsertError;
use scx_boolean::{Cut, Imprint, imprint, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::sc::{block, cut, cylinder, mm, p3, round, sound, union, vol, with_cx};

const BOSS: f64 = 10.0;
const SIDE: f64 = 12.0;

/// A boss 20 high on the plate's top at `(x, y)`, its seam at `seam` radians.
fn boss([x, y]: [f64; 2], seam: f64) -> Brep {
    let toward = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let at = Frame::new(Point3::new(x, y, 0.0), Vec3::new(0.0, 0.0, 1.0), toward).unwrap();
    made::cylinder(&at, mm(BOSS), mm(20.0), &Document::default())
        .unwrap()
        .body
}

/// The plate 60 long and 10 thick, its top at `z = 0`, from `y = -12` to `far`.
fn plate(far: f64) -> Brep {
    block([-30.0, -SIDE, -10.0], [60.0, SIDE + far, 10.0])
}

/// The volume `r` adds at the foot.
fn ring(r: f64) -> f64 {
    // the square's middle is `r / 2` out from the wall, the quarter disc's `4 r / (3 pi)` in from
    // the ball's centre
    let square = r * r * (BOSS + r / 2.0);
    let disc = FRAC_PI_4 * r * r * (BOSS + r - 4.0 * r / (3.0 * PI));
    2.0 * PI * (square - disc)
}

/// The edges of the boss's foot at `(x, y)`.
fn foot(b: &Brep, [x, y]: [f64; 2]) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.25, 0.5, 0.75].iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length());
                p.z.abs() < 1e-6 && (fmath::hypot(p.x - x, p.y - y) - BOSS).abs() < 1e-3
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The faces on the plate's top.
fn on_top(b: &Brep) -> impl Iterator<Item = Face<'_>> {
    b.faces().filter(|f| {
        f.uses().all(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => [0.25, 0.75].iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length());
                p.z.abs() < 1e-6
            }),
            EdgeShape::Collapsed => true,
        })
    })
}

fn tops(b: &Brep) -> usize {
    on_top(b).count()
}

/// The vertices beside `p`, as far as the ring and the side are one there.
fn at(b: &Brep, p: [f64; 3]) -> Vec<VertexId> {
    b.vertices()
        .filter(|v| v.point().distance(p3(p)) <= 0.015)
        .map(scx_brep::Vertex::id)
        .collect()
}

/// Where `b` owes that a rail and an edge meet, with the gap it states there.
fn meetings_owed(b: &Brep) -> Vec<(Point3, f64)> {
    b.vertices()
        .filter_map(|v| {
            let r = v.accuracy()?;
            let owed = (r.basis.debts().sampled()).any(|o| o == Owed::RailMeetings);
            owed.then(|| (v.point(), r.acc.length().mm()))
        })
        .collect()
}

/// Where a line on the top ends `x` beside the touches at the two sides, the ring (radius 12) is
/// `12 - sqrt(144 - x^2)` from the side there, 4.2e-6 at 0.01: one with it, as is all between that
/// and the touch. The body owes nothing where that is proved. Where `owed`, one meeting there is read
/// on samples: the body says so at both, with that gap, and nowhere else.
fn owes_its_touches(case: &str, out: &Brep, x: f64, owed: bool) {
    let all = meetings_owed(out);
    assert_eq!(all.len(), if owed { 2 } else { 0 }, "{case}: {all:?}");
    let sag = SIDE - (SIDE * SIDE - x * x).sqrt();
    for side in [-SIDE, SIDE] {
        let there = |(at, gap): &(Point3, f64)| {
            at.distance(p3([x, side, 0.0])) < 1e-9 && (gap - sag).abs() < 1e-9
        };
        assert_eq!(all.iter().any(there), owed, "{case} at {side}: {all:?}");
    }
}

/// `b` with its edges `picks` rounded `r`.
fn blended(b: &Brep, picks: &[EdgeId], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = scx_blend::BlendAsk {
        edges: picks.to_vec(),
        size: scx_blend::Size::Radius(mm(r)),
        section: Section::Circle,
    };
    asked(b, &[ask], proofs)
}

/// `b` with `asks` made.
fn asked(b: &Brep, asks: &[scx_blend::BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend(b, asks, &mut cx).map(|made| made.done.body)
}

/// `b` with the foot at `c` rounded `r` in both modes: clean, one solid, `before` and the ring,
/// within `off`. Gives the body of the last.
fn rounded(case: &str, b: &Brep, c: [f64; 2], r: f64, before: f64, off: f64) -> Brep {
    let picks = foot(b, c);
    let bodies = [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let made = blended(b, &picks, r, proofs).unwrap();
        sound(&format!("{case} {proofs:?}"), &made);
        let gap = vol(&made) - (before + ring(r));
        assert!(gap.abs() < off, "{case} {proofs:?}: volume off by {gap:e}");
        made
    });
    let [_, last] = bodies;
    last
}

const PLATE: f64 = 60.0 * 24.0 * 10.0;
const POST: f64 = PI * BOSS * BOSS * 20.0;

/// The reported case: a second boss on the top. Each part of the top keeps what stands on it: the
/// boss on the one side, a hole on the other.
#[test]
fn a_ring_that_touches_both_sides_parts_the_top_with_what_stands_on_it() {
    let bare = union(&plate(SIDE), &boss([0.0, 0.0], 0.6));
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let drill = cylinder([-20.0, 0.0, -20.0], [0.0, 0.0, 1.0], 2.0, 30.0);
    let (post, hole) = (PI * 9.0 * 5.0, PI * 4.0 * 10.0);
    let both = cut(&union(&bare, &small), &drill);
    for (case, b, before, holes) in [
        ("alone", &bare, 0.0, [0, 0]),
        ("beside a boss", &union(&bare, &small), post, [0, 1]),
        ("beside a hole", &cut(&bare, &drill), -hole, [0, 1]),
        ("between a boss and a hole", &both, post - hole, [1, 1]),
    ] {
        let out = rounded(case, b, [0.0, 0.0], 2.0, PLATE + POST + before, 1e-8);
        assert_eq!(tops(&out), 2, "{case}");
        let mut inner: Vec<usize> = on_top(&out).map(|f| f.loops().count() - 1).collect();
        inner.sort_unstable();
        assert_eq!(inner, holes, "{case}");
        for y in [-SIDE, SIDE] {
            assert_eq!(at(&out, [0.0, y, 0.0]).len(), 1, "{case}: the touch at {y}");
        }
    }
}

/// The boss's seam anywhere on it, at the touch and beside it too: the ring's own vertex is the
/// touch's there, and there is no second one while the ring and the side are one between them.
#[test]
fn the_bosss_seam_may_fall_on_the_touch() {
    for (seam, both) in [
        (FRAC_PI_2, true),
        (-FRAC_PI_2, true),
        (-FRAC_PI_2, false),
        (FRAC_PI_2 + 4e-7, true),
        (-FRAC_PI_2 - 1e-5, true),
        (-FRAC_PI_2 + 3e-3, true),
    ] {
        let far = if both { SIDE } else { 20.0 };
        let b = union(&plate(far), &boss([0.0, 0.0], seam));
        let case = format!("seam {seam}, both {both}");
        let before = 600.0 * (SIDE + far) + POST;
        let out = rounded(&case, &b, [0.0, 0.0], 2.0, before, 1e-8);
        assert_eq!(tops(&out), if both { 2 } else { 1 }, "{case}");
        assert_eq!(at(&out, [0.0, -SIDE, 0.0]).len(), 1, "{case}");
    }
}

/// A line drawn on the top from side to side, at the touch and a hair beside it: the plate's sides
/// have a vertex where it ends, and the touch takes that one.
#[test]
fn a_line_drawn_on_the_top_may_end_at_the_touch() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.6)), &small);
    for x in [0.0, 1e-5, 2e-5, 1e-3, -1e-3, 0.01, 0.05] {
        let top = on_top(&b).find(|f| f.loops().count() == 3).unwrap().id();
        let foot = (BOSS * BOSS - x * x).sqrt();
        let cuts = [-SIDE, foot].map(|y| {
            let line = Line::new(Point3::new(x, y, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
            Cut::over(Curve::Line(line), Extent1d::new(0.0, SIDE - foot).unwrap())
        });
        let drawn = with_cx(|cx| imprint_curves(&b, top, &cuts, cx))
            .unwrap()
            .done
            .body;
        let case = format!("a line at {x}");
        let out = rounded(
            &case,
            &drawn,
            [0.0, 0.0],
            2.0,
            PLATE + POST + PI * 45.0,
            1e-8,
        );
        assert!(tops(&out) >= 2, "{case}");
        owes_its_touches(&case, &out, x, false);
    }
}

/// `b` with a bare vertex at each of `points`, on the edge of the top that passes there.
fn pricked(b: &Brep, points: &[[f64; 3]]) -> Brep {
    points.iter().fold(b.clone(), |b, &p| {
        let (e, t) = b
            .edges()
            .find_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let steps = |t: f64| curve.point(t).distance(p3(p));
                let t = match curve {
                    Curve::Line(l) => {
                        let v = l.direction();
                        (p3(p) - l.origin()).dot(v) / v.dot(v)
                    }
                    Curve::Circle(_) => (0..3)
                        .map(|k| fmath::atan2(p[1], p[0]) - 0.6 + f64::from(k - 1) * 2.0 * PI)
                        .find(|t| interval.contains_value(*t, 0.0) && steps(*t) < 1e-9)?,
                    _ => return None,
                };
                (interval.contains_value(t, 0.0) && steps(t) < 1e-9).then_some((e.id(), t))
            })
            .unwrap();
        with_cx(|cx| scx_local::split_edge(&b, e, t, cx))
            .unwrap()
            .done
            .body
    })
}

/// No line at all, but a bare vertex in the plate's sides, in the boss's foot, or in both beside
/// each other, at and near the touch on either side of it.
#[test]
fn a_bare_vertex_beside_the_touch_changes_nothing() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.6)), &small);
    let mut wrong = Vec::new();
    for d in [0.0, 1e-5, 2e-5, 3e-5, 1e-4, 1e-3, 0.01, 0.05, 1.0] {
        for x in [d, -d] {
            let y = (BOSS * BOSS - x * x).sqrt();
            let sides = [[x, -SIDE, 0.0], [x, SIDE, 0.0]];
            let feet = [[x, -y, 0.0], [x, y, 0.0]];
            let all = [sides, feet].concat();
            for (r, on, points) in [
                (2.0, "sides", &sides[..]),
                (2.0, "foot", &feet[..]),
                (2.0, "both", &all[..]),
                (1.999_992, "foot", &feet[..]),
                (1.999_992, "both", &all[..]),
                (2.000_008, "both", &all[..]),
                (2.000_008, "foot", &feet[..]),
            ] {
                let case = format!("{r}, {on} at {x}");
                let off = if r == 2.0 { 1e-8 } else { 1e-6 };
                let got = std::panic::catch_unwind(|| {
                    let given = pricked(&b, points);
                    let before = PLATE + POST + PI * 45.0;
                    let out = rounded(&case, &given, [0.0, 0.0], r, before, off);
                    assert_eq!(tops(&out), 2, "{case}");
                });
                if got.is_err() {
                    wrong.push(case);
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The same line drawn all round the part, over the boss's wall and foot too, 0.01 beside the
/// touch: the ring and the side are one from the line's end to the ring's own vertex, 0.002 on.
#[test]
fn a_line_drawn_round_the_part_may_end_beside_the_touch() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.0)), &small);
    for x in [0.0, 1e-3, 0.01, -0.01] {
        let tool = block([x, -50.0, -15.0], [100.0, 100.0, 60.0]);
        let drawn = with_cx(|cx| imprint(&b, &tool, Imprint::Edges, cx))
            .unwrap()
            .body;
        let case = format!("a line round the part at {x}");
        let out = rounded(
            &case,
            &drawn,
            [0.0, 0.0],
            2.0,
            PLATE + POST + PI * 45.0,
            1e-8,
        );
        assert_eq!(tops(&out), 2, "{case}");
        owes_its_touches(&case, &out, x, x.abs() == 0.01);
    }
}

/// A size within the resolution of the touch is the touch: from 12 less it to 12 and it.
#[test]
fn a_ring_within_the_resolution_of_the_side_touches_it() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.6)), &small);
    let before = PLATE + POST + PI * 45.0;
    for (r, parts) in [(1.99, 1), (1.999_98, 1), (1.999_992, 2), (2.000_008, 2)] {
        let out = rounded(&format!("{r}"), &b, [0.0, 0.0], r, before, 1e-6);
        assert_eq!(tops(&out), parts, "{r}");
    }
}

/// The plate's uprights rounded and the boss set in the corner, its ring touching the arc from
/// inside; the plate turned and moved away.
#[test]
fn a_ring_touches_a_rounded_corner_and_a_turned_plate() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let wide = block([-30.0, -30.0, -10.0], [60.0, 60.0, 10.0]);
    // a corner of 20 about (10, 10), the ring of 12 touching it along the diagonal
    let upright = crate::sc::edge_at(&wide, [30.0, 30.0, -5.0]);
    let corner = round(&wide, &[upright], 20.0).unwrap();
    let c = 10.0 + 8.0 * core::f64::consts::FRAC_1_SQRT_2;
    let b = union(&corner, &boss([c, c], 0.2));
    let before = 36000.0 - (4.0 - PI) * 100.0 * 10.0 + POST;
    let out = rounded("corner", &b, [c, c], 2.0, before, 1e-7);
    assert_eq!(tops(&out), 1);

    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.6)), &small);
    let picks = foot(&b, [0.0, 0.0]);
    let away = Affine::rotation(Point3::new(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let turned = crate::between_lids::moved(&b, &away);
    let out = round(&turned, &picks, 2.0).unwrap();
    sound("turned", &out);
    let gap = vol(&out) - (PLATE + POST + PI * 45.0 + ring(2.0));
    assert!(gap.abs() < 1e-7, "turned: {gap:e}");
    assert_eq!(out.faces().len(), b.faces().len() + 2);
}

/// Too little work allowed is the answer, whatever the walk it ends in: never that the top cannot be
/// parted.
#[test]
fn a_short_grant_is_never_a_refusal_of_the_touch() {
    let small = cylinder([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let b = union(&union(&plate(SIDE), &boss([0.0, 0.0], 0.6)), &small);
    let one = foot(&b, [0.0, 0.0]);
    let (two, picks) = two_bosses(0.0, [[0.0, 1.0]; 2], false);
    for (b, edges) in [(b, one), (two, picks.concat())] {
        let ask = scx_blend::BlendAsk {
            edges,
            size: scx_blend::Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let (mut short, mut built) = (0, 0);
        for k in 0..16 {
            let doc = Document::default();
            let settings = Settings::new().with_budget(1 << (2 * k));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match scx_blend::blend(&b, core::slice::from_ref(&ask), &mut cx) {
                Ok(_) => built += 1,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "grant {k}: {e:?}");
                    short += 1;
                }
            }
        }
        assert!(short > 2 && built > 2, "{short} short, {built} built");
    }
}

/// Two bosses on adjoining faces of a block, one on the top at `x = 0` and one on the side at `x = d`,
/// each foot's ring touching the edge between the two faces, the seam of each on the side of its axis
/// that `seams` gives: so much toward the touch, and so much across. `split`: the block's faces are cut
/// at `x = 0` all round, so the edge has a vertex there.
fn two_bosses(d: f64, seams: [[f64; 2]; 2], split: bool) -> (Brep, [Vec<EdgeId>; 2]) {
    let (up, out) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, -1.0, 0.0));
    let (a, c) = (Point3::new(0.0, 0.0, 0.0), Point3::new(d, -SIDE, -SIDE));
    let post = |o: Point3, z: Vec3, touch: Vec3, [to, across]: [f64; 2]| {
        let f = Frame::new(o, z, touch * to + z.cross(touch) * across).unwrap();
        made::cylinder(&f, mm(BOSS), mm(20.0), &Document::default())
            .unwrap()
            .body
    };
    let bare = block([-30.0, -SIDE, -40.0], [60.0, 42.0, 40.0]);
    let mut b = union(
        &union(&bare, &post(a, up, out, seams[0])),
        &post(c, out, up, seams[1]),
    );
    if split {
        let tool = block([0.0, -80.0, -90.0], [100.0, 200.0, 200.0]);
        b = with_cx(|cx| imprint(&b, &tool, Imprint::Edges, cx))
            .unwrap()
            .body;
    }
    let on = |o: Point3, z: Vec3| {
        b.edges().filter(move |e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.25, 0.5, 0.75].iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length()) - o;
                p.dot(z).abs() < 1e-6 && (p.length() - BOSS).abs() < 1e-3
            }),
            EdgeShape::Collapsed => false,
        })
    };
    let ids = |o, z| on(o, z).map(scx_brep::Edge::id).collect();
    let picks = [ids(a, up), ids(c, out)];
    (b, picks)
}

/// Row `PF11409`: both feet rounded in one request, the two rings touching one edge from its two faces
/// at one place or `d` apart.
#[test]
fn two_rings_may_touch_one_edge_from_its_two_faces() {
    let mut wrong = Vec::new();
    for d in [
        0.0, 9e-6, 1.5e-5, 3e-5, 3e-4, 1e-3, 0.01, 0.02, -1.5e-5, -1e-3, -0.01,
    ] {
        for (seams, split) in [(true, false), (true, true), (false, false), (false, true)] {
            let (b, picks) = two_bosses(d, [[if seams { 1.0 } else { -1.0 }, 0.0]; 2], split);
            let picks = picks.concat();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{d:e} apart, seams {seams}, split {split}, {proofs:?}");
                let got = std::panic::catch_unwind(|| {
                    let made = blended(&b, &picks, 2.0, proofs)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    if (d, seams, split) == (3e-4, false, false) {
                        // the check does not decide how the two rounds, both tangent to the edge here,
                        // meet, and names no fault
                        let full = |cx: &mut Cx<'_>| scx_check::check(&made, cx, Scope::Full);
                        let told = with_cx(full).unwrap();
                        assert!(told.list.is_empty(), "{case}: {told:?}");
                    } else {
                        sound(&case, &made);
                    }
                    let off = vol(&made) - (60.0 * 42.0 * 40.0 + 2.0 * (POST + ring(2.0)));
                    assert!(off.abs() < 1e-8, "{case}: volume off by {off:e}");
                });
                if got.is_err() {
                    wrong.push(case);
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF11409`: the same two rings with the seam of either foot anywhere, rounds and chamfers, in one
/// request and in one each. The edge gets one vertex from both where the two touches are one point.
#[test]
fn two_rings_touch_one_edge_wherever_their_seams_lie() {
    let (to, off) = ([1.0, 0.0], [-1.0, 0.0]);
    let (over, under) = ([0.0, 1.0], [0.0, -1.0]);
    let (near, far) = ([0.96, 0.28], [-0.96, 0.28]);
    let blocks = 60.0 * 42.0 * 40.0 + 2.0 * POST;
    // the triangle's middle is a third of its side out from the wall
    let cone = 2.0 * PI * (BOSS + 2.0 / 3.0) * 2.0;
    let mut wrong = Vec::new();
    for d in [0.0, 9e-6, 1e-5, 1.5e-5, 1e-3, -9e-6] {
        for seams in [
            [over, over],
            [over, under],
            [near, near],
            [far, near],
            [to, off],
            [off, to],
            [off, over],
            [over, off],
        ] {
            let (b, picks) = two_bosses(d, seams, false);
            let ask = |edges: &[EdgeId], round: bool| scx_blend::BlendAsk {
                edges: edges.to_vec(),
                size: if round {
                    scx_blend::Size::Radius(mm(2.0))
                } else {
                    scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.0)))
                },
                section: if round {
                    Section::Circle
                } else {
                    Section::Chord
                },
            };
            let each = |rounds: [bool; 2]| -> Vec<scx_blend::BlendAsk> {
                picks.iter().zip(rounds).map(|(e, r)| ask(e, r)).collect()
            };
            for (what, asks, want) in [
                ("rounds", vec![ask(&picks.concat(), true)], 2.0 * ring(2.0)),
                ("rounds, one each", each([true, true]), 2.0 * ring(2.0)),
                ("chamfers, one each", each([false, false]), 2.0 * cone),
                ("one of each", each([false, true]), cone + ring(2.0)),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{d:e} apart, seams {seams:?}, {what}, {proofs:?}");
                    let got = std::panic::catch_unwind(|| {
                        let made =
                            asked(&b, &asks, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        sound(&case, &made);
                        // under `Sample` a circle read from stations, two of them close beside the
                        // touch, has its radius to 2e-11
                        let gap = vol(&made) - (blocks + want);
                        assert!(gap.abs() < 1e-7, "{case}: volume off by {gap:e}");
                    });
                    if got.is_err() {
                        wrong.push(case);
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF12884`: two rings that touch the edge from its two faces `d` apart, about the resolution. The edge
/// has two vertices there, and an edge between them, where that is an edge: exactly the resolution long it
/// is one (Brett's D190), only a shorter one goes. The same with the picks in either order, either
/// ring the further along, and in both modes.
/// Not with both seams at the touches: each ring has its own vertex there then, and the two are still
/// made one at 1.001e-5.
#[test]
fn an_edge_exactly_the_resolution_long_between_two_touches_stays() {
    let mut wrong = Vec::new();
    for (d, two) in [
        (0.999e-5, false),
        (1e-5, true),
        (1.000_000_1e-5, true),
        (1.001e-5, true),
    ] {
        for d in [d, -d] {
            for seams in [
                [[0.0, 1.0]; 2],
                [[-1.0, 0.0]; 2],
                [[1.0, 0.0], [-1.0, 0.0]],
                [[-0.96, 0.28], [0.0, -1.0]],
                [[0.96, 0.28], [-0.8, 0.6]],
            ] {
                let (b, picks) = two_bosses(d, seams, false);
                let orders = [picks.concat(), [&picks[1][..], &picks[0][..]].concat()];
                for (k, edges) in orders.iter().enumerate() {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let case = format!("{d:e} apart, seams {seams:?}, order {k}, {proofs:?}");
                        let got = std::panic::catch_unwind(|| {
                            let made = blended(&b, edges, 2.0, proofs)
                                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                            sound(&case, &made);
                            let want = 60.0 * 42.0 * 40.0 + 2.0 * (POST + ring(2.0));
                            let gap = vol(&made) - want;
                            assert!(gap.abs() < 1e-7, "{case}: volume off by {gap:e}");
                            let near = |v: &scx_brep::Vertex<'_>| {
                                v.point().distance(p3([0.0, -SIDE, 0.0])) < 1e-3
                            };
                            let there: Vec<_> = made.vertices().filter(near).collect();
                            let ids: Vec<_> = there.iter().map(|v| v.id()).collect();
                            let between = made
                                .edges()
                                .filter(|e| e.ends().iter().all(|v| ids.contains(v)))
                                .filter(|e| e.ends()[0] != e.ends()[1])
                                .count();
                            let counts = (there.len(), between);
                            assert_eq!(counts, if two { (2, 1) } else { (1, 0) }, "{case}");
                            if let [v, w] = there.as_slice() {
                                let long = v.point().distance(w.point());
                                assert!((long - d.abs()).abs() < 1e-12, "{case}: {long:e} long");
                            }
                        });
                        if got.is_err() {
                            wrong.push(case);
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A ring that touches one side alone leaves the top one face whose outline passes the touch twice; a
/// line drawn on the top is put back on it all the same.
#[test]
fn a_line_is_put_back_on_a_top_that_touches_itself() {
    let b = union(&plate(20.0), &boss([0.0, 0.0], 0.6));
    for x in [0.0, 0.01, 1.0] {
        let foot = (BOSS * BOSS - x * x).sqrt();
        let cuts = [[-SIDE, -foot], [foot, 20.0]].map(|[from, to]| {
            let line = Line::new(Point3::new(x, from, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
            Cut::over(Curve::Line(line), Extent1d::new(0.0, to - from).unwrap())
        });
        let top = on_top(&b).find(|f| f.loops().count() == 2).unwrap().id();
        let drawn = with_cx(|cx| imprint_curves(&b, top, &cuts, cx))
            .unwrap()
            .done
            .body;
        let case = format!("a line at {x}");
        let out = rounded(&case, &drawn, [0.0, 0.0], 2.0, 19_200.0 + POST, 1e-8);
        // at 1 the ring is 0.04 from the side, and the line cuts that strip too
        assert_eq!(tops(&out), if x == 1.0 { 3 } else { 2 }, "{case}");
    }
}
