// Written for solidcorex. Apache-2.0.
//! Several full rounds in one call between walls split into panels on one plane (#669): the body
//! is the one the walls give unsplit, and the one the rounds give one after another, whichever
//! comes first, also where two of the rounds share a split wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeSet;

use scx_blend::{BlendedFull, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::sc::b3::{
    block, cut, cylinder, extrude_on, frame, full_clean, p3, plane_xy, polygon, union, vol, with_cx,
};

/// What the round between walls 10 apart takes or adds over 40.
const ROUND: f64 = 40.0 * 25.0 * (2.0 - FRAC_PI_2);

/// Planes to split a wall by.
type Cuts = Vec<Surface>;

/// The flat face of `b` through `p`, square to `way`, whose corners stand round `p`.
fn face_at(b: &Brep, p: Point3, way: Vec3) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let Surface::Plane(plane) = f.surface() else {
                return false;
            };
            let square = plane.frame().z().as_vec().dot(way).abs() > 1.0 - 1e-12;
            let corners = f.uses().map(|u| u.edge().start().point());
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for c in corners {
                for (k, x) in [c.x, c.y, c.z].into_iter().enumerate() {
                    lo[k] = lo[k].min(x);
                    hi[k] = hi[k].max(x);
                }
            }
            let at = [p.x, p.y, p.z];
            square && (0..3).all(|k| lo[k] - 1e-9 <= at[k] && at[k] <= hi[k] + 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "one face at {p:?}");
    found[0]
}

fn ask(sides: [FaceId; 2], middle: FaceId) -> FullAsk {
    FullAsk {
        sides: sides.map(|f| vec![f]),
        middle: vec![middle],
    }
}

/// `n` ribs 10 wide, 10 apart, 40 long and `height` high on a plate, the ribs' rounds and then the
/// grooves', and the ribs' walls from one side to the other: each but the two outer ones serves a
/// rib and a groove.
fn comb(n: u32, height: f64) -> (Brep, Vec<FullAsk>, Vec<FaceId>) {
    let at = |k: u32| 20.0 * f64::from(k);
    let mut b = block([-20.0, 0.0, -10.0], [20.0, at(n) - 10.0, height]);
    for k in 1..n {
        let groove = block([-21.0, at(k) - 10.0, 0.0], [21.0, at(k), height + 1.0]);
        b = cut(&b, &groove);
    }
    let wall = |y: f64| face_at(&b, p3(0.1, y, 0.4 * height), Vec3::Y);
    let level = |y: f64, z: f64| face_at(&b, p3(0.1, y, z), Vec3::Z);
    let walls: Vec<FaceId> = (0..n)
        .flat_map(|k| [wall(at(k)), wall(at(k) + 10.0)])
        .collect();
    let rib = |k: u32| {
        let i = 2 * k as usize;
        ask([walls[i], walls[i + 1]], level(at(k) + 5.0, height))
    };
    let groove = |k: u32| {
        let i = 2 * k as usize;
        ask([walls[i - 1], walls[i]], level(at(k) - 5.0, 0.0))
    };
    let asks = (0..n).map(rib).chain((1..n).map(groove)).collect();
    (b, asks, walls)
}

/// A bar 40 long, 10 wide and `height` high, the rounds over its top and over one end, which share
/// both walls, and the walls.
fn hook(height: f64) -> (Brep, Vec<FullAsk>, Vec<FaceId>) {
    let b = block([-20.0, 0.0, 0.0], [20.0, 10.0, height]);
    let walls = [0.0, 10.0].map(|y| face_at(&b, p3(0.1, y, 1.0), Vec3::Y));
    let top = face_at(&b, p3(0.1, 5.0, height), Vec3::Z);
    let end = face_at(&b, p3(20.0, 5.0, 1.0), Vec3::X);
    (b, vec![ask(walls, top), ask(walls, end)], walls.to_vec())
}

/// What the bar of [`hook`] holds with both rounds: at `t` from its middle plane it is `15 + s`
/// from the origin to the round end and `height - 5 + s` high, `s` the root of `25 - t^2`, whose
/// integral over the width is `25 pi / 2` and that of its square `500 / 3`.
fn hooked(height: f64) -> f64 {
    10.0 * 35.0 * (height - 5.0) + (35.0 + height - 5.0) * 12.5 * PI + 500.0 / 3.0
}

/// The plane across the run at `x`.
fn across(x: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(x, 0.0, 0.0), Vec3::X, Vec3::Y)))
}

/// The plane along `z = height + slope * x`.
fn along(height: f64, slope: f64) -> Surface {
    let up = Vec3::new(-slope, 0.0, 1.0);
    Surface::Plane(Plane::new(frame(p3(0.0, 0.0, height), up, Vec3::Y)))
}

/// `ask` over what its faces became.
fn carried(ask: &FullAsk, changes: &Changes) -> FullAsk {
    let go = |group: &Vec<FaceId>| {
        let mut seen = BTreeSet::new();
        let kept = group.iter().flat_map(|f| changes.faces.kept(*f));
        kept.filter(|f| seen.insert(*f)).collect()
    };
    FullAsk {
        sides: ask.sides.each_ref().map(go),
        middle: go(&ask.middle),
    }
}

/// `b` with walls split, each by its own cuts, and the asks over all the panels.
fn split(b: &Brep, asks: &[FullAsk], cuts: &[(FaceId, Cuts)]) -> (Brep, Vec<FullAsk>) {
    let (mut out, mut asks) = (b.clone(), asks.to_vec());
    for (wall, cuts) in cuts {
        let tools: Vec<_> = cuts.iter().map(Tool::Surface).collect();
        let done = with_cx(|cx| split_faces(&out, &[*wall], &tools, cx)).unwrap();
        asks = asks.iter().map(|a| carried(a, &done.changes)).collect();
        out = done.body;
    }
    (out, asks)
}

fn run(b: &Brep, asks: &[FullAsk]) -> Result<BlendedFull, FullError> {
    with_cx(|cx| blend_full(b, asks, cx))
}

/// The rounds of `asks` one after another, in `order`.
fn in_turn(b: &Brep, asks: &[FullAsk], order: &[usize]) -> Result<Brep, FullError> {
    let (mut b, mut asks) = (b.clone(), asks.to_vec());
    for &i in order {
        let made = run(&b, &asks[i..=i])?;
        asks = asks
            .iter()
            .map(|a| carried(a, &made.done.changes))
            .collect();
        b = made.done.body;
    }
    Ok(b)
}

/// The same asks from the last to the first, each with its walls and its panels the other way.
fn reversed(asks: &[FullAsk]) -> Vec<FullAsk> {
    let mut asks: Vec<FullAsk> = asks.iter().rev().cloned().collect();
    for ask in &mut asks {
        ask.sides.swap(0, 1);
        ask.sides.iter_mut().for_each(|side| side.reverse());
    }
    asks
}

/// The lowest and highest place of the body's points in x, y and z.
fn reach(b: &Brep) -> [[f64; 3]; 2] {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in b.vertices() {
        let p = v.point();
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(x);
            hi[k] = hi[k].max(x);
        }
    }
    [lo, hi]
}

/// `a` and `b` fill one volume, as large as `want`: neither holds anything the other does not.
fn one_solid(a: &Brep, b: &Brep, want: f64, what: &str) {
    for (b, of) in [(a, "the call"), (b, "the other")] {
        let got = vol(b);
        assert!((got - want).abs() < 1e-6, "{what}: {of} {got} for {want}");
    }
    let [ra, rb] = [reach(a), reach(b)];
    for (x, y) in ra.iter().flatten().zip(rb.iter().flatten()) {
        assert!((x - y).abs() < 1e-6, "{what}: {ra:?} and {rb:?}");
    }
    // each vertex of one lies on the skin of the other
    for (p, q) in [(a, b), (b, a)] {
        for v in p.vertices() {
            let gap = skin(q, v.point());
            assert!(gap < 1e-5, "{what}: {:?} is {gap} off", v.point());
        }
    }
}

/// How far `p` is from the nearest surface of `b` that has a face reaching it.
fn skin(b: &Brep, p: Point3) -> f64 {
    let gap = |f: scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(plane) => (p - plane.frame().origin())
            .dot(plane.frame().z().as_vec())
            .abs(),
        Surface::Cylinder(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            let out = p - o - z * (p - o).dot(z);
            (out.length() - c.radius().mm()).abs()
        }
        _ => f64::INFINITY,
    };
    b.faces().map(gap).fold(f64::INFINITY, f64::min)
}

/// Built clean by one call, whichever ask, wall and panel is named first, as large as `want`, with
/// none of the middles left; and the body the unsplit walls of `plain` give.
fn built(
    (b, asks): (&Brep, &[FullAsk]),
    plain: (&Brep, &[FullAsk]),
    want: f64,
    what: &str,
) -> BlendedFull {
    let whole = run(plain.0, plain.1).unwrap_or_else(|e| panic!("{what}, unsplit: {e:?}"));
    let mut first = None;
    for asks in [reversed(asks), asks.to_vec()] {
        let out = run(b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(&out.done.body, what);
        one_solid(&out.done.body, &whole.done.body, want, what);
        for ask in &asks {
            let middle = out.done.body.face(ask.middle[0]);
            assert!(middle.is_none(), "{what}: a middle stays");
        }
        assert_eq!(out.radii.len(), asks.len(), "{what}");
        first = Some(out);
    }
    first.unwrap()
}

/// The ways a wall `height` high from `z = 0` is split here: level, upright, slanted, crossed, and on
/// the lines of contact 5 from its ends.
fn ways(height: f64) -> Vec<(&'static str, Cuts)> {
    let middle = 0.5 * height;
    vec![
        ("level near the top", vec![along(height - 2.0, 0.0)]),
        ("level near the foot", vec![along(2.0, 0.0)]),
        (
            "level at the contacts",
            vec![along(height - 5.0, 0.0), along(5.0, 0.0)],
        ),
        ("upright", vec![across(1.0), across(-13.0)]),
        ("slanted", vec![along(middle, 0.3)]),
        ("steep", vec![along(middle, 1.5), along(middle, -1.5)]),
        (
            "crossed",
            vec![along(height - 3.0, 0.02), across(4.0), along(middle, 0.1)],
        ),
    ]
}

/// Two ribs and the groove between them, each two of them on a wall they share, with the outer
/// walls, one wall of the groove, both, or all walls split: one call gives what the unsplit walls
/// give and what the rounds give in turn, from the first to the last and back.
#[test]
fn a_comb_with_split_walls_is_the_body_of_the_rounds_in_turn() {
    for height in [20.0, 12.0] {
        let (b, asks, walls) = comb(2, height);
        let want = vol(&b) - ROUND;
        for (name, cuts) in ways(height) {
            let some: [&[usize]; 4] = [&[0, 3], &[1], &[1, 2], &[0, 1, 2, 3]];
            for on in some {
                let what = format!("{height} high, {name} on {on:?}");
                let cuts: Vec<_> = on.iter().map(|&k| (walls[k], cuts.clone())).collect();
                let (s, parts) = split(&b, &asks, &cuts);
                let out = built((&s, &parts), (&b, &asks), want, &what);
                for order in [[0, 1, 2], [2, 1, 0]] {
                    let turns = in_turn(&s, &parts, &order)
                        .unwrap_or_else(|e| panic!("{what}, {order:?}: {e:?}"));
                    full_clean(&turns, &what);
                    one_solid(&out.done.body, &turns, want, &what);
                }
            }
        }
    }
}

/// Other splits on each wall, and each wall split its own way: what one round joins or takes whole
/// is not what the next one does.
#[test]
fn every_wall_may_be_split_its_own_way() {
    let (b, asks, walls) = comb(3, 17.0);
    let want = vol(&b) - ROUND;
    let ways = ways(17.0);
    for shift in 0..ways.len() {
        let way = |k: usize| ways[(k + shift) % ways.len()].1.clone();
        let cuts: Vec<_> = (0..walls.len()).map(|k| (walls[k], way(k))).collect();
        let (s, parts) = split(&b, &asks, &cuts);
        let what = format!("shifted by {shift}");
        let out = built((&s, &parts), (&b, &asks), want, &what);
        for order in [[0, 1, 2, 3, 4], [4, 1, 3, 0, 2]] {
            let turns = in_turn(&s, &parts, &order).unwrap();
            one_solid(&out.done.body, &turns, want, &what);
        }
    }
}

/// The rounds over the top and over the end of a bar share both walls and meet at a corner. The
/// call builds them however the walls are split. In turn the second one needs its split wall
/// to end on two flat faces, and one of them is a round by then; where it is built it is the
/// same body.
#[test]
fn two_rounds_that_meet_at_a_corner_share_split_walls() {
    let mut turns = 0;
    for height in [30.0, 14.0] {
        let (b, asks, walls) = hook(height);
        assert!((vol(&run(&b, &asks).unwrap().done.body) - hooked(height)).abs() < 1e-6);
        let mut ways = ways(height);
        ways.push((
            "beside the corner",
            vec![across(12.0), along(height - 8.0, 0.0)],
        ));
        // the panel in the corner has a rim on both middles and no whole line of either ball
        ways.push(("over the corner", vec![along(height - 12.0, 0.5)]));
        ways.push(("across the corner", vec![along(height + 17.0, -1.0)]));
        for (name, cuts) in ways {
            for on in [&walls[..1], &walls[..]] {
                let what = format!("{height} high, {name} on {}", on.len());
                let cuts: Vec<_> = on.iter().map(|&w| (w, cuts.clone())).collect();
                let (s, parts) = split(&b, &asks, &cuts);
                let out = built((&s, &parts), (&b, &asks), hooked(height), &what);
                for order in [[0, 1], [1, 0]] {
                    match in_turn(&s, &parts, &order) {
                        Ok(body) => {
                            turns += 1;
                            full_clean(&body, &what);
                            let got = vol(&body);
                            assert!((got - vol(&out.done.body)).abs() < 1e-6, "{what}: {got}");
                        }
                        Err(FullError::Trace(_)) => {}
                        Err(e) => panic!("{what}, {order:?}: {e:?}"),
                    }
                }
            }
        }
    }
    assert!(turns >= 12, "{turns} bodies made in turn");
}

/// Where two splits cross, the round over the top joins the four panels on one way round the
/// crossing and the one over the end on another: the split neither reaches goes too, and is
/// drawn again below both.
#[test]
fn a_split_left_between_joined_panels_goes_and_comes_back() {
    let (b, asks, walls) = hook(14.0);
    let cuts = vec![(walls[1], vec![along(7.8, -0.1), across(8.0)])];
    let (s, parts) = split(&b, &asks, &cuts);
    assert_eq!(parts[0].sides[1].len(), 4);
    let out = built((&s, &parts), (&b, &asks), hooked(14.0), "a crossing");
    let below = out.done.body.edges().any(|e| {
        let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
        ends.iter()
            .all(|p| (p.x - 8.0).abs() < 1e-9 && (p.y - 10.0).abs() < 1e-9)
            && ends.iter().any(|p| p.z.abs() < 1e-9)
    });
    assert!(below, "the upright below the crossing");
}

/// The panels a round does not need may be left out of its ask while another names them, a split
/// on a line of contact is no gap, and one that a ball takes whole does not come back.
#[test]
fn an_ask_names_only_the_panels_it_needs() {
    let height = 14.0;
    let (b, asks, walls) = comb(2, height);
    let want = vol(&b) - ROUND;
    for depth in [4.0, 5.0, 6.0] {
        let cuts = [along(height - depth, 0.0), along(depth, 0.0), across(3.0)];
        let cuts: Vec<_> = walls.iter().map(|&w| (w, cuts.to_vec())).collect();
        let (s, mut parts) = split(&b, &asks, &cuts);
        let low = |f: &FaceId| {
            let corners = s
                .face(*f)
                .unwrap()
                .uses()
                .map(|u| u.edge().start().point().z);
            corners.fold(f64::INFINITY, f64::min)
        };
        for part in &mut parts[..2] {
            for side in &mut part.sides {
                side.retain(|f| low(f) >= height - depth - 1e-9 || depth < 5.0 && low(f) > 1.0);
            }
        }
        let what = format!("{depth} from the ends");
        built((&s, &parts), (&b, &asks), want, &what);
    }
}

/// A round on split walls together with ones on whole walls: a rib, a wedge and a ring that stand
/// on the same plate. Each adds what it adds alone.
#[test]
fn split_and_whole_walls_go_together() {
    let plate = block([-30.0, -10.0, -10.0], [30.0, 120.0, 0.0]);
    let split_rib = block([-20.0, 0.0, -1.0], [20.0, 10.0, 20.0]);
    let whole_rib = block([-20.0, 30.0, -1.0], [20.0, 40.0, 20.0]);
    let outline = polygon(&[[-20.0, 60.0], [20.0, 58.0], [20.0, 72.0], [-20.0, 70.0]]);
    let wedge = extrude_on(&plane_xy(), outline, Vec::new(), -1.0, 20.0);
    let tube = cut(
        &cylinder([0.0, 100.0, -1.0], [0.0, 0.0, 1.0], 15.0, 21.0),
        &cylinder([0.0, 100.0, -2.0], [0.0, 0.0, 1.0], 9.0, 23.0),
    );
    let mut b = plate;
    for part in [&split_rib, &whole_rib, &wedge, &tube] {
        b = union(&b, part);
    }
    let top = |x: f64, y: f64| face_at(&b, p3(x, y, 20.0), Vec3::Z);
    let wall = |y: f64| face_at(&b, p3(0.1, y, 8.0), Vec3::Y);
    let beside = |middle: FaceId| {
        let across = b.face(middle).unwrap().uses().flat_map(|u| {
            let on: Vec<FaceId> = u.edge().fins().map(|f| f.face).collect();
            on
        });
        across.filter(|f| *f != middle).collect::<BTreeSet<_>>()
    };
    // the wedge's long walls lean, and the ring's are the cylinders
    let leaning = top(0.0, 65.0);
    let walls: Vec<FaceId> = beside(leaning)
        .into_iter()
        .filter(|f| match b.face(*f).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().as_vec().x.abs() < 0.5,
            _ => false,
        })
        .collect();
    // its rims have one vertex each
    let ring = b.faces().find(|f| {
        let mut rims = f.uses().map(|u| u.edge().start().point());
        rims.all(|p| (p.z - 20.0).abs() < 1e-9 && p.y > 80.0)
    });
    let ring = ring.unwrap().id();
    let round: Vec<FaceId> = beside(ring).into_iter().collect();
    let asks = vec![
        ask([wall(0.0), wall(10.0)], top(0.1, 5.0)),
        ask([wall(30.0), wall(40.0)], top(0.1, 35.0)),
        ask([walls[0], walls[1]], leaning),
        ask([round[0], round[1]], ring),
    ];
    let alone: f64 = asks
        .iter()
        .map(|a| vol(&run(&b, std::slice::from_ref(a)).unwrap().done.body) - vol(&b))
        .sum();
    let cuts = vec![(wall(10.0), vec![along(17.0, 0.1), across(2.0)])];
    let (s, parts) = split(&b, &asks, &cuts);
    assert_eq!(parts[0].sides[1].len(), 4);
    for parts in [parts.clone(), reversed(&parts)] {
        let out = run(&s, &parts).unwrap();
        full_clean(&out.done.body, "four kinds");
        let got = vol(&out.done.body) - vol(&s);
        assert!((got - alone).abs() < 1e-6, "{got} for {alone}");
        assert_eq!(out.radii.len(), 4);
        for ask in &parts {
            assert!(out.done.body.face(ask.middle[0]).is_none());
        }
    }
}

/// Turned and far from the origin, the numbers of the walls are rounded.
#[test]
fn a_turned_comb_with_split_walls_is_built_like_the_one_it_was() {
    let (b, asks, walls) = comb(2, 12.0);
    let cuts = ways(12.0);
    let cuts: Vec<_> = (0..4).map(|k| (walls[k], cuts[k + 2].1.clone())).collect();
    let (s, parts) = split(&b, &asks, &cuts);
    let want = vol(&b) - ROUND;
    for d in [0.0, 1e4] {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let map = Affine::translation(Vec3::new(d, -2.0 * d, 0.3 * d)) * turn;
        let moved = |b: &Brep| {
            let (doc, mut draft) = (Document::default(), b.clone().into_draft());
            draft.transform(&map, &doc).unwrap();
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let (s, b) = (moved(&s), moved(&b));
        built((&s, &parts), (&b, &asks), want, &format!("turned, {d} out"));
    }
}

/// Each round is told with the panels at the middle's edges it was asked over.
#[test]
fn the_rounds_are_told_by_the_panels_of_the_part() {
    let (b, asks, walls) = comb(2, 20.0);
    let cuts = vec![(walls[1], vec![along(17.0, 0.0), along(3.0, 0.0)])];
    let (s, parts) = split(&b, &asks, &cuts);
    let out = run(&s, &parts).unwrap();
    for part in &parts {
        for side in &part.sides {
            let told = out.made.iter().any(|m| {
                let [wall, middle] = m.between();
                side.contains(&wall) && middle == part.middle[0]
            });
            assert!(told, "{side:?} at {:?}", part.middle);
        }
        // every panel of the split wall is still told: the wall below, or gone with the round
        for f in part.sides.iter().flatten() {
            assert!(
                out.done
                    .changes
                    .faces
                    .kept(*f)
                    .iter()
                    .all(|g| { out.done.body.face(*g).is_some() })
            );
        }
    }
}

/// What a call refuses with whole walls it refuses with split ones: a wall two rounds leave too
/// little of, told by a panel of it, a face named by two asks, and a middle in several faces.
#[test]
fn what_is_refused_is_told_by_the_panels() {
    // 9.9 high the two balls on the wall need 10
    let (b, asks, walls) = comb(2, 9.9);
    assert!(matches!(run(&b, &asks), Err(FullError::TooShort { .. })));
    let cuts = vec![(walls[1], vec![along(5.0, 0.0), across(3.0)])];
    let (s, parts) = split(&b, &asks, &cuts);
    for parts in [parts.clone(), reversed(&parts)] {
        match run(&s, &parts) {
            Err(FullError::TooShort { face, needed, .. }) => {
                assert!(
                    parts
                        .iter()
                        .any(|a| a.sides.iter().flatten().any(|f| *f == face))
                );
                assert!((needed.mm() - 5.0).abs() < 1e-9);
            }
            other => panic!("{:?}", other.err()),
        }
    }

    // the panel under the rim of one ask is the middle of another
    let (b, asks, walls) = hook(30.0);
    let (s, parts) = split(&b, &asks, &[(walls[0], vec![along(20.0, 0.0)])]);
    let panel = parts[0].sides[0][1];
    let mut twice = parts.clone();
    twice[1].middle = vec![panel];
    twice[1].sides = [
        vec![parts[1].middle[0]],
        vec![s.faces().last().unwrap().id()],
    ];
    assert!(matches!(
        run(&s, &twice),
        Err(FullError::AskedTwice { .. } | FullError::Twice { .. })
    ));

    // the middle of one of the rounds in two faces is for a call of its own
    let middle = parts[0].middle[0];
    let (s, parts) = split(&s, &parts, &[(middle, vec![across(1.0)])]);
    assert_eq!(parts[0].middle.len(), 2);
    let e = run(&s, &parts).unwrap_err();
    assert!(matches!(e, FullError::SeveralFaces { .. }), "{e:?}");
}

fn within(b: &Brep, asks: &[FullAsk], limit: u64, stop: &Stop) -> Result<BlendedFull, FullError> {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    blend_full(b, asks, &mut cx)
}

/// A grant short of what the call needs ends it as a spent budget, and a stop as a stop.
#[test]
fn every_short_grant_on_split_walls_is_told() {
    let free = Stop::new();
    let (b, asks, walls) = hook(14.0);
    let cuts = vec![(walls[1], vec![along(7.8, -0.1), across(8.0)])];
    let (s, parts) = split(&b, &asks, &cuts);
    let kind = |limit: u64| within(&s, &parts, limit, &free).err().map(|e| e.kind());
    let (mut short, mut enough) = (0, 1_u64 << 40);
    while enough - short > 1 {
        let limit = u64::midpoint(short, enough);
        *(if kind(limit).is_none() {
            &mut enough
        } else {
            &mut short
        }) = limit;
    }
    for limit in (0..enough.min(600)).chain((600..enough).step_by(97)) {
        assert_eq!(
            kind(limit),
            Some(ErrorKind::Exhausted),
            "{limit} of {enough}"
        );
    }
    let set = Stop::new();
    set.set();
    let e = within(&s, &parts, u64::MAX, &set).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

/// What split walls add to the work charged for ten ribs is about twice what they add for five. It
/// says nothing of more ribs, nor of the time, nor of the rounds on whole walls.
#[test]
fn a_long_comb_with_split_walls_is_read_in_proportion() {
    let more = [5, 10].map(|n| {
        let (b, asks, walls) = comb(n, 20.0);
        let cuts = vec![along(17.0, 0.0), along(3.0, 0.05)];
        let cuts: Vec<_> = walls.iter().map(|&w| (w, cuts.clone())).collect();
        let (s, parts) = split(&b, &asks, &cuts);
        let out = run(&s, &parts).unwrap().done;
        full_clean(&out.body, "a long comb");
        let got = vol(&out.body) - vol(&b);
        assert!((got + ROUND).abs() < 1e-5, "{n} ribs: {got}");
        out.report.work - run(&b, &asks).unwrap().done.report.work
    });
    assert!(5 * more[1] < 11 * more[0], "{more:?}");
}
