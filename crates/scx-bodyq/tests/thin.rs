// Written for solidcorex. Apache-2.0. New: the pin has no thin-place query, so every truth
// here is a closed form (research 74 §2.4, Q4).
//! `thin_places` (research 74 §56) on slabs, a tube and a slotted block, whose walls and gaps
//! are known exactly.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;

use scx_bodyq::{Across, BodyqError, BodyqRefusal, ThinError, ThinPlace, Under, thin_places};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::Short;
use scx_testkit::bodies::made::{ExtrudeFaces, Made, Region, Segment, Span, block, extrude};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The body's coincidence at the default resolution, generously: the brackets close to it.
const NEAR: f64 = 1e-5;

/// A budget no test here comes near.
fn budget() -> Budget {
    Budget::new(1_000_000)
}

fn run(body: &Brep, below: f64) -> Vec<ThinPlace> {
    thin_places(body, mm(below), &mut budget(), &Stop::new()).unwrap()
}

/// The pair as `thin_places` orders it.
fn pair(a: FaceId, b: FaceId) -> [FaceId; 2] {
    if a < b { [a, b] } else { [b, a] }
}

/// Each place's gap holds `gap` to within [`NEAR`], and it has a witness that far apart.
fn holds(t: &ThinPlace, gap: f64) {
    let g = t.closest.gap;
    assert!(g.lower() <= gap + NEAR && gap - NEAR <= g.upper(), "{t:?}");
    assert!(g.upper() - g.lower() <= NEAR, "{t:?}");
    let w = t.closest.witness.expect("a witness");
    let d = (w.b.point - w.a.point).length();
    assert!(d <= g.upper() * (1.0 + 1e-12) + 1e-12, "{t:?}");
}

/// A `size` block from the origin.
fn slab(size: [f64; 3]) -> Made<scx_testkit::bodies::made::BlockFaces> {
    block(&Frame::WORLD, size.map(mm), &doc()).unwrap()
}

#[test]
fn a_slab_is_thin_across_its_thickness() {
    let s = slab([10.0, 10.0, 0.5]);
    let places = run(&s.body, 1.0);
    assert_eq!(places.len(), 1, "{places:?}");
    let t = &places[0];
    assert_eq!(t.faces, pair(s.faces.bottom, s.faces.top));
    holds(t, 0.5);
    assert_eq!(t.under, Under::Proved);
    assert_eq!(t.across, Across::Material);
    assert!(run(&s.body, 0.4).is_empty());
}

#[test]
fn faces_that_share_an_edge_are_left_out() {
    // Every pair of a block's faces shares an edge but the three opposite pairs.
    let s = slab([10.0, 7.0, 0.5]);
    let places = run(&s.body, 100.0);
    let [y0, x1, y1, x0] = s.faces.sides;
    let want: BTreeSet<[FaceId; 2]> = [
        pair(s.faces.bottom, s.faces.top),
        pair(x0, x1),
        pair(y0, y1),
    ]
    .into_iter()
    .collect();
    let got: BTreeSet<[FaceId; 2]> = places.iter().map(|t| t.faces).collect();
    assert_eq!(got, want, "{places:?}");
    for t in &places {
        let gap = if t.faces == pair(x0, x1) {
            10.0
        } else if t.faces == pair(y0, y1) {
            7.0
        } else {
            0.5
        };
        holds(t, gap);
        assert_eq!(t.across, Across::Material, "{t:?}");
    }
}

#[test]
fn a_slab_as_thick_as_the_length_asked_is_reported_at_it() {
    let s = slab([10.0, 10.0, 0.5]);
    let places = run(&s.body, 0.5);
    assert_eq!(places.len(), 1, "{places:?}");
    holds(&places[0], 0.5);
    let g = places[0].closest.gap;
    match places[0].under {
        Under::Proved => assert!(g.upper() <= 0.5, "{g:?}"),
        Under::Level => assert!(g.lower() <= 0.5 && 0.5 < g.upper(), "{g:?}"),
    }
}

#[test]
fn a_tube_is_thin_across_its_wall() {
    // Coaxial cylinders of radii 5 and 4.5, 20 long: the wall is 0.5.
    let outer = vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)];
    let hole = vec![Segment::circle(p(0.0, 0.0), 4.5, Sense::Forward)];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let tube = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc()).unwrap();
    let places = run(&tube.body, 1.0);
    assert_eq!(places.len(), 1, "{places:?}");
    let t = &places[0];
    assert_eq!(
        t.faces,
        pair(tube.faces.walls[0][0], tube.faces.walls[1][0])
    );
    holds(t, 0.5);
    assert_eq!(t.under, Under::Proved);
    assert_eq!(t.across, Across::Material);
}

/// A block 20 by 10 by 30 with a slot 2 wide and 6 deep down its `y = 10` side, its floor 4
/// above `y = 0`. The walls by segment: 0 `y = 0`, 1 `x = 20`, 2 the top right of the slot,
/// 3 the slot's right wall, 4 its floor, 5 its left wall, 6 the top left, 7 `x = 0`.
fn slotted() -> Made<ExtrudeFaces> {
    let corners = [
        p(0.0, 0.0),
        p(20.0, 0.0),
        p(20.0, 10.0),
        p(11.0, 10.0),
        p(11.0, 4.0),
        p(9.0, 4.0),
        p(9.0, 10.0),
        p(0.0, 10.0),
    ];
    let outer = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), &doc()).unwrap()
}

#[test]
fn a_slot_is_thin_across_its_width() {
    let s = slotted();
    let w = &s.faces.walls[0];
    // Across the slot: its walls, the two tops, and each top against the far wall, all 2.
    let air: BTreeSet<[FaceId; 2]> = [
        pair(w[3], w[5]),
        pair(w[2], w[6]),
        pair(w[6], w[3]),
        pair(w[2], w[5]),
    ]
    .into_iter()
    .collect();
    let places = run(&s.body, 3.0);
    let got: BTreeSet<[FaceId; 2]> = places.iter().map(|t| t.faces).collect();
    assert_eq!(got, air, "{places:?}");
    for t in &places {
        holds(t, 2.0);
        assert_eq!(t.under, Under::Proved, "{t:?}");
        assert_eq!(t.across, Across::Air, "{t:?}");
    }
    // Under the slot: its floor and both walls against `y = 0`, all 4, across material.
    let wall: BTreeSet<[FaceId; 2]> = [pair(w[4], w[0]), pair(w[3], w[0]), pair(w[5], w[0])]
        .into_iter()
        .collect();
    let places = run(&s.body, 5.0);
    let got: BTreeSet<[FaceId; 2]> = places.iter().map(|t| t.faces).collect();
    assert_eq!(got, air.union(&wall).copied().collect(), "{places:?}");
    for t in places.iter().filter(|t| wall.contains(&t.faces)) {
        holds(t, 4.0);
        assert_eq!(t.across, Across::Material, "{t:?}");
    }
}

/// A bar 20 by 10 and 5 long with a V groove down its `y = 10` side, 8 wide at its mouth, whose
/// bottom edge is `web` above `y = 0`, its profile drawn from corner `first`. The faces of
/// `y = 0` and of the groove's two walls.
fn grooved(web: f64, first: usize) -> (Made<ExtrudeFaces>, FaceId, [FaceId; 2]) {
    let corners = [
        p(0.0, 0.0),
        p(20.0, 0.0),
        p(20.0, 10.0),
        p(14.0, 10.0),
        p(10.0, web),
        p(6.0, 10.0),
        p(0.0, 10.0),
    ];
    let n = corners.len();
    let outer = (0..n)
        .map(|k| Segment::line(corners[(first + k) % n], corners[(first + k + 1) % n]))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc()).unwrap();
    // the wall of the side from corner `k`
    let wall = |k: usize| made.faces.walls[0][(k + n - first) % n];
    let (flat, walls) = (wall(0), [wall(3), wall(4)]);
    (made, flat, walls)
}

/// The web under a V groove is `web` thick at the groove's bottom edge, which both its walls
/// hold: each is a thin place against `y = 0`, wherever the profile was drawn from (row PF6604:
/// a wall whose plane's origin is at the groove's mouth was proved 3.5 off, so its thin place
/// was left out).
#[test]
fn the_web_under_a_v_groove_is_thin_at_both_its_walls() {
    let mut wrong = Vec::new();
    for web in [0.25, 0.75] {
        for first in 0..7 {
            let (g, flat, walls) = grooved(web, first);
            let want: BTreeSet<[FaceId; 2]> = walls.iter().map(|&w| pair(w, flat)).collect();
            let places = run(&g.body, 1.0);
            let got: BTreeSet<[FaceId; 2]> = places.iter().map(|t| t.faces).collect();
            if got != want {
                wrong.push(format!("web {web} from {first}: {got:?} for {want:?}"));
                continue;
            }
            for t in &places {
                holds(t, web);
                assert_eq!(t.under, Under::Proved, "{t:?}");
                assert_eq!(t.across, Across::Material, "{t:?}");
            }
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn places_come_in_face_order_and_the_same_work_each_time() {
    let s = slotted();
    let (mut b1, mut b2) = (budget(), budget());
    let one = thin_places(&s.body, mm(5.0), &mut b1, &Stop::new()).unwrap();
    let two = thin_places(&s.body, mm(5.0), &mut b2, &Stop::new()).unwrap();
    assert_eq!(one, two);
    assert_eq!(b1.used(), b2.used());
    assert!(one.windows(2).all(|w| w[0].faces < w[1].faces), "{one:?}");
}

#[test]
fn a_spent_budget_gives_what_was_found() {
    let s = slotted();
    let mut full = budget();
    let all = thin_places(&s.body, mm(5.0), &mut full, &Stop::new()).unwrap();
    let mut short = Budget::new(full.used() / 2);
    match thin_places(&s.body, mm(5.0), &mut short, &Stop::new()) {
        Err(ThinError::Short(cut)) => {
            let found = &cut.found;
            assert!(found.len() < all.len(), "{found:?}");
            assert_eq!(found[..], all[..found.len()]);
            assert!(found.iter().all(|t| t.faces < cut.faces));
            assert!(matches!(cut.why, Short::Exhausted(_)), "{cut:?}");
        }
        r => panic!("{r:?}"),
    }
}

/// Wherever the budget runs out, also while a search still queues its rims, the answer is what was
/// found and that the budget ran out, never a body without a boundary. The first unit
/// goes to the pairs of the first face, before one is searched: a limit of 0 is
/// `ThinError::Query`, every other `ThinError::Short`.
#[test]
fn any_budget_too_small_is_a_short_answer() {
    let s = slotted();
    let mut full = budget();
    let all = thin_places(&s.body, mm(5.0), &mut full, &Stop::new()).unwrap();
    for units in 0..full.used() {
        match thin_places(&s.body, mm(5.0), &mut Budget::new(units), &Stop::new()) {
            Err(ThinError::Short(cut)) => {
                assert!(matches!(cut.why, Short::Exhausted(_)), "{units}: {cut:?}");
                assert_eq!(cut.found[..], all[..cut.found.len()], "{units}");
                assert!(units >= 1, "{units}: {cut:?}");
            }
            Err(ThinError::Query(BodyqError::Exhausted { .. })) => {
                assert_eq!(units, 0);
            }
            r => panic!("{units} of {}: {r:?}", full.used()),
        }
    }
}

/// A stopped search is cancelled with nothing charged.
#[test]
fn a_stopped_search_is_cancelled() {
    let (mut budget, stop) = (budget(), Stop::new());
    stop.set();
    assert_eq!(
        thin_places(&slotted().body, mm(5.0), &mut budget, &stop),
        Err(ThinError::Query(BodyqError::Cancelled))
    );
    assert_eq!(budget.used(), 0);
}

#[test]
fn bad_lengths_are_refused() {
    let s = slab([1.0, 1.0, 1.0]);
    for below in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            thin_places(&s.body, mm(below), &mut budget(), &Stop::new()),
            Err(ThinError::Query(BodyqError::Refused(
                BodyqRefusal::Tolerance
            ))),
            "{below}"
        );
    }
}
