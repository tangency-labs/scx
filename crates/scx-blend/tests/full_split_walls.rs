// Written for solidcorex. Apache-2.0.
//! Full rounds between walls split into panels on one plane (PR 840, row PF11235): the body is
//! the one the walls give unsplit, however the part is turned, wherever an opening lies and
//! however thin a panel is.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::full_trace::{Failure, trace};
use scx_blend::{BlendedFull, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::{Cylinder, Plane, Surface};

use crate::sc::b3::{
    block, cut, cylinder, edge_near, extrude_on, frame, full_clean, p3, polygon, union, vol,
    with_cx,
};

/// What the round between walls 10 apart takes or adds over 40.
const ROUND: f64 = 40.0 * 25.0 * (2.0 - FRAC_PI_2);

/// The rib 40 long, 10 wide and 20 high, or the groove of that section, and the height of its
/// middle face.
fn body(groove: bool) -> (Brep, f64) {
    if groove {
        let stock = block([-20.0, -25.0, -10.0], [20.0, 25.0, 20.0]);
        (
            cut(&stock, &block([-21.0, -5.0, 0.0], [21.0, 5.0, 21.0])),
            0.0,
        )
    } else {
        (block([-20.0, -5.0, 0.0], [20.0, 5.0, 20.0]), 20.0)
    }
}

/// The two walls and the middle face between them, at `z`.
fn faces(b: &Brep, z: f64) -> [FaceId; 3] {
    let rims = [-5.0, 5.0].map(|y| b.edge(edge_near(b, p3(0.0, y, z), 1e-6)).unwrap());
    let on = |k: usize| rims[k].fins().map(|f| f.face);
    let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let wall = |k: usize| on(k).find(|f| *f != middle).unwrap();
    [wall(0), wall(1), middle]
}

/// The plane across the run at `x`.
fn across(x: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(x, 0.0, 0.0), Vec3::X, Vec3::Y)))
}

/// `b` with its walls split by `cuts`, and the ask over all the panels.
fn split(b: &Brep, ids: [FaceId; 3], cuts: [&[Surface]; 2]) -> (Brep, FullAsk) {
    let mut out = b.clone();
    let mut groups = ids.map(|f| vec![f]);
    for (k, cuts) in cuts.iter().enumerate() {
        if cuts.is_empty() {
            continue;
        }
        let tools: Vec<_> = cuts.iter().map(Tool::Surface).collect();
        let done = with_cx(|cx| split_faces(&out, &groups[k], &tools, cx)).unwrap();
        groups = groups.map(|g| {
            let kept = g.iter().flat_map(|f| done.changes.faces.kept(*f));
            kept.collect()
        });
        out = done.body;
    }
    let [a, c, middle] = groups;
    let sides = [a, c];
    (out, FullAsk { sides, middle })
}

fn run(b: &Brep, ask: &FullAsk) -> Result<BlendedFull, FullError> {
    with_cx(|cx| blend_full(b, std::slice::from_ref(ask), cx))
}

fn turned(b: &Brep, d: f64) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let map = Affine::translation(Vec3::new(d, -2.0 * d, 0.3 * d)) * turn;
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Built clean in both orders of the walls and of the panels, the middle gone, `added` more.
fn built(b: &Brep, ask: &FullAsk, added: f64, what: &str) {
    let mut other = ask.clone();
    other.sides.swap(0, 1);
    other.sides[0].reverse();
    for ask in [ask, &other] {
        let out = run(b, ask).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let done = &out.done.body;
        full_clean(done, what);
        assert!(
            done.face(ask.middle[0]).is_none(),
            "{what}: the middle stays"
        );
        let got = vol(done) - vol(b);
        assert!((got - added).abs() < 1e-6, "{what}: {got} for {added}");
    }
}

/// The numbers of a turned part are rounded: its walls are square to the middle and its panels
/// on one plane to the last bits only.
#[test]
fn a_turned_part_with_split_walls_is_built_like_the_one_it_was() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let added = if groove { ROUND } else { -ROUND };
        let cuts = [across(2.0), across(-7.0)];
        let (s, ask) = split(&b, faces(&b, z), [&cuts, &[across(3.0)]]);
        built(&s, &ask, added, "as drawn");
        for d in [0.0, 1e4] {
            built(&turned(&s, d), &ask, added, &format!("turned, {d} out"));
        }
    }
}

/// Panels a little wider than the resolution, inside the run and at its end.
#[test]
fn a_panel_as_thin_as_the_resolution_is_no_gap() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let added = if groove { ROUND } else { -ROUND };
        for cuts in [[2.0, 2.000_015], [2.0, 2.001], [2.0, 19.999_985]] {
            let (s, ask) = split(&b, faces(&b, z), [&cuts.map(across), &[]]);
            built(&s, &ask, added, &format!("cuts at {cuts:?}"));
        }
    }
}

/// An opening of the wall on the line of contact does not count, at the middle of a panel, where
/// a trace has a station, or beside it: the body is the unsplit wall's.
#[test]
fn an_opening_does_not_count_wherever_it_lies() {
    let (b, z) = body(false);
    for x in [11.0, 14.0, -9.0] {
        let c = cut(&b, &cylinder([x, -30.0, 15.0], [0.0, 1.0, 0.0], 1.2, 30.0));
        let ids = faces(&c, z);
        let plain = FullAsk {
            sides: [vec![ids[0]], vec![ids[1]]],
            middle: vec![ids[2]],
        };
        let whole = run(&c, &plain).unwrap();
        let added = vol(&whole.done.body) - vol(&c);
        let (s, ask) = split(&c, ids, [&[across(2.0)], &[]]);
        built(&s, &ask, added, &format!("an opening at {x}"));
    }
}

/// Split a wall along z = height + slope * x.
fn along(height: f64, slope: f64) -> Surface {
    Surface::Plane(Plane::new(frame(
        p3(0.0, 0.0, height),
        Vec3::new(-slope, 0.0, 1.0),
        Vec3::Y,
    )))
}

/// The ball touches 5 down from the rim. Follow the same wall past a level
/// or slanting split, also when the split is the very line of contact.
#[test]
fn the_contact_can_be_on_the_panel_below_the_rim() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let ids = faces(&b, z);
        let plain = FullAsk {
            sides: [vec![ids[0]], vec![ids[1]]],
            middle: vec![ids[2]],
        };
        let whole = run(&b, &plain).unwrap();
        let added = vol(&whole.done.body) - vol(&b);
        assert!((added - if groove { ROUND } else { -ROUND }).abs() < 1e-6);
        let down = if groove { 1.0 } else { -1.0 };
        for (depth, slope) in [(2.0, 0.0), (2.0, 0.05), (5.0, 0.0)] {
            let cuts = [along(z + down * depth, slope)];
            let (s, ask) = split(&b, ids, [&cuts, &[]]);
            assert_eq!(ask.sides[0].len(), 2);
            let mut other = ask.clone();
            other.sides[0].reverse();
            other.sides.swap(0, 1);
            let rim = s.edge(edge_near(&s, p3(0.0, -5.0, z), 1e-6)).unwrap();
            let at_rim = rim.fins().find(|f| f.face != ids[2]).unwrap().face;
            for pick in [&ask, &other] {
                let out = run(&s, pick).unwrap();
                full_clean(&out.done.body, "wall under the split");
                assert!(out.done.body.face(ids[2]).is_none());
                assert_eq!(out.radii, whole.radii);
                assert!(out.made.iter().any(|m| m.between() == [at_rim, ids[2]]));
                assert!((vol(&out.done.body) - vol(&whole.done.body)).abs() < 1e-6);
            }
        }
        let cuts = [along(z + down, 0.0), along(z + 3.0 * down, 0.025)];
        let (s, ask) = split(&b, ids, [&cuts, &[along(z + 5.0 * down, 0.0)]]);
        assert_eq!(ask.sides.each_ref().map(Vec::len), [3, 2]);
        built(
            &turned(&s, 1e4),
            &ask,
            added,
            "both walls, turned and far out",
        );
    }
}

/// A split from z = 14 to z = 16 crosses the rail at x = 0. Its
/// surviving half still divides the flat wall below the round.
#[test]
fn the_part_of_a_slant_below_the_contact_stays() {
    let (b, z) = body(false);
    let (s, ask) = split(&b, faces(&b, z), [&[along(15.0, 0.05)], &[]]);
    let out = run(&s, &ask).unwrap();
    let done = &out.done.body;
    full_clean(done, "a split through the contact");
    assert!((vol(done) - vol(&b) + ROUND).abs() < 1e-6);
    let edge = done
        .edge(edge_near(done, p3(-10.0, -5.0, 14.5), 1e-6))
        .unwrap();
    assert!(
        edge.fins()
            .all(|f| matches!(done.face(f.face).unwrap().surface(), Surface::Plane(_)))
    );
}

/// A ledge 4 down remains a stop even if part of the wall is much deeper.
#[test]
fn a_part_of_the_wall_is_too_short() {
    let step = cut(&body(false).0, &block([5.0, -6.0, -1.0], [21.0, 6.0, 16.0]));
    for plane in [across(5.0), along(18.0, 0.0)] {
        let cuts = [plane];
        let (s, ask) = split(&step, faces(&step, 20.0), [&cuts, &cuts]);
        let e = run(&s, &ask).unwrap_err();
        let FullError::TooShort {
            face,
            reaches,
            needed,
            ..
        } = e
        else {
            panic!("{e:?}")
        };
        assert!(ask.sides.iter().flatten().any(|f| *f == face));
        assert!((reaches.mm() - 4.0).abs() < 1e-9, "{reaches:?}");
        assert!((needed.mm() - 5.0).abs() < 1e-9);
    }
}

/// A slot cut through the whole length of a wall separates two panels
/// of the same plane. The ball cannot cross the missing millimetre.
#[test]
fn the_contact_cannot_cross_a_slot_in_the_wall() {
    let slot = block([-21.0, -6.0, 17.0], [21.0, -4.0, 18.0]);
    let b = cut(&body(false).0, &slot);
    let [top, right, middle] = faces(&b, 20.0);
    let foot = b.edge(edge_near(&b, p3(0.0, -5.0, 0.0), 1e-6)).unwrap();
    let low = foot
        .fins()
        .map(|fin| fin.face)
        .find(|&f| {
            b.face(f)
                .unwrap()
                .uses()
                .any(|u| u.edge().start().point().z > 1.0)
        })
        .unwrap();
    let ask = FullAsk {
        sides: [vec![top, low], vec![right]],
        middle: vec![middle],
    };
    let e = run(&b, &ask).unwrap_err();
    assert!(
        matches!(e, FullError::TooShort { face, reaches, .. }
            if face == top && (reaches.mm() - 2.0).abs() < 1e-9),
        "{e:?}"
    );
}

/// Leave a strip out between two named panels, or name the lower one over
/// just the first part of the run. Neither may carry the line of contact.
#[test]
fn a_gap_or_a_partial_continuation_does_not_count_as_wall() {
    let (b, z) = body(false);
    let ids = faces(&b, z);
    let (s, mut ask) = split(&b, ids, [&[along(18.0, 0.0), along(17.0, 0.0)], &[]]);
    let height = |f: &FaceId| {
        s.face(*f)
            .unwrap()
            .uses()
            .map(|u| u.edge().start().point().z)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    ask.sides[0].sort_by(|a, b| height(b).total_cmp(&height(a)));
    assert_eq!(ask.sides[0].len(), 3);
    ask.sides[0].remove(1);
    let top = ask.sides[0][0];
    assert!(matches!(run(&s, &ask), Err(FullError::TooShort { face, .. }) if face == top));
    let (s, mut ask) = split(&b, ids, [&[along(18.0, 0.0)], &[]]);
    let low = ask.sides[0]
        .iter()
        .copied()
        .find(|&f| {
            s.face(f)
                .unwrap()
                .uses()
                .all(|u| u.edge().start().point().z < 19.0)
        })
        .unwrap();
    let plane = across(7.0);
    let parts = with_cx(|cx| split_faces(&s, &[low], &[Tool::Surface(&plane)], cx)).unwrap();
    let pieces = parts.changes.faces.kept(low);
    assert_eq!(pieces.len(), 2);
    ask.sides[0].retain(|&f| f != low);
    for piece in pieces {
        let mut partial = ask.clone();
        partial.sides[0].push(piece);
        let e = run(&parts.body, &partial).unwrap_err();
        assert!(
            matches!(e, FullError::TooShort { face, reaches, .. }
                if partial.sides[0].contains(&face) && (reaches.mm() - 2.0).abs() < 1e-9),
            "{e:?}"
        );
    }
}

/// A bar 60 long under a flat top and two walls `z +- slope y + drift x = slope`.
fn low_roof(slope: f64, drift: f64) -> (Brep, FullAsk) {
    let mut bar = block([0.0, -8.0, -5.0], [60.0, 8.0, 0.0]);
    for side in [-1.0, 1.0] {
        let out = Vec3::new(drift, side * slope, 1.0).normalized().unwrap();
        let along = Vec3::new(slope, -side * drift, 0.0).normalized().unwrap();
        let down = Vec3::from(out).cross(along.into());
        let above = frame(p3(0.0, side, 0.0), along.into(), down);
        let square = polygon(&[[-50.0, 0.0], [50.0, 0.0], [50.0, 50.0], [-50.0, 50.0]]);
        bar = cut(&bar, &extrude_on(&above, square, Vec::new(), -10.0, 80.0));
    }
    let rims = [-1.0, 1.0].map(|y| bar.edge(edge_near(&bar, p3(30.0, y, 0.0), 1e-3)).unwrap());
    let on = |k: usize| rims[k].fins().map(|f| f.face);
    let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let sides = [0, 1].map(|k| vec![on(k).find(|f| *f != middle).unwrap()]);
    let middle = vec![middle];
    (bar, FullAsk { sides, middle })
}

/// Between a top and two walls that fall by 0.02 the ball has a radius of 100: where the walls
/// drift by 6e-7 over the length, less than a tenth of the resolution, it changes by 0.003 and
/// its feet move by 6e-5. The trace says so and offers no constant radius. The same walls drawn
/// straight are one section, and so are square walls with that drift.
#[test]
fn a_drift_that_the_contacts_enlarge_is_no_translated_section() {
    let slope = 0.02;
    let radius = |x: f64, drift: f64| {
        let d = (1.0 + slope * slope + drift * drift).sqrt();
        (slope - drift * x) / (d - 1.0)
    };
    for drift in [1e-8, 0.0, -1e-8] {
        let (b, ask) = low_roof(slope, drift);
        let mut other = ask.clone();
        other.sides.swap(0, 1);
        for ask in [&ask, &other] {
            let t = trace(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
            for s in &t.stations {
                let want = radius(s.centre.x, drift);
                assert!((s.radius.mm() - want).abs() < 1e-5, "{drift:e}: {s:?}");
            }
            let ends = [t.stations[0], *t.stations.last().unwrap()];
            let change = (ends[0].radius.mm() - ends[1].radius.mm()).abs();
            assert!(
                (change - 0.003 * drift.abs() * 1e8).abs() < 2e-5,
                "{change}"
            );
            assert_eq!(t.rounds.is_some(), drift == 0.0, "{drift:e}");
        }
    }
    // a rib 10 wide that narrows by 6e-7 to each side: nothing enlarges it
    for lean in [1e-8, -1e-8] {
        let (mut b, _) = body(false);
        for side in [-1.0, 1.0] {
            let out = Vec3::new(lean, side, 0.0).normalized().unwrap();
            let down = Vec3::from(out).cross(Vec3::Z);
            let beyond = frame(p3(0.0, side * 4.0, 0.0), Vec3::Z, down);
            let square = polygon(&[[-50.0, 0.0], [50.0, 0.0], [50.0, 50.0], [-50.0, 50.0]]);
            b = cut(&b, &extrude_on(&beyond, square, Vec::new(), -10.0, 30.0));
        }
        let rims = [-4.0, 4.0].map(|y| b.edge(edge_near(&b, p3(0.0, y, 20.0), 1e-5)).unwrap());
        let on = |k: usize| rims[k].fins().map(|f| f.face);
        let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
        let sides = [0, 1].map(|k| vec![on(k).find(|f| *f != middle).unwrap()]);
        let middle = vec![middle];
        let ask = FullAsk { sides, middle };
        let t = trace(&b, &ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(t.rounds.is_some(), "{lean:e}");
    }
}

/// A rib with `n` panels to each wall, 15 deep and in order along the run, and under them a
/// strip nobody asks for: its panel at one end.
fn long_strip(n: u32) -> (Brep, FullAsk, FaceId) {
    let (b, z) = body(false);
    let mut cuts: Vec<Surface> = (1..n)
        .map(|k| across(-20.0 + 40.0 * f64::from(k) / f64::from(n)))
        .collect();
    cuts.push(Surface::Plane(Plane::new(frame(
        p3(0.0, 0.0, 5.0),
        Vec3::Z,
        Vec3::X,
    ))));
    let (s, mut ask) = split(&b, faces(&b, z), [&cuts, &cuts]);
    let high = |f: &FaceId| {
        let uses = s.face(*f).unwrap().uses();
        uses.map(|u| u.edge().start().point().z).fold(0.0, f64::max) > 19.0
    };
    let low = ask.sides[0].iter().copied().find(|f| !high(f)).unwrap();
    for side in &mut ask.sides {
        side.retain(high);
        // along the run, whatever order the split left them in
        let place = |f: &FaceId| {
            let uses = s.face(*f).unwrap().uses();
            uses.map(|u| u.edge().start().point().x)
                .fold(f64::INFINITY, f64::min)
        };
        side.sort_by(|f, g| place(f).total_cmp(&place(g)));
        assert_eq!(side.len(), n as usize);
    }
    (s, ask, low)
}

fn within(b: &Brep, ask: &FullAsk, limit: u64, stop: &Stop) -> Result<BlendedFull, FullError> {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    blend_full(b, std::slice::from_ref(ask), &mut cx)
}

/// The least grant with which `run` does not end for want of one.
fn needed(run: impl Fn(u64) -> bool) -> u64 {
    let (mut short, mut enough) = (0, 1_u64 << 40);
    while enough - short > 1 {
        let limit = u64::midpoint(short, enough);
        *(if run(limit) { &mut enough } else { &mut short }) = limit;
    }
    enough
}

/// Twice the panels are twice the reading, also where the last one is missing or lies below the
/// edge, and what is missing is told.
#[test]
fn a_long_split_strip_is_read_in_proportion() {
    let free = Stop::new();
    let mut costs = Vec::new();
    for n in [16, 32] {
        let (s, ask, low) = long_strip(n);
        let mut lost = ask.clone();
        lost.sides[0].pop();
        let mut below = lost.clone();
        below.sides[0].push(low);
        let last = |ask: &FullAsk| within(&s, ask, u64::MAX, &free).unwrap_err();
        let e = last(&lost);
        assert!(matches!(e, FullError::Trace(Failure::Ends)), "{e:?}");
        let e = last(&below);
        // the strip below is the same wall: what is told is the end without a panel
        assert!(matches!(e, FullError::Trace(Failure::Ends)), "{e:?}");
        costs.push([&lost, &below].map(|ask| {
            needed(|limit| {
                let e = within(&s, ask, limit, &free).unwrap_err();
                e.kind() != ErrorKind::Exhausted
            })
        }));
        if n == 16 {
            built(&s, &ask, -ROUND, "sixteen panels");
        }
    }
    for k in 0..2 {
        let [few, many] = [costs[0][k], costs[1][k]];
        assert!(many > few && 5 * many < 11 * few, "{costs:?}");
    }
}

/// Every grant short of what a small strip needs ends its reading as a spent budget, and a stop
/// as a stop.
#[test]
fn every_short_grant_on_a_small_strip_is_told() {
    let free = Stop::new();
    let (s, ask, low) = long_strip(2);
    let mut below = ask.clone();
    below.sides[0].pop();
    let mut lost = below.clone();
    below.sides[0].push(low);
    lost.sides[1].reverse();
    for ask in [&below, &lost] {
        let kind = |limit: u64| within(&s, ask, limit, &free).unwrap_err().kind();
        let need = needed(|limit| kind(limit) != ErrorKind::Exhausted);
        for limit in 0..need {
            assert_eq!(kind(limit), ErrorKind::Exhausted, "{limit} of {need}");
        }
    }
    let path = |limit: u64| trace(&s, &ask, &mut Budget::new(limit), &free);
    let need = needed(|limit| path(limit).is_ok());
    for limit in 0..need {
        let e = path(limit).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {need}: {e:?}");
    }
    let set = Stop::new();
    set.set();
    let e = within(&s, &ask, u64::MAX, &set).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled);
    let e = trace(&s, &ask, &mut Budget::unlimited(), &set).unwrap_err();
    assert_eq!(e, Failure::Stopped);
}

/// `b` with the plane of `face` moved out by `by`, its corners and edges where they were.
fn offset_plane(b: &Brep, face: FaceId, by: f64) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    let g = draft.face_mut(face).unwrap();
    let Surface::Plane(p) = &g.surface else {
        panic!("a plane")
    };
    let f = *p.frame();
    let at = f.origin() + f.z().as_vec() * by;
    g.surface = Surface::Plane(Plane::new(
        Frame::new(at, f.z().into(), f.x().into()).unwrap(),
    ));
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The walls of a low roof in two panels each, the plane of the second 2^-29 beside the first
/// while its corners lie on that: 1.9e-9 between walls falling by a 64th is 1.5e-5 of the
/// radius, so no constant one is offered, whichever panel is named first. Where the planes are
/// the same one is.
#[test]
fn a_step_between_the_planes_counts_and_not_the_corners() {
    let step = 1.0 / f64::from(1 << 29);
    let (b, whole) = low_roof(1.0 / 64.0, 0.0);
    let ids = [whole.sides[0][0], whole.sides[1][0], whole.middle[0]];
    let cut = [across(30.0)];
    let (s, mut ask) = split(&b, ids, [&cut, &cut]);
    let far = |f: &FaceId| {
        let uses = s.face(*f).unwrap().uses();
        uses.map(|u| u.edge().start().point().x).fold(0.0, f64::max) > 31.0
    };
    for side in &mut ask.sides {
        side.sort_by_key(far);
        assert_eq!(side.len(), 2);
    }
    let mut stepped = s.clone();
    for side in &ask.sides {
        stepped = offset_plane(&stepped, side[1], step);
    }
    let mut other = ask.clone();
    for side in &mut other.sides {
        side.reverse();
    }
    for ask in [&ask, &other] {
        for (b, offered) in [(&s, true), (&stepped, false)] {
            let t = trace(b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(t.rounds.is_some(), offered);
        }
    }
}

/// The same between a flat top and two round walls that the ball nearly fits, whose axes lean
/// down along the run: by 4.7e-10 over it the ball stays in place, by 6e-8 it changes by 5e-5.
#[test]
fn leaning_cylinders_are_read_through_the_contacts() {
    // the ball of 40 touches the walls of radius 50 at `lean` to each side
    let lean = 0.05;
    let (side, low) = (10.0 * fmath::sin(lean), -40.0 - 10.0 * fmath::cos(lean));
    let edge = (2500.0 - low * low).sqrt() - side;
    let foot = low + (2500.0 - (8.0 + side) * (8.0 + side)).sqrt();
    let p = |y: f64, z: f64| Point2::new(y, z);
    let outline = vec![
        Segment::line(p(-8.0, -5.0), p(8.0, -5.0)),
        Segment::line(p(8.0, -5.0), p(8.0, foot)),
        Segment::arc(p(-side, low), p(8.0, foot), p(edge, 0.0), Sense::Forward),
        Segment::line(p(edge, 0.0), p(-edge, 0.0)),
        Segment::arc(p(side, low), p(-edge, 0.0), p(-8.0, foot), Sense::Forward),
        Segment::line(p(-8.0, foot), p(-8.0, -5.0)),
    ];
    let along = frame(Point3::ORIGIN, Vec3::X, Vec3::Y);
    let b = extrude_on(&along, outline, Vec::new(), 0.0, 60.0);
    let rims = [-edge, edge].map(|y| b.edge(edge_near(&b, p3(30.0, y, 0.0), 1e-6)).unwrap());
    let on = |k: usize| rims[k].fins().map(|f| f.face);
    let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let [left, right] = [0, 1].map(|k| on(k).find(|f| *f != middle).unwrap());
    let ask = FullAsk {
        sides: [vec![left], vec![right]],
        middle: vec![middle],
    };
    for (power, offered) in [(None, true), (Some(31), true), (Some(24), false)] {
        let (doc, mut draft) = (Document::default(), b.clone().into_draft());
        let by = power.map_or(0.0, |n| 1.0 / f64::from(1_u32 << n));
        for face in ask.sides.iter().flatten() {
            let g = draft.face_mut(*face).unwrap();
            let Surface::Cylinder(c) = &g.surface else {
                panic!("a cylinder")
            };
            let (f, radius) = (*c.frame(), c.radius());
            assert!(
                f.origin().x.abs() < 1e-12,
                "the axis is held where the run starts"
            );
            let axis = Vec3::from(f.z());
            let lean = axis - Vec3::Z * (axis.x.signum() * by / 60.0);
            let moved = Frame::new(f.origin(), lean, f.x().into()).unwrap();
            g.surface = Surface::Cylinder(Cylinder::new(moved, radius, c.sense()).unwrap());
        }
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let mut other = ask.clone();
        other.sides.swap(0, 1);
        for ask in [&ask, &other] {
            let t = trace(&body, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let ends = [&t.stations[0], t.stations.last().unwrap()].map(|s| s.radius.mm());
            // it is 40 at the end where the axes are held, whichever comes first
            assert!((ends[0].max(ends[1]) - 40.0).abs() < 1e-8, "{ends:?}");
            let grown = by / (1.0 - fmath::cos(0.05));
            assert!(
                ((ends[1] - ends[0]).abs() - grown).abs() < 1e-5,
                "{by:e}: {ends:?}"
            );
            assert_eq!(t.rounds.is_some(), offered, "{by:e}");
        }
    }
}

/// A wall the middle does not meet is looked for around it, and its outline is paid for first,
/// however long: here the end of a slab with a saw's teeth, under a rib.
#[test]
fn a_wall_that_is_not_met_is_paid_for() {
    let free = Stop::new();
    let cost = |teeth: u32| {
        let mut saw = vec![[20.0, 0.0], [-20.0, 0.0]];
        for k in 0..teeth {
            let x = |k: f64| -20.0 + 40.0 * k / f64::from(teeth);
            saw.push([x(f64::from(k)), -5.0]);
            saw.push([x(f64::from(k) + 0.5), -4.0]);
        }
        saw.push([20.0, -5.0]);
        // drawn in x and z, along -y
        let on = frame(Point3::ORIGIN, -Vec3::Y, Vec3::X);
        let slab = extrude_on(&on, polygon(&saw), Vec::new(), -30.0, 30.0);
        let b = union(&slab, &block([-20.0, -5.0, 0.0], [20.0, 5.0, 20.0]));
        let [wall, _, middle] = faces(&b, 20.0);
        let end = b.edge(edge_near(&b, p3(0.0, -30.0, 0.0), 1e-6)).unwrap();
        let uses = |f: FaceId| b.face(f).unwrap().uses().count();
        let end = end.fins().map(|f| f.face).max_by_key(|f| uses(*f)).unwrap();
        let ask = FullAsk {
            sides: [vec![end], vec![wall]],
            middle: vec![middle],
        };
        let e = within(&b, &ask, u64::MAX, &free).unwrap_err();
        assert!(
            matches!(e, FullError::Apart { face } if face == end),
            "{e:?}"
        );
        let kind = |limit: u64| within(&b, &ask, limit, &free).unwrap_err().kind();
        let need = needed(|limit| kind(limit) != ErrorKind::Exhausted);
        assert!(need > uses(end) as u64, "{need}");
        for limit in need.saturating_sub(20)..need {
            assert_eq!(kind(limit), ErrorKind::Exhausted, "{limit} of {need}");
        }
        (need, uses(end) as u64)
    };
    let ((few, short), (many, long)) = (cost(10), cost(1000));
    assert!(long > 2000);
    assert_eq!(many - few, long - short);
}

/// The panels of side `k` that `pick` takes by their corners, split again by `cut`.
fn split_some(
    (s, ask): (Brep, FullAsk),
    k: usize,
    cut: &Surface,
    pick: impl Fn(&[Point3]) -> bool,
) -> (Brep, FullAsk) {
    let hit = |f: &FaceId| pick(&corners(&s, *f));
    let hit: Vec<_> = ask.sides[k].iter().copied().filter(hit).collect();
    let done = with_cx(|cx| split_faces(&s, &hit, &[Tool::Surface(cut)], cx)).unwrap();
    let kept = |g: &Vec<FaceId>| {
        let faces = g.iter().flat_map(|f| done.changes.faces.kept(*f));
        faces.collect::<Vec<_>>()
    };
    let (sides, middle) = (ask.sides.each_ref().map(kept), kept(&ask.middle));
    (done.body, FullAsk { sides, middle })
}

fn corners(b: &Brep, f: FaceId) -> Vec<Point3> {
    let uses = b.face(f).unwrap().uses();
    uses.map(|u| u.edge().start().point()).collect()
}

/// A panel that begins below the contact may be named with the wall, however little below: the
/// round is the unsplit wall's.
#[test]
fn a_panel_below_the_contact_may_be_named() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let (added, down) = if groove { (ROUND, 1.0) } else { (-ROUND, -1.0) };
        for depth in [5.000_001, 5.000_005, 5.000_01, 5.01, 6.0, 12.0] {
            let cuts = [along(z + down * depth, 0.0)];
            let (s, ask) = split(&b, faces(&b, z), [&cuts, &[]]);
            assert_eq!(ask.sides[0].len(), 2);
            built(&s, &ask, added, &format!("split {depth} down"));
        }
        // the ball reaches the first split and not the second, which stays an edge
        let cuts = [2.0, 8.0].map(|d| along(z + down * d, 0.0));
        let (s, ask) = split(&b, faces(&b, z), [&cuts, &[]]);
        built(&s, &ask, added, "splits 2 and 8 down");
        let out = run(&s, &ask).unwrap().done.body;
        let stays = p3(0.0, if groove { 5.0 } else { -5.0 }, z + down * 8.0);
        let stays = [stays, p3(0.0, -stays.y, stays.z)];
        assert!(out.edges().any(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            let mid = p + (q - p) * 0.5;
            stays.iter().any(|s| (mid - *s).length() < 1e-6)
        }));
    }
}

/// A wall split along the run and across it, a half of it split along, a slant that ends on the
/// middle's edge and splits that bend: where the splits the ball reaches are joined, the edge
/// along the middle is whole again too.
#[test]
fn a_wall_split_both_ways_is_one_wall() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let ids = faces(&b, z);
        let (added, down) = if groove { (ROUND, 1.0) } else { (-ROUND, -1.0) };
        let at = |depth: f64, slope: f64| along(z + down * depth, -down * slope);
        for depth in [2.0, 5.0, 8.0] {
            let cuts = [at(depth, 0.0), across(2.0)];
            let (s, ask) = split(&b, ids, [&cuts, &[]]);
            assert_eq!(ask.sides[0].len(), 4);
            built(&s, &ask, added, &format!("crossed {depth} down"));
            built(&turned(&s, 1e4), &ask, added, "crossed, turned and far out");
            let half = split(&b, ids, [&[across(2.0)], &[]]);
            let (s, ask) = split_some(half, 0, &at(depth, 0.0), |c| c.iter().all(|p| p.x > 1.0));
            assert_eq!(ask.sides[0].len(), 3);
            built(&s, &ask, added, &format!("a half split {depth} down"));
        }
        let (s, ask) = split(&b, ids, [&[at(0.0, 0.1)], &[]]);
        built(&s, &ask, added, "a slant from the middle's edge");
        let halves = split(&b, ids, [&[across(0.0)], &[]]);
        let bent = split_some(halves, 0, &at(5.5, -0.1), |c| c.iter().all(|p| p.x < 1.0));
        let right = |c: &[Point3]| c.iter().all(|p| p.x > -1.0);
        let (s, ask) = split_some(bent, 0, &at(5.5, 0.05), right);
        assert_eq!(ask.sides[0].len(), 4);
        built(&s, &ask, added, "a split that bends");
    }
}

/// An opening parts a slanting split into two edges between the same two panels, one in the
/// ball's reach and one below it: both go, and the lower one is put back.
#[test]
fn a_split_on_both_sides_of_an_opening_is_one_split() {
    let (b, z) = body(false);
    let c = cut(
        &b,
        &cylinder([0.0, -30.0, 15.0], [0.0, 1.0, 0.0], 1.2, 30.0),
    );
    let ids = faces(&c, z);
    let plain = FullAsk {
        sides: [vec![ids[0]], vec![ids[1]]],
        middle: vec![ids[2]],
    };
    let added = vol(&run(&c, &plain).unwrap().done.body) - vol(&c);
    let (s, ask) = split(&c, ids, [&[along(15.0, 0.05)], &[along(15.0, 0.05)]]);
    built(&s, &ask, added, "a slant through an opening");
}

/// A strip of the wall that is not named is told in one way, whatever is named first: above
/// the contact the panel at the middle is too short, below it the lower panel is not the
/// wall's.
#[test]
fn a_strip_left_out_is_told_in_either_order() {
    let (b, z) = body(false);
    for (depth, reached) in [(2.0, true), (5.0, false), (8.0, false)] {
        let cuts = [along(z - depth, 0.0), along(z - depth - 1.0, 0.0)];
        let (s, mut ask) = split(&b, faces(&b, z), [&cuts, &[]]);
        let low = |c: &[Point3]| c.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
        let find = |z: f64| {
            let mut side = ask.sides[0].iter().copied();
            side.find(|f| (low(&corners(&s, *f)) - z).abs() < 1e-9)
        };
        let [top, strip, foot] = [z - depth, z - depth - 1.0, 0.0].map(|z| find(z).unwrap());
        ask.sides[0].retain(|f| *f != strip);
        let mut other = ask.clone();
        other.sides[0].reverse();
        for ask in [&ask, &other] {
            let e = run(&s, ask).unwrap_err();
            let told = match e {
                FullError::TooShort { face, .. } => reached && face == top,
                FullError::Apart { face } => !reached && face == foot,
                _ => false,
            };
            assert!(told, "{depth}: {e:?}");
        }
    }
}

/// Every short grant on walls that are joined ends as a spent budget, and a stop as a stop.
#[test]
fn every_short_grant_on_a_joined_wall_is_told() {
    let free = Stop::new();
    let (b, z) = body(false);
    let cuts = [along(z - 5.0, 0.05), across(2.0)];
    let (s, ask) = split(&b, faces(&b, z), [&cuts, &[]]);
    let kind = |limit: u64| within(&s, &ask, limit, &free).err().map(|e| e.kind());
    let need = needed(|limit| kind(limit).is_none());
    for limit in (0..need.min(400)).chain((400..need).step_by(97)) {
        let kind = kind(limit);
        assert_eq!(kind, Some(ErrorKind::Exhausted), "{limit} of {need}");
    }
    let set = Stop::new();
    set.set();
    let e = within(&s, &ask, u64::MAX, &set).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

/// `b` with a vertex drawn on the edge through each of `at`.
fn with_vertices(b: &Brep, at: &[Point3]) -> Brep {
    let (doc, mut b) = (Document::default(), b.clone());
    for p in at {
        let edge = b
            .edges()
            .find(|e| {
                let ends = [e.start().point(), e.end().point()];
                let past = ends.map(|q| (*p - q).length()).iter().sum::<f64>();
                past - (ends[1] - ends[0]).length() < 1e-9
            })
            .unwrap();
        let share = (*p - edge.start().point()).length()
            / (edge.end().point() - edge.start().point()).length();
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            panic!("a curve")
        };
        let t = interval.min() + interval.length() * share;
        let (id, mut draft) = (edge.id(), b.clone().into_draft());
        draft.split_edge(id, t).unwrap();
        b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    }
    b
}

/// A vertex drawn on an edge of the part, below the contact, is the part's own: it stays, as
/// itself, whether the splits above it are joined or none is, on the other wall, under the split
/// one, down its end between the ends of two splits, and beside another.
#[test]
fn vertices_that_end_no_split_stay() {
    let (b, z) = body(false);
    let own = [
        p3(0.0, 5.0, 0.0),
        p3(-3.0, 5.0, 0.0),
        p3(4.0, -5.0, 0.0),
        p3(20.0, 5.0, 3.0),
        p3(20.0, -5.0, 8.0),
        p3(20.0, -5.0, 7.0),
    ];
    // two slants from the ball's reach end 10 and 14 down, one on each side of the last two
    let slants = [along(14.5, -0.225), along(12.0, -0.3)];
    let level = |depth: f64| vec![along(z - depth, 0.0)];
    for (cuts, joins) in [
        (vec![], false),
        (level(6.0), false),
        (level(2.0), true),
        (slants.to_vec(), true),
    ] {
        let (s, ask) = split(&b, faces(&b, z), [&cuts, &[]]);
        let s = with_vertices(&s, &own);
        built(&s, &ask, -ROUND, "with vertices of its own");
        let out = run(&s, &ask).unwrap().done;
        for p in own {
            let near = |v: &scx_brep::Vertex<'_>| (v.point() - p).length() < 1e-9;
            let id = s.vertices().find(near).unwrap().id();
            let kept = out.changes.vertices.kept(id);
            assert_eq!(kept.len(), 1, "{p:?} under {} splits, {joins}", cuts.len());
            assert!(near(&out.body.vertex(kept[0]).unwrap()), "{p:?}");
        }
    }
}

/// A vertex on one rim of the middle and none across from it, as a round built before leaves
/// one, or two that are not across from each other: the round is the one without them.
#[test]
fn a_vertex_on_one_rim_divides_no_round() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let ids = faces(&b, z);
        let ask = FullAsk {
            sides: [vec![ids[0]], vec![ids[1]]],
            middle: vec![ids[2]],
        };
        let added = if groove { ROUND } else { -ROUND };
        for at in [
            vec![p3(1.0, -5.0, z)],
            vec![p3(1.0, 5.0, z), p3(-3.0, 5.0, z)],
            vec![p3(1.0, -5.0, z), p3(-3.0, 5.0, z)],
            vec![p3(1.0, -5.0, z), p3(1.0, 5.0, z)],
        ] {
            let s = with_vertices(&b, &at);
            built(&s, &ask, added, &format!("vertices at {at:?}"));
        }
    }
}

/// The panel told as too short is the one that ends above the contact, or the one over it, and
/// not another whose split only happens to lie as deep: on either side, over a round arch, and
/// either of two over one ledge.
#[test]
fn the_panel_told_is_where_the_wall_ends() {
    for side in [1.0, -1.0] {
        let span = |a: f64, b: f64| if side > 0.0 { [a, b] } else { [-b, -a] };
        let block_at = |x: [f64; 2], z: f64| block([x[0], -6.0, -1.0], [x[1], 6.0, z]);
        let ledge = cut(&body(false).0, &block_at(span(5.0, 21.0), 16.0));
        let arch = cut(&body(false).0, &block_at(span(6.0, 14.0), 12.0));
        let arch = cut(
            &arch,
            &cylinder([side * 10.0, -30.0, 12.0], [0.0, 1.0, 0.0], 4.0, 60.0),
        );
        for b in [&ledge, &arch] {
            let halves = split(b, faces(b, 20.0), [&[across(0.0)], &[]]);
            let on = |c: &[Point3], way: f64| c.iter().all(|p| p.x * way > -1e-9);
            let part = split_some(halves, 0, &along(18.0, 0.0), |c| on(c, side));
            let (s, ask) = split_some(part, 0, &along(16.0, 0.0), |c| on(c, -side));
            assert_eq!(ask.sides[0].len(), 4);
            let mut other = ask.clone();
            other.sides[0].reverse();
            for ask in [&ask, &other] {
                let e = run(&s, ask).unwrap_err();
                let FullError::TooShort { face, reaches, .. } = e else {
                    panic!("{e:?}")
                };
                assert!((reaches.mm() - 4.0).abs() < 1e-6, "{reaches:?}");
                assert!(ask.sides[0].contains(&face));
                assert!(on(&corners(&s, face), side), "{side}: {face:?}");
            }
        }
        // both panels over the one ledge end as deep: either is right, the sound part is not
        let cuts = [across(side * 5.0), across(side * 12.0), along(18.0, 0.0)];
        let (s, ask) = split(&ledge, faces(&ledge, 20.0), [&cuts, &[]]);
        let e = run(&s, &ask).unwrap_err();
        let FullError::TooShort { face, reaches, .. } = e else {
            panic!("{e:?}")
        };
        assert!((reaches.mm() - 4.0).abs() < 1e-9);
        let c = corners(&s, face);
        assert!(c.iter().all(|p| p.x * side > 5.0 - 1e-9), "{face:?}");
    }
}

/// The rib `b` with both walls split across the run at `split_at` and 2 down is too short, `reaches`
/// down, and the panel told is the lower one at the place `at` along the run: with the panels
/// and the walls in either order, as it stands and turned.
fn told_at(b: &Brep, split_at: f64, reaches: f64, at: f64) {
    let cuts = [across(split_at), along(18.0, 0.0)];
    let (s, ask) = split(b, faces(b, 20.0), [&cuts, &cuts]);
    assert_eq!(ask.sides.each_ref().map(Vec::len), [4, 4]);
    let mut asks = vec![ask; 4];
    asks[1].sides[0].reverse();
    asks[2].sides.swap(0, 1);
    asks[3].sides[0].rotate_left(1);
    let out = turned(&s, 10.0);
    for ask in &asks {
        for b in [&s, &out] {
            let e = run(b, ask).unwrap_err();
            let FullError::TooShort {
                face, reaches: got, ..
            } = e
            else {
                panic!("{at}: {e:?}")
            };
            assert!(
                (got.mm() - reaches).abs() < 1e-9,
                "{at}: {got:?} for {reaches}"
            );
            let c = corners(&s, face);
            assert!(c.iter().all(|p| p.z < 18.0 + 1e-9), "{at}: {c:?}");
            assert!(
                c.iter().any(|p| p.x < at) && c.iter().any(|p| p.x > at),
                "{at}: {c:?}"
            );
        }
    }
}

/// Of two ledges less than the resolution apart, on either side of the depth the ball needs or
/// both above it, the higher one ends the wall, though the other is the wider.
#[test]
fn the_panel_told_is_over_the_higher_of_two_ledges() {
    for side in [1.0, -1.0] {
        let ledge = |b: &Brep, x: [f64; 2], z: f64| {
            let [a, c] = if side > 0.0 { x } else { [-x[1], -x[0]] };
            cut(b, &block([a, -6.0, -1.0], [c, 6.0, z]))
        };
        for (wide, narrow) in [
            (15.0, 15.000_013),
            (15.000_006, 15.000_013),
            (15.000_009, 15.000_011),
            (15.000_006, 15.000_030),
            (15.000_020, 15.000_025),
        ] {
            let b = ledge(&body(false).0, [-19.0, -1.0], wide);
            let b = ledge(&b, [6.0, 14.0], narrow);
            told_at(&b, 0.0, 20.0 - narrow, side * 10.0);
        }
        let b = ledge(&body(false).0, [-19.0, -1.0], 15.000_025);
        let b = ledge(&b, [6.0, 14.0], 15.000_020);
        told_at(&b, 0.0, 20.0 - 15.000_025, side * -10.0);
    }
}

/// A round arch that comes a hair too near at its crest alone, 0.03 of the run, and is cut
/// short on one side: the panel over the crest is told, with the wall split beside the arch or
/// through it.
#[test]
fn the_panel_told_is_over_the_crest_of_an_arch() {
    for side in [1.0, -1.0] {
        let notch = |b: &Brep, x: [f64; 2], z: f64| {
            let [a, c] = if side > 0.0 { x } else { [-x[1], -x[0]] };
            cut(b, &block([a, -6.0, -1.0], [c, 6.0, z]))
        };
        for z in [12.000_050, 12.000_100] {
            let b = notch(&body(false).0, [7.0, 13.0], z);
            let round = cylinder([side * 10.0, -30.0, z], [0.0, 1.0, 0.0], 3.0, 60.0);
            let b = notch(&cut(&b, &round), [6.0, 9.0], 13.0);
            for split_at in [0.0, side * 9.5] {
                told_at(&b, split_at, 17.0 - z, side * 10.0);
            }
        }
    }
}

/// Finding the panel to tell is paid for before it is done: every grant that is short of it ends
/// as a spent budget.
#[test]
fn every_short_grant_on_a_wall_too_short_is_told() {
    let free = Stop::new();
    let b = cut(&body(false).0, &block([6.0, -6.0, -1.0], [14.0, 6.0, 12.0]));
    let round = cylinder([10.0, -30.0, 12.0], [0.0, 1.0, 0.0], 4.0, 60.0);
    let b = cut(&b, &round);
    let cuts = [across(0.0), along(18.0, 0.0)];
    let (s, ask) = split(&b, faces(&b, 20.0), [&cuts, &[]]);
    let kind = |limit: u64| within(&s, &ask, limit, &free).unwrap_err().kind();
    let need = needed(|limit| kind(limit) != ErrorKind::Exhausted);
    for limit in 0..need {
        assert_eq!(kind(limit), ErrorKind::Exhausted, "{limit} of {need}");
    }
    let e = within(&s, &ask, need, &free).unwrap_err();
    assert!(matches!(e, FullError::TooShort { .. }), "{e:?}");
}

/// A rib whose wall is cut by `n` slants from its top to its foot, all through the contact, or
/// into `n` strips below it.
fn many_cuts(n: u32, slants: bool) -> (Brep, FullAsk) {
    let (b, z) = body(false);
    let place = |k: u32| f64::from(k) / f64::from(n - 1);
    let cuts: Vec<Surface> = (0..n)
        .map(|k| {
            if slants {
                along(15.0 - 2.0 * (-12.0 + 29.0 * place(k)), 2.0)
            } else {
                along(z - 6.0 - 12.0 * place(k), 0.0)
            }
        })
        .collect();
    split(&b, faces(&b, z), [&cuts, &[]])
}

/// The work charged for 32 splits is about twice that for 16, joined and put back, or left where
/// they are. It says nothing of more splits, nor of the time.
#[test]
fn many_splits_are_joined_in_proportion() {
    for slants in [true, false] {
        let work = [16, 32].map(|n| {
            let (s, ask) = many_cuts(n, slants);
            assert_eq!(ask.sides[0].len(), n as usize + 1);
            built(&s, &ask, -ROUND, "many splits");
            run(&s, &ask).unwrap().done.report.work
        });
        assert!(
            work[1] > work[0] && 5 * work[1] < 12 * work[0],
            "slants {slants}: {work:?}"
        );
    }
}
