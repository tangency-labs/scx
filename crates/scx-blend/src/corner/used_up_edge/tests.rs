// Written for solidcorex. Apache-2.0.
//! The choice between the two ends, the history a mitre gets, and what the walks cost.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::UnitVec3;
use scx_surface::{Cylinder, Plane};

use super::*;

fn unit(v: Vec3) -> UnitVec3 {
    v.normalized().unwrap()
}

fn frame(origin: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(origin, z, x).unwrap()
}

/// The corner `x, y >= 0` over the plane `z = 0.2 x`, 10 on its two edges and 3 on the upright one, its
/// walls ending on a plane `end` above that one.
fn uneven(end: f64) -> Option<Past> {
    let tilt = 1.04_f64.sqrt();
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let along = [unit(x + z * 0.2).as_vec(), y];
    let rim = Rim {
        vertex: VertexId::from_raw(0),
        wall: EdgeId::from_raw(0),
        plane: FaceId::from_raw(0),
        up: z,
        along,
        pair: [EdgeId::from_raw(1), EdgeId::from_raw(2)],
        radii: [10.0, 3.0],
        // the rails of the walls y = 0 and x = 0
        setbacks: [10.0 * tilt, 10.0 * tilt + 2.0],
        crossing: [10.0, 10.0],
    };
    let at = Point3::new(0.0, 0.0, end);
    let normal = unit(z - x * 0.2);
    let face = Surface::Plane(Plane::new(frame(at, normal.as_vec(), y)));
    rim.past(
        Point3::new(0.0, 0.0, 0.0),
        &face,
        (at, normal.as_vec()),
        1e-5,
    )
}

/// Between the two rails one wall still carries the ball, so the mitre alone is no end there.
#[test]
fn the_mitre_alone_is_chosen_only_where_neither_wall_is_left() {
    let near = 10.0 * 1.04_f64.sqrt();
    for end in [9.0, 10.0, near - 1e-6] {
        assert_eq!(uneven(end), Some(Past::Mitre), "{end}");
    }
    for end in [near + 1e-6, 10.5, 11.2, 12.0, near + 2.0 - 1e-6, 12.5] {
        assert!(matches!(uneven(end), Some(Past::Wedge(_))), "{end}");
    }
}

/// A line runs into the open of a bore, and never into that of a round bar through its far side.
#[test]
fn only_a_bore_is_open_behind_its_wall() {
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let wall = Surface::Cylinder(
        Cylinder::new(
            frame(Point3::new(0.0, 0.0, 0.0), z, x),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let bore = open_behind(
        &wall,
        (Point3::new(-5.0, 0.0, 0.0), x),
        Point3::new(-9.0, 0.0, 0.0),
        x,
    );
    assert_eq!(bore, Some([4.0, 14.0]));
    let bar = open_behind(
        &wall,
        (Point3::new(5.0, 0.0, 0.0), x),
        Point3::new(-1.0, 0.0, 0.0),
        x,
    );
    assert_eq!(bar, None);
}

/// A block with two top edges rounded, what that pass made and changed, and the corner between them.
fn rounded() -> (Blended, UsedUp, FaceId) {
    let p = |x, y, z| Point3::new(x, y, z);
    let corners = [
        p(0.0, 0.0, 9.0),
        p(9.0, 0.0, 9.0),
        p(9.0, 9.0, 9.0),
        p(0.0, 9.0, 9.0),
        p(0.0, 0.0, 0.0),
        p(9.0, 0.0, 0.0),
        p(9.0, 9.0, 0.0),
        p(0.0, 9.0, 0.0),
    ];
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [0, 4, 5, 1],
        [1, 5, 6, 2],
        [2, 6, 7, 3],
        [3, 7, 4, 0],
    ];
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let block = scx_make::polyhedron(&corners, &rings, &mut cx)
        .unwrap()
        .body;
    let at = |q: Point3| {
        let mut v = block.vertices().filter(|v| (v.point() - q).length() < 1e-6);
        v.next().unwrap().id()
    };
    let between = |a: Point3, b: Point3| {
        let (a, b) = (at(a), at(b));
        let mut e = block
            .edges()
            .filter(|e| e.ends() == [a, b] || e.ends() == [b, a]);
        e.next().unwrap().id()
    };
    let face = |on: &dyn Fn(Point3) -> bool| {
        let mut f = block.faces().filter(|f| {
            f.uses()
                .flat_map(|u| block.edge(u.record().edge).unwrap().ends())
                .all(|v| on(block.vertex(v).unwrap().point()))
        });
        f.next().unwrap().id()
    };
    let pair = [
        between(corners[0], corners[1]),
        between(corners[0], corners[3]),
    ];
    let asks = [BlendAsk {
        edges: pair.to_vec(),
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let used = UsedUp {
        wall: between(corners[0], corners[4]),
        pair,
        radius: 2.0,
        // the wall the mitre's foot lies on stands for the end face
        end: face(&|p| p.x < 1e-6),
        plane: face(&|p| p.z > 9.0 - 1e-6),
        vertex: at(corners[0]),
        past: Past::Mitre,
    };
    let far = face(&|p| p.x > 9.0 - 1e-6);
    (
        blend_once(&block, &asks, &BlendOptions::default(), &mut cx).unwrap(),
        used,
        far,
    )
}

/// The mitre comes from the wall edge beside what it came from, in the one sorted entry it has.
#[test]
fn a_mitre_keeps_its_place_and_its_origins_in_the_history() {
    let (first, used, _) = rounded();
    let mut changes = first.done.changes.clone();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = FirstPass::read(&changes, &first.made, &[&used], &mut budget, &stop).unwrap();
    let found = mitre(&used, &first.done.body, &read, &mut budget, &stop).unwrap();
    let from = |c: &Changes| {
        let mut all = c.edges.created.iter().filter(|(e, _)| *e == found);
        let one = all.next().map(|(_, o)| o.as_slice().to_vec());
        assert!(all.next().is_none(), "one entry");
        one.unwrap_or_default()
    };
    let before = from(&changes);
    stands_for(&mut changes, found, &used);
    let after = from(&changes);
    for of in [Origin::Edge(used.wall), Origin::Vertex(used.vertex)] {
        assert!(after.contains(&of), "{after:?}");
    }
    let kept = |o: &&Origin| **o != Origin::Free;
    assert!(
        before.iter().filter(kept).all(|o| after.contains(o)),
        "{before:?}, {after:?}"
    );
    let ids: Vec<EdgeId> = changes.edges.created.iter().map(|(e, _)| *e).collect();
    assert!(ids.is_sorted_by(|a, b| a < b), "{ids:?}");
}

/// `walk` at every grant under its cost, at it, and stopped.
fn paid_for<T>(what: &str, walk: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) {
    let mut all = Budget::unlimited();
    let hits = walk(&mut all, &Stop::new()).err().map(|e| e.name());
    let cost = all.used();
    assert!(cost > 0, "{what}");
    let halted = |budget: &mut Budget, stop: &Stop| match walk(budget, stop) {
        Ok(_) => panic!("{what}: finished"),
        Err(e) => e.kind(),
    };
    for grant in (0..cost)
        .step_by((cost as usize / 200).max(1))
        .chain([cost - 1])
    {
        let kind = halted(&mut Budget::new(grant), &Stop::new());
        assert_eq!(kind, ErrorKind::Exhausted, "{what}: {grant} of {cost}");
    }
    let exact = walk(&mut Budget::new(cost), &Stop::new());
    assert_eq!(exact.err().map(|e| e.name()), hits, "{what}");
    let stop = Stop::new();
    stop.set();
    let kind = halted(&mut Budget::unlimited(), &stop);
    assert_eq!(kind, ErrorKind::Cancelled, "{what}");
}

/// Every walk is paid for by the item and polls the stop with each, the misses too.
#[test]
fn the_walks_are_paid_for() {
    let (first, used, far) = rounded();
    let body = &first.done.body;
    let changes = &first.done.changes;
    let free = || (Budget::unlimited(), Stop::new());
    let many: Vec<MadeFace> = first.made.iter().cycle().take(1000).cloned().collect();
    paid_for("the lists of the first pass", |b, s| {
        FirstPass::read(changes, &many, &[&used], b, s)
    });
    let (mut b, s) = free();
    FirstPass::read(changes, &many, &[&used], &mut b, &s).unwrap();
    assert!(b.used() >= 1000);

    // the mitre is looked at last thing: its foot is not on this end face
    let miss = UsedUp {
        end: far,
        ..used.clone()
    };
    let read = FirstPass::read(changes, &first.made, &[&used, &miss], &mut b, &s).unwrap();
    paid_for("the mitre", |b, s| mitre(&used, body, &read, b, s));
    let (mut b, s) = free();
    let refused = mitre(&miss, body, &read, &mut b, &s).unwrap_err();
    assert!(matches!(
        refused,
        InsertError::RollRefused {
            why: RollRefusedWhy::NoArc,
            ..
        }
    ));
    paid_for("no mitre", |b, s| mitre(&miss, body, &read, b, s));

    let all: BTreeSet<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    let (mut b, s) = free();
    assert_eq!(joints(body, &all, &mut b, &s).unwrap(), []);
    assert!(b.used() as usize > all.len());
    paid_for("no joint", |b, s| joints(body, &all, b, s));

    // a set is made once, however many corners stand on its face
    let read_for = |n: usize| {
        let (mut b, s) = free();
        FirstPass::read(changes, &first.made, &vec![&used; n], &mut b, &s).unwrap();
        b.used()
    };
    assert_eq!(read_for(1000) - read_for(1), 2 * 999);

    let corners = vec![used.clone(); 1000];
    paid_for("the corners", |b, s| parted(&corners, b, s));
    let walls = BTreeMap::from([(used.wall, used.vertex)]);
    let made: Vec<_> = (0..1000)
        .map(|e| (EdgeId::from_raw(e), Origins::new(vec![Origin::Free])))
        .collect();
    paid_for("the created edges", |b, s| {
        from_walls(body, made.iter(), &walls, b, s)
    });
}

/// A stop set while a long list is read ends the read there, not at the list's end.
#[test]
fn a_stop_ends_a_walk_part_way() {
    let (first, used, _) = rounded();
    // the list sets the stop itself as its entry 64 is read
    let at = |i: u32, stop: &Stop| {
        if i == 64 {
            stop.set();
        }
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let faces = (0..1000).inspect(|&i| at(i, &stop)).map(FaceId::from_raw);
    let ended = set_of(faces, &mut budget, &stop).unwrap_err();
    assert_eq!(ended.kind(), ErrorKind::Cancelled);
    assert_eq!(budget.used(), 64);

    let walls = BTreeMap::from([(used.wall, used.vertex)]);
    let made: Vec<_> = (0..1000)
        .map(|e| (EdgeId::from_raw(e), Origins::new(vec![Origin::Free])))
        .collect();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = (0..).zip(&made).inspect(|&(i, _)| at(i, &stop));
    let read = read.map(|(_, x)| x);
    let ended = from_walls(&first.done.body, read, &walls, &mut budget, &stop).unwrap_err();
    assert_eq!(ended.kind(), ErrorKind::Cancelled);
    // one for the wall, then each edge and its origins
    let each = 1 + made[0].1.as_slice().len() as u64;
    assert_eq!(budget.used(), 1 + 64 * each);
}

/// The corner of [`uneven`] on a block 40 wide, its walls `end` high.
fn uneven_block(end: f64) -> (Brep, [BlendAsk; 2]) {
    let p = |x: f64, y: f64, up: f64| Point3::new(x, y, 0.2 * x + up);
    let foot = [[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]];
    let corners = [end, 0.0].map(|up| foot.map(|[x, y]| p(x, y, up))).concat();
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [0, 4, 5, 1],
        [1, 5, 6, 2],
        [2, 6, 7, 3],
        [3, 7, 4, 0],
    ];
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let block = scx_make::polyhedron(&corners, &rings, &mut cx)
        .unwrap()
        .body;
    let between = |a: Point3, b: Point3| {
        let is = |v, q: Point3| (block.vertex(v).unwrap().point() - q).length() < 1e-6;
        let mut e = block.edges().filter(|e| {
            let [s, t] = e.ends();
            is(s, a) && is(t, b) || is(s, b) && is(t, a)
        });
        e.next().unwrap().id()
    };
    let [o, x, y, up] = [p(0.0, 0.0, 0.0), corners[5], corners[7], corners[0]];
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(vec![between(o, x), between(o, y)], 10.0),
        ask(vec![between(o, up)], 3.0),
    ];
    (block, asks)
}

/// `run` at each of `grants` under its cost and at it: whatever it answers, a meter round it reads what
/// it took from the budget it was given. Its work, and what it made with all it asks for.
fn metered_whole<T>(
    what: &str,
    grants: u64,
    run: impl Fn(&mut Cx<'_>, &mut Budget) -> Result<T, InsertError>,
) -> (u64, Result<T, InsertError>) {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let at = |grant: u64| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(grant);
        let made = run(&mut cx, &mut budget);
        assert_eq!(scratch.charged(), budget.used(), "{what} at {grant}");
        (budget.used(), made)
    };
    let (cost, made) = at(u64::MAX);
    assert!(cost > 0, "{what}");
    let each = (cost / grants).max(1) as usize;
    for grant in (0..cost).step_by(each).chain([cost - 1]) {
        let (_, short) = at(grant);
        let kind = short.err().map(|e| e.kind());
        assert_eq!(kind, Some(ErrorKind::Exhausted), "{what} at {grant}");
    }
    assert_eq!(at(cost).1.is_ok(), made.is_ok(), "{what}");
    (cost, made)
}

/// What the walks take is noted once, on success, on a late miss and on a short grant, beside what the
/// steps between them note themselves, and is in the report.
#[test]
fn a_meter_round_the_blend_reads_the_walks() {
    let (first, used, far) = rounded();
    let all = [used.clone()];
    let (cost, made) = metered_whole("the mitre's corner", 200, |cx, budget| {
        filled(first.clone(), &all, cx, budget)
    });
    let filled_first = made.unwrap().0;
    let works = |b: &Blended| b.done.report.work;
    assert_eq!(works(&filled_first) - works(&first), cost);

    let missed = [UsedUp {
        end: far,
        ..used.clone()
    }];
    let (_, made) = metered_whole("a late miss", 200, |cx, budget| {
        filled(first.clone(), &missed, cx, budget)
    });
    assert_eq!(made.err().map(|e| e.name()), Some("blend_roll_refused"));

    let (cost, made) = metered_whole("the mitres' look-up", 200, |cx, budget| {
        mitres(&filled_first.done, &all, cx, budget)
    });
    let found = made.unwrap();
    assert!(cost > filled_first.done.changes.edges.created.len() as u64);
    // on this block some of the wall edge is left, listed before the mitre
    let of_wall = &found[&used.vertex];
    assert_eq!((of_wall.len(), of_wall[0]), (2, used.wall));
}

/// The same through a whole blend, by the mitre alone and by a wedge: the report's work is what a
/// meter round it reads.
#[test]
fn the_report_has_the_work_a_meter_reads() {
    for end in [9.0, 11.2] {
        let (block, asks) = uneven_block(end);
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        let done = cx
            .metered(&mut budget, |cx| {
                blend_once(&block, &asks, &BlendOptions::default(), cx)
            })
            .unwrap();
        assert_eq!(budget.used(), done.done.report.work, "{end}");
    }
}
