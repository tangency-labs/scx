// Written for solidcorex. Apache-2.0.
//! Row `PF11620`: `scx_local::move_faces`, the application's Transform Face, takes the rounds in the
//! inside corners of a flat face along, on parts no profile describes: pockets, bosses, a round
//! about a boss, features in the way, the same parts on nets.
//!
//! **Truth.** The part modelled at the size it is moved to, sharp and then rounded, as somebody would
//! have drawn it (the campaign of the pin's #38041). Where its volume is short it is by hand.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, Motion, move_faces};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc_b12::{at, block, cut, cylinder, face_at, fillet, mm, p2, union, vol, with_cx};

/// A part by its size: the move's place and direction, and the part as it is after a move by `d`.
struct Part {
    name: &'static str,
    at: [f64; 3],
    way: [f64; 3],
    made: fn(f64) -> Brep,
}

/// A pocket 30 x 20 in a block 50 x 40 x 25, its floor at 13 less `down`, its wall at x = 40 out by
/// `out`; its uprights rounded by `up` and its floor's edges by `foot`.
fn pocket(down: f64, out: f64, up: f64, foot: f64) -> Brep {
    let (z, x) = (13.0 - down, 40.0 + out);
    let mut b = cut(
        &block([0.0; 3], [50.0, 40.0, 25.0]),
        &block([10.0, 10.0, z], [x - 10.0, 20.0, 20.0]),
    );
    if up > 0.0 {
        let mid = (z + 25.0) / 2.0;
        let edges = [[10.0, 10.0], [x, 10.0], [x, 30.0], [10.0, 30.0]].map(|[x, y]| [x, y, mid]);
        b = fillet(&b, &edges, up);
    }
    let c = f64::midpoint(10.0, x);
    let edges = [[c, 10.0, z], [c, 30.0, z], [10.0, 20.0, z], [x, 20.0, z]];
    fillet(&b, &edges, foot)
}

/// A boss 20 x 14 and 12 high on a plate 60 x 40 x 10, the plate's top up by `rise`, the boss's side
/// at x = 40 out by `out`; its uprights rounded by `up` and its foot by `foot`.
fn boss(rise: f64, out: f64, up: f64, foot: f64) -> Brep {
    let (z, x) = (10.0 + rise, 40.0 + out);
    let mut b = union(
        &block([0.0; 3], [60.0, 40.0, z]),
        &block([20.0, 13.0, 5.0], [x - 20.0, 14.0, 17.0]),
    );
    if up > 0.0 {
        let mid = f64::midpoint(z, 22.0);
        let edges = [[20.0, 13.0], [x, 13.0], [x, 27.0], [20.0, 27.0]].map(|[x, y]| [x, y, mid]);
        b = fillet(&b, &edges, up);
    }
    let c = f64::midpoint(20.0, x);
    let edges = [[c, 13.0, z], [c, 27.0, z], [20.0, 20.0, z], [x, 20.0, z]];
    fillet(&b, &edges, foot)
}

/// A round boss of radius 9 on a plate, its foot rounded by 2, the plate's top up by `d`.
fn round_boss(d: f64) -> Brep {
    let b = union(
        &block([-25.0, -25.0, 0.0], [50.0, 50.0, 10.0 + d]),
        &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 9.0, 20.0),
    );
    fillet(&b, &[[0.0, -9.0, 10.0 + d]], 2.0)
}

/// A blind bore of radius 9 with its floor's edge rounded by 2, the floor up by `d`.
fn blind_bore(d: f64) -> Brep {
    let b = cut(
        &block([-25.0, -25.0, 0.0], [50.0, 50.0, 25.0]),
        &cylinder([0.0, 0.0, 10.0 + d], [0.0, 0.0, 1.0], 9.0, 20.0),
    );
    fillet(&b, &[[0.0, -9.0, 10.0 + d]], 2.0)
}

/// A plate with a wall along its back out by `d`, and in front of it a pin 6 high (`pin`) or a hole
/// through, 2.45 from the wall before it moves; the wall's foot rounded by 2.
fn over(d: f64, pin: bool) -> Brep {
    let b = union(
        &block([0.0, -30.0, 0.0], [20.0, 30.0, 12.0]),
        &block([0.0, -10.0 - d, 12.0], [20.0, 10.0 + d, 9.0]),
    );
    let tool = |z: f64, h: f64| cylinder([10.0, -12.45, z], [0.0, 0.0, 1.0], 0.4, h);
    let b = fillet(&b, &[[1.0, -10.0 - d, 12.0]], 2.0);
    if pin {
        union(&b, &tool(10.0, 8.0))
    } else {
        cut(&b, &tool(-1.0, 14.0))
    }
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const RIGHT: [f64; 3] = [1.0, 0.0, 0.0];

fn parts() -> Vec<Part> {
    let part = |name, at, way, made| Part {
        name,
        at,
        way,
        made,
    };
    vec![
        part("pocket floor", [25.0, 20.0, 13.0], UP, |d| {
            pocket(-d, 0.0, 0.0, 2.0)
        }),
        part(
            "pocket floor, round uprights",
            [25.0, 20.0, 13.0],
            UP,
            |d| pocket(-d, 0.0, 4.0, 2.0),
        ),
        part(
            "pocket floor, equal uprights",
            [25.0, 20.0, 13.0],
            UP,
            |d| pocket(-d, 0.0, 2.0, 2.0),
        ),
        part("pocket wall", [40.0, 20.0, 20.0], RIGHT, |d| {
            pocket(0.0, d, 0.0, 2.0)
        }),
        part(
            "pocket wall, round uprights",
            [40.0, 20.0, 20.0],
            RIGHT,
            |d| pocket(0.0, d, 4.0, 2.0),
        ),
        part("plate under a boss", [5.0, 5.0, 10.0], UP, |d| {
            boss(d, 0.0, 0.0, 2.0)
        }),
        part(
            "plate under a boss, round uprights",
            [5.0, 5.0, 10.0],
            UP,
            |d| boss(d, 0.0, 3.0, 2.0),
        ),
        part("boss wall", [40.0, 20.0, 18.0], RIGHT, |d| {
            boss(0.0, d, 0.0, 2.0)
        }),
        part(
            "boss wall, round uprights",
            [40.0, 20.0, 18.0],
            RIGHT,
            |d| boss(0.0, d, 3.0, 2.0),
        ),
        part(
            "plate under a round boss",
            [20.0, 20.0, 10.0],
            UP,
            round_boss,
        ),
        part("floor of a bore", [0.0, 0.0, 10.0], UP, blind_bore),
        part(
            "wall over a hole",
            [1.0, -10.0, 18.0],
            [0.0, -1.0, 0.0],
            |d| over(d, false),
        ),
        part(
            "wall over a pin",
            [1.0, -10.0, 18.0],
            [0.0, -1.0, 0.0],
            |d| over(d, true),
        ),
    ]
}

/// `b` with every plane and cylinder, or every plane alone, written as a net.
fn on_nets(b: &Brep, take: fn(&Surface) -> bool) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let taken = b.faces().filter(|f| take(f.surface()));
    let faces: Vec<FaceId> = taken.map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn sound(b: &Brep, want: f64) -> bool {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    report.list.is_empty() && report.class == Class::Solid && (vol(b) - want).abs() <= 1e-7 * want
}

/// Every part moved in and out, as it is, with its planes on nets and with every face on one. The
/// wall over a hole or a pin takes its round along until the round reaches it, and is refused from
/// there on. A round about an axis on a net is not read as one, so a part with such a round may be
/// refused; none is given back wrong.
#[test]
fn a_flat_face_takes_the_rounds_in_its_corners_along() {
    let mut bad = Vec::new();
    for part in parts() {
        let plain = (part.made)(0.0);
        let planes = on_nets(&plain, |s| matches!(s, Surface::Plane(_)));
        let all = on_nets(&plain, |_| true);
        for (kind, was) in [("plain", plain), ("planes", planes), ("all", all)] {
            let face = face_at(&was, part.at);
            let way = Vec3::new(part.way[0], part.way[1], part.way[2]);
            for d in [-4.0, -1.5, -0.5, 0.25, 1.0, 2.6, 4.0] {
                let want = vol(&(part.made)(d));
                let reached = part.name.starts_with("wall over") && d >= 1.0;
                match with_cx(|cx| move_faces(&was, &[face], Motion::Translate(way * d), cx)) {
                    Ok(done) if !reached && sound(&done.body, want) => {}
                    Ok(done) => {
                        let got = vol(&done.body);
                        bad.push(format!("{} {kind} by {d}: {got} not {want}", part.name));
                    }
                    Err(_) if reached || kind == "all" => {}
                    Err(e) => bad.push(format!("{} {kind} by {d}: {e}", part.name)),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The round on an outside edge stays (the pin's
/// `a_round_on_an_outside_edge_stays_where_a_face_moves_beside_it`): the plate's top up 3 takes the
/// round about the boss along, and stands off the one on its edge by a step as wide as that round.
#[test]
fn a_round_on_an_outside_edge_stays_beside_one_that_goes() {
    let (r, d) = (0.8, 3.0);
    let b = union(
        &block([-15.0, -15.0, -10.0], [30.0, 30.0, 10.0]),
        &cylinder([0.0, 0.0, -2.0], [0.0, 0.0, 1.0], 3.0, 8.0),
    );
    let b = fillet(&fillet(&b, &[[0.0, 3.0, 0.0]], r), &[[15.0, 0.0, 0.0]], r);
    let top = face_at(&b, [-10.0, 0.0, 0.0]);
    let by = Motion::Translate(Vec3::new(0.0, 0.0, d));
    let done = with_cx(|cx| move_faces(&b, &[top], by, cx)).unwrap();
    let corner = (1.0 - PI / 4.0) * r * r;
    let centroid = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let want =
        900.0 * (10.0 + d) + 9.0 * PI * (6.0 - d) + corner * (2.0 * PI * (3.0 + centroid) - 30.0)
            - 30.0 * r * d;
    assert!(sound(&done.body, want), "{} not {want}", vol(&done.body));
}

const fn on_net(f: &scx_brep::Face<'_>) -> bool {
    matches!(f.surface(), Surface::Nurbs(_))
}

/// t2 1381D: a pocket's floor goes out through the back, and what is left of its rounds is a ledge about
/// the hole. With nets and promotion off no plane is handed back for one: each is on its net again (issue
/// #1252); the walls of the way out are new faces, on planes. The floor of a round bore, whose round no
/// space is swept beside, is refused as on main; on nets and with either setting it is no other body.
#[test]
fn a_floor_out_through_the_back_hands_back_no_plane_for_a_net() {
    let floors = [
        (pocket(0.0, 0.0, 0.0, 2.0), [25.0, 20.0, 13.0], Some(5408.0)),
        (pocket(0.0, 0.0, 2.0, 2.0), [25.0, 20.0, 13.0], Some(5408.0)),
        (blind_bore(0.0), [0.0, 0.0, 10.0], None),
    ];
    for (plain, at, less) in floors {
        let floor = face_at(&plain, at);
        let planes = on_nets(&plain, |s| matches!(s, Surface::Plane(_)));
        // A ball in a corner on a net is not read as one: no round could go along, and none has to.
        let all = on_nets(&plain, |_| true);
        for (nets, was) in [(false, &plain), (true, &planes), (true, &all)] {
            for (kept, d) in [(false, 14.0), (false, 17.0), (true, 14.0), (true, 17.0)] {
                let name = format!("{at:?} nets {nets} kept {kept} by {d}");
                let settings = Settings::new().with_geometry_promotion_disabled(kept);
                let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let by = Motion::Translate(Vec3::new(0.0, 0.0, -d));
                match (move_faces(was, &[floor], by, &mut cx), less) {
                    (Ok(done), Some(less)) => {
                        let want = vol(&plain) - less;
                        assert!(sound(&done.body, want), "{name}: {}", vol(&done.body));
                        for f in was.faces().filter(|f| kept && on_net(f)) {
                            let left = done.changes.faces.kept(f.id());
                            let mut left = left.iter().filter_map(|g| done.body.face(*g));
                            assert!(left.all(|g| on_net(&g)), "{name}: {:?}", f.id());
                        }
                    }
                    (Err(LocalError::Refused(_)), None) => {}
                    (made, _) => panic!("{name}: {:?}", made.map(|d| vol(&d.body))),
                }
            }
        }
    }
}

/// A rib whose wall turns by 5e-5 halfway, its foot rounded: the two rounds meet in a ridge, not
/// smoothly, so the one half's wall does not take the other half's round off its own wall.
#[test]
fn a_round_past_a_ridge_is_not_taken_along() {
    let turn = 5.0e-5;
    let far = 30.0 + 30.0 * turn;
    let outline = [
        [0.0, 30.0],
        [30.0, 30.0],
        [60.0, far],
        [60.0, 40.0],
        [0.0, 40.0],
    ];
    let sides = (0..5)
        .map(|i| {
            let ([a, b], [c, d]) = (outline[i], outline[(i + 1) % 5]);
            Segment::line(p2(a, b), p2(c, d))
        })
        .collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(mm(5.0), mm(22.0));
    let rib = with_cx(|cx| extrude(&region, &at([0.0; 3]), span, cx)).unwrap();
    let b = union(&block([0.0; 3], [60.0, 40.0, 10.0]), &rib.body);
    let b = fillet(
        &b,
        &[[15.0, 30.0, 10.0], [45.0, 30.0 + 15.0 * turn, 10.0]],
        2.0,
    );
    let wall = face_at(&b, [15.0, 30.0, 18.0]);
    let other = face_at(&b, [45.0, 30.0 + 15.0 * turn, 18.0]);
    let rounds: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(rounds.len(), 2);
    let beside = |w: FaceId| {
        let uses: Vec<FaceId> = (b.face(w).unwrap().uses())
            .flat_map(|u| u.edge().fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        *rounds.iter().find(|r| uses.contains(r)).unwrap()
    };
    let theirs = beside(other);
    assert_ne!(theirs, beside(wall));
    for d in [-1.0, -0.001, 0.001, 1.0] {
        let by = Motion::Translate(Vec3::new(0.0, d, 0.0));
        match with_cx(|cx| move_faces(&b, &[wall], by, cx)) {
            Ok(done) => {
                assert!(sound(&done.body, vol(&done.body)), "by {d}");
                for f in [other, theirs] {
                    let (now, was) = (done.body.face(f).unwrap(), b.face(f).unwrap());
                    assert_eq!(now.surface(), was.surface(), "by {d}");
                }
            }
            Err(LocalError::Refused(_)) => {}
            Err(e) => panic!("by {d}: {e}"),
        }
    }
}

/// A rib shorter than the side it stands on: the round at its foot ends at the rib's top, or under a
/// shelf over the rib, and the side goes on above it. The side and the rib's wall, in and out, take the
/// round along, on one side of the rib or on both. The volumes are by hand: the boxes, and
/// `(1 - pi/4) r^2` along each round.
#[test]
fn a_round_that_ends_below_the_moved_sides_edge_goes_along() {
    let (r, high) = (1.5, 7.0);
    let one = (1.0 - PI / 4.0) * r * r * high;
    for shelf in [false, true] {
        for both in [false, true] {
            let mut b = union(
                &block([0.0; 3], [60.0, 14.0, 18.0]),
                &block([25.0, 13.0, 0.0], [8.0, 8.0, high]),
            );
            if shelf {
                b = union(&b, &block([15.0, 13.0, high], [28.0, 8.0, 5.0]));
            }
            let feet = [[33.0, 14.0, 3.0], [25.0, 14.0, 3.0]];
            let b = fillet(&b, &feet[..if both { 2 } else { 1 }], r);
            let rounds = if both { 2.0 * one } else { one };
            let over = if shelf { 28.0 * 5.0 } else { 0.0 };
            // The side up to y, the rib's wall at x.
            let want =
                |y: f64, x: f64| 60.0 * 18.0 * y + ((x - 25.0) * high + over) * (21.0 - y) + rounds;
            let (side, wall) = (
                face_at(&b, [5.0, 14.0, 9.0]),
                face_at(&b, [33.0, 20.0, 3.0]),
            );
            for d in [-4.0, -1.5, -0.2, 0.001, 0.8, 1.5, 4.0] {
                let faces = [
                    (side, Vec3::new(0.0, d, 0.0), want(14.0 + d, 33.0)),
                    (wall, Vec3::new(d, 0.0, 0.0), want(14.0, 33.0 + d)),
                ];
                for (f, by, want) in faces {
                    let name = format!("shelf {shelf}, both {both}, {f:?} by {d}");
                    let done = with_cx(|cx| move_faces(&b, &[f], Motion::Translate(by), cx));
                    let done = done.unwrap_or_else(|e| panic!("{name}: {e}"));
                    let got = vol(&done.body);
                    assert!(sound(&done.body, want), "{name}: {got} not {want}");
                    assert_eq!(done.body.faces().len(), b.faces().len(), "{name}");
                }
            }
        }
    }
}
