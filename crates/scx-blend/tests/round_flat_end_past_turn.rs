// Written for solidcorex. Apache-2.0.
//! A round that ends on the tangent plane of a curved end face, and whose edge turns close to that end
//! (#3729).
//!
//! The plate is that of [`super::chamfer_split_edge_end`]: 30 high, its lower outline from `(0, 0)` to a
//! joint at `(a, 0)` and on to the far side, closed by an arc of 6.5 about `(-2.5, 6)`. The arc's tangent
//! at `(0, 0)` runs along `x = 2.4 y`, so a round of the default end takes what lies at `x > 2.4 y`. That
//! plane was forgotten past the joint. Carried on it ends the next piece too, as long as it leads away
//! from that edge: up to a turn by `atan(1 / 2.4)`, 22.62 degrees. From there on it is refused as soon as
//! it comes to the joint.
//!
//! What a round takes is summed from the outline: along the line at `t` from each piece, the length
//! between its mitre, its far end and the plane, times `r - sqrt(2 r t - t^2)`, over `t`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, EndStyle, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, Event, NoTrace, NotHonoured, PlainCx, Scratch, Settings, Trace, Warning, WarningKind,
};
use scx_brep::{Brep, Document, EdgeId, Entity, VertexId};
use scx_check::Scope;
use scx_make::{Span, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::chamfer_split_edge_end::{BOTH, Plate, mm, outline};
use super::plan::as_nurbs;

use std::sync::atomic::{AtomicUsize, Ordering};

/// The far side of the plate.
const FAR: f64 = 5.0;

/// What a round of `r` takes along the two pieces of `line`: with the plane `x = 2.4 y` carried on past the
/// joint, or dropped there.
fn taken(line: &[Point2], r: f64, carried: bool) -> f64 {
    const N: u32 = 20_000;
    let a = line[1].x;
    let v = line[line.len() - 1] - line[1];
    let u = v * (1.0 / v.length());
    let lean = u.y / (1.0 + u.x);
    let h = r / f64::from(N);
    let mut sum = 0.0;
    for i in 0..N {
        let t = (f64::from(i) + 0.5) * h;
        let first = (a - lean * t - 2.4 * t).max(0.0);
        // on the second piece at `s` from the joint: the far side, and the plane
        let o = line[1] + Vec2::new(-u.y, u.x) * t;
        let (mut from, mut to) = (lean * t, (FAR - o.x) / u.x);
        let (grow, at) = (u.x - 2.4 * u.y, o.x - 2.4 * o.y);
        if carried && grow > 0.0 {
            from = from.max(-at / grow);
        } else if carried {
            to = to.min(-at / grow);
        }
        sum += (first + (to - from).max(0.0)) * (r - (2.0 * r * t - t * t).sqrt());
    }
    sum * h
}

/// The radius at which the plane just comes to the joint at `a`, before a turn of `slope`.
fn comes_to_joint(a: f64, slope: f64) -> f64 {
    a / (2.4 + fmath::tan(0.5 * fmath::atan2(slope, 1.0)))
}

/// What the round takes, and what is said of it.
fn rounded(
    body: &Brep,
    edges: &[EdgeId],
    (r, ends): (f64, EndStyle),
    surface_extension: SurfaceExtension,
    proofs: Proofs,
) -> Result<(f64, Vec<Warning>), InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        surface_extension,
        ends,
        ..BlendOptions::default()
    };
    let done = blend_with(body, &[ask], &opts, &mut cx)?.done;
    let checked = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(checked.list.is_empty(), "{r}: {:?}", checked.list);
    let vol = |b: &Brep| {
        volume(
            b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    Ok((vol(body) - vol(&done.body), done.report.warnings))
}

/// The default end, stopped at the ends of the picks.
fn stopped(plate: &Plate, r: f64, proofs: Proofs) -> Result<f64, InsertError> {
    let at = (r, EndStyle::Square);
    rounded(
        &plate.body,
        &plate.edges,
        at,
        SurfaceExtension::Tangent,
        proofs,
    )
    .map(|x| x.0)
}

fn low_vertex(body: &Brep, x: f64, y: f64) -> VertexId {
    let near = |p: Point3| fmath::hypot(p.x - x, p.y - y) < 1e-6 && p.z.abs() < 1e-6;
    body.vertices().find(|v| near(v.point())).unwrap().id()
}

/// The planes a round says were dropped: the edge, the round's end, the joint and how deep.
fn dropped(said: &[Warning]) -> Vec<(Entity, VertexId, VertexId, f64)> {
    said.iter()
        .filter_map(|w| match w.kind {
            WarningKind::PickNotHonoured {
                why: NotHonoured::EndPlaneDropped { vertex, joint, by },
            } => Some((w.entity, vertex, joint, by.mm())),
            _ => None,
        })
        .collect()
}

/// The issue's rows. Stopped at its ends the round takes what the plane leaves of both pieces; by the rule
/// before it takes what it took, and says that the plane was dropped.
#[test]
fn the_plane_goes_on_past_a_turn() {
    for (slope, r, new, old) in [
        (0.2, 2.0, 3.324_547, 3.535_596),
        (0.2, 4.0, 9.380_781, 12.959_393),
        (-0.3, 4.0, 11.195_618, 12.603_802),
    ] {
        for (seam, mirror) in [(0.0, false), (200.0, false), (35.127, true)] {
            let mut plate = Plate::new(outline(&[2.0], slope), seam, mirror);
            for (carried, by_hand) in [(true, new), (false, old)] {
                let sum = taken(&plate.line, r, carried);
                assert!((sum - by_hand).abs() < 1e-5, "{slope}, {r}: {sum}");
            }
            for proofs in BOTH {
                plate.edges.reverse();
                let got = stopped(&plate, r, proofs).unwrap();
                assert!((got - new).abs() < 1e-5, "{slope}, {r}: {got}, not {new}");
                let at = (r, EndStyle::AsBefore);
                let tangent = SurfaceExtension::Tangent;
                let (got, said) = rounded(&plate.body, &plate.edges, at, tangent, proofs).unwrap();
                assert!((got - old).abs() < 1e-5, "{slope}, {r}: {got}, not {old}");
                assert_eq!(dropped(&said).len(), 1, "{said:?}");
            }
        }
    }
}

/// What a round of `r` takes along the pieces of `line`, each turned a little to the left of the one before: at
/// each depth the outline moved in by it, a piece that is used up there left out. The plane `x = 2.4 y` ends the
/// pieces before the last.
fn taken_over_turns(line: &[Point2], r: f64) -> f64 {
    const N: u32 = 20_000;
    let pieces: Vec<(Point2, Vec2)> = (line.windows(2))
        .map(|w| (w[0], (w[1] - w[0]) * (1.0 / (w[1] - w[0]).length())))
        .collect();
    let left = |u: Vec2| Vec2::new(-u.y, u.x);
    let h = r / f64::from(N);
    let mut sum = 0.0;
    for i in 0..N {
        let t = (f64::from(i) + 0.5) * h;
        for (k, &(a, u)) in pieces.iter().enumerate() {
            let o = a + left(u) * t;
            let (mut from, mut to) = (f64::NEG_INFINITY, (FAR - o.x) / u.x);
            let others = (pieces.iter().enumerate().filter(|x| x.0 != k))
                .map(|(_, &(q, v))| (left(v), (o - q).dot(left(v)) - t));
            let plane = (Vec2::new(1.0, -2.4), o.x - 2.4 * o.y);
            for (n, off) in others.chain((k + 1 < pieces.len()).then_some(plane)) {
                let grow = n.dot(u);
                if grow > 0.0 {
                    from = from.max(-off / grow);
                } else {
                    to = to.min(-off / grow);
                }
            }
            sum += (to - from).max(0.0) * (r - (2.0 * r * t - t * t).sqrt());
        }
    }
    sum * h
}

/// Three picks, the middle one so short that a round uses it up: the first and the last share a section, and the look
/// for the plane reads its corners along the first (`crease::walls_past` has the direction by itself).
#[test]
fn a_piece_used_up_between_two_rounds_leaves_a_shared_section() {
    let line = [[0.0, 0.0], [2.0, 0.0], [2.1, 0.02], [5.0, 1.47]].map(|[x, y]| Point2::new(x, y));
    let mut plate = Plate::new(line.to_vec(), 0.0, false);
    for (r, want) in [(0.5, 0.272_547), (0.7, 0.523_076), (0.76, 0.612_657)] {
        let sum = taken_over_turns(&line, r);
        assert!((sum - want).abs() < 1e-6, "{r}: {sum}");
        for proofs in BOTH {
            plate.edges.reverse();
            let got = stopped(&plate, r, proofs).unwrap();
            assert!(
                (got - want).abs() < 1e-6,
                "{r}, {proofs:?}: {got}, not {want}"
            );
        }
    }
}

/// The warning names the first edge, the round's end, the joint and how far the section reaches behind the
/// plane there. A round too small to be reached, one that is cured and one that follows say nothing.
#[test]
fn the_plane_left_off_is_named() {
    let plate = Plate::new(outline(&[2.0], 0.2), 0.0, false);
    let ask = |r, ends, extension| {
        let made = rounded(
            &plate.body,
            &plate.edges,
            (r, ends),
            extension,
            Proofs::Prove,
        );
        dropped(&made.unwrap().1)
    };
    let (old, tangent) = (EndStyle::AsBefore, SurfaceExtension::Tangent);
    let said = ask(4.0, old, tangent);
    let [(edge, end, joint, by)] = said[..] else {
        panic!("{said:?}");
    };
    assert_eq!(edge, Entity::Edge(plate.edges[0]));
    assert_eq!(end, low_vertex(&plate.body, 0.0, 0.0));
    assert_eq!(joint, low_vertex(&plate.body, 2.0, 0.0));
    // the mitre's far corner at 4 from the first piece, against the plane
    let corner = 2.0 - 4.0 * fmath::tan(0.5 * fmath::atan2(0.2, 1.0));
    assert!((by - (2.4 * 4.0 - corner) / 2.6).abs() < 1e-9, "{by}");
    assert!(ask(0.7, old, tangent).is_empty());
    assert!(ask(4.0, EndStyle::Square, tangent).is_empty());
    assert!(ask(4.0, old, SurfaceExtension::Follow).is_empty());
    assert!(ask(4.0, old, SurfaceExtension::FollowUnlessLevel).is_empty());
}

/// A turn by a hundredth of a degree, either way, gives what no turn gives.
#[test]
fn a_turn_by_a_hundredth_of_a_degree_is_no_turn() {
    let slope = fmath::tan(0.01_f64.to_radians());
    for r in [2.0, 4.0] {
        let none = stopped(
            &Plate::new(outline(&[2.0], 0.0), 0.0, false),
            r,
            Proofs::Prove,
        );
        let none = none.unwrap();
        for slope in [slope, -slope] {
            let plate = Plate::new(outline(&[2.0], slope), 0.0, false);
            for proofs in BOTH {
                let got = stopped(&plate, r, proofs).unwrap();
                assert!((got - none).abs() < 1e-3, "{slope}, {r}: {got}, not {none}");
                let sum = taken(&plate.line, r, true);
                assert!((got - sum).abs() < 1e-5, "{slope}, {r}: {got}, not {sum}");
            }
        }
    }
}

/// Where the plane doesn't lead away from the second edge the round is built up to the size at which the plane
/// comes to the joint, whole, and refused from a resolution past it, with that size. Running alike with
/// the edge is refused too. (At the very size the two meet in a point the body is refused for its short edge,
/// as before.) A second edge in two pieces changes nothing, nor does the order of the picks.
#[test]
fn a_plane_that_does_not_lead_away_is_refused_where_it_comes_to_the_joint() {
    let alike = 1.0 / 2.4;
    let steep = fmath::tan(30.0_f64.to_radians());
    for slope in [alike, steep, 1.0] {
        let line = outline(&[2.0], slope);
        let mut parted = line.clone();
        parted.insert(2, line[1] + (line[2] - line[1]) * 0.4);
        let most = comes_to_joint(2.0, slope);
        // the size that brings the joint's far corner a resolution farther behind the plane
        let hair = 1e-5 * 2.6 * most / 2.0;
        for line in [line, parted] {
            let mut plate = Plate::new(line, 0.0, false);
            for (deep, built) in [
                (-2.0, true),
                (0.5, true),
                (1.01, false),
                (2.0, false),
                (1e4, false),
            ] {
                plate.edges.reverse();
                let r = most + deep * hair;
                let got = stopped(&plate, r, Proofs::Prove);
                if built {
                    let (got, sum) = (got.unwrap(), taken(&plate.line, r, false));
                    assert!(
                        (got - sum).abs() < 1e-5,
                        "{slope}, {deep}: {got}, not {sum}"
                    );
                    continue;
                }
                let refused = got.unwrap_err();
                assert_eq!(refused.kind(), ErrorKind::Unsupported, "{refused:?}");
                let said = refused.to_string();
                let InsertError::EndPlaneStays {
                    edge,
                    joint,
                    end,
                    most: Some(told),
                } = refused
                else {
                    panic!("{slope}, {deep}: {refused:?}");
                };
                assert!(plate.edges.contains(&edge));
                assert_eq!(joint, low_vertex(&plate.body, 2.0, 0.0));
                assert_eq!(end, low_vertex(&plate.body, 0.0, 0.0));
                assert!((told - most).abs() < 1e-6, "{told}, not {most}");
                // the size said is the size told, and the plane does not stand in the way of it
                assert!(
                    said.contains(&format!("a radius below {told} mm")),
                    "{said}"
                );
                if let Err(e) = stopped(&plate, told, Proofs::Prove) {
                    assert!(!matches!(e, InsertError::EndPlaneStays { .. }), "{e:?}");
                }
            }
        }
    }
}

/// Just short of running alike the plane still leads away, and the plane is carried on from a resolution past
/// the joint without a jump.
#[test]
fn a_plane_that_leads_away_comes_to_the_joint_without_a_jump() {
    for slope in [0.2, 0.41, -0.5] {
        let plate = Plate::new(outline(&[2.0], slope), 0.0, false);
        let most = comes_to_joint(2.0, slope);
        for deep in [-2.0, 0.5, 1.01, 2.0, 100.0] {
            let r = most * (1.0 + deep * 1e-5 * 1.3);
            let got = stopped(&plate, r, Proofs::Prove).unwrap();
            let sum = taken(&plate.line, r, true);
            assert!(
                (got - sum).abs() < 1e-5,
                "{slope}, {deep}: {got}, not {sum}"
            );
        }
    }
}

/// Just the resolution behind the plane, and a rounding of the size either way, is reached, wherever the seam lies,
/// in either order of the picks, mirrored, and with a face as a spline copy: the round is refused by
/// name, or says that the plane was dropped. A millionth of the resolution less is not reached.
#[test]
fn just_the_resolution_is_reached_from_every_seam() {
    let steep = fmath::tan(30.0_f64.to_radians());
    let seams = [
        (0.0, false),
        (200.0, false),
        (35.127, true),
        (70.244, false),
        (108.862, true),
    ];
    for (slope, seams) in [
        (steep, &seams[..]),
        (1.0 / 2.4, &seams[1..2]),
        (1.0, &seams[1..2]),
    ] {
        let most = comes_to_joint(2.0, slope);
        let hair = 1e-5 * 2.6 * most / 2.0;
        let just = most + hair;
        for &(seam, mirror) in seams {
            let mut plate = Plate::new(outline(&[2.0], slope), seam, mirror);
            // spline copies of the two faces at the first edge, and of the end face where that is built
            let first = plate.body.edge(plate.edges[0]).unwrap();
            let mut faces: Vec<_> = first.fins().map(|f| f.face).collect();
            if seam > 100.0 && mirror {
                let arc = |f: &scx_brep::Face<'_>| {
                    matches!(f.surface(), scx_surface::Surface::Cylinder(_))
                };
                faces.extend(plate.body.faces().find(arc).map(scx_brep::Face::id));
            }
            let copies: Vec<Brep> = faces.iter().map(|&f| as_nurbs(&plate.body, f)).collect();
            for (r, reached) in [
                (most + 0.999_999 * hair, false),
                (just.next_down(), true),
                (just, true),
                (just.next_up(), true),
                (most + 1.000_001 * hair, true),
            ] {
                let sum = taken(&plate.line, r, false);
                let exact = BOTH.map(|p| (p, &plate.body));
                for (proofs, body) in exact.into_iter().chain(copies.iter().map(|c| (BOTH[0], c))) {
                    for _ in 0..2 {
                        plate.edges.reverse();
                        let ask = |ends| {
                            let tangent = SurfaceExtension::Tangent;
                            rounded(body, &plate.edges, (r, ends), tangent, proofs)
                        };
                        let row = format!("{slope}, {seam}, {r}");
                        let (got, said) = ask(EndStyle::AsBefore).unwrap();
                        assert!((got - sum).abs() < 1e-5, "{row}: {got}, not {sum}");
                        assert_eq!(dropped(&said).len(), usize::from(reached), "{row}");
                        match ask(EndStyle::Square) {
                            Err(InsertError::EndPlaneStays { .. }) if reached => {}
                            Ok((got, _)) if !reached => {
                                assert!((got - sum).abs() < 1e-5, "{row}: {got}, not {sum}");
                            }
                            got => panic!("{row}: {got:?}"),
                        }
                    }
                }
            }
        }
    }
}

/// The same plate far out: turned so that the end plane's normal runs along `x`, and moved along `y`, the joint is
/// read more coarsely than the end plane. Just the resolution is reached at every distance; a hundredth of the
/// resolution either side of it, clear of the rounding a thousand metres out, is read as it is. So too turned
/// otherwise.
#[test]
fn just_the_resolution_is_reached_far_out() {
    let slope = fmath::tan(30.0_f64.to_radians());
    let most = comes_to_joint(2.0, slope);
    let hair = 1e-5 * 2.6 * most / 2.0;
    let along_x = fmath::atan2(2.4, 1.0).to_degrees();
    for turn in [along_x, 20.0] {
        for far in [0.0, 4096.0, 8192.0, 20_000.0, 100_000.0, 1_048_576.0] {
            let line = outline(&[2.0], slope);
            let mut plate = Plate::placed(line, turn, false, Vec2::new(0.0, far));
            for (by, reached) in [(0.99, false), (1.0, true), (1.01, true)] {
                let r = most + by * hair;
                for proofs in BOTH {
                    for _ in 0..2 {
                        plate.edges.reverse();
                        let ask = |ends| {
                            let tangent = SurfaceExtension::Tangent;
                            rounded(&plate.body, &plate.edges, (r, ends), tangent, proofs)
                        };
                        let row = format!("{turn}, {far}, {by}, {proofs:?}");
                        let (_, said) =
                            ask(EndStyle::AsBefore).unwrap_or_else(|e| panic!("{row}: {e:?}"));
                        assert_eq!(dropped(&said).len(), usize::from(reached), "{row}");
                        match ask(EndStyle::Square) {
                            Err(InsertError::EndPlaneStays { .. }) if reached => {}
                            Ok(_) if !reached => {}
                            got => panic!("{row}: {got:?}"),
                        }
                    }
                }
            }
        }
    }
}

/// Counts how often a region's cut at a flat end begins and is made, and sets the stop as one begins.
struct Cuts<'a> {
    begun: AtomicUsize,
    made: AtomicUsize,
    stop: &'a Stop,
    stop_at: usize,
}

impl Trace for Cuts<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("crease.flat_end")
            && self.begun.fetch_add(1, Ordering::Relaxed) + 1 == self.stop_at
        {
            self.stop.set();
        }
        if event == Event::Phase("crease.flat_end.cut") {
            self.made.fetch_add(1, Ordering::Relaxed);
        }
    }
}

/// The plane cuts the two pieces past the first joint one after the other. A stop as either cut begins ends the
/// round as a stop, and a grant that ends inside the second as a spent budget. (One that would end in the first is
/// spent before, by the plan: `crease::walls_past` has the two cuts alone, at every grant.)
#[test]
fn a_grant_or_a_stop_ends_in_the_cut() {
    let line = vec![
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(2.0, 0.1),
        Point2::new(5.0, 0.7),
    ];
    let plate = Plate::new(line, 0.0, false);
    for proofs in BOTH {
        let run = |grant: u64, stop_at: usize| {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs).with_budget(grant);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let trace = Cuts {
                begun: AtomicUsize::new(0),
                made: AtomicUsize::new(0),
                stop: &stop,
                stop_at,
            };
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let ask = BlendAsk {
                edges: plate.edges.clone(),
                size: Size::Radius(mm(3.0)),
                section: Section::Circle,
            };
            let opts = BlendOptions {
                ends: EndStyle::Square,
                ..BlendOptions::default()
            };
            let made = blend_with(&plate.body, &[ask], &opts, &mut cx);
            let count = |n: &AtomicUsize| n.load(Ordering::Relaxed);
            (made, count(&trace.begun), count(&trace.made))
        };
        let (whole, begun, cut) = run(u64::MAX, 0);
        let work = whole.unwrap().done.report.work;
        assert_eq!((begun, cut), (2, 2), "{proofs:?}");
        for nth in [1, 2] {
            let (made, begun, cut) = run(u64::MAX, nth);
            assert!(matches!(made, Err(InsertError::Stopped)), "{nth}: {made:?}");
            assert_eq!((begun, cut), (nth, nth - 1));
        }
        // the least grant at which `there` holds
        let least = |there: &dyn Fn(u64) -> bool| {
            let (mut under, mut to) = (0, work);
            while to - under > 1 {
                let mid = under + (to - under) / 2;
                if there(mid) {
                    to = mid;
                } else {
                    under = mid;
                }
            }
            to
        };
        let from = least(&|g| run(g, 0).1 == 2);
        let past = least(&|g| run(g, 0).2 == 2);
        assert!(past - from > 50, "{from}, {past} of {work}");
        for grant in (from..past).step_by(5).chain([past - 1]) {
            let (made, begun, cut) = run(grant, 0);
            assert!(
                matches!(made, Err(InsertError::Exhausted(_))),
                "{grant} of {work}: {made:?}"
            );
            assert_eq!((begun, cut), (2, 1), "{grant} of {work}");
        }
    }
}

/// The end face, the walls and the bottom as spline copies: the same bodies and the same refusal.
#[test]
fn spline_copies_end_alike() {
    for (slope, built) in [(0.2, Some(9.380_781)), (1.0, None)] {
        let plate = Plate::new(outline(&[2.0], slope), 0.0, false);
        for f in plate.body.faces().map(scx_brep::Face::id) {
            let copy = as_nurbs(&plate.body, f);
            let at = (4.0, EndStyle::Square);
            for proofs in BOTH {
                let got = rounded(&copy, &plate.edges, at, SurfaceExtension::Tangent, proofs);
                match (built, got) {
                    (Some(sum), Ok((got, _))) => assert!((got - sum).abs() < 1e-5, "{f:?}: {got}"),
                    (None, Err(InsertError::EndPlaneStays { .. })) => {}
                    (_, got) => panic!("{slope}, {f:?}: {got:?}"),
                }
            }
        }
    }
}

/// A plate with a post of 6.5 at either end of its lower outline `(0, 0)`, `(2.5, 0)`, `(5, 2.5 slope)`, and the
/// two edges picked.
fn between_posts(slope: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let high = 2.5 * slope;
    let around = [
        (-2.5, 0.0),
        (2.5, 0.0),
        (5.0, high),
        (7.5, high),
        (7.5, 14.0),
        (-2.5, 14.0),
        (-2.5, 0.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let sides = around
        .windows(2)
        .map(|w| Segment::line(w[0], w[1]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(30.0));
    let plate = extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc)).unwrap();
    let mut body = plate.body;
    for (x, y) in [(-2.5, 6.0), (7.5, high + 6.0)] {
        let foot = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::new(0.8, 0.6, 0.0)).unwrap();
        let post = cylinder(&foot, mm(6.5), mm(30.0), &mut plain.cx(&doc)).unwrap();
        let op = BooleanOp::Union;
        body = boolean(&body, &post.body, op, &mut plain.cx(&doc))
            .unwrap()
            .body;
    }
    let ends = |a: VertexId, b: VertexId| {
        let both = |e: &scx_brep::Edge<'_>| e.ends().contains(&a) && e.ends().contains(&b);
        body.edges().find(both).unwrap().id()
    };
    let at = [(0.0, 0.0), (2.5, 0.0), (5.0, high)].map(|(x, y)| low_vertex(&body, x, y));
    let edges = vec![ends(at[0], at[1]), ends(at[1], at[2])];
    (body, edges)
}

/// Each end's plane goes on past the joint, over the piece at the other end. (With the second edge falling by
/// 0.35 it would run within 10 degrees of the post's tangent, and the round ends square there.)
#[test]
fn the_planes_of_both_ends_go_on() {
    const N: u32 = 20_000;
    for (slope, r) in [(0.2, 1.0), (0.2, 2.0), (-0.2, 1.0), (-0.2, 2.0)] {
        let (body, edges) = between_posts(slope);
        let u = Vec2::new(1.0, slope) * (1.0 / fmath::hypot(1.0, slope));
        let lean = u.y / (1.0 + u.x);
        let h = r / f64::from(N);
        let sum: f64 = (0..N)
            .map(|i| {
                let t = (f64::from(i) + 0.5) * h;
                // the line at `t` from each piece, from its mitre back or on, between the two planes
                let strip = |o: Point2, d: Vec2, from: f64, to: f64| {
                    let (mut from, mut to) = (from, to);
                    let past = |c: f64, g: f64| -c / g;
                    from = from.max(past(o.x - 2.4 * o.y, d.x - 2.4 * d.y));
                    let (c, g) = (5.0 - o.x - 2.4 * (o.y - 2.5 * slope), -d.x - 2.4 * d.y);
                    if g < 0.0 {
                        to = to.min(past(c, g));
                    }
                    (to - from).max(0.0)
                };
                let first = strip(
                    Point2::new(0.0, t),
                    Vec2::new(1.0, 0.0),
                    -9.0,
                    2.5 - lean * t,
                );
                let o = Point2::new(2.5 - u.y * t, u.x * t);
                (first + strip(o, u, lean * t, 9.0)) * (r - (2.0 * r * t - t * t).sqrt())
            })
            .sum::<f64>()
            * h;
        for proofs in BOTH {
            let at = (r, EndStyle::Square);
            let (got, _) = rounded(&body, &edges, at, SurfaceExtension::Tangent, proofs).unwrap();
            assert!((got - sum).abs() < 1e-5, "{slope}, {r}: {got}, not {sum}");
        }
    }
}
