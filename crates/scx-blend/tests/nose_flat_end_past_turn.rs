// Written for solidcorex. Apache-2.0.
//! A chamfer that ends flat on a level nose, and whose edge turns close to that end (#4247).
//!
//! The plate is 30 high. Its lower outline runs from `(0, 0)` to a joint at `(a, 0)` and on, at a turn. An arc
//! of 6.5 about `(-6.5, 0)` closes it the long way round and comes up to `(0, 0)` along `x = 0`, square to the
//! edge. So a chamfer ends flat on the plane `x = 0`. That plane ended the first piece only. It goes on past
//! the joint as a round's does ([`super::round_flat_end_past_turn`]), by the same rule.
//!
//! What a blend takes is summed from the outline: along the line at `t` from each piece, the length between
//! its mitres or its far end, as far as it lies before the planes, times the blend's depth at `t`, over `t`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EndStyle, InsertError, Size, SurfaceExtension, blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::chamfer_split_edge_end::{BOTH, mm};
use super::plan::as_nurbs;

/// The nose's radius.
const R: f64 = 6.5;
/// The plate's far side in `y`.
const TOP: f64 = 14.0;

/// The direction at `degrees` from `x`.
fn way(degrees: f64) -> Vec2 {
    let a = degrees.to_radians();
    Vec2::new(fmath::cos(a), fmath::sin(a))
}

/// `(0, 0)`, a joint at `(a, 0)`, and 4 on at a turn of `degrees`.
fn line(a: f64, degrees: f64) -> Vec<Point2> {
    let joint = Point2::new(a, 0.0);
    vec![Point2::new(0.0, 0.0), joint, joint + way(degrees) * 4.0]
}

/// As [`line`], by the slope of the second piece.
fn sloped(a: f64, slope: f64) -> Vec<Point2> {
    line(a, fmath::atan2(slope, 1.0).to_degrees())
}

struct Nose {
    body: Brep,
    edges: Vec<EdgeId>,
    /// Where the first piece starts, and the joint after it.
    at: [VertexId; 2],
}

impl Nose {
    /// The plate over `line`, turned about `z` by `degrees`, which moves the seam along the arc, and mirrored in
    /// `x` first if `mirror`. With `both` the last piece ends on a level nose of its own.
    fn new(line: &[Point2], degrees: f64, mirror: bool, both: bool) -> Self {
        Self::over(line, None, degrees, mirror, both)
    }

    /// The plate of [`Self::new`], its last piece an arc about `bent` where that is given.
    fn over(line: &[Point2], bent: Option<Point2>, degrees: f64, mirror: bool, both: bool) -> Self {
        let (c, s) = (way(degrees).x, way(degrees).y);
        let q = |p: Point2| {
            let x = if mirror { -p.x } else { p.x };
            Point2::new(x * c - p.y * s, x * s + p.y * c)
        };
        let end = line[line.len() - 1];
        let mut sides: Vec<(Point2, Point2, Option<Point2>)> =
            line.windows(2).map(|w| (w[0], w[1], None)).collect();
        if let Some(last) = sides.last_mut() {
            last.2 = bent;
        }
        let mut from = end;
        if both {
            let v = end - line[line.len() - 2];
            let u = v * (1.0 / v.length());
            let centre = end + u * R;
            from = centre + Vec2::new(-u.y, u.x) * R;
            sides.push((end, from, Some(centre)));
        }
        for to in [
            Point2::new(from.x, TOP),
            Point2::new(-R, TOP),
            Point2::new(-R, R),
        ] {
            if (to - from).length() > 1e-9 {
                sides.push((from, to, None));
            }
            from = to;
        }
        sides.push((from, line[0], Some(Point2::new(-R, 0.0))));
        if mirror {
            sides.reverse();
        }
        let segments = sides
            .iter()
            .map(|&(a, b, centre)| {
                let (a, b) = if mirror { (b, a) } else { (a, b) };
                match centre {
                    Some(m) => Segment::arc(q(m), q(a), q(b), Sense::Forward),
                    None => Segment::line(q(a), q(b)),
                }
            })
            .collect();
        let doc = Document::default();
        let region = Region::new(segments, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(30.0));
        let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let low = |p: Point2| {
            let p = q(p);
            let near = |v: &scx_brep::Vertex<'_>| {
                let x = v.point();
                fmath::hypot(x.x - p.x, x.y - p.y) < 1e-6 && x.z.abs() < 1e-6
            };
            body.vertices().find(near).unwrap().id()
        };
        let edges = line
            .windows(2)
            .map(|w| {
                let (a, b) = (low(w[0]), low(w[1]));
                let both = |e: &scx_brep::Edge<'_>| {
                    matches!(e.shape(), EdgeShape::Curve { .. })
                        && e.ends().contains(&a)
                        && e.ends().contains(&b)
                };
                body.edges().find(both).unwrap().id()
            })
            .collect();
        let at = [low(line[0]), low(line[1])];
        Self { body, edges, at }
    }

    fn plain(line: &[Point2]) -> Self {
        Self::new(line, 0.0, false, false)
    }

    /// The face of the bottom.
    fn bottom(&self) -> FaceId {
        let low = |f: &scx_brep::Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.z < -0.5);
        self.body.faces().find(low).unwrap().id()
    }

    /// A chamfer of `d` on the bottom and `down` on the walls.
    fn unequal(&self, d: f64, down: f64) -> Size {
        Size::Chamfer(Chamfer::Distances {
            first: mm(d),
            second: mm(down),
            along: self.bottom(),
        })
    }
}

fn equal(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// What a blend that is `d` wide on the bottom and `depth(t)` deep at `t` takes along `line`: before the plane
/// `x = 0` all along if `carried`, else on the first piece only; and before the plane square to the last piece
/// at its end if `both`, else up to the far side at that `x`.
fn taken(
    line: &[Point2],
    d: f64,
    depth: impl Fn(f64) -> f64,
    (carried, both): (bool, bool),
) -> f64 {
    const N: u32 = 20_000;
    let ways: Vec<Vec2> = line
        .windows(2)
        .map(|w| (w[1] - w[0]) * (1.0 / (w[1] - w[0]).length()))
        .collect();
    let lean: Vec<f64> = ways
        .windows(2)
        .map(|w| (w[0].x * w[1].y - w[0].y * w[1].x) / (1.0 + w[0].dot(w[1])))
        .collect();
    let (end, last) = (line[line.len() - 1], ways[ways.len() - 1]);
    let h = d / f64::from(N);
    let mut sum = 0.0;
    for i in 0..N {
        let t = (f64::from(i) + 0.5) * h;
        for (k, u) in ways.iter().enumerate() {
            let o = line[k] + Vec2::new(-u.y, u.x) * t;
            let mut from = if k > 0 { lean[k - 1] * t } else { -o.x / u.x };
            if carried {
                from = from.max(-o.x / u.x);
            }
            let mut to = match lean.get(k) {
                Some(l) => (line[k + 1] - line[k]).length() - l * t,
                None => (end.x - o.x) / u.x,
            };
            if both {
                let past = (end - o).dot(last) / u.dot(last);
                to = if k + 1 < ways.len() {
                    to.min(past)
                } else {
                    past
                };
            }
            sum += (to - from).max(0.0) * depth(t);
        }
    }
    sum * h
}

/// [`taken`] by a chamfer of `d` on the bottom and `down` on the walls, its plane carried on or not.
fn chamfer_takes(line: &[Point2], (d, down): (f64, f64), carried: bool) -> f64 {
    taken(line, d, |t| (d - t) * down / d, (carried, false))
}

/// What a blend takes, what is said of it, and the body it leaves.
type Made = (f64, Vec<Warning>, Brep);

/// The blend, which leaves a clean solid.
fn blended(
    body: &Brep,
    edges: &[EdgeId],
    (size, ends, surface_extension): (Size, EndStyle, SurfaceExtension),
    proofs: Proofs,
) -> Result<Made, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let section = if matches!(size, Size::Radius(_)) {
        Section::Circle
    } else {
        Section::Chord
    };
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        surface_extension,
        ends,
        ..BlendOptions::default()
    };
    let done = blend_with(body, &[ask], &opts, &mut cx)?.done;
    let report = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let vol = |b: &Brep| {
        let accuracy = RelAccuracy::new(1e-10).unwrap();
        let mut budget = Budget::unlimited();
        volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
            .unwrap()
            .value
    };
    Ok((vol(body) - vol(&done.body), done.report.warnings, done.body))
}

/// A chamfer with the end `ends`, and the option a chamfer doesn't read at its default.
fn chamfered(nose: &Nose, size: Size, ends: EndStyle, proofs: Proofs) -> Result<Made, InsertError> {
    let how = (size, ends, SurfaceExtension::default());
    blended(&nose.body, &nose.edges, how, proofs)
}

/// The planes a blend says were dropped: the edge, the blend's end, the joint and how deep.
fn dropped(said: &[Warning]) -> Vec<(Entity, VertexId, VertexId, f64)> {
    said.iter()
        .filter_map(|w| match &w.kind {
            WarningKind::PickNotHonoured {
                why: NotHonoured::EndPlaneDropped { vertex, joint, by },
            } => Some((w.entity, *vertex, *joint, by.mm())),
            _ => None,
        })
        .collect()
}

/// Square at the picks' ends, and by the rule before.
const NEW: EndStyle = EndStyle::Square;
const OLD: EndStyle = EndStyle::AsBefore;

/// How far behind `x = 0` the farthest corner lies that the blend has made.
fn behind(nose: &Nose, made: &Brep) -> f64 {
    let old = |v: &scx_brep::Vertex<'_>| {
        let near = |o: scx_brep::Vertex<'_>| (o.point() - v.point()).length() < 1e-9;
        nose.body.vertices().any(near)
    };
    (made.vertices().filter(|v| !old(v)))
        .map(|v| -v.point().x)
        .fold(0.0, f64::max)
}

/// The rows of the issue, the last column summed there too.
#[test]
fn the_plane_goes_on_past_a_turn() {
    for (slope, d, sum) in [
        (0.3, 3.0, 20.2791),
        (1.0, 2.0, 9.2145),
        (1.0, 3.0, 20.8573),
        (2.0, 1.0, 2.3764),
        (2.0, 2.0, 9.8035),
        (2.0, 3.0, 22.3486),
    ] {
        let l = sloped(0.5, slope);
        let nose = Nose::plain(&l);
        for down in [d, 0.5 * d, 2.0 * d] {
            let size = if down == d {
                equal(d)
            } else {
                nose.unequal(d, down)
            };
            let truth = chamfer_takes(&l, (d, down), true);
            assert!((truth - sum * down / d).abs() < 1e-3, "{truth}");
            for proofs in BOTH {
                let (got, said, made) = chamfered(&nose, size.clone(), NEW, proofs).unwrap();
                assert!(
                    (got - truth).abs() < 1e-5,
                    "{slope}, {d}, {down}: {got}, not {truth}"
                );
                assert!(dropped(&said).is_empty(), "{said:?}");
                assert!(behind(&nose, &made) < 1e-6, "{slope}, {d}, {down}");
            }
        }
    }
}

/// By the rule before, the body is the one it was, and the warning says where the plane was dropped.
#[test]
fn the_rule_before_names_the_plane_it_drops() {
    for (slope, d, sum) in [(1.0, 3.0, 21.4199), (2.0, 2.0, 10.1926)] {
        let l = sloped(0.5, slope);
        let nose = Nose::plain(&l);
        for proofs in BOTH {
            let (got, said, made) = chamfered(&nose, equal(d), OLD, proofs).unwrap();
            assert!((got - sum).abs() < 1e-4, "{got}");
            let [(edge, end, joint, by)] = dropped(&said)[..] else {
                panic!("{said:?}");
            };
            assert_eq!(edge, Entity::Edge(nose.edges[0]));
            assert_eq!([end, joint], nose.at);
            // the mitre's far corner, against `x = 0`
            let deep = d * fmath::tan(0.5 * fmath::atan2(slope, 1.0)) - 0.5;
            assert!((by - deep).abs() < 1e-9, "{by}, not {deep}");
            assert!((behind(&nose, &made) - deep).abs() < 1e-6);
        }
    }
    let nose = Nose::plain(&sloped(0.5, 1.0));
    let (_, said, _) = chamfered(&nose, equal(1.0), OLD, Proofs::Prove).unwrap();
    assert!(dropped(&said).is_empty(), "{said:?}");
}

/// Where the plane comes to the joint, and with the turn, the volume has no jump.
#[test]
fn neither_the_size_nor_the_turn_makes_a_jump() {
    let l = line(0.5, 45.0);
    let nose = Nose::plain(&l);
    let lean = fmath::tan(22.5_f64.to_radians());
    // (within a resolution of the contact the mitre's corner and the flat end's are nearer than two corners
    // may be, and the chamfer may be refused for that, as before)
    for past in [-100.0, -2.0, -1.01, 1.01, 2.0, 100.0] {
        let d = (0.5 + past * 1e-5) / lean;
        let truth = chamfer_takes(&l, (d, d), true);
        for proofs in BOTH {
            let (got, ..) = chamfered(&nose, equal(d), NEW, proofs)
                .unwrap_or_else(|e| panic!("{past} {proofs:?}: {e:?}"));
            assert!((got - truth).abs() < 2e-5, "{past}: {got}, not {truth}");
        }
    }
    // no turn: 4.5 long, `d * d / 2` across
    for degrees in [-0.01, 0.01] {
        let nose = Nose::plain(&line(0.5, degrees));
        let (got, ..) = chamfered(&nose, equal(3.0), NEW, Proofs::Prove).unwrap();
        assert!((got - 20.25).abs() < 1e-3, "{degrees}: {got}");
    }
}

/// From a right angle on the plane does not lead away from the next edge: refused from the size on at which it
/// comes to the joint, which is named for a chamfer of one size.
#[test]
fn a_plane_that_does_not_lead_away_is_refused() {
    for degrees in [90.0_f64, 100.0] {
        let u = way(degrees);
        let mut l = line(0.5, degrees);
        l[2] = l[1] + u * (TOP / u.y);
        let nose = Nose::plain(&l);
        let lean = fmath::tan(0.5 * degrees.to_radians());
        let contact = 0.5 / lean;
        for proofs in BOTH {
            for (size, named) in [
                (equal(1.0), Some(contact)),
                (equal(3.0), Some(contact)),
                (nose.unequal(1.0, 0.5), None),
            ] {
                let got = chamfered(&nose, size, NEW, proofs).map(|x| x.0);
                let Err(InsertError::EndPlaneStays {
                    edge,
                    joint,
                    end,
                    most,
                }) = got
                else {
                    panic!("{degrees}: {got:?}");
                };
                assert_eq!(edge, nose.edges[1]);
                assert_eq!([end, joint], nose.at);
                match (most, named) {
                    (None, None) => {}
                    (Some(a), Some(b)) => assert!((a - b).abs() < 1e-9, "{a}, not {b}"),
                    other => panic!("{other:?}"),
                }
            }
        }
        let (got, said, _) = chamfered(&nose, equal(0.9 * contact), NEW, Proofs::Prove).unwrap();
        let (old, ..) = chamfered(&nose, equal(0.9 * contact), OLD, Proofs::Prove).unwrap();
        assert!((got - old).abs() < 1e-9 && dropped(&said).is_empty());
    }
}

/// A next piece that turns: a chamfer small enough to stay clear of the plane is built, and one that reaches it is
/// refused at the corner for its own cause, under either rule, so no body drops the plane there.
#[test]
fn before_a_piece_that_turns_no_plane_is_dropped() {
    let joint = Point2::new(0.5, 0.0);
    let centre = joint + way(135.0) * 4.0;
    let l = vec![Point2::new(0.0, 0.0), joint, centre + way(-5.0) * 4.0];
    let nose = Nose::over(&l, Some(centre), 0.0, false, false);
    for ends in [NEW, OLD] {
        for proofs in BOTH {
            let (_, said, _) = chamfered(&nose, equal(0.5), ends, proofs).unwrap();
            assert!(dropped(&said).is_empty(), "{said:?}");
            let got = chamfered(&nose, equal(2.0), ends, proofs).map(|x| x.0);
            assert!(
                matches!(got, Err(InsertError::CornerSolve { .. })),
                "{ends:?}: {got:?}"
            );
        }
    }
}

/// The plane goes on over two joints.
#[test]
fn the_plane_goes_on_over_two_joints() {
    let (a, b) = (
        Point2::new(0.1, 0.0),
        Point2::new(0.1, 0.0) + way(30.0) * 0.4,
    );
    let l = vec![Point2::new(0.0, 0.0), a, b, b + way(60.0) * 4.0];
    let nose = Nose::plain(&l);
    for d in [0.3, 0.5, 0.7] {
        let truth = chamfer_takes(&l, (d, d), true);
        for proofs in BOTH {
            let (got, _, made) = chamfered(&nose, equal(d), NEW, proofs).unwrap();
            assert!((got - truth).abs() < 1e-5, "{d}: {got}, not {truth}");
            assert!(behind(&nose, &made) < 1e-6, "{d}");
        }
    }
}

/// A level nose at either end: each plane goes on over the other's piece.
#[test]
fn the_planes_of_both_noses_go_on() {
    let joint = Point2::new(0.5, 0.0);
    let l = vec![Point2::new(0.0, 0.0), joint, joint + way(45.0) * 0.8];
    let nose = Nose::new(&l, 0.0, false, true);
    for d in [1.0, 2.0] {
        let truth = taken(&l, d, |t| d - t, (true, true));
        for proofs in BOTH {
            let (got, ..) = chamfered(&nose, equal(d), NEW, proofs).unwrap();
            assert!((got - truth).abs() < 1e-5, "{d}: {got}, not {truth}");
        }
    }
}

/// The seam of the nose in other places, the plate mirrored, and either pick first.
#[test]
fn seams_mirrors_and_pick_orders_end_alike() {
    let l = sloped(0.5, 2.0);
    for mirror in [false, true] {
        for degrees in [0.0, 35.127, 70.244, 200.0] {
            let mut nose = Nose::new(&l, degrees, mirror, false);
            for _ in 0..2 {
                let (got, ..) = chamfered(&nose, equal(3.0), NEW, Proofs::Prove).unwrap();
                assert!((got - 22.3486).abs() < 1e-4, "{degrees}, {mirror}: {got}");
                nose.edges.reverse();
            }
        }
    }
}

/// Each face in turn as a spline copy. With the wall of the first edge as one, the chamfer of 3 is refused at the
/// joint's mitre, whether the plane goes on or not.
#[test]
fn spline_copies_end_alike() {
    for (degrees, built) in [(45.0, true), (90.0, false)] {
        let mut l = line(0.5, degrees);
        if !built {
            l[2] = Point2::new(0.5, TOP);
        }
        let nose = Nose::plain(&l);
        let bottom = nose.bottom();
        let edge = nose.body.edge(nose.edges[0]).unwrap();
        let first = edge.fins().map(|f| f.face).find(|&f| f != bottom);
        for f in nose.body.faces().map(scx_brep::Face::id) {
            let copy = as_nurbs(&nose.body, f);
            for proofs in BOTH {
                let ask = |ends| {
                    let how = (equal(3.0), ends, SurfaceExtension::default());
                    blended(&copy, &nose.edges, how, proofs).map(|x| x.0)
                };
                match ask(NEW) {
                    Ok(got) if built => {
                        assert!((got - 20.8573).abs() < 1e-4, "{f:?} {proofs:?}: {got}");
                    }
                    Err(InsertError::EndPlaneStays { .. }) if !built => {}
                    Err(InsertError::Mitre { .. }) if built && Some(f) == first => {
                        let old = ask(OLD);
                        assert!(matches!(old, Err(InsertError::Mitre { .. })), "{old:?}");
                    }
                    got => panic!("{degrees}, {f:?} of {first:?} {proofs:?}: {got:?}"),
                }
            }
        }
    }
}

/// A round that is flat on a level face alone ends there as one on the tangent plane does, past the turn too.
#[test]
fn a_round_flat_on_a_level_face_alone_ends_alike() {
    let l = sloped(0.5, 1.0);
    let nose = Nose::plain(&l);
    let r = 3.0;
    let sum = |carried| {
        taken(
            &l,
            r,
            |t| r - (2.0 * r * t - t * t).sqrt(),
            (carried, false),
        )
    };
    for extension in [
        SurfaceExtension::Tangent,
        SurfaceExtension::FollowUnlessLevel,
    ] {
        for (ends, left) in [(NEW, 0), (OLD, 1)] {
            for proofs in BOTH {
                let how = (Size::Radius(mm(r)), ends, extension);
                let (got, said, _) = blended(&nose.body, &nose.edges, how, proofs).unwrap();
                let truth = sum(left == 0);
                assert!(
                    (got - truth).abs() < 1e-5,
                    "{extension:?} {ends:?}: {got}, not {truth}"
                );
                assert_eq!(dropped(&said).len(), left, "{said:?}");
            }
        }
    }
}
