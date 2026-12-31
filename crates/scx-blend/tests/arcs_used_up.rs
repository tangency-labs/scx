// Written for solidcorex. Apache-2.0.

//! Row `PF6404`: the rim arcs of a ball on a cube's faces, rounded or chamfered past the size
//! that uses up the straight cube edges between them, or where the circles touch and there is no
//! such edge (the case lab's `box_sphere_cap`).
//!
//! The part is the cube of half side 10 and a ball in common. Truth: each picked circle's edge
//! rounded alone and the results in common, by symmetry one integral over the wedge of the
//! plane square to a face's axis where that face's profile alone is the boundary, taken by
//! Gauss's rule in polar coordinates, apart from any kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Overflow, RollWhy, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, Origin, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

pub(crate) fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub(crate) fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

pub(crate) fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cube of half side 10 about the origin and the ball of radius `r` about `c` in common.
pub(crate) fn capped(r: f64, c: [f64; 3]) -> Brep {
    capped_under(Proofs::Prove, r, c)
}

fn capped_under(proofs: Proofs, r: f64, c: [f64; 3]) -> Brep {
    under(proofs, |cx| {
        let corner = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let cube = scx_make::block(&corner, [mm(20.0); 3], cx).unwrap().body;
        let at = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&at, mm(r), cx).unwrap().body;
        boolean(&cube, &ball, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    })
}

/// The rim arcs, each with the direction of its circle's face from the cube's centre and its
/// middle point. The ball's own seam is a circle too, between two sides of the ball: no rim.
pub(crate) fn arcs(b: &Brep) -> Vec<(EdgeId, [i32; 3], Point3)> {
    let flat = |f: FaceId| {
        matches!(
            b.face(f).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        )
    };
    b.edges()
        .filter(|e| e.fins().any(|f| flat(f.face)))
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Circle(c),
                interval,
            } => {
                let o = c.frame().origin();
                let z: Vec3 = c.frame().z().into();
                let d = |p: f64, n: f64| if n.abs() > 0.5 { p.signum() as i32 } else { 0 };
                Some((
                    e.id(),
                    [d(o.x, z.x), d(o.y, z.y), d(o.z, z.z)],
                    curve.point(interval.mid()),
                ))
            }
            _ => None,
        })
        .collect()
}

pub(crate) fn round(edges: Vec<EdgeId>, s: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(s)),
        section: Section::Circle,
    }
}

pub(crate) fn chamfer(edges: Vec<EdgeId>, s: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    }
}

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

fn built(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    under(proofs, |cx| blend(b, asks, cx))
}

/// `got` is a solid with nothing found by the Full check, its volume `truth` to `within`, and
/// it has a made face along every one of `picked`.
fn holds(got: &Blended, truth: f64, within: f64, picked: &[EdgeId], what: &str) {
    let out = &got.done.body;
    let v = vol(out);
    assert!((v - truth).abs() <= within, "{what}: {v} against {truth}");
    let full = under(Proofs::Prove, |cx| {
        scx_check::check(out, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
    for e in picked {
        assert!(
            got.made
                .iter()
                .any(|m| m.edge() == *e && out.face(m.face()).is_some()),
            "{what}: no face made along {e:?}"
        );
    }
}

/// Every truth is Gauss's rule at 56 nodes a piece, its difference from 40 nodes under 1e-11;
/// the volumes are the exact surfaces' own, so what is left is the volume's rounding.
const WITHIN: f64 = 1e-7;

fn all_of(b: &Brep) -> Vec<EdgeId> {
    arcs(b).into_iter().map(|x| x.0).collect()
}

/// The body's faces, a line each: its surface and its loops' edges with their ends.
fn listed(b: &Brep) -> String {
    use std::fmt::Write as _;
    let mut out = String::new();
    for f in b.faces() {
        let s = format!("{:?}", f.surface());
        let _ = writeln!(out, "{:?} {}", f.id(), &s[..s.len().min(180)]);
        for l in f.loops() {
            for u in l.uses() {
                let e = b.edge(u.record().edge).unwrap();
                let _ = writeln!(
                    out,
                    "    {:?} {:?} {:?} {:?}",
                    e.id(),
                    u.sense(),
                    e.start().point(),
                    e.end().point()
                );
            }
        }
    }
    out
}

/// The faces made are `pieces`: 6 whole rounds each beside its circle's 4 arcs, or 24 pieces
/// each beside one. Either way 24 pairs of a face and an arc, the same in the faces made and
/// in the changes, every arc of `edges` in as many as its circle has whole faces: one. An arc
/// a piece names has the middle of one of the piece's rails within the size `s`.
fn associated(got: &Blended, b: &Brep, edges: &[EdgeId], pieces: usize, s: f64) {
    let out = &got.done.body;
    let made: BTreeSet<_> = got.made.iter().map(|m| (m.face(), m.edge())).collect();
    let told: BTreeSet<_> = got
        .done
        .changes
        .faces
        .created
        .iter()
        .flat_map(|(f, os)| {
            os.iter()
                .filter_map(|o| match o {
                    Origin::Edge(e) => Some((*f, *e)),
                    _ => None,
                })
                .collect::<Vec<_>>()
        })
        .collect();
    assert_eq!(got.made.len(), 24, "size {s}");
    assert_eq!(made, told, "size {s}");
    let faces: BTreeSet<_> = made.iter().map(|x| x.0).collect();
    let arcs: BTreeSet<_> = made.iter().map(|x| x.1).collect();
    assert_eq!(faces.len(), pieces, "size {s}");
    assert_eq!(arcs, edges.iter().copied().collect(), "size {s}");
    if pieces == 6 {
        return;
    }
    let mid = |b: &Brep, e: EdgeId| match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    };
    for (f, e) in made {
        let arc = mid(b, e).unwrap();
        let near = out
            .face(f)
            .unwrap()
            .loops()
            .flat_map(|l| l.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .filter_map(|e| mid(out, e))
            .any(|p| (p - arc).length() <= s);
        assert!(near, "size {s}: {f:?} is not beside {e:?}");
    }
}

/// Each case is (R, size, faces, truth): the 6 planes, the 6 circles' rounds and the ball's 8
/// triangles where they are left, 20 or 12.
fn past_the_edges(ask: Ask, cases: &[(f64, f64, usize, f64)]) {
    for &(r, s, faces, truth) in cases {
        let b = capped(r, [0.0; 3]);
        let edges = all_of(&b);
        assert_eq!(edges.len(), 24);
        let got = built(&b, &[ask(edges.clone(), s)], Proofs::Sample)
            .unwrap_or_else(|e| panic!("R {r} s {s}: {e}"));
        holds(&got, truth, WITHIN, &edges, &format!("R {r} s {s}"));
        let out = &got.done.body;
        assert_eq!(out.faces().count(), faces, "R {r} s {s}:\n{}", listed(out));
        associated(&got, &b, &edges, if faces == 38 { 24 } else { 6 }, s);
    }
}

/// The lab's report (R 14.2, round 1.5) and larger rounds, the last past the size at which the
/// ball's triangles are gone (4.262693 at R 14.2).
#[test]
fn rounds_past_the_cube_edges_end_meet_in_creases() {
    past_the_edges(
        round,
        &[
            (14.2, 1.5, 20, 7_720.732_413_355),
            (14.2, 4.0, 20, 7_606.441_848_166),
            (14.2, 4.3, 12, 7_584.434_085_802),
            (14.5, 1.5, 20, 7_799.117_301_621),
            (14.5, 2.0, 20, 7_787.181_320_174),
            (15.0, 3.0, 20, 7_851.974_619_675),
        ],
    );
}

/// The same for the chamfer, each foot its distance along its own face; the triangles are gone
/// past 2.355095 at R 14.2 and 1.713719 at R 15.
#[test]
fn chamfers_past_the_cube_edges_end_meet_in_creases() {
    past_the_edges(
        chamfer,
        &[
            (14.2, 0.5, 20, 7_710.077_277_226),
            (14.2, 1.5, 20, 7_512.910_551_862),
            (14.2, 2.4, 12, 7_212.377_768_185),
            (14.5, 0.6, 20, 7_782.102_510_451),
            (15.0, 1.7, 20, 7_721.116_237_040),
            (15.0, 2.0, 12, 7_652.154_258_649),
        ],
    );
}

/// The size at which each cube edge is one point: it counts as used up. There each circle's
/// round narrows to nothing at the four points and is four faces: 6 + 8 + 24.
#[test]
fn the_size_that_leaves_a_point_of_each_edge_builds() {
    past_the_edges(round, &[(15.0, 2.5, 38, 7_867.939_352_318)]);
    past_the_edges(chamfer, &[(14.5, 0.5, 38, 7_791.675_083_226)]);
}

/// One request's body does not depend on how its arcs are split between asks or their order.
#[test]
fn the_picks_order_and_asks_change_nothing() {
    let b = capped(14.2, [0.0; 3]);
    let edges = all_of(&b);
    let mut turned: Vec<EdgeId> = edges.iter().rev().copied().collect();
    turned.rotate_left(7);
    let (a, c) = turned.split_at(11);
    let got = built(
        &b,
        &[round(a.to_vec(), 1.5), round(c.to_vec(), 1.5)],
        Proofs::Sample,
    )
    .unwrap();
    holds(&got, 7_720.732_413_355, WITHIN, &edges, "two asks");
    for m in &got.made {
        assert_eq!(m.ask(), usize::from(c.contains(&m.edge())));
    }
}

/// The same at the size that leaves a point of each edge, where each arc has a face of its
/// own: one circle's arcs in two asks, in the picks' reverse order.
#[test]
fn at_the_touch_each_arcs_face_answers_its_own_ask() {
    let b = capped(14.5, [0.0; 3]);
    let edges = all_of(&b);
    let back = edges.iter().rev().copied();
    let (one, two): (Vec<_>, Vec<_>) = back.enumerate().partition(|(i, _)| i % 2 == 0);
    let [one, two] = [one, two].map(|v| v.into_iter().map(|x| x.1).collect::<Vec<_>>());
    let split = arcs(&b).iter().any(|x| {
        let of = |v: &[EdgeId]| arcs(&b).iter().any(|y| y.1 == x.1 && v.contains(&y.0));
        of(&one) && of(&two)
    });
    assert!(split, "a circle has arcs in both asks");
    let asks = [chamfer(one, 0.5), chamfer(two.clone(), 0.5)];
    let got = built(&b, &asks, Proofs::Sample).unwrap();
    holds(
        &got,
        7_791.675_083_226,
        WITHIN,
        &edges,
        "two asks at the touch",
    );
    associated(&got, &b, &edges, 24, 0.5);
    for m in &got.made {
        assert_eq!(m.ask(), usize::from(two.contains(&m.edge())));
    }
}

/// Three blends at each corner of the ball, the x and y circles' chamfers (4) taking the whole
/// of the z circles' rounds (0.5): the body is the four chamfers' alone (truth: an integral over
/// x and y of the height all four leave, no point of a z round nearer than 0.08 to being left),
/// and each of the 8 z arcs is named as taken, never left out in silence.
#[test]
fn a_round_the_two_others_take_whole_is_named() {
    let b = capped(14.2, [0.0; 3]);
    let (z, xy): (Vec<_>, Vec<_>) = arcs(&b).into_iter().partition(|x| x.1[2] != 0);
    let [z, xy] = [z, xy].map(|v| v.into_iter().map(|x| x.0).collect::<Vec<_>>());
    assert_eq!((z.len(), xy.len()), (8, 16));
    let asks = [chamfer(xy.clone(), 4.0), round(z.clone(), 0.5)];
    let got = built(&b, &asks, Proofs::Sample).unwrap();
    holds(&got, 6_707.540_470_664, WITHIN, &xy, "z taken");
    assert!(got.made.iter().all(|m| xy.contains(&m.edge())));
    let named: BTreeSet<EdgeId> = got
        .done
        .report
        .warnings
        .iter()
        .filter_map(|w| match (w.entity, w.kind) {
            (
                Entity::Edge(e),
                WarningKind::PickNotHonoured {
                    why: NotHonoured::TakenByRound { by: Some(by) },
                },
            ) => {
                assert!(xy.contains(&by));
                Some(e)
            }
            _ => None,
        })
        .collect();
    assert_eq!(named, z.into_iter().collect());
}

/// A round of 9 at R 14.2 has its ball's centre on a circle of 5.1: refused by name.
#[test]
fn a_ball_wider_than_its_centres_circle_is_refused_by_name() {
    let b = capped(14.2, [0.0; 3]);
    match built(&b, &[round(all_of(&b), 9.0)], Proofs::Sample) {
        Err(InsertError::Unrolled { why, .. }) => {
            assert!(matches!(why, RollWhy::PastAxis { .. }), "{why:?}");
        }
        other => panic!("{other:?}"),
    }
}

/// One face's four arcs: its circle rounded alone, cut by the four walls (truth: the cube and
/// ball less one integral over the round's section, each radius by the angle inside the walls).
#[test]
fn one_faces_arcs_alone_round_the_whole_circle() {
    let b = capped(14.2, [0.0; 3]);
    let top: Vec<EdgeId> = arcs(&b)
        .into_iter()
        .filter(|x| x.1 == [0, 0, 1])
        .map(|x| x.0)
        .collect();
    assert_eq!(top.len(), 4);
    for (ask, truth) in [
        (round as Ask, 7_734.647_599_868),
        (chamfer as Ask, 7_692.621_240_578),
    ] {
        let got = built(&b, &[ask(top.clone(), 1.5)], Proofs::Sample).unwrap();
        holds(&got, truth, WITHIN, &top, "one face");
    }
}

/// One of those four arcs split twice near its middle, the piece between 1.8, 2.2 or 3 zones
/// long, all picked: the same body, a face made beside every piece in the faces made and in the changes,
/// and no piece named as taken by a round, there being one round.
#[test]
fn a_piece_of_an_arc_a_few_zones_long_is_rounded_with_it() {
    for (zones, proofs) in [
        (1.8, Proofs::Prove),
        (1.8, Proofs::Sample),
        (2.2, Proofs::Sample),
        (3.0, Proofs::Sample),
    ] {
        let (b, top) = split_about_a_middle(zones);
        for (ask, truth) in [
            (round as Ask, 7_734.647_599_868),
            (chamfer as Ask, 7_692.621_240_578),
        ] {
            let what = format!("{zones} zones, {proofs:?}");
            let got = built(&b, &[ask(top.clone(), 1.5)], proofs).unwrap();
            holds(&got, truth, WITHIN, &top, &what);
            for e in &top {
                let told = got
                    .done
                    .changes
                    .faces
                    .created
                    .iter()
                    .any(|(_, os)| os.contains(Origin::Edge(*e)));
                assert!(told, "{what}: {e:?} is in no change");
            }
            let named: Vec<_> = got
                .done
                .report
                .warnings
                .iter()
                .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                .collect();
            assert!(named.is_empty(), "{what}: {named:?}");
        }
    }
}

/// The 14.2 body with one arc of its top circle split at `zones / 2` either side of the
/// middle, and that circle's six arcs.
fn split_about_a_middle(zones: f64) -> (Brep, Vec<EdgeId>) {
    let top = |b: &Brep| -> Vec<EdgeId> {
        let all = arcs(b).into_iter();
        all.filter(|x| x.1 == [0, 0, 1]).map(|x| x.0).collect()
    };
    let whole = capped(14.2, [0.0; 3]);
    let first = top(&whole)[0];
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = whole.edge(first).unwrap().shape()
    else {
        panic!("the arc is no circle's");
    };
    let half = 0.5 * zones * whole.resolution().zone().mm() / c.radius().mm();
    let mut draft = whole.edit();
    let (_, rest) = draft.split_edge(first, interval.mid() - half).unwrap();
    draft.split_edge(rest, interval.mid() + half).unwrap();
    let b = draft.finish(&Document::default()).unwrap().0;
    let six = top(&b);
    assert_eq!(six.len(), 6);
    (b, six)
}

/// An arc left out where the round would run on into it: refused, naming that arc.
#[test]
fn a_round_running_on_into_an_arc_not_picked_is_refused_there() {
    let b = capped(14.2, [0.0; 3]);
    let of = arcs(&b);
    let left = of
        .iter()
        .find(|x| x.1 == [0, 0, 1] && x.2.x > 0.0 && x.2.y > 0.0)
        .unwrap()
        .0;
    let rest: Vec<EdgeId> = of.iter().map(|x| x.0).filter(|e| *e != left).collect();
    for ask in [round as Ask, chamfer as Ask] {
        match built(&b, &[ask(rest.clone(), 1.5)], Proofs::Sample) {
            Err(InsertError::Unrolled { overflow, why }) => {
                assert!(matches!(*overflow, Overflow::UsesUp { .. }), "{overflow:?}");
                assert_eq!(why, RollWhy::RunsInto { edge: left });
            }
            other => panic!("{other:?}"),
        }
    }
}

/// The ball 1 off the centre along x, radius 15: the top circle is 11 from the wall at -x and
/// 10 from the walls at +-y, its rail 10.72 (round 1). Its two arcs at -x use up the edge
/// between them and end at the y walls, whose edges are left (truth: the section's integral
/// over the half turn between the walls).
#[test]
fn an_off_centre_balls_arcs_stop_at_the_walls_their_rail_reaches() {
    let b = capped(15.0, [1.0, 0.0, 0.0]);
    let two: Vec<EdgeId> = arcs(&b)
        .into_iter()
        .filter(|x| x.1 == [0, 0, 1] && x.2.x < 1.0)
        .map(|x| x.0)
        .collect();
    assert_eq!(two.len(), 2);
    for (ask, s, truth) in [
        (round as Ask, 1.0, 7_873.355_516_649),
        (chamfer as Ask, 0.3, 7_873.242_823_559),
    ] {
        let got = built(&b, &[ask(two.clone(), s)], Proofs::Sample).unwrap();
        holds(&got, truth, WITHIN, &two, "off centre");
    }
}

/// Below the size that uses the edges up (0.195238 at R 14.2) each arc has its own round: 14
/// faces and 24 rounds.
fn own_rounds(ask: Ask, cases: &[(f64, f64)]) {
    let b = capped(14.2, [0.0; 3]);
    let edges = all_of(&b);
    for &(s, truth) in cases {
        let got = built(&b, &[ask(edges.clone(), s)], Proofs::Sample)
            .unwrap_or_else(|e| panic!("size {s}: {e:?}"));
        holds(&got, truth, WITHIN, &edges, &format!("size {s}"));
        assert_eq!(got.done.body.faces().count(), 38, "size {s}");
    }
}

#[test]
fn below_that_size_each_arc_keeps_its_own_round() {
    own_rounds(
        round,
        &[(0.05, 7_737.671_211_397), (0.1, 7_737.618_733_082)],
    );
}

/// The same just below that size, down to 0.2 of each edge left (row PF6523): the arc and the
/// cube edge it meets are 7.3 degrees off one line, and the arc's rail is run on to its crossing
/// with that edge all the same, the edge between two rounds and not one a round runs on along.
/// The pin builds these.
#[test]
fn just_below_that_size_each_arc_keeps_its_own_round() {
    own_rounds(
        round,
        &[
            (0.15, 7_737.530_902_105),
            (0.19, 7_737.434_896_203),
            (0.194, 7_737.424_024_662),
        ],
    );
    // the chamfer that leaves 0.37 of each edge: 0.081667 would use it up
    own_rounds(chamfer, &[(0.08, 7_736.968_238_872)]);
}

/// The ball of radius `10 sqrt 2`, whose circles touch at the middles of the cube's edges: four
/// arcs meet at each of the 12 vertices and no cube edge is left.
fn touch() -> f64 {
    200.0_f64.sqrt()
}

/// The unit normal of the ring torus `f` lies on at `p`, out from its tube's centre; `p` is on
/// the torus to `within`.
fn tube_normal(b: &Brep, f: FaceId, p: Point3, within: f64) -> Vec3 {
    let Surface::Torus(t) = b.face(f).unwrap().surface() else {
        panic!("{f:?} is no round")
    };
    let (o, z): (Point3, Vec3) = (t.frame().origin(), t.frame().z().into());
    let v = p - o;
    let flat = v - z * v.dot(z);
    let from = v - flat * (t.major().mm() / flat.length());
    let off = (from.length() - t.minor().mm()).abs();
    assert!(off <= within, "{f:?} {p:?}: {off} over {within}");
    from * (1.0 / from.length())
}

/// The circles' rounds of `got` meet in 12 sharp lines, one between each two faces of the cube
/// beside each other, each in the plane midway between them. Where a line crosses the middle of
/// its cube edge it is `at` out from the cube's centre along both, and the rounds' normals there
/// are `cos` apart: a corner, not a third round tangent to both.
fn meet_in_sharp_lines(got: &Blended, b: &Brep, at: f64, cos: f64) {
    let out = &got.done.body;
    let circle: BTreeMap<EdgeId, [i32; 3]> = arcs(b).into_iter().map(|x| (x.0, x.1)).collect();
    let round: BTreeMap<FaceId, [i32; 3]> = got
        .made
        .iter()
        .map(|m| (m.face(), circle[&m.edge()]))
        .collect();
    let mut middles: BTreeSet<[[i32; 3]; 2]> = BTreeSet::new();
    for e in out.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let [f, g] = faces[..] else { continue };
        let (Some(m), Some(n)) = (round.get(&f), round.get(&g)) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if m == n {
            continue;
        }
        let along = |d: &[i32; 3], p: Point3| {
            f64::from(d[0]) * p.x + f64::from(d[1]) * p.y + f64::from(d[2]) * p.z
        };
        // a line fitted to the crossing is as near both tubes as its own record says; a line with
        // none (a circle) is on them. The fit's samples stand within the kernel's fit, and the
        // record counts the sag between them too, a quarter of it at most (row PF7070)
        let within = e.accuracy().map_or(0.0, |r| r.acc.length().mm()).max(1e-9);
        assert!(
            within <= 1.25 * out.resolution().approx().mm(),
            "{m:?} {n:?}: {within}"
        );
        // the line and its images on both tubes, read between the fit's samples: within the
        // kernel's fit of each other, and within what the record says
        let images: Vec<_> = e
            .uses()
            .filter_map(|x| match x.geom() {
                UseGeom::Pcurve { curve, .. } => Some((x.face().surface(), curve)),
                UseGeom::Point(_) => None,
            })
            .collect();
        for k in 0_u16..=1000 {
            let t = interval.min() + interval.length() * f64::from(k) / 1000.0;
            let p = curve.point(t);
            let on: Vec<Point3> = images.iter().map(|(s, c)| s.point(c.point(t))).collect();
            let [a, b] = on[..] else { panic!("{on:?}") };
            let off = a.distance(p).max(b.distance(p)).max(a.distance(b));
            assert!(
                off <= within.min(out.resolution().approx().mm()),
                "{m:?} {n:?}: {off} at {t}, recorded {within}"
            );
        }
        // the line's direction from one end to the other is along the cube edge that was
        let axis = [0, 1, 2].map(|i| 1 - (m[i] + n[i]).abs());
        let ends = [e.start().point(), e.end().point()].map(|p| along(&axis, p));
        let end = ends[0].abs().max(ends[1].abs());
        for k in 0_u8..=16 {
            let p = curve.point(interval.min() + interval.length() * f64::from(k) / 16.0);
            assert!(
                (along(m, p) - along(n, p)).abs() <= 1e-6,
                "{m:?} {n:?} {p:?}"
            );
            // at its two ends, on the ball both rounds are tangent to, the line closes: the angle
            // between the normals falls from the middle's no faster than in a straight line (the
            // tori's own, at rounds 0.25, 1 and 2)
            let left = 1.0 - along(&axis, p).abs() / end;
            if left > 1e-3 {
                let turned = tube_normal(out, f, p, within).dot(tube_normal(out, g, p, within));
                let least = 0.99 * fmath::acos(cos) * left;
                assert!(
                    fmath::acos(turned.min(1.0)) >= least,
                    "{m:?} {n:?} {p:?}: {turned} at {left}"
                );
            }
        }
        if ends[0].min(ends[1]) > 1e-9 || ends[0].max(ends[1]) < -1e-9 {
            continue;
        }
        // the middle, by halves on the way along the edge
        let (mut a, mut c) = (interval.min(), interval.max());
        let up = along(&axis, curve.point(c)) > along(&axis, curve.point(a));
        for _ in 0..60 {
            let h = a + (c - a) * 0.5;
            if (along(&axis, curve.point(h)) > 0.0) == up {
                c = h;
            } else {
                a = h;
            }
        }
        let p = curve.point(a);
        // `within` off both tubes, whose normals are 24 degrees off the mirror plane
        assert!(
            (along(m, p) - at).abs() <= 2.0 * within,
            "{m:?} {n:?}: {p:?}"
        );
        let turned = tube_normal(out, f, p, within).dot(tube_normal(out, g, p, within));
        assert!((turned - cos).abs() <= 1e-5, "{m:?} {n:?}: {turned}");
        middles.insert([*m.min(n), *m.max(n)]);
    }
    assert_eq!(middles.len(), 12);
}

/// At the touch the rounds of two circles run into each other from the first and meet in a
/// sharp line (decision D97), 6 planes, 6 rounds and 8 triangles; no ball is rolled over the
/// 12 points (74 faces, 7700.942481508 at round 1). The normals' angle is the section's own:
/// the tube's circle against the line `r = z`.
#[test]
fn rounds_at_the_touch_meet_in_a_sharp_line() {
    past_the_edges(
        round,
        &[
            (touch(), 1.0, 20, 7_712.815_612_454),
            (touch(), 2.0, 20, 7_689.102_472_068),
        ],
    );
    let b = capped(touch(), [0.0; 3]);
    let got = built(&b, &[round(all_of(&b), 1.0)], Proofs::Sample).unwrap();
    meet_in_sharp_lines(&got, &b, 9.934_029_304_616, 0.667_263_783_914);
}

/// The small rounds under Sample: two tori nearly side by side, whose crossing the Boolean finds
/// by its sampled search. Truths integrated apart from any body: six alike wedges, each the
/// square of half side `z` inside the circle of the round's radius there.
#[test]
fn small_rounds_at_the_touch_meet_in_a_sharp_line() {
    past_the_edges(
        round,
        &[
            (touch(), 0.25, 20, 7_720.063_541_951),
            (touch(), 0.5, 20, 7_718.615_190_696),
            (touch(), 0.75, 20, 7_716.203_484_217),
        ],
    );
    let b = capped(touch(), [0.0; 3]);
    let got = built(&b, &[round(all_of(&b), 0.25)], Proofs::Sample).unwrap();
    meet_in_sharp_lines(&got, &b, 9.983_973_979_342, 0.659_388_540_345);
    // the Full check under Sample too (`holds` asks it under Prove)
    let full = under(Proofs::Sample, |cx| {
        scx_check::check(&got.done.body, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid);
    assert!(full.list.is_empty(), "{:?}", full.list);
}

/// The small rounds under Prove too, and 0.05 and 0.1 under both (row PF6453): one torus's rim
/// dips past the other beside their node, the survey seeds both its crossings there, and the arcs
/// from the node end at them. These were refused, naming the vertex.
#[test]
fn small_rounds_at_the_touch_are_proved() {
    let b = capped(touch(), [0.0; 3]);
    let edges = all_of(&b);
    for (s, truth, proofs) in [
        (0.05, 7_720.531_023_610, Proofs::Prove),
        (0.05, 7_720.531_023_610, Proofs::Sample),
        (0.1, 7_720.472_053_982, Proofs::Prove),
        (0.1, 7_720.472_053_982, Proofs::Sample),
        (0.25, 7_720.063_541_951, Proofs::Prove),
        (0.5, 7_718.615_190_696, Proofs::Prove),
        (0.75, 7_716.203_484_217, Proofs::Prove),
    ] {
        let got = built(&b, &[round(edges.clone(), s)], proofs).unwrap();
        holds(&got, truth, WITHIN, &edges, &format!("s {s} {proofs:?}"));
    }
}

#[test]
fn chamfers_at_the_touch_meet_in_a_sharp_line() {
    past_the_edges(
        chamfer,
        &[
            (touch(), 0.25, 20, 7_713.033_692_831),
            (touch(), 1.0, 20, 7_612.480_663_415),
        ],
    );
}

/// Through the touch: `beyond` past it in the ball's radius the body is the touch's, the same faces
/// and the same sharp lines, its volume `truth` (integrated: each of six alike wedges the square
/// of half side `z` inside the circle of the round's radius there).
fn runs_through(beyond: f64, truth: f64) {
    let b = capped(touch() + beyond, [0.0; 3]);
    let edges = all_of(&b);
    assert_eq!(edges.len(), 24, "{beyond}");
    let got = built(&b, &[round(edges.clone(), 1.0)], Proofs::Sample)
        .unwrap_or_else(|e| panic!("{beyond}: {e}"));
    holds(&got, truth, 1e-6, &edges, &format!("touch {beyond}"));
    assert_eq!(got.done.body.faces().count(), 20, "{beyond}");
    // the ball's growth turns the rounds' rails by less than this
    if beyond.abs() < 1e-6 {
        meet_in_sharp_lines(&got, &b, 9.934_029_304_616, 0.667_263_783_914);
    }
}

/// Half a nanometre below the touch and 64 nanometres above it (R 14.1422) the body is the touch's.
#[test]
fn the_body_runs_through_the_touch_without_a_jump() {
    runs_through(-5e-7, 7_712.815_457_455);
    runs_through(14.1422 - touch(), 7_712.835_568_357);
}

/// Half a nanometre above it. Sizes within a few nanometres above the touch build or are refused by turns
/// (built: 14.1421361, 14.1421363; refused: this one, 14.142137, 14.14214): the two tori cross in a
/// node where their rails meet on the ball, and whether the Boolean settles it turns on where
/// its window ends beside it. None of these sizes was built before the rounds met in a line.
#[test]
fn the_body_runs_through_the_touch_half_a_nanometre_above_it() {
    runs_through(5e-7, 7_712.815_767_453);
}

/// One face's circle alone at the touch: its round whole, the four faces beside it cut by it
/// as by any round that ends on a face (truth: the cube and ball less the one ring's part in
/// the square of the four walls, an integral over the height).
#[test]
fn one_circle_alone_at_the_touch_is_rounded_whole() {
    let b = capped(touch(), [0.0; 3]);
    let top: Vec<EdgeId> = arcs(&b)
        .into_iter()
        .filter(|x| x.1 == [0, 0, 1])
        .map(|x| x.0)
        .collect();
    assert_eq!(top.len(), 4);
    for (ask, s, truth) in [
        (round as Ask, 1.0, 7_719.185_369_326),
        (chamfer as Ask, 1.0, 7_699.927_995_311),
    ] {
        let got = built(&b, &[ask(top.clone(), s)], Proofs::Sample).unwrap();
        holds(&got, truth, WITHIN, &top, "one circle at the touch");
    }
}

/// Below the touch, past the size where neighbouring circles' rounds cross on the ball (row
/// `PF7129`): 6 plane faces, 6 rounds and what is left of the ball, `ball` faces, and between
/// each two neighbouring rounds one sharp line in the plane midway between their faces.
fn crossed(got: &Blended, truth: f64, ball: usize, picked: &[EdgeId], what: &str) {
    holds(got, truth, WITHIN, picked, what);
    let out = &got.done.body;
    assert_eq!(out.faces().count(), 12 + ball, "{what}:\n{}", listed(out));
    let made: BTreeSet<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    assert_eq!(made.len(), 6, "{what}");
    let mut met: BTreeSet<Vec<FaceId>> = BTreeSet::new();
    for e in out.edges() {
        let beside: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if beside.len() < 2 || !beside.is_subset(&made) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{what}: a line without a curve");
        };
        met.insert(beside.into_iter().collect());
        for k in 0..=8 {
            let p = curve.point(interval.min() + interval.length() * f64::from(k) / 8.0);
            let mut far = [p.x.abs(), p.y.abs(), p.z.abs()];
            far.sort_by(f64::total_cmp);
            assert!(
                far[2] - far[1] <= 1e-5,
                "{what}: {p:?} is off the middle plane"
            );
        }
    }
    assert_eq!(met.len(), 12, "{what}: each pair of neighbours meets");
}

/// (R, size, truth, faces left of the ball). Truth: the body is star shaped about the ball's
/// centre, so a third of the cube of its reach over the directions; one integral in the angle
/// from a face's axis. The circles' rounds cross from chamfer `R (45 deg - acos(10 / R))`, 0.7643
/// at R 13.4, and the ball's last 8 triangles go where 45 is 54.7356 (3.0413 there).
fn all_six(ask: Ask, cases: &[(f64, f64, f64, usize)]) {
    for &(r, s, truth, ball) in cases {
        let b = capped(r, [0.0; 3]);
        let edges = all_of(&b);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("R {r} s {s} {proofs:?}");
            let got = built(&b, &[ask(edges.clone(), s)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            crossed(&got, truth, ball, &edges, &what);
        }
    }
}

#[test]
fn chamfers_of_whole_circles_that_cross_meet_in_a_sharp_line() {
    all_six(
        chamfer,
        &[
            (13.4, 1.0, 7_289.082_299_209, 8),
            (13.4, 0.8, 7_331.275_142_432, 8),
            // from here the feet pass over the neighbours' flats
            (13.4, 1.75, 7_064.066_747_381, 8),
            (13.4, 2.5, 6_755.043_029_470, 8),
            (14.1, 0.25, 7_699.629_778_994, 8),
            (11.0, 4.2, 4_413.513_886_592, 8),
        ],
    );
}

#[test]
fn rounds_of_whole_circles_that_cross_meet_in_a_sharp_line() {
    all_six(
        round,
        &[
            (13.4, 1.9, 7_381.472_524_207, 8),
            (13.4, 2.0, 7_378.600_553_305, 8),
            (13.4, 3.0, 7_339.334_376_747, 8),
            (13.4, 4.0, 7_279.454_147_986, 8),
            (14.1, 0.25, 7_706.904_656_492, 8),
        ],
    );
}

/// Just past the size where they begin to cross, 1.792: at the ends of a sharp line the two tori
/// bend nearly alike, their curvatures a fiftieth of either apart (row PF6453).
#[test]
fn rounds_that_only_just_cross_meet_in_a_sharp_line() {
    all_six(
        round,
        &[
            (13.4, 1.805, 7_384.030_427_779, 8),
            (13.4, 1.81, 7_383.899_902_663, 8),
            (13.4, 1.82, 7_383.637_491_943, 8),
            (13.4, 1.83, 7_383.373_264_205, 8),
            (13.4, 1.85, 7_382.839_344_065, 8),
        ],
    );
}

/// Sizes a little further past it (row PF6453).
#[test]
fn rounds_a_little_past_the_first_crossing_meet_in_a_sharp_line() {
    all_six(
        round,
        &[
            (13.4, 2.1, 7_375.542_309_077, 8),
            (13.4, 2.2, 7_372.295_872_868, 8),
        ],
    );
}

/// Past the size that uses up the ball's last pieces the blends alone meet, three at a corner.
#[test]
fn blends_that_take_the_last_of_the_ball_meet_at_corners() {
    all_six(
        chamfer,
        &[
            (13.4, 3.5, 6_255.739_498_804, 0),
            (13.4, 8.9, 2_913.522_757_976, 0),
        ],
    );
}

#[test]
fn rounds_that_take_the_last_of_the_ball_meet_at_corners() {
    all_six(round, &[(13.4, 6.0, 7_086.889_429_541, 0)]);
}

/// Two of the six circles alone, two sizes, and a ball off centre where only some neighbours'
/// blends cross (0.5: those of the far face stand clear).
#[test]
fn only_the_circles_that_cross_are_joined() {
    let on = |b: &Brep, d: [i32; 3]| -> Vec<EdgeId> {
        let found: Vec<EdgeId> = arcs(b).iter().filter(|a| a.1 == d).map(|a| a.0).collect();
        assert!(!found.is_empty(), "{d:?}");
        found
    };
    let (x, z) = ([1, 0, 0], [0, 0, 1]);
    let cases: [(&str, Ask, f64, f64, f64); 2] = [
        ("two chamfers", chamfer, 1.5, 1.5, 7_316.868_383_815),
        ("unequal chamfers", chamfer, 1.5, 1.0, 7_341.551_831_788),
    ];
    let b = capped(13.4, [0.0; 3]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (name, ask, sx, sz, truth) in cases {
            let what = format!("{name} {proofs:?}");
            let (ex, ez) = (on(&b, x), on(&b, z));
            let got = built(&b, &[ask(ex.clone(), sx), ask(ez.clone(), sz)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            holds(&got, truth, WITHIN, &[ex, ez].concat(), &what);
        }
        for (c, ask, s, truth) in [
            (0.3, chamfer as Ask, 1.0, 7_284.332_878_457),
            (0.5, chamfer, 1.0, 7_275.726_657_307),
        ] {
            let b = capped(13.4, [c, 0.0, 0.0]);
            let what = format!("off by {c}, size {s}, {proofs:?}");
            let edges = all_of(&b);
            let got = built(&b, &[ask(edges.clone(), s)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            holds(&got, truth, WITHIN, &edges, &what);
        }
    }
}

/// Row `PF7338`: circles asked apart, a chamfer so wide (from about 1.53) that it reaches the
/// flats beside it, which are not picked. It is no reason to cut it before its neighbour: all are
/// taken away together, whichever is asked first and whatever the sizes. The truth has each
/// face's own size in the same integral.
#[test]
fn a_chamfer_past_an_unpicked_flat_meets_its_unequal_neighbour() {
    type Case<'a> = (&'a [([i32; 3], f64)], f64);
    let b = capped(13.4, [0.0; 3]);
    let on = |d: [i32; 3]| -> Vec<EdgeId> {
        arcs(&b).iter().filter(|a| a.1 == d).map(|a| a.0).collect()
    };
    let (x, z, w) = ([1, 0, 0], [0, 0, 1], [-1, 0, 0]);
    let cases: [Case<'_>; 6] = [
        (&[(x, 2.0), (z, 1.0)], 7_305.900_599_387),
        (&[(z, 1.0), (x, 2.0)], 7_305.900_599_387),
        (&[(x, 1.55), (z, 1.5)], 7_313.819_035_703),
        (&[(x, 2.0), (z, 2.0)], 7_247.343_040_103),
        (&[(x, 3.0), (z, 1.0)], 7_204.766_089_895),
        (&[(x, 2.0), (w, 1.0), (z, 1.0)], 7_286.390_872_260),
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (sizes, truth) in cases {
            let what = format!("{sizes:?} {proofs:?}");
            let asks: Vec<BlendAsk> = sizes.iter().map(|&(d, s)| chamfer(on(d), s)).collect();
            let got = built(&b, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            // a circle's two arcs are one edge once its ball's seam is off them: its face names
            // the lower
            let picked: Vec<EdgeId> = sizes.iter().map(|&(d, _)| on(d)[0]).collect();
            holds(&got, truth, WITHIN, &picked, &what);
        }
    }
}

/// Two circles asked apart whose rounds, of one size or two, stand clear: each cuts its own part
/// of the ball (the pin builds these five, to the same volumes).
#[test]
fn rounds_asked_apart_that_stand_clear_are_each_whole() {
    let b = capped(13.4, [0.0; 3]);
    let on = |d: [i32; 3]| -> Vec<EdgeId> {
        arcs(&b).iter().filter(|a| a.1 == d).map(|a| a.0).collect()
    };
    let (x, z) = (on([1, 0, 0]), on([0, 0, 1]));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (p, q, truth) in [
            (1.0, 1.0, 7_403.678_741_104),
            (1.5, 1.0, 7_402.281_676_356),
            (1.5, 1.5, 7_400.884_611_609),
            (1.55, 1.5, 7_400.708_151_855),
            (2.0, 1.0, 7_400.188_212_307),
        ] {
            let what = format!("{p} beside {q} {proofs:?}");
            let got = built(&b, &[round(x.clone(), p), round(z.clone(), q)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            // from 1.55 +x's two arcs are one edge (the ball's seam is taken off them), and its
            // face names the lower
            holds(&got, truth, WITHIN, &[x[0], z[0]], &what);
        }
    }
}

/// Two rounds of [`only_the_circles_that_cross_are_joined`], and the ball off centre.
#[test]
fn only_the_rounds_that_cross_are_joined() {
    let b = capped(13.4, [0.0; 3]);
    let two: Vec<EdgeId> = arcs(&b)
        .iter()
        .filter(|a| a.1 == [1, 0, 0] || a.1 == [0, 0, 1])
        .map(|a| a.0)
        .collect();
    // A circle's two arcs are one edge once its ball's seam is off them: its face names the lower.
    let lower: Vec<EdgeId> = [[1, 0, 0], [0, 0, 1]]
        .iter()
        .filter_map(|n| arcs(&b).iter().filter(|a| a.1 == *n).map(|a| a.0).min())
        .collect();
    assert_eq!(lower.len(), 2);
    let on = |n: [i32; 3]| {
        arcs(&b)
            .iter()
            .filter(|a| a.1 == n && two.contains(&a.0))
            .count()
    };
    assert_eq!((two.len(), on([1, 0, 0]), on([0, 0, 1])), (3, 2, 1));
    let off = capped(13.4, [0.5, 0.0, 0.0]);
    let all = all_of(&off);
    assert_eq!(all.len(), 7);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (b, edges, named, s, truth) in [
            (&b, &two, &lower, 2.5, 7_390.926_591_121),
            (&off, &all, &all, 2.0, 7_362.910_425_835),
        ] {
            let what = format!("size {s}, {proofs:?}");
            let got = built(b, &[round(edges.clone(), s)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            holds(&got, truth, WITHIN, named, &what);
        }
    }
}

/// The real limit: a chamfer as wide as the flat's own radius, `sqrt(R^2 - 100)`, leaves nothing
/// of the flat. It is refused with a size just short of that, whether or not the chamfers cross
/// before it.
#[test]
fn a_chamfer_that_uses_up_the_flat_is_refused_with_the_flats_radius() {
    for (r, s) in [(11.0, 4.7), (10.5, 3.3), (13.4, 9.0)] {
        let b = capped(r, [0.0; 3]);
        let limit = (r * r - 100.0_f64).sqrt();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match built(&b, &[chamfer(all_of(&b), s)], proofs) {
                Err(InsertError::TooLarge { fits, .. }) => {
                    assert!(
                        (limit - 0.02..limit).contains(&fits),
                        "R {r} {proofs:?}: {fits}"
                    );
                }
                Err(e) => panic!("R {r} s {s} {proofs:?}: {e} ({e:?})"),
                Ok(_) => panic!("R {r} s {s} {proofs:?}: built"),
            }
        }
    }
}

/// A ball of radius 10 about the origin cut flat 5 from its centre, square to each of `axes`.
fn ball_cut(axes: &[Vec3]) -> Brep {
    under(Proofs::Prove, |cx| {
        let o = Point3::new(0.0, 0.0, 0.0);
        let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let mut ball = scx_make::sphere(&at, mm(10.0), cx).unwrap().body;
        for &z in axes {
            let y = Vec3::Y;
            let x = y.cross(z);
            let corner = Frame::new(o - z * 25.0 - x * 15.0 - y * 15.0, z, x).unwrap();
            let below = scx_make::block(&corner, [mm(30.0); 3], cx).unwrap().body;
            ball = boolean(&ball, &below, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
        }
        ball
    })
}

/// Two flats 5 from the centre of a ball of radius 10, both chamfered 6. The rims stand clear
/// of each other and each flat keeps the radius `sqrt(75) - 6`, but each foot is 94.38 degrees
/// from its axis: together the chamfers take all of the ball, their feet's circles never cross,
/// and the two cones meet in one line all round.
///
/// Truth: twice a third of the cube of the reach over the directions nearer the one axis, by
/// Gauss's rule. For opposed axes it is two cone frusta, `2 pi h (a^2 + a m + m^2) / 3` with
/// `a = sqrt(75) - 6`, `h = 5` and `m` where the chamfer's section passes the middle: the same
/// to 1e-10.
#[test]
fn two_chamfers_that_take_all_of_the_ball_meet_all_round() {
    for (apart, truth) in [
        (175.0_f64, 1_179.197_872_123),
        (178.0, 1_174.520_200_745),
        (180.0, 1_173.633_757_107),
    ] {
        let g = apart.to_radians();
        let b = ball_cut(&[Vec3::Z, Vec3::new(fmath::sin(g), 0.0, fmath::cos(g))]);
        let edges = arcs(&b).into_iter().map(|x| x.0).collect::<Vec<_>>();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("axes {apart} apart, {proofs:?}");
            let got = built(&b, &[chamfer(edges.clone(), 6.0)], proofs)
                .unwrap_or_else(|e| panic!("{what}: {e} ({e:?})"));
            holds(&got, truth, WITHIN, &edges, &what);
            let out = &got.done.body;
            assert_eq!(out.faces().count(), 4, "{what}:\n{}", listed(out));
        }
    }
}

/// Rows `PF7130`, `PF7211`: a blend that runs all the way round its flat has one seam, and that seam ends
/// at a corner the round has anyway, so no edge or vertex is there for nothing. Counted from the
/// shape: 8 triangles of the ball give 24 corners and 24 arcs, 12 sharp lines join them, and
/// each of the 6 flats adds its rail, the one vertex on it and the seam: 48 edges, 30 vertices.
/// With the ball gone the 8 corners, 12 lines and the same 6 rails and seams: 24 and 14.
#[test]
fn a_whole_blends_seam_ends_at_a_corner() {
    let cases: [(Ask, f64, f64, usize, usize); 9] = [
        (chamfer, 14.6, 1.0, 48, 30),
        (chamfer, 13.4, 1.0, 48, 30),
        (chamfer, 14.0, 1.0, 48, 30),
        (chamfer, 14.5, 1.0, 48, 30),
        // past 1.714 at R 15 the ball is gone
        (chamfer, 15.0, 2.0, 24, 14),
        (chamfer, 13.4, 3.5, 24, 14),
        (round, 14.2, 1.5, 48, 30),
        (round, touch(), 1.0, 48, 30),
        // the ball is gone
        (round, 14.2, 4.3, 24, 14),
    ];
    let mut wrong = Vec::new();
    for (ask, r, s, edges, vertices) in cases {
        let b = capped(r, [0.0; 3]);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("R {r} s {s} {proofs:?}");
            match built(&b, &[ask(all_of(&b), s)], proofs) {
                Ok(got) => {
                    let out = &got.done.body;
                    let n = (out.edges().count(), out.vertices().count());
                    if n != (edges, vertices) {
                        wrong.push(format!("{what}: {n:?}, not {:?}", (edges, vertices)));
                    }
                }
                Err(e) => wrong.push(format!("{what}: {e}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same at radius 14, round 1, which only Sample builds yet (row `PF6453`): here two rounds'
/// seams end at one place of the line they meet in, and both go.
#[test]
fn two_seams_that_end_at_one_place_both_go_to_a_corner() {
    let b = capped(14.0, [0.0; 3]);
    let edges = all_of(&b);
    let got = built(&b, &[round(edges.clone(), 1.0)], Proofs::Sample).unwrap();
    holds(&got, 7_665.846_737_604, WITHIN, &edges, "R 14 s 1");
    let out = &got.done.body;
    assert_eq!((out.edges().count(), out.vertices().count()), (48, 30));
}

/// Row `PF7454`: turning a seam and joining its line write each use anew, and how far a use stands
/// off its edge is read at the pin's samples under `Proofs::Sample`, recorded so, as a Boolean's
/// uses are; under Prove every such distance is proved. One body either way.
#[test]
fn a_turned_seams_uses_are_measured_as_the_caller_asks() {
    use scx_num::cert::{Basis, Owed};
    let b = capped(14.0, [0.0; 3]);
    let edges = all_of(&b);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{proofs:?}");
        let got = built(&b, &[chamfer(edges.clone(), 1.0)], proofs)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        holds(&got, 7_559.811_157_221, WITHIN, &edges, &what);
        let out = &got.done.body;
        assert_eq!((out.edges().count(), out.vertices().count()), (48, 30));
        let owed = Basis::Deferred {
            owed: Owed::PcurveEdgeGap,
        };
        let seen = out
            .edges()
            .flat_map(|e| e.uses().collect::<Vec<_>>())
            .filter(|u| u.bound().is_some_and(|r| r.basis == owed))
            .count();
        assert_eq!(seen > 0, proofs == Proofs::Sample, "{what}: {seen}");
    }
}

/// Off centre by 0.3 and 0.5 every seam still ends at a corner: no vertex joins just the two
/// halves of one sharp line and a seam.
#[test]
fn an_off_centre_balls_seams_end_at_corners() {
    for (ask, r, c, s) in [
        (chamfer as Ask, 14.6, 0.3, 1.0),
        (chamfer, 13.4, 0.5, 1.0),
        // the ball is gone, no three corners alike
        (chamfer, 13.4, 0.3, 3.5),
        (round, 14.0, 0.3, 1.5),
    ] {
        let b = capped(r, [c, 0.0, 0.0]);
        let got = built(&b, &[ask(all_of(&b), s)], Proofs::Sample)
            .unwrap_or_else(|e| panic!("R {r} off by {c}: {e}"));
        let out = &got.done.body;
        let seams: Vec<EdgeId> = out
            .edges()
            .filter(|e| {
                let f: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
                f.len() == 1
            })
            .map(scx_brep::Edge::id)
            .collect();
        for v in out.vertices() {
            let at: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            let others: Vec<_> = at.iter().filter(|e| !seams.contains(e)).collect();
            // a corner, or the one vertex of a closed rail
            assert!(
                others.len() != 2 || others[0] == others[1],
                "R {r} off by {c}: a vertex splits a line\n{}",
                listed(out)
            );
        }
    }
}

/// How main answers a plan the ring route does not take, by what stops the ordinary route.
#[derive(Debug, PartialEq, Eq)]
enum Stops {
    CornerSolve,
    NotPlane,
    TooLarge,
    ClosesToPoint,
    /// Nothing does: rims that touch are rounded on the nets as they are (issue 1086).
    Never,
}

/// The faces of `b` as nets, its edges as they are.
fn nets_of(b: &Brep) -> Brep {
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    nurbs_twin_of(b, &all).unwrap().body
}

fn promoting(b: &Brep, ask: BlendAsk, proofs: Proofs, on: bool) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!on);
    blend(
        b,
        &[ask],
        &mut Cx::new(&doc, &settings, &mut Scratch::new(), &Stop::new(), &NoTrace),
    )
}

/// On nets the setting for geometry promotion chooses the route (rows PF6508, PF6451, PF6194).
/// With it on, a ball's net is its ball and a cube face's its plane, read so once by certificate,
/// and the body is the one built from the analytic faces, past the edges' end, at the touch and
/// below it. With it off a net is a net: the ring route does not take the plan, and the ordinary
/// route's refusal stands, one of its own and none of the ring route's; but at the touch the
/// rounds meet as they do on the ball (issue 1086).
#[test]
fn blends_on_nets_meet_as_on_the_ball_they_are_where_promoted() {
    for (ask, r, s, truth, [faces, lines, corners], stops) in [
        (
            round as Ask,
            14.2,
            1.5,
            7_720.732_413_355,
            [20, 48, 30],
            Stops::CornerSolve,
        ),
        (
            chamfer,
            15.0,
            2.0,
            7_652.154_258_649,
            [12, 24, 14],
            Stops::CornerSolve,
        ),
        (
            chamfer,
            13.8,
            1.0,
            7_478.351_285_184,
            [20, 48, 30],
            Stops::NotPlane,
        ),
        (
            chamfer,
            14.0,
            1.0,
            7_559.811_157_221,
            [20, 48, 30],
            Stops::NotPlane,
        ),
        (
            chamfer,
            touch(),
            1.0,
            7_612.480_663_415,
            [20, 48, 30],
            Stops::ClosesToPoint,
        ),
        (
            round,
            touch(),
            1.0,
            7_712.815_612_454,
            [20, 48, 30],
            Stops::Never,
        ),
        (
            round,
            touch(),
            0.25,
            7_720.063_541_951,
            [20, 48, 30],
            Stops::Never,
        ),
        (
            round,
            14.0,
            1.0,
            7_665.846_737_604,
            [20, 48, 30],
            Stops::NotPlane,
        ),
        (
            round,
            13.4,
            2.0,
            7_378.600_553_305,
            [20, 48, 30],
            Stops::TooLarge,
        ),
        (
            chamfer,
            14.1,
            2.5,
            7_125.115_509_699,
            [12, 24, 14],
            Stops::NotPlane,
        ),
    ] {
        let what = format!("R {r} s {s}");
        // made under Sample, as the blend is: the touch's rounds are refused on the nets of
        // the body made under Prove (PF7874)
        let b = capped_under(Proofs::Sample, r, [0.0; 3]);
        let edges = all_of(&b);
        let b = nets_of(&b);
        let got = promoting(&b, ask(edges.clone(), s), Proofs::Sample, true)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        holds(&got, truth, WITHIN, &edges, &what);
        let out = &got.done.body;
        assert_eq!(
            [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ],
            [faces, lines, corners],
            "{what}:\n{}",
            listed(out)
        );
        let off = match promoting(&b, ask(edges.clone(), s), Proofs::Sample, false) {
            Ok(got) if stops == Stops::Never => {
                holds(&got, truth, 1e-4, &edges, &format!("{what}, not promoted"));
                Stops::Never
            }
            Err(InsertError::CornerSolve { .. }) => Stops::CornerSolve,
            Err(InsertError::Unrolled {
                why: RollWhy::NotPlane { .. },
                ..
            }) => Stops::NotPlane,
            Err(InsertError::TooLarge { .. }) => Stops::TooLarge,
            Err(InsertError::FaceClosesToPoint { .. }) => Stops::ClosesToPoint,
            other => panic!("{what}: {:?}", other.map(|g| listed(&g.done.body))),
        };
        assert_eq!(off, stops, "{what}, not promoted");
    }
}

/// Just past the size where the rounds of a centred ball's circles begin to cross, the lens between
/// them thinner than two zones, each two mirror each other and meet in the plane between them (row
/// PF8508; refused by name before, PF7547). R 13.75 is the reported part, 1.0 the
/// reported size, 0.95 one just past its crossing at 0.9467. Truth: as [`all_six`]'s.
#[test]
fn rounds_of_a_centred_ball_meet_in_sharp_lines_however_little_they_cross() {
    for (r, s, truth, net) in [
        (13.75, 0.95, 7_569.190_975_449, false),
        (13.75, 1.0, 7_568.444_171_811, false),
        (13.4, 1.795, 7_384.290_119_958, true),
    ] {
        let b = capped(r, [0.0; 3]);
        let edges = all_of(&b);
        let nets = nets_of(&b);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for part in [Some(&b), net.then_some(&nets)].into_iter().flatten() {
                let what = format!("R {r} s {s} {proofs:?}");
                let got = promoting(part, round(edges.clone(), s), proofs, true)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                crossed(&got, truth, 8, &edges, &what);
            }
        }
    }
}

/// About a ball off the cube's centre the rounds of two rims at different distances do not mirror
/// each other, and their sharp line is not made where they only just cross, the lens no deeper
/// than two zones: they are refused by name before anything is cut, on the ball and planes and on
/// nets read as them, in both modes (row PF7547; the line is owed, PF7980). With the ball 0.1
/// towards one face its rounds meet the four beside it at 1.621476; the depth is the closed form's,
/// 6e-6 and 1.53e-5 at these two sizes.
#[test]
fn rounds_of_an_off_centre_ball_that_only_just_cross_are_refused_by_name() {
    let b = capped(13.4, [0.1, 0.0, 0.0]);
    let edges = all_of(&b);
    let nets = nets_of(&b);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for part in [&b, &nets] {
            for s in [1.6265, 1.6295] {
                let got = promoting(part, round(edges.clone(), s), proofs, true);
                let Err(InsertError::Unrolled {
                    why: RollWhy::LensUnresolved { edge, other },
                    ..
                }) = &got
                else {
                    panic!("{s} {proofs:?}: {:?}", got.map(|g| listed(&g.done.body)));
                };
                assert!(edge != other && edges.contains(edge) && edges.contains(other));
            }
        }
    }
    // nets not read as the ball have no such lens: the ordinary route says what fits
    let net = promoting(&nets, round(edges, 1.6265), Proofs::Sample, false);
    assert!(
        matches!(net, Err(InsertError::TooLarge { .. })),
        "{:?}",
        net.map(|g| listed(&g.done.body))
    );
}

/// Rounds that stop short of each other by less than a zone, or whose rims just meet, do not cross:
/// they are built in both modes, never refused as a lens (row PF7547). Their rims meet at the round
/// `(10 - R / sqrt 2) / (1 - 1 / sqrt 2)`, the size a refusal of a larger one says fits. Truth:
/// closed form ([`ringed`]).
#[test]
fn rounds_that_just_meet_or_stand_a_hair_apart_are_built() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for r in [12.6, 13.4, 14.0] {
        let b = capped(r, [0.0; 3]);
        let edges = all_of(&b);
        let meet = (10.0 - r * half) / (1.0 - half);
        // up to a zone of ball left between the rounds, and well past two; between those main
        // gives a body that is not a manifold, on no route of this test
        for apart in [0.0, 1e-9, 1e-6, 5e-6, 4e-5] {
            let s = meet - apart;
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("R {r}, {apart:e} short of meeting, {proofs:?}");
                let got = built(&b, &[round(edges.clone(), s)], proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                holds(&got, ringed(r, s), WITHIN, &edges, &what);
            }
        }
    }
}

/// Where the rims pass each other on the ball by no more than a zone the blends of two circles just
/// meet, and the body is built so, a ring's on each circle; by an edge's width they are refused by
/// name, never with a defect; past that they meet in sharp lines (row PF8508). `past` is how much
/// larger the blend is than the size at which they meet. A chamfer `s` leaves the ball `s / R`
/// from its circle, so two rims pass by `2 past`; two rounds' by 0.45, 2 and 6 zones here.
#[test]
fn blends_whose_rims_pass_by_an_edges_width_are_refused_by_name() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let r = 13.75_f64;
    let b = capped(r, [0.0; 3]);
    let edges = all_of(&b);
    let rounds = (10.0 - r * half) / (1.0 - half);
    let chamfers = r * (std::f64::consts::FRAC_PI_4 - fmath::acos(10.0 / r));
    for (ask, meet, refused, truth, sizes) in [
        (
            round as Ask,
            rounds,
            2.2e-5,
            ringed(r, rounds),
            [5e-6, 7e-5],
        ),
        (chamfer as Ask, chamfers, 1e-5, 7_556.130_875, [3e-6, 2e-5]),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = built(&b, &[ask(edges.clone(), meet + refused)], proofs);
            assert!(
                matches!(
                    &got,
                    Err(InsertError::Unrolled {
                        why: RollWhy::LensUnresolved { .. },
                        ..
                    })
                ),
                "{refused:e} past meeting: {:?}",
                got.map(|g| listed(&g.done.body))
            );
            for past in sizes {
                let what = format!("{past:e} past meeting {proofs:?}");
                let got = built(&b, &[ask(edges.clone(), meet + past)], proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                // the volume falls by 14 a millimetre for the rounds and 100 for the chamfers
                holds(&got, truth, 3e-3, &edges, &what);
            }
        }
    }
}

/// The volume of the cube of half side 10 and the ball of radius `r` in common, below the touch,
/// with its six rims rounded by `s`: the ball less six caps, each cut at the round's centre
/// height `10 - s` instead and given back its slab under the face, whose radius at the height
/// `h` over the centre's is `ring + sqrt(s^2 - h^2)`, and the ball up to where the round leaves it.
fn ringed(r: f64, s: f64) -> f64 {
    use std::f64::consts::PI;
    let (low, d) = (10.0 - s, r - s);
    let ring = (d * d - low * low).sqrt();
    // the round leaves the ball at the height `foot`, on the line through both centres
    let foot = low * r / d;
    let cap = PI * (r - foot) * (r - foot) * (2.0 * r + foot) / 3.0;
    // pi times the integral of (ring + sqrt(s^2 - h^2))^2 for h from foot - low to s
    let part = |h: f64| {
        let q = (s * s - h * h).max(0.0).sqrt();
        let arc = 0.5 * (h * q + s * s * fmath::atan2(h, q));
        ring * ring * h + 2.0 * ring * arc + s * s * h - h * h * h / 3.0
    };
    let slab = PI * (part(s) - part(foot - low));
    4.0 / 3.0 * PI * r * r * r - 6.0 * (cap - slab)
}
