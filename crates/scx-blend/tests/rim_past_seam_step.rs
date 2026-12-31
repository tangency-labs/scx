// Written for solidcorex. Apache-2.0.
//! A round or chamfer at a hole's rim after the top was pulled up, larger than the pull (#2623).
//! The pulled part is drawn again with the hole and joined on. The wall is one face then, but each
//! part brought its own seam: the seam goes up the old wall, along what is left of the old rim, and
//! up the new wall. A blend larger than the pull leaves the wall below that step, across the old
//! wall's seam.
//!
//! The volumes of the holes come from closed forms, all others from the same shape made in one piece.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// The plate's height before the pull, and the hole's radius.
const LOW: f64 = 10.0;
const R: f64 = 5.0;
/// Where the pulled part's seam stands, in degrees from the old wall's.
const SEAMS: [f64; 5] = [0.0, 1e-3, 30.0, 180.0, 300.0];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// The frame at `z` on the hole's axis, its x and so the seam of what is made there at `degrees`.
fn axis(z: f64, degrees: f64) -> Frame {
    let a = degrees.to_radians();
    let x = Vec3::new(cos(a), sin(a), 0.0);
    Frame::new(Point3::new(20.0, 20.0, z), Vec3::Z, x).unwrap()
}

fn rod(z: f64, degrees: f64, r: f64, h: f64) -> Brep {
    run(Proofs::Prove, |cx| {
        scx_make::cylinder(&axis(z, degrees), mm(r), mm(h), cx)
    })
    .unwrap()
    .body
}

/// What the part is.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    /// A plate with a round hole.
    Hole,
    /// With a hole that widens upward, or narrows.
    Cone(f64, f64),
    /// With a hollow of a ball.
    Ball,
    /// With a hole of radius 5 up to 9, and a wider one of 8 over it.
    Bored,
    /// A round post.
    Post,
}

impl Kind {
    /// The part between the heights `lo` and `hi`, made in one, its seams at `degrees`.
    fn part(self, lo: f64, hi: f64, degrees: f64) -> Brep {
        let tool = match self {
            Self::Post => return rod(lo, degrees, 8.0, hi - lo),
            Self::Hole => rod(-5.0, degrees, R, 30.0),
            Self::Bored => {
                let wide = rod(9.0, degrees, 8.0, 20.0);
                cut(&rod(-5.0, degrees, R, 14.0), &wide, BooleanOp::Union)
            }
            Self::Cone(from, to) => {
                run(Proofs::Prove, |cx| {
                    scx_make::cone(&axis(-5.0, degrees), [from, to].map(mm), mm(25.0), cx)
                })
                .unwrap()
                .body
            }
            Self::Ball => {
                run(Proofs::Prove, |cx| {
                    scx_make::sphere(&axis(5.0, degrees), mm(8.0), cx)
                })
                .unwrap()
                .body
            }
        };
        let at = Frame::new(Point3::new(0.0, 0.0, lo), Vec3::Z, Vec3::X).unwrap();
        let size = [40.0, 40.0, hi - lo].map(mm);
        let stock = run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
            .unwrap()
            .body;
        cut(&stock, &tool, BooleanOp::Subtract)
    }

    /// The part up to [`LOW`], pulled up by each of `pulls` in turn, the seam of each `degrees`
    /// further round.
    fn pulled(self, pulls: &[f64], degrees: f64) -> Brep {
        let mut b = self.part(0.0, LOW, 0.0);
        let (mut from, mut at) = (LOW, 0.0);
        for pull in pulls {
            at += degrees;
            let more = self.part(from, from + pull, at);
            b = cut(&b, &more, BooleanOp::Union);
            from += pull;
        }
        b
    }
}

/// Whether `e` lies at the height `z` and is no seam.
fn level(e: Edge<'_>, z: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    faces[0] != faces[1]
        && [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| {
                let p = curve.point(t);
                (p.z - z).abs() < 1e-6 && hypot(p.x - 20.0, p.y - 20.0) < 12.0
            })
}

fn rim(b: &Brep, z: f64) -> Vec<EdgeId> {
    let on: Vec<EdgeId> = (b.edges().filter(|e| level(*e, z))).map(Edge::id).collect();
    assert!(!on.is_empty(), "{z}");
    on
}

fn sized(round: bool, s: f64) -> (Size, Section) {
    if round {
        (Size::Radius(mm(s)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord)
    }
}

/// What a blend makes: its volume, faces, and edges but the seams.
type Made = (f64, usize, usize);

/// The body with its rims at the heights `on` rounded or chamfered by their sizes, checked in full;
/// the refusal's name where it is refused.
fn blended(b: &Brep, on: &[(f64, bool, f64)], proofs: Proofs) -> Result<Made, &'static str> {
    let asks: Vec<BlendAsk> = on
        .iter()
        .map(|&(z, round, s)| {
            let (size, section) = sized(round, s);
            BlendAsk {
                edges: rim(b, z),
                size,
                section,
            }
        })
        .collect();
    checked(b, &asks, proofs)
}

/// [`blended`] with the blends asked for as they are.
fn checked(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Made, &'static str> {
    run(proofs, |cx| {
        let body = match blend(b, asks, cx) {
            Ok(made) => made.done.body,
            Err(e) => return Err(e.name()),
        };
        let c = scx_check::check(&body, cx, scx_check::Scope::Full).unwrap();
        assert!(
            c.is_clean() && c.class == scx_check::Class::Solid,
            "{proofs:?}: {c:?}"
        );
        let volume = scx_mass::volume(
            &body,
            scx_mass::RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        Ok((
            volume.unwrap().value,
            body.faces().count(),
            body.edges().count(),
        ))
    })
}

/// What the plate `h` high with its hole holds once the hole's rim is rounded or chamfered by `s`.
fn hole_left(h: f64, round: bool, s: f64) -> f64 {
    let off = if round {
        R * s * s * (1.0 - PI / 4.0) + s * s * s * (5.0 / 6.0 - PI / 4.0)
    } else {
        R * s * s / 2.0 + s * s * s / 6.0
    };
    1600.0 * h - PI * R * R * h - 2.0 * PI * off
}

/// The sizes asked after a pull: under it, at it and beside it on both sides, and over it.
fn sizes(pull: f64) -> [f64; 11] {
    let near = [0.0, -1e-7, 1e-7, -1e-5, 1e-5, 1e-3].map(|d| pull + d);
    let [a, b, c, d, e, f] = near;
    [0.5 * pull, a, b, c, d, e, f, pull + 0.1, 3.5, 4.0, 5.5]
}

/// The issue's plate, with its volumes: a round of 4 leaves 18130.375680, a chamfer of 3
/// 18087.876201, after a pull of 2 as on the plate drawn 12 high.
#[test]
fn a_blend_larger_than_the_pull_builds_with_the_issue_s_volumes() {
    for proofs in BOTH {
        for degrees in SEAMS {
            let b = Kind::Hole.pulled(&[2.0], degrees);
            for (round, s, left) in [(true, 4.0, 18_130.375_680), (false, 3.0, 18_087.876_201)] {
                let (volume, faces, _) = blended(&b, &[(12.0, round, s)], proofs).unwrap();
                assert!((volume - left).abs() < 1e-6, "{degrees} {s}: {volume}");
                assert_eq!(faces, 8, "{degrees} {s}");
            }
        }
    }
}

/// Pulls of 1, 2 and 3 with sizes under, at and over them, the pulled part's seam anywhere. The
/// blend is one face, and the rim's rail on the wall is cut at the wall's seam alone.
#[test]
fn a_rim_takes_every_size_after_a_pull() {
    for proofs in BOTH {
        for pull in [1.0, 2.0, 3.0] {
            let h = LOW + pull;
            for degrees in SEAMS {
                let b = Kind::Hole.pulled(&[pull], degrees);
                for round in [true, false] {
                    for s in sizes(pull) {
                        let what = format!("{proofs:?} pull {pull} seam {degrees} {round} {s}");
                        let made = blended(&b, &[(h, round, s)], proofs);
                        let (volume, faces, edges) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        let off = (volume - hole_left(h, round, s)).abs();
                        assert!(off < 1e-6, "{what}: {volume}, off {off}");
                        assert_eq!(faces, 8, "{what}");
                        // the plate drawn so has 17; the step in the seam stays under a smaller blend
                        let step = if s < pull - 1e-4 { 2 } else { 1 };
                        assert!((17..=17 + step).contains(&edges), "{what}: {edges} edges");
                    }
                }
            }
        }
    }
}

/// Two pulls one after the other leave two steps, and a blend may end between them.
#[test]
fn a_rim_takes_every_size_after_two_pulls() {
    for degrees in [30.0, 180.0] {
        let b = Kind::Hole.pulled(&[0.8, 1.2], degrees);
        for round in [true, false] {
            for s in [0.5, 1.2, 1.5, 2.0, 2.1, 4.0] {
                let what = format!("seam {degrees} {round} {s}");
                let made = blended(&b, &[(12.0, round, s)], Proofs::Prove);
                let (volume, faces, _) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = (volume - hole_left(12.0, round, s)).abs();
                assert!(off < 1e-6, "{what}: {volume}, off {off}");
                assert_eq!(faces, 8, "{what}");
            }
        }
    }
}

/// Both rims in one blend: the seam ends on the rail over the step and on the one at the plate's
/// foot. The foot's rim alone is as before.
#[test]
fn the_rims_above_and_below_the_step_are_blended_together() {
    let taken = |round, s| hole_left(12.0, round, 0.0) - hole_left(12.0, round, s);
    let b = Kind::Hole.pulled(&[2.0], 30.0);
    for proofs in BOTH {
        for (round, s) in [(true, 3.0), (false, 3.0), (true, 1.0)] {
            let (volume, faces, _) =
                blended(&b, &[(12.0, round, s), (0.0, true, 1.5)], proofs).unwrap();
            let left = hole_left(12.0, round, s) - taken(true, 1.5);
            assert!((volume - left).abs() < 1e-6, "{round} {s}: {volume}");
            assert_eq!(faces, 9, "{round} {s}");
        }
        for s in [1.0, 2.0, 4.0] {
            let (volume, faces, _) = blended(&b, &[(0.0, true, s)], proofs).unwrap();
            assert!((volume - hole_left(12.0, true, s)).abs() < 1e-6, "{s}");
            assert_eq!(faces, 8, "{s}");
        }
    }
}

/// A conical hole, a ball's hollow, a post and a bore with a shoulder give after a pull what the same
/// part made in one gives, refusals too: where the wall ends at the shoulder it ends there still.
#[test]
fn other_walls_give_what_the_part_made_in_one_gives() {
    let kinds = [
        Kind::Cone(4.0, 9.0),
        Kind::Cone(9.0, 4.0),
        Kind::Ball,
        Kind::Post,
        Kind::Bored,
    ];
    for kind in kinds {
        let one = kind.part(0.0, 12.0, 0.0);
        for degrees in [30.0, 180.0] {
            let b = kind.pulled(&[2.0], degrees);
            for round in [true, false] {
                for s in [1.0, 2.0, 2.1, 3.5, 4.0] {
                    let what = format!("{kind:?} seam {degrees} {round} {s}");
                    let ask = [(12.0, round, s)];
                    let (got, want) = (
                        blended(&b, &ask, Proofs::Prove),
                        blended(&one, &ask, Proofs::Prove),
                    );
                    match (got, want) {
                        (Ok(got), Ok(want)) => {
                            assert!((got.0 - want.0).abs() < 1e-6, "{what}: {got:?} {want:?}");
                            assert_eq!(got.1, want.1, "{what}");
                        }
                        (got, want) => assert_eq!(got.err(), want.err(), "{what}"),
                    }
                }
            }
        }
    }
}

/// The pulled plate as nets and the plate made in one as nets, each against the volume by hand. A round is a
/// fit on both, the same one, up to 1.2e-4 off. The chamfer round the whole wall of the plate made in one is
/// exact, as its nets are proved to be a plane and a cylinder (row `PF12055`). The pulled plate's wall is two
/// nets, and its chamfer is a fit, up to 1.7e-4 off, but for a size that stays on the upper one.
#[test]
fn a_rim_of_nets_takes_every_size_after_a_pull() {
    let nets = |b: Brep| {
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        assert!((net.faces()).all(|f| matches!(f.surface(), Surface::Nurbs(_))));
        net
    };
    let b = nets(Kind::Hole.pulled(&[2.0], 30.0));
    let one = nets(Kind::Hole.part(0.0, 12.0, 0.0));
    for proofs in BOTH {
        for round in [true, false] {
            for s in [1.0, 2.0, 2.1, 3.0, 4.0] {
                let ask = [(12.0, round, s)];
                let made = blended(&b, &ask, proofs);
                let (volume, faces, _) = made.unwrap_or_else(|e| panic!("{round} {s}: {e}"));
                let (want, ..) = blended(&one, &ask, proofs).unwrap();
                assert_eq!(faces, 8, "{round} {s}");
                let hand = hole_left(12.0, round, s);
                if round {
                    assert!((volume - want).abs() < 1e-6, "{s}: {volume} {want}");
                } else {
                    assert!((want - hand).abs() < 1e-6, "{s}: {want} {hand}");
                }
                let off = (volume - hand).abs();
                assert!(off < 2e-4, "{round} {s}: {volume}, off {off}");
            }
        }
    }
}

/// A straight seam in two pieces, a vertex of it alone between them, and a rim in two edges over the
/// step: neither is a seam's end or a hole's.
#[test]
fn a_seam_in_two_pieces_and_a_rim_in_two_edges_change_nothing() {
    let split = |b: &Brep, e: EdgeId, t: f64| {
        let cut = run(Proofs::Prove, |cx| scx_local::split_edge(b, e, t, cx));
        cut.unwrap().done.body
    };
    let span = |b: &Brep, e: EdgeId| match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { interval, .. } => *interval,
        EdgeShape::Collapsed => panic!("{e:?}"),
    };
    let one = Kind::Hole.part(0.0, 12.0, 0.0);
    let seam = one
        .edges()
        .find(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces[0] == faces[1]
        })
        .unwrap()
        .id();
    let its = span(&one, seam);
    let straight = split(&one, seam, its.min() + its.length() * 10.0 / 12.0);
    let step = Kind::Hole.pulled(&[2.0], 30.0);
    let top = rim(&step, 12.0)[0];
    let its = span(&step, top);
    let halves = split(&step, top, its.min() + 0.3 * its.length());
    assert_eq!(rim(&halves, 12.0).len(), 2);
    for (name, b) in [("seam", &straight), ("rim", &halves)] {
        for round in [true, false] {
            for s in [1.0, 2.0, 2.1, 4.0] {
                let what = format!("{name} {round} {s}");
                let made = blended(b, &[(12.0, round, s)], Proofs::Prove);
                let (volume, ..) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = (volume - hole_left(12.0, round, s)).abs();
                assert!(off < 1e-6, "{what}: {volume}, off {off}");
            }
        }
    }
}

/// A low plate pulled up twice, both rims blended at once: each seam piece before its own rail goes, and
/// the two rails end the one piece between the steps at its two ends.
#[test]
fn both_rims_end_on_the_wall_between_two_steps() {
    let taken = |round, s| hole_left(12.0, round, 0.0) - hole_left(12.0, round, s);
    for degrees in [30.0, 180.0] {
        let mut b = Kind::Hole.part(0.0, 2.0, 0.0);
        for (lo, hi, at) in [(2.0, 10.0, degrees), (10.0, 12.0, 2.0 * degrees)] {
            b = cut(&b, &Kind::Hole.part(lo, hi, at), BooleanOp::Union);
        }
        for proofs in BOTH {
            for [(top, s), (foot, t)] in [
                [(true, 3.0), (true, 3.0)],
                [(false, 4.0), (true, 2.5)],
                [(true, 3.0), (false, 1.0)],
                [(false, 1.0), (false, 3.0)],
            ] {
                let what = format!("{degrees} {proofs:?} {top} {s}, {foot} {t}");
                let left = hole_left(12.0, top, s) - taken(foot, t);
                // whichever rim is asked for first
                let mut asks = [(12.0, top, s), (0.0, foot, t)];
                for _ in 0..2 {
                    let made = blended(&b, &asks, proofs);
                    let (volume, faces, _) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!((volume - left).abs() < 1e-6, "{what}: {volume}, not {left}");
                    assert_eq!(faces, 9, "{what}");
                    asks.reverse();
                }
            }
        }
    }
}

/// A chamfer with unequal setbacks passes the step by the setback along the wall, whatever the one on
/// the top is.
#[test]
fn an_unequal_chamfer_passes_the_step_by_its_setback_on_the_wall() {
    let b = Kind::Hole.pulled(&[2.0], 30.0);
    let on = rim(&b, 12.0);
    let top = (b.edge(on[0]).unwrap().fins().map(|f| f.face))
        .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    for proofs in BOTH {
        for (across, down) in [(1.5, 3.0), (3.0, 1.5), (1.5, 2.0), (3.0, 2.0 + 1.1e-5)] {
            let size = Size::Chamfer(Chamfer::Distances {
                first: mm(across),
                second: mm(down),
                along: top,
            });
            let ask = BlendAsk {
                edges: on.clone(),
                size,
                section: Section::Chord,
            };
            let (volume, faces, _) = checked(&b, &[ask], proofs).unwrap();
            // the cut triangle's centroid stands a third of `across` outside the hole
            let off = PI * across * down * (R + across / 3.0);
            let left = hole_left(12.0, true, 0.0) - off;
            assert!(
                (volume - left).abs() < 1e-6,
                "{across} {down}: {volume}, not {left}"
            );
            assert_eq!(faces, 8, "{across} {down}");
        }
    }
}

/// A grant that doesn't cover the reading of the seam ends the call as exhausted, never as a refusal.
#[test]
fn a_short_grant_ends_the_reading_of_the_step_as_exhausted() {
    let b = Kind::Hole.pulled(&[2.0], 30.0);
    let ask = [BlendAsk {
        edges: rim(&b, 12.0),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    let within = |limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&b, &ask, &mut cx).map(|made| made.done.report.work)
    };
    let work = within(u64::MAX).unwrap();
    for sixteenth in 0..16 {
        let e = within(work * sixteenth / 16).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{sixteenth}: {e:?}");
    }
}

/// The tilt of a leaning top, in degrees.
const LEAN: f64 = 8.0;

/// The part between the heights `lo` and 13, its seam at `degrees` and its top leaning by [`LEAN`] about
/// the line along y through the hole's axis.
fn leaning(lo: f64, degrees: f64) -> Brep {
    let (s, c) = (sin(LEAN.to_radians()), cos(LEAN.to_radians()));
    let along = Vec3::new(c, 0.0, s);
    let corner = Point3::new(20.0, 20.0, 13.0) + along * -100.0 + Vec3::Y * -100.0;
    let over = Frame::new(corner, Vec3::new(-s, 0.0, c), along).unwrap();
    let size = [200.0, 200.0, 50.0].map(mm);
    let over = run(Proofs::Prove, |cx| scx_make::block(&over, size, cx)).unwrap();
    cut(
        &Kind::Hole.part(lo, 30.0, degrees),
        &over.body,
        BooleanOp::Subtract,
    )
}

/// The hole's upper rim on the leaning top.
fn leaning_rim(b: &Brep) -> Vec<EdgeId> {
    let slope = sin(LEAN.to_radians()) / cos(LEAN.to_radians());
    let on = b.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| {
                let p = curve.point(t);
                (p.z - 13.0 - slope * (p.x - 20.0)).abs() < 1e-6
                    && hypot(p.x - 20.0, p.y - 20.0) < 6.0
            })
    });
    on.map(Edge::id).collect()
}

/// Under a leaning top the rail leans too, and may cross the wall's level step twice beside the seam that
/// goes down from the rim. Each size gives the body of the part made in one, or says that where the seam
/// is crossed isn't decided: never a body whose seam runs through the blend.
#[test]
fn a_leaning_rim_over_a_step_is_right_or_undecided_by_name() {
    let one = leaning(0.0, 0.0);
    for (old, new) in [(0.0, 300.0), (90.0, 0.0), (0.0, 180.0)] {
        let low = Kind::Hole.part(0.0, LOW, old);
        let b = cut(&low, &leaning(LOW, new), BooleanOp::Union);
        for round in [true, false] {
            for s in [1.5, 2.9, 3.0, 3.4, 5.0] {
                let what = format!("seams {old} {new}, {round} {s}");
                let ask = |b: &Brep| {
                    let (size, section) = sized(round, s);
                    BlendAsk {
                        edges: leaning_rim(b),
                        size,
                        section,
                    }
                };
                let want = checked(&one, &[ask(&one)], Proofs::Prove).unwrap();
                match checked(&b, &[ask(&b)], Proofs::Prove) {
                    Ok(got) => {
                        assert!((got.0 - want.0).abs() < 1e-5, "{what}: {got:?} {want:?}");
                        assert_eq!(got.1, want.1, "{what}");
                    }
                    Err(e) => {
                        assert_eq!(e, "blend_seam_undecided", "{what}");
                        assert!((2.0..4.0).contains(&s), "{what}");
                    }
                }
            }
        }
    }
}

/// Where the plate is made of nets and the rail runs 1e-5 over the step, all along it, how the two lie
/// isn't read at the zone's edge. The rail is clear of the step, and the seam ends in its first piece.
#[test]
fn a_rail_at_the_zone_s_edge_over_the_step_is_clear_of_it() {
    let pulled = Kind::Hole.pulled(&[1.0], 30.0);
    let b = scx_bodyq::nurbs_twin(&pulled, &[]).unwrap().body;
    for proofs in BOTH {
        for round in [true, false] {
            let s = 1.0 - 1e-5;
            let (volume, faces, _) = blended(&b, &[(11.0, round, s)], proofs).unwrap();
            let off = (volume - hole_left(11.0, round, s)).abs();
            assert!(off < 1e-4, "{round}: {volume}, off {off}");
            assert_eq!(faces, 8, "{round}");
        }
    }
}
