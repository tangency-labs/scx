// Written for solidcorex. Apache-2.0.
//! Shells of a plate with round bosses that touch along an upright line (row `PF12548`, issue #3229).
//!
//! The join closes the crevice beside the touch, so the bosses hang together by a neck, and their tops
//! share a short edge at its end (#3608; one face before). Inside the walls the bosses stand apart: the hollow has a round of its own in each, and
//! each round ends the wall under its boss's top. One top that was left where it was took the hollow
//! through that lid, and the full check has nothing to say about a boss without a lid. So the volumes are
//! worked out here by hand, and the lids are counted.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, LoopRecord, VertexId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces, shell};
use scx_surface::Surface;

use crate::sc_b11::{block, cylinder, mm, union, vol, with_cx};

/// The plate, its middle at the origin and its bottom at `z = 0`.
const SIDE: f64 = 50.0;
const THICK: f64 = 8.0;
const TOP: f64 = 20.0;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A boss: where it stands on the line through the middle, and its radius.
type Boss = (f64, f64);

/// The plate with `bosses` up to `z = 20`, their line `turn` degrees about `z`.
fn part(bosses: &[Boss], turn: f64) -> Brep {
    let (s, c) = (sin(turn.to_radians()), cos(turn.to_radians()));
    let plate = block([-SIDE / 2.0, -SIDE / 2.0, 0.0], [SIDE, SIDE, THICK]);
    bosses.iter().fold(plate, |b, &(x, r)| {
        union(&b, &cylinder([x * c, x * s, 0.0], [0.0, 0.0, 1.0], r, TOP))
    })
}

/// The faces of `b` on a plane square to `z` at height `z`.
fn level(b: &Brep, z: f64) -> Vec<FaceId> {
    let on = b.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
            && f.uses().all(|u| (u.start().point().z - z).abs() < 1e-7)
    });
    on.map(scx_brep::Face::id).collect()
}

/// What the part with `bosses` keeps where its walls are `t`; `floor` whether the bottom stays.
fn walls(bosses: &[Boss], t: f64, floor: bool) -> f64 {
    let up = TOP - THICK;
    let rounds = |by: f64| -> f64 { bosses.iter().map(|&(_, r)| PI * (r - by) * (r - by)).sum() };
    let from = if floor { t } else { 0.0 };
    let hollow = (SIDE - 2.0 * t) * (SIDE - 2.0 * t) * (THICK - t - from) + rounds(t) * up;
    SIDE * SIDE * THICK + rounds(0.0) * up - hollow
}

fn shelled(b: &Brep, open: &[FaceId], t: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    shelled_on(b, open, t, &Settings::new().with_proofs(proofs))
}

fn shelled_on(b: &Brep, open: &[FaceId], t: f64, settings: &Settings) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    shell(b, open, mm(-t), Join::Extend, cx).map(|d| d.body)
}

fn clean(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap()).is_clean()
}

/// The shell of `b` with its bottom open and with none, in both proof modes: the volume by hand, the
/// check, and a lid of the wall's thickness for every boss.
fn holds(b: &Brep, bosses: &[Boss], t: f64, name: &str) {
    for proofs in BOTH {
        for floor in [false, true] {
            let open = if floor { vec![] } else { level(b, 0.0) };
            assert_eq!(open.len(), usize::from(!floor), "{name}");
            let made = shelled(b, &open, t, proofs)
                .unwrap_or_else(|e| panic!("{name}, floor {floor}, {proofs:?}: {e:?}"));
            let (got, want) = (vol(&made), walls(bosses, t, floor));
            assert!(
                (got - want).abs() < 1e-5,
                "{name}, floor {floor}, {proofs:?}: {got} for {want}"
            );
            assert_eq!(level(&made, TOP - t).len(), bosses.len(), "{name}");
            assert!(clean(&made), "{name}, floor {floor}, {proofs:?}");
        }
    }
}

/// `b` with the two faces `f` and `g` of one plane, which share a vertex, written as one that passes it
/// twice: what a part from outside may hold.
fn as_one(b: &Brep, f: FaceId, g: FaceId) -> Brep {
    let at = |f: FaceId| -> Vec<VertexId> {
        (b.face(f).unwrap().uses())
            .map(|u| u.start().id())
            .collect()
    };
    let (p, q) = (at(f), at(g));
    let v = *p.iter().find(|v| q.contains(v)).unwrap();
    let mut d = b.edit();
    let gone = d.merge_face(g, f).unwrap();
    d.edit_face(f, |r| {
        let mut uses = r.loops.remove(0).uses;
        uses.rotate_left(p.iter().position(|w| *w == v).unwrap());
        let mut more = gone.loops[0].uses.clone();
        more.rotate_left(q.iter().position(|w| *w == v).unwrap());
        uses.extend(more);
        r.loops.insert(0, LoopRecord::new(uses));
    })
    .unwrap();
    with_cx(|cx| {
        d.write_pcurves(f, cx.doc).unwrap();
        d.finish(cx.doc).unwrap().0
    })
}

/// Two bosses that touch along an edge of four walls (no crevice is closed), their tops one face.
fn one_top() -> ([Boss; 2], Brep) {
    let bosses = [(-8.0, 8.0), (8.000_01, 8.0)];
    let b = part(&bosses, 0.0);
    assert!(b.edges().any(|e| e.fins().len() == 4));
    let tops = level(&b, TOP);
    assert_eq!(tops.len(), 2);
    let one = as_one(&b, tops[0], tops[1]);
    assert_eq!(level(&one, TOP).len(), 1);
    (bosses, one)
}

#[test]
fn every_touching_boss_keeps_its_lid() {
    for (r, turn, t) in [
        (8.0, 0.0, 2.0),
        (6.0, 0.0, 2.0),
        (8.0, 30.0, 0.5),
        (6.0, 90.0, 2.0),
        (8.0, 90.0, 3.0),
    ] {
        let bosses = [(-8.0, 8.0), (r, r)];
        let b = part(&bosses, turn);
        holds(&b, &bosses, t, &format!("r {r} turned {turn}, wall {t}"));
    }
}

#[test]
fn every_boss_of_a_row_of_three_keeps_its_lid() {
    let bosses = [(-12.0, 6.0), (0.0, 6.0), (12.0, 6.0)];
    holds(&part(&bosses, 0.0), &bosses, 2.0, "three in a row");
}

#[test]
fn bosses_whose_tops_are_one_face_keep_their_lids() {
    let (bosses, b) = one_top();
    holds(&b, &bosses, 2.0, "one top");
}

#[test]
fn every_boss_of_a_row_of_four_keeps_its_lid() {
    let bosses = [(-13.5, 4.5), (-4.5, 4.5), (4.5, 4.5), (13.5, 4.5)];
    for turn in [0.0, 41.0] {
        let name = format!("four in a row, turned {turn}");
        holds(&part(&bosses, turn), &bosses, 1.5, &name);
    }
}

/// A bore down through one boss has a wall of its own in the hollow; a post on one boss is hollow too, and
/// its lid stands higher.
#[test]
fn a_bore_or_a_post_in_a_touching_boss_costs_no_lid() {
    let bosses = [(-7.5, 7.5), (7.5, 7.5)];
    let (pair, t) = (part(&bosses, 0.0), 1.5);
    let round = |r: f64, z: f64, h: f64| cylinder([7.5, 0.0, z], [0.0, 0.0, 1.0], r, h);
    let bored = crate::sc_b11::cut(&pair, &round(2.0, -1.0, TOP + 2.0));
    let tube = PI * (3.5 * 3.5 * (TOP - t) - 2.0 * 2.0 * TOP);
    let posted = union(&pair, &round(2.5, TOP - 1.0, 4.0));
    let post = PI * (2.5 * 2.5 * 3.0 - 3.0);
    for (b, more, higher) in [(bored, tube, 0), (posted, post, 1)] {
        let want = walls(&bosses, t, false) + more;
        for proofs in BOTH {
            let made = shelled(&b, &level(&b, 0.0), t, proofs).unwrap();
            assert!(
                (vol(&made) - want).abs() < 1e-5,
                "{} for {want}",
                vol(&made)
            );
            assert_eq!(level(&made, TOP - t).len(), 2);
            assert_eq!(level(&made, TOP + 3.0 - t).len(), higher);
            assert!(clean(&made));
        }
    }
}

/// Both tops and both walls moved in one call: the tops go down as the walls part.
#[test]
fn both_tops_go_down_as_their_walls_part() {
    let b = part(&[(-8.0, 8.0), (8.0, 8.0)], 0.0);
    let tops = level(&b, TOP);
    assert_eq!(tops.len(), 2);
    let round = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let asks: Vec<_> = (round.map(scx_brep::Face::id).chain(tops))
        .map(|f| (f, mm(-1.5)))
        .collect();
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx).unwrap()).body;
    let want = SIDE * SIDE * THICK + 2.0 * PI * 6.5 * 6.5 * (TOP - 1.5 - THICK);
    assert!(
        (vol(&made) - want).abs() < 1e-5,
        "{} for {want}",
        vol(&made)
    );
    assert_eq!(level(&made, TOP - 1.5).len(), 2);
    assert!(clean(&made));
}

/// Only the walls of the bosses move here, and the one top follows them in two pieces.
#[test]
fn the_walls_of_bosses_under_one_top_move_in() {
    let (bosses, b) = one_top();
    let round = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let asks: Vec<_> = round.map(|f| (f.id(), mm(-1.0))).collect();
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx).unwrap()).body;
    let less: f64 = (bosses.iter())
        .map(|&(_, r)| PI * (r * r - (r - 1.0) * (r - 1.0)) * (TOP - THICK))
        .sum();
    assert!((vol(&made) - (vol(&b) - less)).abs() < 1e-5);
    assert_eq!(level(&made, TOP).len(), 2);
    assert!(clean(&made));
}

/// Not reached yet, and said so: a boss a little higher than the one it touches.
#[test]
fn touching_bosses_of_two_heights_are_refused_by_name() {
    let plate = part(&[(-8.0, 8.0)], 0.0);
    let b = union(
        &plate,
        &cylinder([8.0, 0.0, 0.0], [0.0, 0.0, 1.0], 8.0, TOP + 1.0),
    );
    for proofs in BOTH {
        let made = shelled(&b, &level(&b, 0.0), 2.0, proofs);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(
                    OffsetUnsupported::TopologyChanges { .. }
                ))
            ),
            "{proofs:?}: {made:?}"
        );
    }
}

/// Too small a budget is said to be that: never a refusal of another name, and no lid is lost.
#[test]
fn a_short_grant_costs_no_lid() {
    let (bosses, one) = one_top();
    let closed = [(-8.0, 8.0), (8.0, 8.0)];
    for (b, bosses) in [(part(&closed, 0.0), closed), (one, bosses)] {
        let (open, want) = (level(&b, 0.0), walls(&bosses, 2.0, false));
        let mut short = 0;
        for grant in (0..24).map(|k| 1 << k) {
            match shelled_on(&b, &open, 2.0, &Settings::new().with_budget(grant)) {
                Ok(made) => assert!((vol(&made) - want).abs() < 1e-5, "{grant}"),
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
                    short += 1;
                }
            }
        }
        assert!((1..24).contains(&short), "{short}");
    }
}
