// Written for solidcorex. Apache-2.0.
//! The top of a block moved with a round beside it, by Move Face and by Offset Face, on planes and
//! cylinders and on their exact spline copies (rows `PF13676`, `PF13677`; issues 4360 and 4361). The
//! round keeps its radius in all four, whatever is cut through it. Move Face left the spline round
//! where it was and cut it, 22799.576 for 22785.514 with the top in by 1, and Offset Face refused a
//! round that a hole cuts clean across.
//!
//! The volumes are this file's own integrals over the finished shape: the width of the cut at each
//! `x` times the height of the part there, and the area of each level section.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::sqrt;
use scx_offset::{Join, OffsetError, direct, offset_faces};

use crate::sc_b12::{block, cut, cylinder, face_at, fillet, mm, vol};

const SIZE: [f64; 3] = [40.0, 30.0, 20.0];
const R: f64 = 1.5;
const MOVES: [f64; 3] = [1.0, -1.0, -2.0];

/// The middles of the four top edges.
const RIM: [[f64; 3]; 4] = [
    [40.0, 15.0, 20.0],
    [0.0, 15.0, 20.0],
    [20.0, 0.0, 20.0],
    [20.0, 30.0, 20.0],
];

/// What is cut through the round at x = 40.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Cut {
    None,
    /// An upright hole of this radius about (x, 15).
    Hole(f64, f64),
    /// A slot from x = 34 out through the side, 6 wide.
    Slot,
}

/// A hole through the side, which cuts the round clean across.
const ACROSS: Cut = Cut::Hole(40.0, 4.0);
/// A hole inside the round's own width.
const INSIDE: Cut = Cut::Hole(39.25, 0.5);
/// A hole that only touches the line where the round begins.
const TOUCHING: Cut = Cut::Hole(34.5, 4.0);
/// A hole that takes half a millimetre of the round.
const GRAZING: Cut = Cut::Hole(35.0, 4.0);

fn block_with(edges: &[[f64; 3]], what: Cut) -> Brep {
    let b = fillet(&block([0.0; 3], SIZE), edges, R);
    match what {
        Cut::None => b,
        Cut::Hole(x, r) => cut(&b, &cylinder([x, 15.0, -1.0], [0.0, 0.0, 1.0], r, 30.0)),
        Cut::Slot => cut(&b, &block([34.0, 12.0, -1.0], [10.0, 6.0, 30.0])),
    }
}

/// The integral of `f` from `a` to `b`, by Simpson's rule.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000_u32;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// What `what` takes out of the block of height `h`.
fn taken(what: Cut, h: f64) -> f64 {
    let begins = SIZE[0] - R;
    let height = |x: f64| {
        let past = (x - begins).max(0.0);
        h - R + sqrt((R * R - past * past).max(0.0))
    };
    let (width, from, to): (Box<dyn Fn(f64) -> f64>, f64, f64) = match what {
        Cut::None => return 0.0,
        Cut::Slot => (Box::new(|_| 6.0), 34.0, SIZE[0]),
        Cut::Hole(c, r) => (
            Box::new(move |x| 2.0 * sqrt((r * r - (x - c) * (x - c)).max(0.0))),
            c - r,
            (c + r).min(SIZE[0]),
        ),
    };
    // by the sine of an angle, which is smooth where a width or the round's height has a root
    let part = |a: f64, b: f64| {
        let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
        let at = |t: f64| {
            let x = mid + half * sin(t);
            width(x) * height(x) * half * cos(t)
        };
        integral(at, -PI / 2.0, PI / 2.0)
    };
    if from < begins && begins < to {
        part(from, begins) + part(begins, to)
    } else {
        part(from, to)
    }
}

/// The block of height `h` with one round along x = 40.
fn one_round(what: Cut, h: f64) -> f64 {
    SIZE[0] * SIZE[1] * h - (1.0 - PI / 4.0) * R * R * SIZE[1] - taken(what, h)
}

/// The block of height `h` with a round along each top edge, its uprights rounded by `upright`.
fn four_rounds(upright: f64, what: Cut, h: f64) -> f64 {
    let level = |s: f64| {
        let r = upright - s.min(upright);
        (SIZE[0] - 2.0 * s) * (SIZE[1] - 2.0 * s) - (4.0 - PI) * r * r
    };
    let rim = integral(|t| level(R - R * cos(t)) * R * cos(t), 0.0, PI / 2.0);
    level(0.0) * (h - R) + rim - taken(what, h)
}

fn whole(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The top of `b` moved by `d` with Move Face, or with Offset Face.
fn moved(b: &Brep, d: f64, offset: bool, settings: &Settings) -> Result<Brep, OffsetError> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let top = face_at(b, [10.0, 15.0, SIZE[2]]);
    if offset {
        offset_faces(b, &[(top, mm(d))], Join::Extend, cx).map(|m| m.body)
    } else {
        direct::move_faces(b, &[top], Motion::Offset(mm(d)), cx).map(|m| m.body)
    }
}

/// How a move is asked: with Offset Face or Move Face, and with geometry promotion off.
type Asked = (bool, bool);

/// Every move has to be built.
const fn all_built(_: Asked) -> bool {
    false
}

/// What is wrong with the top of `exact` and of its spline copy moved by each of [`MOVES`], by both
/// commands, under both proof modes and, on splines, with geometry promotion on and off. On splines a
/// move for which `open` holds may be refused by name, or leave the full check undecided. It may not be
/// wrong, or end in an internal error.
fn wrong(
    name: &str,
    exact: &Brep,
    want: impl Fn(f64) -> f64,
    open: impl Fn(Asked) -> bool,
) -> Vec<String> {
    let spline = nurbs_twin_of(exact, &whole(exact)).unwrap().body;
    let mut bad = Vec::new();
    for (b, kinds) in [(exact, &[false][..]), (&spline, &[false, true])] {
        for (d, offset) in MOVES.into_iter().flat_map(|d| [(d, false), (d, true)]) {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for &off in kinds {
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off);
                    let may = kinds.len() > 1 && open((offset, off));
                    let found = match moved(b, d, offset, &settings) {
                        Err(OffsetError::Stopped | OffsetError::Exhausted) => {
                            Some("out of work".to_owned())
                        }
                        Err(e)
                            if may
                                && matches!(
                                    e.kind(),
                                    ErrorKind::Refused | ErrorKind::Unsupported
                                ) =>
                        {
                            None
                        }
                        Err(e) => Some(format!("{e:?}")),
                        Ok(made) => unsound(&made, b.faces().len(), want(SIZE[2] + d), may),
                    };
                    let command = if offset { "offset" } else { "move" };
                    let kind = if kinds.len() > 1 { "spline" } else { "exact" };
                    bad.extend(found.map(|w| {
                        format!("{name} {kind} {command} {d} {proofs:?} promotion off {off}: {w}")
                    }));
                }
            }
        }
    }
    bad
}

fn unsound(made: &Brep, faces: usize, want: f64, undecided: bool) -> Option<String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let c = scx_check::check(made, cx, Scope::Full).unwrap();
    let got = vol(made);
    let clean = c.is_clean() || undecided && c.list.is_empty();
    (!(clean && c.class == Class::Solid)
        || (got - want).abs() > 1e-5
        || made.faces().len() != faces)
        .then(|| {
            format!(
                "{got} for {want}, {} faces for {faces}, {c:?}",
                made.faces().len()
            )
        })
}

#[test]
fn one_round_keeps_its_radius() {
    let bad = wrong(
        "plain",
        &block_with(&RIM[..1], Cut::None),
        |h| one_round(Cut::None, h),
        all_built,
    );
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_round_cut_clean_across_keeps_its_radius() {
    for (name, what) in [("hole", ACROSS), ("slot", Cut::Slot)] {
        let bad = wrong(
            name,
            &block_with(&RIM[..1], what),
            |h| one_round(what, h),
            all_built,
        );
        assert!(bad.is_empty(), "{bad:#?}");
    }
}

/// A spline round with a hole in it comes off only where the hole is filled first, which Offset Face
/// does where it may promote geometry. Open: the same in Move Face, and with promotion off.
const fn holed((offset, off): Asked) -> bool {
    !offset || off
}

#[test]
fn a_round_with_a_hole_at_its_edge_keeps_its_radius() {
    for (name, what) in [("grazing", GRAZING), ("touching", TOUCHING)] {
        let bad = wrong(
            name,
            &block_with(&RIM[..1], what),
            |h| one_round(what, h),
            holed,
        );
        assert!(bad.is_empty(), "{bad:#?}");
    }
}

#[test]
fn a_round_with_a_hole_inside_it_keeps_its_radius() {
    let bad = wrong(
        "inside",
        &block_with(&RIM[..1], INSIDE),
        |h| one_round(INSIDE, h),
        holed,
    );
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Open with promotion off: for some moves the rounds do not go back on the sharp rim, an edge of which
/// ends about 1e-13 from a knot, and one body is right but the full check does not decide it.
#[test]
fn rounds_along_all_four_edges_keep_their_radius() {
    let bad = wrong(
        "rim",
        &block_with(&RIM, Cut::None),
        |h| four_rounds(0.0, Cut::None, h),
        |(_, off)| off,
    );
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn four_rounds_with_a_hole_across_one_keep_their_radius() {
    let mut back = RIM;
    back.reverse();
    for (name, rim) in [("rim and hole", RIM), ("rim the other way and hole", back)] {
        let bad = wrong(
            name,
            &block_with(&rim, ACROSS),
            |h| four_rounds(0.0, ACROSS, h),
            // a spline round cut by the hole doesn't always go back: its corners may find no mitre
            |_| true,
        );
        assert!(bad.is_empty(), "{bad:#?}");
    }
}

#[test]
fn a_rim_over_rounded_uprights_keeps_its_radius() {
    let corners = [[0.0, 0.0], [40.0, 0.0], [0.0, 30.0], [40.0, 30.0]].map(|[x, y]| [x, y, 10.0]);
    let posts = fillet(&block([0.0; 3], SIZE), &corners, 8.0);
    let b = fillet(&posts, &RIM[..1], R);
    let bad = wrong(
        "uprights",
        &b,
        |h| four_rounds(8.0, Cut::None, h),
        all_built,
    );
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A round cut clean across, exact and as splines, offset under budgets that grow from nothing: each
/// one too small ends as spent, and the first that does gives the right body. A stop set before the
/// start ends as a stop.
#[test]
fn a_cut_round_out_of_work_or_stopped_says_so() {
    let exact = block_with(&RIM[..1], ACROSS);
    let spline = nurbs_twin_of(&exact, &whole(&exact)).unwrap().body;
    for (name, b) in [("exact", &exact), ("spline", &spline)] {
        let mut grant = 0_u64;
        let made = loop {
            match moved(b, 1.0, true, &Settings::new().with_budget(grant)) {
                Ok(made) => break made,
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{name} {grant}: {e:?}"),
            }
            grant += grant / 2 + 1;
        };
        assert!(grant > 0, "{name}");
        let want = one_round(ACROSS, SIZE[2] + 1.0);
        let bad = unsound(&made, b.faces().len(), want, false);
        assert!(bad.is_none(), "{name} {grant}: {bad:?}");
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        stop.set();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let top = face_at(b, [10.0, 15.0, SIZE[2]]);
        let ended = offset_faces(b, &[(top, mm(1.0))], Join::Extend, cx).map(|m| m.body);
        assert_eq!(ended.unwrap_err().kind(), ErrorKind::Cancelled, "{name}");
    }
}
