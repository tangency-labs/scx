// Written for solidcorex. Apache-2.0.
//! A step stands out over the rounded corner of the block below it, and its upright edge is blended by
//! more than it stands out (row `PF13338`): the blend ends flush on the block's top, whichever end is
//! asked for, whatever the size, and on spline copies as on the part.
//!
//! The step is 2 high and square at that edge, so a blend of `r` takes `2 r^2 (1 - PI / 4)` rounded and
//! `r^2` chamfered.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndStyle, InsertError, Size, blend_with};
use scx_boolean::{Imprint, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{arc, block, edge_at, extrude_xy, line, mm, union, vol, with_cx};

const STYLES: [EndStyle; 3] = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];

/// The step on the block whose corner is rounded by `corner`: by 7 it stands out by 1.14 along its side, by
/// 5 by 0.17, by 3 not at all.
fn part(corner: f64) -> Brep {
    let (x, y) = (32.0, 15.0);
    let plate = extrude_xy(
        vec![
            line([0.0, -y], [x, -y]),
            line([x, -y], [x, y - corner]),
            arc([x - corner, y - corner], corner, 0.0, FRAC_PI_2),
            line([x - corner, y], [0.0, y]),
            line([0.0, y], [0.0, -y]),
        ],
        vec![],
        0.0,
        6.0,
    );
    union(&plate, &block([10.0, -14.5, 6.0], [19.5, 29.0, 2.0]))
}

/// The step's upright edge over the rounded corner.
fn upright(b: &Brep) -> EdgeId {
    edge_at(b, [29.5, 14.5, 7.0])
}

fn ask(edge: EdgeId, round: bool, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: if round {
            Size::Radius(mm(r))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

fn holds(
    (b, edge): (&Brep, EdgeId),
    (round, r): (bool, f64),
    ends: EndStyle,
    proofs: Proofs,
    what: &str,
) {
    let what = format!("{what} size {r} round {round} {ends:?} {proofs:?}");
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let made = blend_with(b, &[ask(edge, round, r)], &opts, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done;
    let report = scx_check::check(&made.body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let want = 2.0 * r * r * if round { 1.0 - FRAC_PI_4 } else { 0.5 };
    let took = vol(b) - vol(&made.body);
    assert!(
        (took - want).abs() < 1e-6,
        "{what}: took {took}, not {want}"
    );
    // it neither stopped short nor ran on
    let moved = made.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::BlendRanPastEnd { .. }
                | WarningKind::BlendStoppedAtEnd { .. }
                | WarningKind::BlendStoppedUnderRise { .. }
        )
    });
    assert!(!moved, "{what}: {:?}", made.report.warnings);
}

/// Sizes that take the overhang away and, beside the block that is under the whole step, any.
#[test]
fn a_blend_that_takes_an_overhang_away_ends_flush_in_every_style() {
    for (corner, sizes) in [
        (7.0, [2.0, 4.0, 10.0]),
        (5.0, [0.5, 3.0, 10.0]),
        (3.0, [0.5, 3.0, 10.0]),
    ] {
        let b = part(corner);
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (b, what) in [(&b, "part"), (&nets, "splines")] {
            for r in sizes {
                for round in [true, false] {
                    let on = (b, upright(b));
                    for ends in STYLES {
                        let what = format!("{what} corner {corner}");
                        holds(on, (round, r), ends, Proofs::Prove, &what);
                    }
                    holds(on, (round, r), EndStyle::Square, Proofs::Sample, what);
                }
            }
        }
    }
}

/// `b` turned about a line askew to all its faces, its edges the same ones.
fn turned(b: &Brep) -> Brep {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, -2.0, 3.0), 0.717).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &Document::default()).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// The part turned, as it is and as a spline copy made before or after the turn, whole and with its faces
/// divided at x = 24. On a copy turned after it was made the rail leaves its face beside the edge's end by
/// rounding (1e-15), which is no leave between the ends: a chamfer of 4 was judged to run into the block and
/// refused.
#[test]
fn a_turned_spline_copy_ends_as_the_part_does() {
    let whole = part(7.0);
    let tool = block([24.0, -50.0, -50.0], [100.0, 100.0, 100.0]);
    let divided = with_cx(|cx| imprint(&whole, &tool, Imprint::Edges, cx)).unwrap();
    for (b, cut) in [(&whole, "whole"), (&divided.body, "divided")] {
        let edge = upright(b);
        let nets = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (b, copy) in [
            (turned(b), "part"),
            (turned(&nets(b)), "copied, then turned"),
            (nets(&turned(b)), "turned, then copied"),
        ] {
            for round in [true, false] {
                for ends in STYLES {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let what = format!("{cut} {copy}");
                        holds((&b, edge), (round, 4.0), ends, proofs, &what);
                    }
                }
            }
        }
    }
}

/// A budget too small ends the call as spent and a stop as a stop, never as another refusal.
#[test]
fn a_blend_beside_an_overhang_is_paid_for() {
    let part = part(7.0);
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    for b in [&part, &nets] {
        let run = |grant: u64, halted: bool| -> Result<(), InsertError> {
            let doc = Document::default();
            let settings = Settings::new().with_budget(grant);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if halted {
                stop.set();
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asks = [ask(upright(b), true, 4.0)];
            blend_with(b, &asks, &BlendOptions::default(), &mut cx).map(|_| ())
        };
        let (mut grant, mut spent) = (1, 0);
        while let Err(e) = run(grant, false) {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
            spent += 1;
            grant += grant / 8 + 1;
            assert!(grant < 1_000_000);
        }
        assert!(spent > 0);
        let stopped = run(u64::MAX, true).unwrap_err();
        assert_eq!(stopped.kind(), ErrorKind::Cancelled);
    }
}
