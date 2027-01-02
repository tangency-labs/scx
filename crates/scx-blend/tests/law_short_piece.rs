// Written for solidcorex. Apache-2.0.
//! A rolling ball whose radius changes its slope twice within a short stretch (row `PF13656`).
//!
//! On the block 50 x 30 x 20 the edge at `x = 0, z = 20` is rounded, the radius even between the
//! places `0, a, a + g, 30` along it. The ball at a change of slope touches the round before and
//! the round after on two circles that lean along the edge: at one of the two places they stand
//! apart and the ball's own zone lies between them, at the other the rounds cross. Where `g` is
//! short, that crossing leans as far as the zone's circle, and at its middle the round between
//! has nothing left. Such a round is refused with both places; a longer one builds.
//!
//! The volumes are apart from both kernels: over each point near the edge the block is left up to
//! the highest ball of the law, carried on past both ends, by Gauss' rule on panels of 0.02 and
//! of 0.01 near the changes, the two within 2e-7 of each other.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, CornerError, EdgeLaw, InsertError, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

const LONG: f64 = 30.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, grant: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs).with_budget(grant);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block, its faces their exact spline images where `twin`, its edge and that edge's end at
/// `y = 0`, or at `y = 30` where `back`.
fn block(twin: bool, back: bool) -> (Brep, EdgeId, VertexId) {
    let size = [mm(50.0), mm(LONG), mm(20.0)];
    let mut body = made::block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body;
    if twin {
        body = nurbs_twin(&body, &[]).unwrap().body;
    }
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m - Point3::new(0.0, LONG / 2.0, 20.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let end = Point3::new(0.0, if back { LONG } else { 0.0 }, 20.0);
    let from = body
        .vertices()
        .find(|v| (v.point() - end).length() < 1e-9)
        .unwrap()
        .id();
    (body, edge, from)
}

/// One way to ask the round: the proofs, spline faces or not, the law read from the far end or not.
type Way = (Proofs, bool, bool);

fn ways() -> impl Iterator<Item = Way> {
    [Proofs::Sample, Proofs::Prove]
        .into_iter()
        .flat_map(|p| [false, true].map(|twin| (p, twin)))
        .flat_map(|(p, twin)| [false, true].map(|back| (p, twin, back)))
}

/// [`ways`] for a change at `a`: on planes alone where the last piece is under a millimetre long
/// and its zone's circle leans from the end, which a spline end face does not cut yet
/// (`RibNeedsGeneral`, before any corner is read).
fn ways_at(a: f64) -> impl Iterator<Item = Way> {
    ways().filter(move |&(_, twin, _)| !twin || a < 29.0)
}

/// The block rounded by the radii `r` at `0, a, a + g, 30`.
fn rounded(at: (f64, f64), r: [f64; 4], way: Way) -> Result<Brep, InsertError> {
    granted(at, r, way, u64::MAX)
}

/// [`rounded`] on `grant` units of work.
fn granted(
    (a, g): (f64, f64),
    r: [f64; 4],
    (proofs, twin, back): Way,
    grant: u64,
) -> Result<Brep, InsertError> {
    let (body, edge, from) = block(twin, back);
    let (mut at, mut r) = ([a / LONG, (a + g) / LONG], r.map(mm));
    if back {
        at = [1.0 - at[1], 1.0 - at[0]];
        r.reverse();
    }
    let knots = [0.0, 0.0, at[0], at[1], 1.0, 1.0];
    let law = EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, 1, &knots, &r, from);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::law(law.unwrap()),
        section: Section::Circle,
    };
    with_cx(proofs, grant, |cx| blend(&body, &[ask], cx)).map(|b| b.done.body)
}

/// Built every way: the full check finds nothing, and the volume is the balls'.
fn builds(at: (f64, f64), r: [f64; 4], want: f64) {
    for way in ways_at(at.0) {
        let what = format!("{at:?} {r:?} {way:?}");
        let out = rounded(at, r, way).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        right(&out, want, &what, way.0);
    }
}

/// The full check finds nothing on `out`, and its volume is `want`.
fn right(out: &Brep, want: f64, what: &str, proofs: Proofs) {
    let found = with_cx(proofs, u64::MAX, |cx| {
        scx_check::check(out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.class == Class::Solid && found.list.is_empty(),
        "{what}: {:?} {:?}",
        found.class,
        found.list
    );
    let got = volume(
        out,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 2e-5, "{what}: {got}, by hand {want}");
}

/// Refused every way, naming the two places on the edge.
fn refused(at: (f64, f64), r: [f64; 4]) {
    for way in ways_at(at.0) {
        let got = rounded(at, r, way).map(|b| b.faces().count());
        let Err(InsertError::CornerSolve {
            cause: CornerError::LawCornersCross { from, to, .. },
            ..
        }) = got
        else {
            panic!("{at:?} {r:?} {way:?}: {got:?}");
        };
        let mut ys = [from, to].map(|p| {
            assert!(p.x.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9, "{p:?}");
            p.y
        });
        ys.sort_by(f64::total_cmp);
        assert!(
            (ys[0] - at.0).abs() < 1e-6 && (ys[1] - at.0 - at.1).abs() < 1e-6,
            "{at:?} {way:?}: {ys:?}"
        );
    }
}

/// The issue's four rows, and shorter stretches still.
#[test]
fn two_changes_of_slope_too_near_each_other_are_refused_with_both_places() {
    refused((29.1, 0.3), [3.5, 3.5, 3.3, 3.0]);
    refused((15.0, 0.3), [3.5, 3.5, 3.3, 3.0]);
    refused((15.0, 0.3), [3.5, 3.5, 3.3, 1.0]);
    refused((15.0, 0.3), [3.5, 3.5, 3.3, 0.5]);
    refused((15.0, 0.1), [3.5, 3.5, 3.3, 3.0]);
}

/// The zone first and the crossing after it, and a radius that turns back.
#[test]
fn a_radius_that_grows_or_turns_back_within_a_short_stretch_is_refused_too() {
    refused((20.0, 0.35), [3.0, 3.0, 3.3, 3.5]);
    refused((15.0, 0.2), [3.0, 3.3, 3.2, 3.0]);
}

/// The issue's rows that were right stay as they are.
#[test]
fn two_changes_of_slope_further_apart_build_to_the_balls_volume() {
    builds((20.0, 0.35), [3.5, 3.5, 3.3, 3.0], 29_926.072_190);
    builds((20.0, 0.4), [3.5, 3.5, 3.3, 3.0], 29_926.048_382);
    builds((20.0, 0.45), [3.5, 3.5, 3.3, 3.0], 29_926.025_240);
    builds((29.1, 0.5), [3.5, 3.5, 3.3, 3.0], 29_921.676_812);
    builds((15.0, 0.5), [3.5, 3.5, 3.3, 1.0], 29_943.759_505);
    builds((20.0, 0.35), [3.0, 3.0, 3.2, 3.0], 29_940.806_705);
}

/// The refusal is the answer from the least grant that reaches it; a unit less runs out, and says
/// so.
#[test]
fn a_grant_one_short_runs_out_and_is_not_taken_for_the_refusal() {
    let run = |grant| {
        let way = (Proofs::Prove, false, false);
        granted((15.0, 0.3), [3.5, 3.5, 3.3, 3.0], way, grant)
            .map(|b| b.faces().count())
            .unwrap_err()
    };
    let out = |e: &InsertError| matches!(e, InsertError::Exhausted(_));
    let (mut short, mut enough) = (0, 1 << 30);
    assert!(out(&run(short)) && !out(&run(enough)));
    while enough - short > 1 {
        let mid = short + (enough - short) / 2;
        if out(&run(mid)) {
            short = mid;
        } else {
            enough = mid;
        }
    }
    let cause = run(enough);
    assert!(
        matches!(
            cause,
            InsertError::CornerSolve {
                cause: CornerError::LawCornersCross { .. },
                ..
            }
        ),
        "{enough}: {cause:?}"
    );
}

/// The crossing of the two rounds leans past the end face, 0.6 and 0.55 off: refused by the end,
/// on spline faces as on planes, in place of a body whose loop crosses itself.
#[test]
fn a_crossing_past_the_end_face_is_refused_on_spline_faces_too() {
    for g in [0.3, 0.35] {
        for way in ways() {
            let got = rounded((29.1, g), [3.0, 3.0, 3.3, 3.5], way).map(|b| b.faces().count());
            assert!(
                matches!(
                    got,
                    Err(InsertError::CornerSolve {
                        cause: CornerError::LawCornerPastEnd { .. },
                        ..
                    })
                ),
                "{g} {way:?}: {got:?}"
            );
        }
    }
}

/// 9e-3 past the limit, where on spline faces the crossing is marched and its curve has weights.
#[test]
fn a_marched_crossing_past_the_zone_is_refused_by_name() {
    refused((15.0, 0.335), [3.5, 3.5, 3.3, 3.0]);
}

/// Within a hair of the limit, `g = 0.326484`: 1e-5 and 2e-6 past it at the piece's middle the
/// round is refused; where 1e-6 and 5e-6 of the piece are left there it builds.
#[test]
fn a_piece_with_any_middle_left_builds() {
    let r = [3.0, 3.0, 3.2, 3.0];
    refused((15.0, 0.326_478_3), r);
    refused((15.0, 0.326_482_8), r);
    builds((15.0, 0.326_484_5), r, 29_940.150_762);
    builds((15.0, 0.326_486_5), r, 29_940.150_761);
}

/// Whether `body` owes that the meetings of a piece's two ends are all found.
fn owes_meetings(body: &Brep) -> bool {
    body.noted().iter().any(|b| {
        matches!(
            b,
            Basis::Sampled { owed } | Basis::Decided { owed } if *owed == Owed::SplitMeetingsUnproved
        )
    })
}

/// A change of a millionth and of a hundred-millionth of a millimetre, with 1.6e-7 of the piece left
/// at its middle. On planes its ends come within the resolution there at so small an angle that the
/// search for their meetings is not proved to be complete: the round is right, and says so; with the
/// middle used up by as much it is refused. On spline faces the two rounds at the peak are so near
/// each other that they end on one touch circle there, within the resolution of both, which passes no
/// other end: that body has the balls' volume too, on both sides of the limit.
#[test]
fn a_piece_whose_ends_are_not_proved_apart_is_built_and_owes_it() {
    for (g, r, want) in [
        (0.000_788_339_128_242_566, 3.000_001, 29_942.057_494_5),
        (0.000_078_904_082_574_595_15, 3.000_000_01, 29_942.057_504_0),
    ] {
        let r = [3.0, 3.0, r, 3.0];
        let past = g - 3.2e-7;
        builds((15.0, g), r, want);
        for way in ways() {
            let out = rounded((15.0, g), r, way).unwrap();
            assert_eq!(
                owes_meetings(&out),
                !way.1,
                "{g} {way:?}: {:?}",
                out.noted()
            );
        }
        for way in ways() {
            let got = rounded((15.0, past), r, way);
            if way.1 {
                right(&got.unwrap(), want, &format!("{past} {way:?}"), way.0);
            } else {
                let got = got.map(|b| b.faces().count());
                assert!(
                    matches!(
                        got,
                        Err(InsertError::CornerSolve {
                            cause: CornerError::LawCornersCross { .. },
                            ..
                        })
                    ),
                    "{past} {way:?}: {got:?}"
                );
            }
        }
    }
}

/// Ends that stand clear of each other are proved to, and owe nothing of the kind.
#[test]
fn a_piece_whose_ends_stand_apart_owes_no_meeting() {
    for way in ways() {
        let out = rounded((15.0, 0.5), [3.5, 3.5, 3.3, 1.0], way).unwrap();
        assert!(!owes_meetings(&out), "{way:?}: {:?}", out.noted());
    }
}
