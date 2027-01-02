// Written for solidcorex. Apache-2.0.
//! Row PF11966: a block's underside moved up in two steps, past where a leaning bar goes out through the block's
//! side. Where the first step stops within the resolution of that place the underside borders on the bar along the
//! side's own line. The second step would take the block's slab and leave the bar outside the block alone, as one move
//! does. The faces there are those of a bevel beside a notch with an undercut slot behind it, which such a move trims
//! (row PF12230), so it may be refused by name, as may a step that stops short of the place by the resolution or one
//! beside a bar that leans little: none may cut the block along the bar.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use common::move_in_plane as move_faces;
use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, Cut, CutRegion, boolean, imprint_curves};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_curve::{Curve, Line};
use scx_local::{
    LocalError, LocalRefusal, Motion, MoveOptions, MoveRefusal, PastEnd, move_faces_with,
};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The outline `at`, as (x, z), over y from `from` to `to`.
fn prism(at: &[[f64; 2]], from: f64, to: f64) -> Brep {
    tilted(at, from, to, 0.0)
}

/// [`prism`], going up by `tilt` along y.
fn tilted(at: &[[f64; 2]], from: f64, to: f64, tilt: f64) -> Brep {
    let corner = |i: usize| {
        let [x, z] = at.get(i % at.len()).copied().unwrap();
        Point2::new(x, z)
    };
    let segments = (0..at.len()).map(|i| Segment::Line {
        start: corner(i),
        end: corner(i + 1),
    });
    let on = Frame::new(Point3::ORIGIN, -Vec3::Y - Vec3::Z * tilt, Vec3::X).unwrap();
    with_cx(|cx| {
        let region = Region::new(segments.collect(), vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(-to), mm(-from));
        scx_make::extrude(&region, &on, span, cx).unwrap().body
    })
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let mut own = PlainCx::new();
    boolean(a, b, op, &mut own.cx(&doc())).unwrap().body
}

/// The volume of `b`, its full check clean.
fn size(b: &Brep) -> f64 {
    with_cx(|cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
        let to = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let mut budget = scx_num::budget::Budget::unlimited();
        scx_mass::volume(b, to, cx.scratch, &mut budget, cx.stop)
            .unwrap()
            .value
    })
}

/// The flat face at the height `z` that looks down (`out` -1) or up, moved up by `by`.
fn up(b: &Brep, out: f64, z: f64, by: f64) -> Brep {
    tried(b, out, z, by).unwrap()
}

fn tried(b: &Brep, out: f64, z: f64, by: f64) -> Result<Brep, LocalError> {
    tried_past(PastEnd::Stop, b, out, z, by)
}

/// [`tried`], with the choice past an end.
fn tried_past(past: PastEnd, b: &Brep, out: f64, z: f64, by: f64) -> Result<Brep, LocalError> {
    let at = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(p, n)| n.z * out > 0.999_999_9 && (p.z - z).abs() < 1e-7)
    };
    let f = b.faces().find(at).unwrap().id();
    let (by, options) = (Motion::Translate(Vec3::Z * by), MoveOptions::from(past));
    with_cx(|cx| move_faces_with(b, &[f], by, options, cx)).map(|m| m.body)
}

/// A little past the place the first step leaves a strip of the bar's end below the underside; the second goes on
/// past the end of the bar inside the block. The bar goes out through two sides, and the block's side is upright.
#[test]
fn an_underside_goes_on_past_the_end_of_a_bar_in_the_block() {
    let (s, c) = (fmath::sin(0.2), fmath::cos(0.2));
    let p = |u: f64, v: f64| [6.0 + u * c - v * s, 0.5 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 2.0), p(0.0, 2.0)];
    let square = [[0.0, 0.0], [13.0, 0.0], [13.0, 13.0], [0.0, 13.0]];
    let block = both(
        &prism(&square, 0.0, 13.0),
        &prism(&bar, 6.0, 15.0),
        BooleanOp::Union,
    );
    let first = 0.5 + 7.0 * fmath::tan(0.2) + 1e-4;
    let got = size(&up(&up(&block, -1.0, 0.0, first), -1.0, first, 0.7));
    let want = size(&block) - 169.0 * (first + 0.7);
    assert!((got - want).abs() < 1e-6, "{got} for {want}");
}

#[test]
fn an_underside_goes_on_past_where_a_leaning_bar_leaves_the_block() {
    let mut bad: Vec<String> = Vec::new();
    let mut stopped = 0;
    for slope in [0.05, 0.4] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let bar = prism(&bar, 4.0, 15.0);
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let block = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        // The same shape as a hollow, its floor moved up into it.
        let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
        let hollow = both(&prism(&stock, -5.0, 20.0), &block, BooleanOp::Subtract);
        let leaves = 1.0 + 7.0 * fmath::tan(slope);
        for stop in [-1e-4, -1e-5, -4e-6, 0.0, 4e-6, 1e-5, 1e-4] {
            for by in [0.02, 0.3, -0.02] {
                let first = leaves + stop;
                let slab = 144.0 * (first + by);
                for (b, out, more) in [(&block, -1.0, -slab), (&hollow, 1.0, slab)] {
                    let of = format!("{slope} {stop} {by} {out}");
                    // Within the resolution of the place the first step may be refused; farther off it is made.
                    let near = stop.abs() <= 1e-5;
                    let there = match tried(b, out, 0.0, first) {
                        Err(LocalError::Refused(_)) if near => continue,
                        there => there.unwrap(),
                    };
                    stopped += usize::from(!near);
                    match tried(&there, out, first, by) {
                        Ok(made) => {
                            let off = size(&made) - size(b) - more;
                            if off.abs() > 1e-6 {
                                bad.push(format!("{of}: {off}"));
                            }
                        }
                        // At the place the faces do not tell the bar from a bevel (row PF12230).
                        Err(LocalError::Refused(_))
                            if near || slope < 0.1 || stop < 0.0 || by < 0.0 => {}
                        Err(e) => bad.push(format!("{of}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert_eq!(stopped, 24);
}

/// The bar goes out over both ends of the block's side. Where the underside would stop short of it by the resolution,
/// all along or at one end of a bar that is tilted as little, no wall is left there that a next step could go along:
/// that first step is refused by name, or every step after it is right.
#[test]
fn an_underside_does_not_stop_a_hair_short_of_a_bar_as_wide_as_the_block() {
    const GAP: &str = "Refused(Replace(GapDoesNotClose { faces: [FaceId(4), FaceId(3)], cause: \
                       FaceCloses { face: FaceId(4) } }))";
    let mut bad: Vec<String> = Vec::new();
    let least = 1e-5 / 12.0;
    for (slope, tilt, short, refused) in [
        (0.05, 0.0, 1e-5, true),
        (0.2, 0.0, 1e-5, true),
        (0.4, 0.0, 1e-5, true),
        (0.2, 0.0, 3e-6, true),
        (0.2, 5e-7, 4e-6, true),
        (0.2, -5e-7, 1e-5, true),
        (0.2, least, 0.0, true),
        (0.2, -least, 1e-5, true),
        // Past the place by 5e-6 at the bar's higher end and 2.9e-5 at the other: it stops, and every next step is right.
        (0.4, -2e-6, -5e-6, false),
        (0.2, least, 2e-6, false),
        (0.2, -least, 1.2e-5, false),
    ] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let bar = tilted(&bar, -3.0, 15.0, tilt);
        let block = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        // The height at which the bar's underside leaves the side at y = 0.
        let leaves = (1.0 + 7.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt();
        let first = leaves - short;
        let of = format!("{slope} {tilt} {short}");
        let there = match tried(&block, -1.0, 0.0, first) {
            Ok(there) => there,
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { .. }))) => continue,
            // This one the replacement refuses, by the same two faces.
            Err(e) if (slope, tilt, short) == (0.2, 0.0, 3e-6) && format!("{e:?}") == GAP => {
                continue;
            }
            Err(e) => {
                bad.push(format!("{of}: {e:?}"));
                continue;
            }
        };
        if refused {
            bad.push(format!("{of}: made"));
        }
        for by in [0.02, 0.3, -0.02, -0.3] {
            match tried(&there, -1.0, first, by) {
                Ok(made) => {
                    let off = size(&made) - size(&block) + 144.0 * (first + by);
                    if off.abs() > 1e-6 {
                        bad.push(format!("{of} {by}: {off}"));
                    }
                }
                Err(LocalError::Refused(_)) => {}
                Err(e) => bad.push(format!("{of} {by}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The same bar as a hollow in a stock, its floor moved up to `short` under the place where the bar's underside
/// leaves the hollow's side. The wall left there is as high as the resolution at most, and the floor comes to it with
/// a corner that has the underside across both its edges. Every next move of that floor is right or refused by name:
/// it does not follow the underside, which took up to 10.79 mm3 of the stock away or left it standing.
#[test]
fn a_floor_that_lost_the_wall_beside_a_bar_is_not_moved_on_along_the_bar() {
    let mut bad: Vec<String> = Vec::new();
    for (slope, tilt, short) in [
        (0.05, 0.0, 1e-5),
        (0.05, 5e-7, 4e-6),
        (0.05, -5e-7, 1e-5),
        (0.2, 0.0, 1e-5),
        (0.2, -5e-7, 1e-5),
        (0.4, 0.0, 1e-5),
        (0.4, -5e-7, 1e-5),
    ] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
        let bar = tilted(&bar, -3.0, 15.0, tilt);
        let part = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        let hollow = both(&prism(&stock, -5.0, 20.0), &part, BooleanOp::Subtract);
        let first = (1.0 + 7.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt() - short;
        // The first move is right by itself and stays.
        let there = up(&hollow, 1.0, 0.0, first);
        let off = size(&there) - size(&hollow) - 144.0 * first;
        assert!(off.abs() < 1e-6, "{slope} {tilt} {short}: {off}");
        for by in [0.02, 0.3, -0.02, -0.3] {
            let of = format!("{slope} {tilt} {short} {by}");
            match tried(&there, 1.0, first, by) {
                Ok(made) => {
                    let off = size(&made) - size(&hollow) - 144.0 * (first + by);
                    if off.abs() > 1e-6 {
                        bad.push(format!("{of}: {off}"));
                    }
                }
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { .. }))) => {}
                Err(e) => bad.push(format!("{of}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A bar that rises by `tilt` along y, going out through the side x = 14 of a block 14 x 10 x 14: the block, the same
/// as a hollow in a stock, and how high the bar's underside is over that side at y = 0 and y = 10.
fn beside_a_tilted_bar(slope: f64, tilt: f64) -> (Brep, Brep, [f64; 2]) {
    let (s, c) = (fmath::sin(slope), fmath::cos(slope));
    let p = |u: f64, v: f64| [6.0 + u * c - v * s, 1.5 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(11.0, 0.0), p(11.0, 2.0), p(0.0, 2.0)];
    let square = [[0.0, 0.0], [14.0, 0.0], [14.0, 14.0], [0.0, 14.0]];
    let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
    let bar = tilted(&bar, -4.0, 14.0, tilt);
    let block = both(&prism(&square, 0.0, 10.0), &bar, BooleanOp::Union);
    let hollow = both(&prism(&stock, -6.0, 16.0), &block, BooleanOp::Subtract);
    let low = (1.5 + 8.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt();
    (block, hollow, [low, low + 10.0 * tilt])
}

/// The floor of the hollow stands on the bar's underside with a wall that tapers along y to nothing, or to less than
/// the resolution: the first move stops where the underside leaves the side at its higher end, or 4e-6 past it. A
/// step back goes past all of that wall. It is right or refused by name: the wall was taken for one that closes, and
/// the floor ran back down along the underside, 0.3 x 0.3 x 10 / (2 tan 0.4) = 1.06 mm3 too much left standing.
#[test]
fn a_floor_does_not_go_back_along_a_bar_past_the_wall_left_on_it() {
    let mut bad: Vec<String> = Vec::new();
    for (tilt, past) in [(-1e-5, 0.0), (-1e-5, 4e-6), (4e-6, 0.0), (1e-4, 4e-6)] {
        let (_, hollow, ends) = beside_a_tilted_bar(0.4, tilt);
        let first = ends[0].max(ends[1]) + past;
        let there = up(&hollow, 1.0, 0.0, first);
        for by in [0.02, 0.3, -0.02, -0.3] {
            let of = format!("{tilt} {past} {by}");
            match tried(&there, 1.0, first, by) {
                Ok(made) => {
                    let off = size(&made) - size(&hollow) - 140.0 * (first + by);
                    if off.abs() > 1e-6 {
                        bad.push(format!("{of}: {off}"));
                    }
                }
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { .. })))
                    if by < 0.0 => {}
                Err(e) => bad.push(format!("{of}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The first move stops at the lower end of the underside, a tapering wall of the side still under it. The next one
/// goes on past that wall in the hollow, on by hand's volume; it was refused, the wall taken for one that closes.
#[test]
fn a_floor_goes_on_past_a_wall_that_tapers_under_a_bar() {
    for (slope, tilt) in [(0.05, 2e-6), (0.2, 1e-5), (0.4, 1e-4)] {
        let (_, hollow, [low, _]) = beside_a_tilted_bar(slope, tilt);
        let there = up(&hollow, 1.0, 0.0, low);
        for by in [0.02, 0.3] {
            let made = up(&there, 1.0, low, by);
            let off = size(&made) - size(&hollow) - 140.0 * (low + by);
            assert!(off.abs() < 1e-6, "{slope} {tilt} {by}: {off}");
        }
    }
}

/// A cube of 12 joined with a bar that goes out through its side at 0.4 and past both its ends by 3, all cut off flat
/// 4e-6 under where the bar's underside leaves the side. The underside stands on the bar's section at both ends, up to
/// that line. Moved up it is trimmed by the bar's slope, as the same body cut off higher is: the section goes, 6 x 2 /
/// sin 0.4 a millimetre, and beside the cube the wedge 12 h^2 / (2 tan 0.4) past the side. The strip of the side over
/// it is no wall it still ends on.
#[test]
fn an_underside_that_stands_on_a_bar_at_both_ends_is_trimmed_past_the_side_between() {
    let (s, c) = (fmath::sin(0.4), fmath::cos(0.4));
    let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
    let at = 1.0 + 7.0 * s / c - 4e-6;
    let cube = [
        [0.0, at],
        [12.0, at],
        [12.0, 12.0 + 9.0 * s / c],
        [0.0, 12.0],
    ];
    let under = [[-9.0, -9.0], [40.0, -9.0], [40.0, at], [-9.0, at]];
    let bar = tilted(&bar, -3.0, 15.0, 2e-6);
    let block = both(&prism(&cube, 0.0, 12.0), &bar, BooleanOp::Union);
    let block = both(&block, &prism(&under, -9.0, 29.0), BooleanOp::Subtract);
    for h in [0.02, 0.3] {
        let made = up(&block, -1.0, at, h);
        let gone = 144.0 * h + 12.0 * h / s + 12.0 * h * h * c / (2.0 * s);
        let off = size(&made) - size(&block) + gone;
        assert!(off.abs() < 1e-3, "{h}: {off}");
    }
}

/// A step 12 x 12 on ground that climbs from its foot at 0.4 and rises by `tilt` along y, its top at 12 `tilt`: its
/// upright side tapers from there to nothing. Lowered to where the ground's low end meets the side, the top of a
/// step of 0.12 um is made. Lowered past that by 0.02 or 1 it stops on the plane of the side and leaves the ground whole: a pit
/// 12 x 12. In a saved feature any is refused by name. It ran on down along the ground.
#[test]
fn a_step_is_not_lowered_along_the_ground_past_a_side_that_tapers() {
    for tilt in [1e-5_f64, 1e-3, 0.1] {
        let high = 12.0 * tilt;
        let l = (1.0 + tilt * tilt).sqrt();
        let ground = [
            [12.0, 0.0],
            [21.0, 9.0 * fmath::tan(0.4)],
            [21.0, 14.0],
            [12.0, 14.0],
        ];
        let base = prism(
            &[[0.0, -5.0], [20.0, -5.0], [20.0, 10.0], [0.0, 10.0]],
            0.0,
            12.0,
        );
        let over = tilted(&ground, -1.0, 13.0 * l, tilt);
        let above = [[-1.0, high], [12.0, high], [12.0, 14.0], [-1.0, 14.0]];
        let step = both(&base, &over, BooleanOp::Subtract);
        let step = both(&step, &prism(&above, -1.0, 13.0), BooleanOp::Subtract);
        if tilt < 1e-4 {
            let off = size(&up(&step, 1.0, high, -high)) - size(&step) + 144.0 * high;
            assert!(off.abs() < 1e-6, "{off}");
        }
        for more in [0.02, 1.0] {
            let off = size(&up(&step, 1.0, high, -high - more)) - size(&step);
            assert!(
                (off + 144.0 * (high + more)).abs() < 1e-6,
                "{tilt} {more}: {off}"
            );
            let got = tried_past(PastEnd::AsBefore, &step, 1.0, high, -high - more);
            assert!(
                matches!(got, Err(LocalError::Refused(_))),
                "{tilt} {more}: {got:?}"
            );
        }
    }
}

/// A bar that leans by less than the resolution over its length, the first move 1e-5 past the place: its underside is
/// the floor's own plane to all that can be told, and the floor goes on past it, in the block and in the hollow.
#[test]
fn a_floor_goes_on_beside_a_bar_that_leans_less_than_the_resolution() {
    for (slope, tilt) in [(1e-7, 5e-7), (3e-7, 5e-7)] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
        let bar = tilted(&bar, -3.0, 15.0, tilt);
        let block = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        let hollow = both(&prism(&stock, -5.0, 20.0), &block, BooleanOp::Subtract);
        let first = (1.0 + 7.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt() + 1e-5;
        for (b, out) in [(&block, -1.0), (&hollow, 1.0)] {
            let there = up(b, out, 0.0, first);
            for by in [0.02, 0.3] {
                let off = size(&up(&there, out, first, by)) - size(b) - out * 144.0 * (first + by);
                assert!(off.abs() < 1e-6, "{slope} {out} {by}: {off}");
            }
        }
    }
}

/// A block's end, L-shaped or with a round corner, divided by two straight cuts that start in line with a side of it
/// and turn: one patch has the other across both edges of that corner, in its own plane. Either patch and both of them
/// move in and out by hand's volume, also where the block stands turned and far out, and where the cuts meet aslant.
#[test]
fn a_patch_of_a_divided_end_moves_where_the_division_turns_in_line_with_a_side() {
    let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    };
    let ell = [
        [0.0, 0.0],
        [8.0, 0.0],
        [8.0, 4.0],
        [12.0, 4.0],
        [12.0, 12.0],
        [0.0, 12.0],
    ];
    let sharp: Vec<Segment> = (0..6).map(|i| line(ell[i], ell[(i + 1) % 6])).collect();
    // The corner at (0, 0) rounded by 3.
    let mut round = sharp.clone();
    round[0] = line([3.0, 0.0], [8.0, 0.0]);
    round[5] = line([0.0, 12.0], [0.0, 3.0]);
    round.push(Segment::Arc {
        centre: Point2::new(3.0, 3.0),
        start: Point2::new(0.0, 3.0),
        end: Point2::new(3.0, 0.0),
        sense: Sense::Forward,
    });
    let lost = 9.0 - 9.0 * std::f64::consts::PI / 4.0;
    let turn = 23.7_f64.to_radians();
    let aslant = Vec3::new(0.0, fmath::sin(turn), fmath::cos(turn));
    let places = [
        Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap(),
        Frame::new(Point3::new(1000.0, -2000.0, 500.0), aslant, Vec3::X).unwrap(),
    ];
    let mut bad: Vec<String> = Vec::new();
    for (sides, less) in [(&sharp, 0.0), (&round, lost)] {
        // The two cuts, and the area on the side of the origin.
        for (ends, area) in [
            ([[8.0, 4.0], [8.0, 8.0], [0.0, 8.0]], 64.0),
            ([[8.0, 4.0], [8.0, 9.0], [0.0, 6.0]], 60.0),
        ] {
            for (n, on) in places.iter().enumerate() {
                let z = on.z().as_vec();
                let at = |[x, y]: [f64; 2]| {
                    on.origin() + on.x().as_vec() * x + on.y().as_vec() * y + z * 6.0
                };
                let (whole, first, second) = with_cx(|cx| {
                    let region = Region::new(sides.clone(), vec![], cx.doc.resolution()).unwrap();
                    let span = scx_make::Span::new(mm(0.0), mm(6.0));
                    let made = scx_make::extrude(&region, on, span, cx).unwrap().body;
                    let end = made
                        .faces()
                        .find(|f| {
                            f.outward_flat().is_some_and(|(p, m)| {
                                m.dot(z) > 0.999_999 && (p - at([0.0, 0.0])).dot(z).abs() < 1e-6
                            })
                        })
                        .unwrap()
                        .id();
                    let along = |a: [f64; 2], b: [f64; 2]| {
                        let on = Line::through(at(a), at(b)).unwrap();
                        let over = Extent1d::new(0.0, 1.0).unwrap();
                        Cut::over(Curve::Line(on), over)
                    };
                    let cuts = [along(ends[0], ends[1]), along(ends[1], ends[2])];
                    let cut = imprint_curves(&made, end, &cuts, cx).unwrap();
                    assert_eq!(cut.regions.len(), 2);
                    // Before x = 8 and under the second cut.
                    let near = |r: &CutRegion| {
                        let v = r.inside - on.origin();
                        let (x, y) = (v.dot(on.x().as_vec()), v.dot(on.y().as_vec()));
                        x < 8.0 && y < ends[2][1] + (ends[1][1] - ends[2][1]) * x / 8.0
                    };
                    let first = cut.regions.iter().find(|r| near(r)).unwrap().face;
                    let second = cut.regions.iter().find(|r| !near(r)).unwrap().face;
                    (cut.done.body, first, second)
                });
                let area = area - less;
                let all = 128.0 - less;
                for (pick, area) in [
                    (vec![first], area),
                    (vec![second], all - area),
                    (vec![first, second], all),
                    (vec![second, first], all),
                ] {
                    for by in [-0.3, 0.3] {
                        let of = format!("{less} {ends:?} place {n} {pick:?} {by}");
                        let made =
                            with_cx(|cx| move_faces(&whole, &pick, Motion::Translate(z * by), cx));
                        match made {
                            Ok(made) => {
                                let off = size(&made.body) - all * 6.0 - area * by;
                                if off.abs() > 1e-6 {
                                    bad.push(format!("{of}: {off}"));
                                }
                            }
                            Err(e) => bad.push(format!("{of}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The bar goes on past the block's top as well, so no wall stands over it. Past the place by the resolution, told only
/// by the rounding, the first step is refused by name, or every step after it is right. The second stops on the plane of the
/// bar's end, 8 wide in the block: the wedge between that and the bar's underside stays open. In a saved feature it is closed.
#[test]
fn an_underside_does_not_stop_a_hair_past_a_bar_with_no_wall_over_it() {
    let mut bad: Vec<String> = Vec::new();
    let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
    for slope in [0.05, 0.2, 0.4] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 14.0), p(0.0, 14.0)];
        let block = both(
            &prism(&square, 0.0, 12.0),
            &prism(&bar, 4.0, 15.0),
            BooleanOp::Union,
        );
        for past in [4e-6, 1e-5, 1e-4] {
            let first = 1.0 + 7.0 * fmath::tan(slope) + past;
            let there = match tried(&block, -1.0, 0.0, first) {
                Err(LocalError::Refused(_)) if past <= 1e-5 => continue,
                there => there.unwrap(),
            };
            for by in [0.02, 0.3] {
                let open = 4.0 * (past + by) * (past + by) / fmath::tan(slope);
                for (way, open) in [(PastEnd::Stop, open), (PastEnd::AsBefore, 0.0)] {
                    match tried_past(way, &there, -1.0, first, by) {
                        Ok(made) => {
                            let off = size(&made) - size(&block) + 144.0 * (first + by) + open;
                            if off.abs() > 1e-6 {
                                bad.push(format!("{way:?} {slope} {past} {by}: {off}"));
                            }
                        }
                        Err(LocalError::Refused(_)) => {}
                        Err(e) => bad.push(format!("{way:?} {slope} {past} {by}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
