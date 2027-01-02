// Written for solidcorex. Apache-2.0.
//! A blend at the foot of a step longer than its plate, under an overhang whose underside rises from the
//! plate's end by more than 10 degrees (row `PF13257`, issue 3990). Stop ends on the plate's end face,
//! carried on, at every rise and says what goes on past it; Run on goes on to the underside's plane or the
//! step's far end, as the rule before does.
//!
//! The plate is 30 long, z -10 to 0, the step 12 deep and 8 high with its wall's foot at y = 14. The volumes
//! are by hand.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, EndAt, EndChoice, EndStyle, InsertError, NoChoice, OldRule, blend_ends,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    chamfer_ask, cut, edge_at, extrude_on, frame, full_clean, p3, plane_xy, plane_xz, polygon,
    round_ask, union, vol,
};

const STYLES: [EndStyle; 3] = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];

#[derive(Debug, Clone, Copy)]
struct Part {
    /// How far the step runs on past the plate's end at x = 30, and how far its underside rises over that.
    past: f64,
    rise: f64,
    /// How far the wall's top stands back from its foot.
    wall: f64,
    /// How far the plate's end runs on over 14 of y, through the step's foot, the underside with it.
    skew: f64,
    /// How far that end stands out at the plate's bottom.
    under: f64,
}

const PLAIN: Part = Part {
    past: 6.0,
    rise: 6.0,
    wall: 0.0,
    skew: 0.0,
    under: 0.0,
};

impl Part {
    fn body(self) -> Brep {
        let plate = if self.under == 0.0 {
            let far = 30.0 + self.skew * 12.0 / 14.0;
            let plan = [
                [0.0, 0.0],
                [30.0 - self.skew, 0.0],
                [far, 26.0],
                [0.0, 26.0],
            ];
            extrude_on(&plane_xy(), polygon(&plan), vec![], -10.0, 0.0)
        } else {
            let end = 30.0 + self.under;
            let side = [[0.0, -10.0], [end, -10.0], [30.0, 0.0], [0.0, 0.0]];
            extrude_on(&plane_xz(), polygon(&side), vec![], -26.0, 0.0)
        };
        let across = frame(Point3::ORIGIN, Vec3::X, Vec3::Y);
        let section = [
            [14.0, 0.0],
            [26.0, 0.0],
            [26.0, 8.0],
            [14.0 + self.wall, 8.0],
        ];
        let step = extrude_on(&across, polygon(&section), vec![], 0.0, 30.0 + self.past);
        // the wedge under the overhang, its edge along the plate's end
        let q = self.skew / 14.0;
        let h = fmath::hypot(1.0, q);
        let (along, out) = (
            Vec3::new(-q / h, -1.0 / h, 0.0),
            Vec3::new(1.0 / h, -q / h, 0.0),
        );
        let at = frame(Point3::new(30.0 + 16.0 * q, 30.0, 0.0), along, out);
        let wedge = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, self.rise / self.past * h * 20.0],
        ];
        let wedge = extrude_on(&at, polygon(&wedge), vec![], 0.0, 24.0 * h);
        union(&plate, &cut(&step, &wedge))
    }

    /// What a chamfer of 3 gains that stops at the plate's end.
    fn chamfer(self) -> f64 {
        let up = fmath::hypot(self.wall, 8.0);
        let (y, z) = (3.0 * self.wall / up, 3.0 * 8.0 / up);
        0.5 * 3.0 * z * (30.0 + self.skew / 14.0 * (y - 3.0) / 3.0 - self.under / 10.0 * z / 3.0)
    }

    /// What a round of 3 gains that stops there, at an upright wall.
    fn round(self) -> f64 {
        let (area, off) = round_section();
        area * (30.0 - (self.skew / 14.0 + self.under / 10.0) * off)
    }
}

/// The area a round of 3 fills in a square corner, and its centroid's distance from either side.
fn round_section() -> (f64, f64) {
    let area = 9.0 * (1.0 - PI / 4.0);
    (area, 3.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI))
}

/// The cavity `part` leaves in a block.
fn cavity(part: &Brep) -> Brep {
    let around = polygon(&[[-15.0, -5.0], [50.0, -5.0], [50.0, 35.0], [-15.0, 35.0]]);
    cut(&extrude_on(&plane_xy(), around, vec![], -15.0, 15.0), part)
}

fn foot(b: &Brep) -> Vec<EdgeId> {
    vec![edge_at(b, p3(10.0, 14.0, 0.0))]
}

fn options(ends: EndStyle) -> BlendOptions {
    BlendOptions {
        ends,
        ..BlendOptions::default()
    }
}

fn blended(
    b: &Brep,
    ask: BlendAsk,
    opts: &BlendOptions,
    settings: &Settings,
    stop: &Stop,
) -> Result<(Brep, Vec<Warning>, u64), InsertError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    let made = blend_with(b, &[ask], opts, &mut cx)?;
    let report = made.done.report;
    Ok((made.done.body, report.warnings, report.work))
}

/// What a blend says of its ends: how many stopped, and how many ran past.
fn said(warnings: &[Warning]) -> [usize; 2] {
    let stopped = |w: &&Warning| matches!(w.kind, WarningKind::BlendStoppedUnderRise { .. });
    let ran = |w: &&Warning| matches!(w.kind, WarningKind::BlendRanPastEnd { .. });
    [
        warnings.iter().filter(stopped).count(),
        warnings.iter().filter(ran).count(),
    ]
}

/// The blend on planes and on their nets, in both modes and by every style: Stop gains `stop`, the other two
/// `run`. Each is Full clean.
fn gains(what: &str, b: &Brep, ask: fn(Vec<EdgeId>, f64) -> BlendAsk, [stop, run]: [f64; 2]) {
    let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let choice = (stop - run).abs() > 1e-9;
    for (kind, b) in [("planes", b), ("nets", &nets)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for ends in STYLES {
                let what = format!("{what}, {kind}, {proofs:?}, {ends:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (done, warnings, _) = blended(
                    b,
                    ask(foot(b), 3.0),
                    &options(ends),
                    &settings,
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e}"));
                let gain = if ends == EndStyle::Square { stop } else { run };
                let off = vol(&done) - vol(b) - gain;
                assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
                full_clean(&done, &what);
                let says = match ends {
                    EndStyle::Square if choice => [1, 0],
                    EndStyle::RunOn if choice => [0, 1],
                    _ => [0, 0],
                };
                assert_eq!(said(&warnings), says, "{what}");
            }
        }
    }
}

/// From just over 10 degrees to a steep rise, and the cavity such a part leaves, where the blend cuts.
#[test]
fn stop_ends_at_the_plate_and_run_on_at_the_underside() {
    let (area, off) = round_section();
    for (past, rise) in [(6.0, 2.0), (6.0, 6.0), (1.5, 6.0)] {
        let part = Part {
            past,
            rise,
            ..PLAIN
        };
        let b = part.body();
        let slope = rise / past;
        // the chamfer's section is `3 - z` wide at the height z, and the step ends `past` on
        let met = (slope * past).min(3.0);
        let chamfer = (1.5 * met * met - met * met * met / 3.0) / slope
            + past * 0.5 * (3.0 - met) * (3.0 - met);
        let inside = cavity(&b);
        let stop = part.chamfer();
        let gain = [stop, stop + chamfer];
        let what = format!("{rise} over {past}");
        gains(&what, &b, chamfer_ask, gain);
        gains(
            &format!("{what}, cavity"),
            &inside,
            chamfer_ask,
            gain.map(|g| -g),
        );
        if past * slope >= 3.0 {
            let stop = part.round();
            let gain = [stop, stop + area * off / slope];
            gains(&what, &b, round_ask, gain);
            gains(
                &format!("{what}, cavity"),
                &inside,
                round_ask,
                gain.map(|g| -g),
            );
        }
    }
}

/// The rise at which the underside no longer counts as the plate's top carried on: below it the rule before
/// stops too. Stop says at either that the underside rises.
#[test]
fn the_ten_degrees_give_the_end_its_choice() {
    for (degrees, rises) in [(9.99, false), (10.01, true)] {
        let part = Part {
            rise: 6.0 * fmath::tan(f64::to_radians(degrees)),
            ..PLAIN
        };
        let b = part.body();
        // past the end the step stops before the underside's plane is above the chamfer's top
        let met = part.rise;
        let more = (1.5 * met * met - met * met * met / 3.0) / (met / 6.0)
            + 3.0 * (3.0 - met) * (3.0 - met);
        let stop = part.chamfer();
        let run = if rises { stop + more } else { stop };
        for (ends, gain, says) in [
            (EndStyle::AsBefore, run, [0, 0]),
            (EndStyle::Square, stop, [1, 0]),
        ] {
            let what = format!("{degrees} degrees, {ends:?}");
            let ask = chamfer_ask(foot(&b), 3.0);
            let (done, warnings, _) =
                blended(&b, ask, &options(ends), &Settings::new(), &Stop::new()).unwrap();
            let off = vol(&done) - vol(&b) - gain;
            assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
            full_clean(&done, &what);
            assert_eq!(said(&warnings), says, "{what}");
        }
    }
}

/// A wall and a plate's end that lean: Stop ends on the end face carried on, the underside 45 degrees up.
#[test]
fn stop_ends_on_a_leaning_end_carried_on() {
    for s in [-1.0, 1.0] {
        for part in [
            Part {
                wall: 2.0 * s,
                ..PLAIN
            },
            Part {
                skew: 3.0 * s,
                ..PLAIN
            },
            Part {
                under: 1.0 * s,
                ..PLAIN
            },
            Part {
                under: 0.5 * s - 3.5,
                ..PLAIN
            },
        ] {
            let b = part.body();
            let chamfer: fn(Vec<EdgeId>, f64) -> BlendAsk = chamfer_ask;
            let mut asks = vec![(chamfer, part.chamfer())];
            if part.wall == 0.0 {
                asks.push((round_ask, part.round()));
            }
            for (ask, gain) in asks {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{part:?}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let opts = options(EndStyle::Square);
                    let ask = ask(foot(&b), 3.0);
                    let (done, warnings, _) =
                        blended(&b, ask, &opts, &settings, &Stop::new()).unwrap();
                    let off = vol(&done) - vol(&b) - gain;
                    assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
                    full_clean(&done, &what);
                    assert_eq!(said(&warnings), [1, 0], "{what}");
                }
            }
        }
    }
}

/// The plate's end and the underside both run on by 3 over 14 across the step's foot, both styles on planes and
/// nets. By hand, `y` into the step from the foot and `z` up: the blend's section times its length at the
/// section's centroid, `30 + 3/14 y`, and `z` more for a run-on.
#[test]
fn both_styles_end_on_their_own_plane_at_a_skew_end() {
    let part = Part { skew: 3.0, ..PLAIN };
    let b = part.body();
    gains(
        "skew chamfer",
        &b,
        chamfer_ask,
        [134.035_714_286, 138.535_714_286],
    );
    gains(
        "skew round",
        &b,
        round_ask,
        [57.665_156_685, 58.959_406_273],
    );
}

/// An end that leans back over the blend by more than 10 degrees would end it short of the picked edge's
/// end. There every style goes on to the underside, as down a rib's sloping end, and no choice is offered.
#[test]
fn an_end_that_leans_back_over_the_blend_has_no_choice() {
    for (degrees, choice) in [
        (9.99, true),
        (9.999_99, true),
        (10.0, true),
        (10.000_01, false),
        (10.01, false),
    ] {
        let part = Part {
            under: 10.0 * fmath::tan(f64::to_radians(degrees)),
            ..PLAIN
        };
        let b = part.body();
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = [chamfer_ask(foot(&b), 3.0)];
        let ends = blend_ends(&b, &ask, &BlendOptions::default(), &mut cx).unwrap();
        let end = ends.iter().find(|x| x.point.x > 29.0).unwrap();
        if choice {
            assert_eq!(end.choice, EndChoice::Offered, "{degrees}");
            assert_eq!(end.old_rule, OldRule::Is(EndStyle::RunOn), "{degrees}");
        } else {
            let none = EndChoice::None(NoChoice::EndsOnFace);
            assert_eq!(end.choice, none, "{degrees}");
        }
        // the whole chamfer runs to the underside, 1 up over 1
        let run = 4.5 * 31.0;
        let gain = [if choice { part.chamfer() } else { run }, run];
        gains(&format!("{degrees} degrees back"), &b, chamfer_ask, gain);
    }
}

/// Both ends under an overhang, each with a style of its own.
#[test]
fn each_end_keeps_its_own_style() {
    let left = polygon(&[[0.0, 0.0], [-6.0, 0.0], [-6.0, 8.0], [0.0, 8.0]]);
    let more = extrude_on(&plane_xz(), left, vec![], -26.0, -14.0);
    let wedge = polygon(&[[0.0, 0.0], [-7.0, 7.0], [-7.0, 0.0]]);
    let more = cut(&more, &extrude_on(&plane_xz(), wedge, vec![], -27.0, -13.0));
    let b = union(&PLAIN.body(), &more);
    let at = |x: f64| {
        let near = |p: Point3| (p - Point3::new(x, 14.0, 0.0)).length() < 1e-6;
        b.vertices().find(|v| near(v.point())).unwrap().id()
    };
    for a in STYLES {
        for c in STYLES {
            let ends = [(0.0, a), (30.0, c)].map(|(x, style)| EndAt {
                edge: foot(&b)[0],
                vertex: at(x),
                style,
            });
            let ran = ends.iter().filter(|x| x.style != EndStyle::Square).count();
            let opts = BlendOptions {
                end_at: ends.to_vec(),
                ..BlendOptions::default()
            };
            let ask = chamfer_ask(foot(&b), 3.0);
            let (done, _, _) = blended(&b, ask, &opts, &Settings::new(), &Stop::new()).unwrap();
            let off = vol(&done) - vol(&b) - 4.5 * (30.0 + ran as f64);
            assert!(off.abs() < 1e-5, "{a:?}, {c:?}: off by {off:e}");
            full_clean(&done, &format!("{a:?}, {c:?}"));
        }
    }
}

/// Short of its work the blend that stops is `Exhausted`, never another refusal or another body, and a stop
/// is `Cancelled`.
#[test]
fn short_of_its_work_the_stopping_blend_is_exhausted() {
    let b = scx_bodyq::nurbs_twin(&PLAIN.body(), &[]).unwrap().body;
    let opts = options(EndStyle::Square);
    let run = |settings: &Settings, stop: &Stop| {
        blended(&b, chamfer_ask(foot(&b), 3.0), &opts, settings, stop)
            .map(|(made, _, work)| (vol(&made) - vol(&b), work))
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let (_, work) = run(&Settings::new(), &go).unwrap();
    let limits = std::iter::successors(Some(0_u64), |l| Some(l + 1 + l / 6));
    let mut built = false;
    for limit in limits.take_while(|&l| l < work).chain([work - 1, work]) {
        match run(&Settings::new().with_budget(limit), &go) {
            Ok((gain, _)) => {
                assert!((gain - PLAIN.chamfer()).abs() < 1e-5, "{limit}: {gain}");
                built = true;
            }
            Err(e) => assert!(!built && e == ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
    }
    assert!(built);
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(&Settings::new(), &stop), Err(ErrorKind::Cancelled));
}

/// A step that starts 5 in from the plate's other end, where a fill asked to run straight on has no wall to go on
/// along and gains nothing: what the end under the overhang does is its own style's beside it too.
#[test]
fn beside_a_run_on_straight_on_the_overhang_keeps_its_style() {
    let plate = [[0.0, 0.0], [30.0, 0.0], [30.0, 26.0], [0.0, 26.0]];
    let plate = extrude_on(&plane_xy(), polygon(&plate), vec![], -10.0, 0.0);
    let side = polygon(&[
        [5.0, 0.0],
        [30.0, 0.0],
        [36.0, 6.0],
        [36.0, 8.0],
        [5.0, 8.0],
    ]);
    let b = union(&plate, &extrude_on(&plane_xz(), side, vec![], -26.0, -14.0));
    let end = |x: f64| {
        let near = |p: Point3| (p - Point3::new(x, 14.0, 0.0)).length() < 1e-6;
        b.vertices().find(|v| near(v.point())).unwrap().id()
    };
    for a in [EndStyle::Square, EndStyle::RunOn] {
        for (c, right) in [(EndStyle::Square, 0.0), (EndStyle::RunOn, 1.0)] {
            let what = format!("{a:?}, {c:?}");
            let opts = BlendOptions {
                end_at: [(5.0, a), (30.0, c)]
                    .map(|(x, style)| EndAt {
                        edge: foot(&b)[0],
                        vertex: end(x),
                        style,
                    })
                    .to_vec(),
                ..BlendOptions::default()
            };
            let ask = chamfer_ask(foot(&b), 3.0);
            let (done, _, _) = blended(&b, ask, &opts, &Settings::new(), &Stop::new())
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let off = vol(&done) - vol(&b) - 4.5 * (25.0 + right);
            assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
            full_clean(&done, &what);
        }
    }
}

/// The foot picked together with the underside's own edge, which goes on from the foot's end: the two meet there,
/// which is no end, and every style builds one body.
#[test]
fn a_picked_edge_that_goes_on_from_the_foot_leaves_no_end() {
    let b = PLAIN.body();
    let picks = vec![foot(&b)[0], edge_at(&b, p3(33.0, 14.0, 3.0))];
    for ask in [chamfer_ask(picks.clone(), 1.0), round_ask(picks, 1.0)] {
        let made = STYLES.map(|ends| {
            let ask = ask.clone();
            let (done, warnings, _) =
                blended(&b, ask, &options(ends), &Settings::new(), &Stop::new()).unwrap();
            full_clean(&done, &format!("{ends:?}"));
            assert_eq!(said(&warnings), [0, 0], "{ends:?}");
            vol(&done)
        });
        assert!(made.iter().all(|v| (v - made[0]).abs() < 1e-9), "{made:?}");
    }
}
